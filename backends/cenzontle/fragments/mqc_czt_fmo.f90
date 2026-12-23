!! The fragment molecular orbital method, to any order
module mqc_czt_fmo
   !! FMO_n: two nested self-consistencies, then a pass over every n-mer.
   !!
   !! **The inner SCF** is an ordinary fragment SCF -- orbitals converged
   !! against a fixed external potential.
   !!
   !! **The outer SCF**, the monomer loop, converges that potential. Every
   !! fragment is solved in the field of all the others, which changes its
   !! density, which changes the field every other fragment sees. Iterating the
   !! two until the monomer energies stop moving makes the fragment densities
   !! mutually consistent, and it is the step that separates this from computing
   !! fragments independently and adding corrections afterwards.
   !!
   !! **What the field is.** The embedding operator on fragment X, added to its
   !! core Hamiltonian and so present in every Fock build of its inner SCF:
   !!
   !!     u^X_mn = sum_{K/=X} [ -sum_{A in K} Z_A <m|1/|r-R_A||n>
   !!                           + sum_{ls in K} D^K_ls (mn|ls) ]
   !!
   !! -- exact nuclear attraction to the other fragments' nuclei, and the exact
   !! Coulomb operator of their electron densities. Both are integrals over the
   !! real densities, which is the point: a fragment feels the field the rest of
   !! the system genuinely makes, and a dimer feels the field of the converged
   !! monomers, not a set of fitted point charges.
   !!
   !! Replacing that second term with atomic point charges is the ESP-PTC
   !! approximation, available as `esp = "ptc"`. In FMO that is reserved for
   !! *distant* fragments.
   !!
   !! **Three methods live here, along two independent axes.** `esp` decides
   !! what field the fragments were computed in; `expansion` decides how their
   !! energies are assembled. The named methods are particular pairings:
   !!
   !!     esp = "exact", expansion = "fmo"   FMO2
   !!     esp = "ptc",   expansion = "mbe"   electrostatically embedded MBE
   !!     esp = "none",  expansion = "mbe"   plain MBE
   !!
   !! Point charges alone do not make a calculation EE-MBE: ESP-PTC under the
   !! FMO expansion is still FMO, and differs from EE-MBE by
   !! `Tr(D_I u_I) + Tr(D_J u_J) - Tr((D_I+D_J) u_IJ)`, which does not vanish.
   !!
   !! **The energy.** With `E'` an internal energy -- the fragment's own energy
   !! with its polarised density, not counting its interaction with the field --
   !! every group of fragments `S` contributes what its own subsets did not:
   !!
   !!     dE_S = E'_S + Tr(dD_S u_S) - sum over proper subsets T of S of dE_T
   !!
   !!     E = sum over all S up to the level of dE_S
   !!
   !! For a pair that unrolls to `E'_IJ - E'_I - E'_J` plus the pair's density
   !! response to the field outside it, and for a trimer to the usual three-body
   !! expression, neither being written down anywhere. `dD_S` is the n-mer's
   !! density less its members' densities laid side by side.
   !!
   !! **The response term belongs inside the recursion.** Left outside it, a
   !! pair's response is never cancelled by a trimer containing that pair, and
   !! the total misses exactness by precisely the sum of them -- invisible at
   !! level two, where nothing contains a pair.
   !!
   !! **Level `n` on `n` fragments is not an approximation.** The corrections
   !! telescope to the supermolecular energy. `check_fmo` climbs the ladder and
   !! ends on that equality rather than on a tolerance, which is what pins the
   !! many-body coefficients down.
   !!
   !! **Whole molecules by default, and a covalent cut has to be asked for.**
   !! `bond_breaking = "none"` refuses a partition that severs a bond;
   !! `"afo"` detaches it with an adjusted frozen orbital instead, under any
   !! field; with the exact one each neighbour acts as itself, ghost and
   !! split nucleus included (`cut_embedding`). The
   !! refusal of a cut is not a formality either: cut
   !! an even number of bonds per fragment -- a ring, a double bond -- and every
   !! electron count stays even, so nothing else objects, and cyclopropane split
   !! into three CH2 comes back 0.28 Hartree low. Connectivity is therefore
   !! checked directly, with the criterion [[mqc_bond_perception]] uses
   !! everywhere else.
   !!
   !! When a bond *is* detached, the orbital standing in for it comes from
   !! [[mqc_czt_afo]] and is held by [[mqc_fock_projector]]. What belongs
   !! here is the assembly: **`assemble_group` decides a group's boundaries from
   !! its own members, every time**, because a bond cut between two monomers is
   !! whole again inside the dimer holding both ends. Inheriting that decision
   !! from the members is what made an earlier capped version 11 Hartree wrong.
   !!
   !! **A detached atom is described by two fragments**, which is what a field
   !! on top of a frozen orbital has to account for. Its owner holds it with
   !! the hybrid there frozen empty; the fragment across the bond holds the
   !! same functions as a ghost with the bond pair in that hybrid, and the
   !! detached atom's core and other bonds projected out. **Its nucleus is
   !! split to match** -- `Z-1` with the owner, `+1` on the ghost -- so both
   !! fragments come out neutral closed shells and the two charges add back
   !! to `Z` in any group holding the whole bond. That leaves an embedded
   !! total exactly unchanged; see `nuc_charge` on `group_t` and
   !! `splits_nucleus`. So its
   !! density block and its atomic population both arrive twice and are added
   !! -- summing is the only apportionment that leaves the charges adding to the
   !! molecular charge -- and a group is then told not to feel its own share of
   !! that atom as an external charge. What is left of the term is the *other*
   !! fragment's share, which is outside and which the bond pair genuinely
   !! feels; see [[group_own_charge]].
   !!
   !! **Cost.** There are C(N,n) n-mers, so level three on twenty fragments is
   !! 1140 SCFs against 190 for level two. No level is refused, but the binomial
   !! is the whole story.
   use pic_types, only: dp, int_index, int64
   use pic_logger, only: logger => global_logger, verbose_level, debug_level, info_level
   use pic_io, only: to_char
   use mqc_convergence_report, only: convergence_header, convergence_footer
   use pic_mpi_lib, only: comm_t, allreduce, MPI_SUM
   use mqc_error, only: error_t, ERROR_VALIDATION
   use mqc_czt_efmo_pairs, only: vdw_scaled_distance
   use mqc_czt_subsets, only: enumerate_subsets, subtract_subsets
   use mqc_physical_fragment, only: system_geometry_t, to_angstrom
   use mqc_bond_perception, only: connected_components, find_severed_bonds, severed_bond_t
   use mqc_czt_afo, only: afo_model_t, afo_options_t, afo_lmo_set_t, &
                          build_bonded_model, bond_lmo_set, build_group_frozen_set, &
                          lmo_set_pack_size, lmo_set_pack, lmo_set_unpack, orient_cut, &
                          cuts_outside_group, group_electron_shift, &
                          peptide_bond_advice
   use mqc_fock_projector, only: fock_projector_t, build_frozen_basis
   use mqc_czt_integrals, only: czt_molecule_t, build_czt_molecule, &
                                atom_ao_blocks
   use mqc_czt_direct, only: schwarz_bounds, coulomb_from_blocks
   use mqc_czt_pieda, only: pieda_pair_terms_t, cholesky_occupied_orbitals, &
                            hl_density_from_orbitals, hl_prime_energy, combine_pieda_terms
   use mqc_dispersion_apply, only: dispersion_apply
   use mqc_czt_esp, only: esp_matrices
   use mqc_czt_charges, only: mulliken_charges, chelpg_charges
   use mqc_czt_rhf, only: rhf_result_t, SCF_GUESS_PROJ
   use mqc_scf_types, only: scf_numerics_t
   use mqc_cuest_iface, only: cuest_scf_settings_t, correlation_fitting_set
   use mqc_czt_fragment_solver, only: fragment_request_t, fragment_outcome_t, &
                                      solve_fragment_method, fragment_xc_context
   use mqc_czt_xc, only: xc_context_t
   use pic_sorting, only: sort_index
   use mqc_physical_constants, only: HARTREE_TO_KCALMOL
   implicit none
   private

   public :: fmo_options_t
   public :: fmo_result_t
   public :: fmo_pair_t
   public :: run_fmo2
   ! The cut-bond assembly, for EFMO, which detaches a bond exactly as FMO
   ! does and must decide a group's boundaries by the same rule.
   public :: afo_context_t
   public :: group_t
   public :: build_cut_context
   public :: assemble_cut_group
   public :: group_projector

   type :: fmo_options_t
      !! What to run, and how hard
      character(len=64) :: basis = ""
         !! **Empty on purpose, and refused rather than defaulted.** This field
         !! used to start at "6-31g", which no run ever saw: every caller
         !! overwrites it from the deck, and a deck that omits `model.basis`
         !! gets "sto-3g" from `mqc_method_config`. So the initialiser named a
         !! basis nothing was ever computed in, which is worse than no default
         !! at all -- a plumbing bug that lost the deck's basis would have
         !! silently produced 6-31G numbers.
      character(len=16) :: esp = "exact"
         !! How a fragment's neighbours are represented to it.
         !!
         !! `"exact"` builds the embedding from the neighbours' actual
         !! densities: nuclear attraction integrals plus the Coulomb operator of
         !! their density matrices. This is FMO.
         !!
         !! `"ptc"` collapses each neighbour to atomic point charges
         !! (`ptc_charges` picks which). In FMO this approximation is reserved
         !! for distant fragments; using it everywhere is electrostatically
         !! embedded MBE, which is a different and perfectly good method.
         !!
         !! `"none"` removes the embedding, leaving a plain many-body expansion
         !! -- the baseline that says what embedding buys.
         !!
         !! Measured on stacked water clusters (`validation/sweep_fmo`): once
         !! the fragments are far enough apart that exchange and charge transfer
         !! have died, FMO2 with the exact ESP reproduces supermolecular RHF to
         !! 1e-13, while the point-charge variants plateau about five orders
         !! short however far the fragments are moved. **Near contact the
         !! point-charge error can look smaller**, because it takes the opposite
         !! sign to the three-body term FMO2 omits and partly cancels against
         !! it; that is luck, and does not carry to another system.
      character(len=16) :: bond_breaking = "none"
         !! How a cut covalent bond is represented.
         !!
         !! `"none"` refuses a partition that cuts one, naming the two atoms
         !! and the two fragments they were put in. The default, and not a
         !! formality: cutting an even number of bonds per fragment leaves every
         !! electron count even, so nothing else objects, and cyclopropane split
         !! into three CH2 comes back 0.28 Hartree low.
         !!
         !! `"afo"` detaches the bond with GAMESS's adjusted frozen orbitals:
         !! the bond orbital of a small model system frozen empty in the
         !! fragment that gets nothing of the bond and occupied in the one that
         !! gets all of it, with the detached atom's other orbitals frozen
         !! empty there too. See [[mqc_czt_afo]]. It runs under every `esp`.
      integer, allocatable :: net_charge(:)
         !! Each fragment's net charge, as the deck declares it for the
         !! fragment with its cut bonds closed: a lysine residue +1, an
         !! aspartate -1. The electron a detached bond moves is counted on top
         !! of it. Unallocated means every fragment is neutral.
      integer, allocatable :: detached(:)
         !! Atoms, 1-based, a deck names as the detached ends of cut bonds --
         !! GAMESS's `$FMOBND` sign. A cut with neither end named takes the sp3
         !! end, else the lower-numbered one; see `orient_cut`.
      character(len=16) :: cut_nucleus = "auto"
         !! Whether a detached bond's nucleus is split between the two
         !! fragments that describe it, or stays whole with the one that owns
         !! the atom.
         !!
         !! `"auto"`, the default, splits it, field or no field -- GAMESS's
         !! convention, and what leaves each fragment a neutral closed shell;
         !! `splits_nucleus` has the measurements that decided it.
         !!
         !! `"split"` and `"whole"` force either convention. They exist because
         !! the embedded total is *exactly* invariant to the choice and that is
         !! worth asserting rather than deriving twice; see
         !! `the_charge_convention_does_not_move_an_embedded_total` in
         !! `test/test_mqc_afo_fmo.f90`. Neither is reachable from a deck.
      real(dp) :: cap_scale = 1.0_dp
         !! Where a hydrogen cap sits along the bond it closes, for the
         !! many-body path; see [[mqc_physical_fragment]]. Not used by
         !! `"afo"`, which caps only the model systems it builds and derives
         !! their scale from covalent radii rather than from a deck.
      character(len=16) :: far_field = "mulliken"
         !! What a distant fragment contributes to the embedding: the level of
         !! theory the long-range part is evaluated at.
         !!
         !! `"mulliken"` -- point charges from Mulliken populations. The
         !! default, and what production FMO codes use. The approximation is
         !! specifically a population one: the distant fragment's
         !! `sum_ls D_ls (mn|ls)` is replaced by its atomic populations, which
         !! is what that term reduces to.
         !!
         !! `"chelpg"` -- point charges from an ESP fit. Production FMO codes do
         !! not use these. At long separation, where the point-charge
         !! approximation is the only error left, CHELPG beats Mulliken by one
         !! to two orders of magnitude (`validation/sweep_fmo`) -- measured on
         !! stacked water clusters in one basis, so promising rather than
         !! established.
         !!
         !! `"ignore"` -- distant fragments contribute nothing at all, nuclei
         !! included. The cheapest, since no charges are computed and no
         !! integrals evaluated for the distant atoms.
         !!
         !! Read whenever any fragment is distant -- so with `esp = "ptc"`,
         !! which makes all of them distant, and with `esp = "exact"` for those
         !! beyond `resppc`.
      real(dp) :: resppc = 2.0_dp
         !! Where the exact ESP gives way to point charges, as a unitless
         !! separation. Read only when `esp = "exact"`.
         !!
         !! Beyond this separation the distant fragment's electron density is
         !! approximated by its atomic populations rather than entering the
         !! four-index Coulomb term, which is what makes the method scale: the
         !! exact term is needed only within a neighbourhood, so the cost per
         !! fragment stops growing once the system is larger than that.
         !!
         !! The separation is FMO's -- the smallest interatomic distance between
         !! the two fragments, over the sum of those two atoms' van der Waals
         !! radii:
         !!
         !!     R_IJ = min over A in I, B in J of |R_A - R_B| / (vdw_A + vdw_B)
         !!
         !! so it is a contact distance and not a centre-of-mass one. The 2.0
         !! default is GAMESS's RESPPC.
         !!
         !! Negative disables the approximation and makes every fragment exact.
         !! Zero makes every fragment distant, which is then identical to
         !! `esp = "ptc"` -- and is asserted to be, in `check_fmo`.
      real(dp) :: resdim = 0.0_dp
         !! Separation past which a pair is not solved but taken as the
         !! electrostatic interaction of its two monomers, the separated-dimer
         !! (ES-dimer) approximation. Measured as `resppc` is; zero, the
         !! default here, solves every pair. GAMESS's RESDIM, whose FMO2
         !! default of 2.0 the deck layer applies.
         !!
         !! Read only under `expansion = "fmo"` with a field, where a pair's
         !! term is an interaction energy for the approximation to stand in
         !! for.
      integer :: level = 2
         !! How many fragments at a time. Two is FMO2, three is FMO3, and the
         !! expansion is truncated there.
         !!
         !! The cost is the binomial: with N fragments there are C(N,n) n-mers,
         !! so level 3 on twenty fragments is 1140 SCFs against 190 for level 2.
         !! No level is refused, which is not the same as any level being
         !! advisable.
         !!
         !! Level equal to the fragment count is the whole expansion and so is
         !! exact -- the corrections telescope to the supermolecular energy, and
         !! `check_fmo` asserts it at every level a small system allows.
      character(len=16) :: expansion = "fmo"
         !! How the fragment energies are assembled into a total. Orthogonal to
         !! `esp`, which decides what field they were computed in, because the
         !! two choices are genuinely independent and the named methods are
         !! particular pairings of them:
         !!
         !!     esp = "exact", expansion = "fmo"   FMO2
         !!     esp = "ptc",   expansion = "mbe"   electrostatically embedded MBE
         !!     esp = "none",  expansion = "mbe"   plain MBE
         !!
         !! `"fmo"` sums internal energies and adds the density-response term,
         !! as in the module header. `"mbe"` is the ordinary many-body
         !! expansion over the *total* embedded energies:
         !!
         !!     E = sum_I E_I + sum_{I<J} (E_IJ - E_I - E_J)
         !!
         !! with no internal-energy subtraction and no response term. The two
         !! differ by Tr(D_I u_I) + Tr(D_J u_J) - Tr((D_I+D_J) u_IJ), which does
         !! not vanish: `u_I` is the field on I from everything including J,
         !! while `u_IJ` excludes both.
         !!
         !! A caveat belonging to EE-MBE rather than to this implementation: in
         !! the pair difference the point-charge I-J interaction is removed
         !! twice, once with `E_I` and once with `E_J`, while the dimer supplies
         !! the real one.
      integer :: max_outer = 50
         !! Cap on the outer (monomer) SCF
      real(dp) :: outer_tol = 1.0e-7_dp
         !! Outer convergence, on the sum of monomer energies in Hartree.
         !! The energy rather than the density because it is what the answer is
         !! made of, and rather than the charges because with `esp = "exact"`
         !! there are no charges in the loop to converge.
      type(scf_numerics_t) :: scf
         !! How each fragment SCF is driven.
         !!
         !! **Only the drive settings here are read** -- the accelerator, DIIS
         !! subspace, level shift, linear-dependence threshold and incremental
         !! Fock switch. Its `max_iter`, `energy_tol` and `density_tol` are
         !! **not**: the three bare fields below are, and they are passed
         !! positionally so they win. A fragment is a smaller problem and gets
         !! its own, deliberately tighter, budget.
      integer :: scf_max_iter = 100
      real(dp) :: scf_energy_tol = 1.0e-9_dp
      real(dp) :: scf_density_tol = 1.0e-7_dp
      type(cuest_scf_settings_t) :: method
         !! What every fragment and n-mer runs: `functional == ""` and
         !! `.not. run_cc` selects Hartree-Fock, its default. The fragment
         !! solver refuses anything else.
      character(len=8) :: afo_localization = "er"
         !! How a cut bond's model system is localized, "er" or "boys"; see
         !! `afo_options_t%localization`.
      logical :: pieda = .false.
         !! Decompose each near, unconnected pair's interaction energy into
         !! electrostatics, exchange and a charge-transfer-plus-mixing
         !! residual -- GAMESS's `IPIEDA=1`. Read only under
         !! `expansion = "fmo"`; refused otherwise before any fragment runs.
         !!
         !! A pair joined by a detached bond is reported undecomposed, as
         !! without PIEDA. A pair that is not itself connected but still
         !! holds a frozen virtual -- one of its monomers cut elsewhere -- is
         !! decomposed too, the way `pieda_hl` says to.
      character(len=16) :: pieda_hl = "gamess"
         !! How a pair's union state treats a frozen virtual it holds:
         !! `"gamess"`, GAMESS's `IPIEDA=1` (see `hl_prime_energy`), or
         !! `"projected"`, which removes the union orbitals' frozen-virtual
         !! components first (`project_out_frozen_virtuals`). Identical where
         !! a pair holds none.
      character(len=16) :: pieda_dispersion = "none"
         !! `"none"` (the default), `"d4"` or `"d3bj"`: add `Edi`, the
         !! empirical dispersion interaction `E_D(IJ) - E_D(I) - E_D(J)` at the
         !! damping parameters of `method%functional` (`"hf"` when empty), to
         !! every pair `pieda` decomposes, separated pairs included and
         !! connected pairs never. Read only when `pieda` is true. Not
         !! available with an MP2-family method, whose `Edi` is its
         !! correlation. See `pieda_dispersion_term`.
      integer :: reference_fragment = 0
         !! A fragment, numbered from one, whose pair interaction energies are
         !! all that is wanted: every monomer is still solved -- each in the
         !! field of all the others -- and then only the pairs holding this
         !! one. Zero, the default, solves every pair. FMO2 only (`level` 2,
         !! `expansion = "fmo"`); refused otherwise.
      character(len=16) :: dispersion = "none"
         !! `keywords.dft.dispersion` under FMO and EE-MBE: `"none"` (the
         !! default), `"d3bj"` or `"d4"`. Every monomer and every n-mer carries
         !! the correction of its own real atoms, at the damping parameters of
         !! `method%functional` and with its declared net charge, as GAMESS's
         !! `DFTDSM` does; the whole system's is never distributed. A pair's
         !! term therefore holds `E_D(IJ) - E_D(I) - E_D(J)`, separated pairs
         !! included. Refused together with `pieda_dispersion`, which would
         !! count it twice. See `fragment_request_t%dispersion`.
   end type fmo_options_t

   type :: fmo_pair_t
      !! One two-member term of the expansion, kept rather than summed away
      !!
      !! Fragments numbered from one, `i < j`, as the partition numbers them.
      integer :: i = 0, j = 0
      real(dp) :: distance = 0.0_dp
         !! Closest approach of any atom of `i` to any atom of `j`, in
         !! Angstrom. Real atoms only: no ghost, no model-system cap.
      real(dp) :: energy = 0.0_dp
         !! The pair's term after its members' are subtracted, in Hartree.
         !! Under `expansion = "fmo"` that is `E'_IJ - E'_I - E'_J +
         !! Tr(dD_IJ u_IJ)`, the pair interaction energy (IFIE). Under
         !! `expansion = "mbe"` with a field it is a correction and not an
         !! interaction energy, and where `connected` is true it is neither.
      real(dp) :: response = 0.0_dp
         !! `Tr(dD_IJ u_IJ)`, already inside `energy`; zero with no field.
      logical :: connected = .false.
         !! A detached bond joins the two fragments, so `energy` carries the
         !! bond itself and reads in Hartree where its neighbours read in
         !! kcal/mol.
      logical :: separated = .false.
         !! Beyond `resdim`: no pair SCF was run, and `energy` is the
         !! electrostatic interaction of the two monomers, `response` zero.
      logical :: pieda = .false.
         !! Whether `ees`, `eex` and `ect_mix` are meaningful for this pair.
         !! False whenever `fmo_options_t%pieda` is off, and for a connected
         !! pair even when it is on.
      real(dp) :: ees = 0.0_dp
         !! Electrostatics: `es_dimer_energy` on the two converged monomers.
         !! Zero unless `pieda` is true.
      real(dp) :: eex = 0.0_dp
         !! Exact exchange of the pair's higher-level (union) state against
         !! its monomers'. Zero unless `pieda` is true, and exactly zero for
         !! a separated pair.
      real(dp) :: ect_mix = 0.0_dp
         !! The residual, `energy - ees - eex - edi`: charge transfer, orbital
         !! mixing and the density response together, not charge transfer on
         !! its own. Zero unless `pieda` is true, and exactly zero for a
         !! separated pair.
      real(dp) :: edi = 0.0_dp
         !! Hartree. Under an MP2-family method the correlation interaction
         !! `Ec(IJ) - Ec(I) - Ec(J)`, which is part of `energy`. With
         !! `fmo_options_t%dispersion` the empirical dispersion interaction
         !! `E_D(IJ) - E_D(I) - E_D(J)`, also part of `energy`. Otherwise the
         !! same from `fmo_options_t%pieda_dispersion`, which is not part of
         !! `energy` (`energy + edi` is the dispersion-inclusive interaction).
         !! Zero when both are `"none"` and for a connected pair.
      logical :: doubly_cut_neighbor = .false.
         !! `i` and `j` are the two fragments either side of a third one cut
         !! at two bonded atoms -- see `warn_adjacent_cuts`. FMO2 omits a
         !! three-body term of about a Hartree between the three, so this
         !! pair's own term (decomposed or not) is the partition's artefact
         !! and not a number chemistry assigns to it.
   end type fmo_pair_t

   type :: fmo_result_t
      !! The energy, and enough of the parts to see where it came from
      real(dp) :: energy = 0.0_dp
         !! The FMO2 total. Zero with `fmo_options_t%reference_fragment`, whose
         !! run has no total: `pair_sum` is then the reference's interaction
         !! energy and `monomer_sum` plus it is nothing with a name.
      real(dp) :: monomer_sum = 0.0_dp
         !! sum_I E'_I, over every monomer whether or not a reference
         !! fragment was named
      real(dp) :: pair_sum = 0.0_dp
         !! Sum of every n-mer correction. With a reference fragment, of the
         !! reference's pairs only: its interaction energy.
      real(dp) :: response_sum = 0.0_dp
         !! Sum of Tr(dD u), the last term, over the n-mers that were solved:
         !! with a reference fragment, the reference's pairs only
      real(dp), allocatable :: level_sum(:)
         !! Sum of the terms with `m` members, for `m` = 1 to the level run.
         !! Slot one is `monomer_sum`; the rest add up to `pair_sum`, which
         !! despite its name holds every n-mer above one. With a reference
         !! fragment the slots, like `monomer_sum` and `pair_sum`, add up to no
         !! total.
      type(fmo_pair_t), allocatable :: pairs(:)
         !! Every two-member term, in enumeration order. Summed, they are
         !! `level_sum(2)` and so `pair_sum` only at level two; above it
         !! `pair_sum` also holds the larger terms, which are not pairs.
         !! Unallocated when the level run is one.
      integer :: outer_iterations = 0            !! passes of the monomer SCF
      real(dp) :: outer_change = 0.0_dp          !! last movement of the monomer sum
      logical :: converged = .false.
      logical :: edi_in_energy = .false.
         !! Whether each pair's `edi` is inside its `energy`: true for PIEDA
         !! under an MP2-family method or with `fmo_options_t%dispersion`,
         !! false otherwise. Then `ees + eex + ect_mix + edi` is `energy`;
         !! otherwise `edi` is read beside it.
      real(dp), allocatable :: monomer_energy(:)     !! E'_I
      real(dp), allocatable :: charges(:)            !! Mulliken, for reporting only
      real(dp), allocatable :: fragment_charge(:)
         !! What each fragment's own atomic charges add up to, one per
         !! fragment. Allocated only where the charges themselves are, so
         !! `esp = "none"` leaves it absent.
         !!
         !! The declared charge (`net_charge`, zero unless given) for every
         !! fragment wherever a detached bond's nucleus is split, and that is
         !! the statement worth checking: a Mulliken population sums to the
         !! nuclear charge less the electron count, so a fragment reading
         !! anything else means its nucleus and its electrons were not divided
         !! the same way. The system total says
         !! nothing about it -- the plus-and-minus-one convention sums to zero
         !! just as neatly -- and neither does the telescoping identity, which
         !! has no field to be wrong about.
   end type fmo_result_t

   type :: scf_block_t
      !! An SCF table being written to a file, to be printed whole
      logical :: active = .false.
      integer :: console_level = 0
      character(len=:), allocatable :: path
   end type scf_block_t

   type :: fragment_t
      !! One fragment: what persists between passes, and nothing that does not
      !!
      !! No molecule and no Schwarz bounds. Those are heavy and are rebuilt from
      !! the geometry wherever they are needed; holding them would mean
      !! materialising every fragment up front, and they are the objects that
      !! must not cross a wire. What stays is small: a density, an energy, a few
      !! indices.
      integer :: nao = 0                         !! size of its basis, for block layout
      integer :: nao_full = 0
         !! The basis its SCF actually saw. Larger than `nao` when a detached
         !! bond made it carry the functions of an atom it does not own, and
         !! equal to it otherwise. `nao` stays the owned part because everything
         !! that lays fragments side by side counts in that; `density` and
         !! `charges` are this size.
      integer, allocatable :: mol_atom(:)
         !! The system atom behind each atom of the molecule its SCF saw -- its
         !! own atoms in `atoms` order, then any ghosts. As long as that
         !! molecule, so longer than `atoms` when it carries one.
      integer, allocatable :: ao_off(:)
         !! First basis function of each of those atoms, 0-based
      integer, allocatable :: ao_count(:)
         !! How many basis functions each of them has
      real(dp), allocatable :: density(:, :)
      real(dp), allocatable :: charges(:)        !! computed while its molecule was in hand
      integer, allocatable :: atoms(:)           !! its atoms, as system indices
      integer, allocatable :: z(:)
      character(len=2), allocatable :: sym(:)
      real(dp), allocatable :: xyz(:, :)
      real(dp) :: energy = 0.0_dp                !! internal, E'
      real(dp) :: energy_total = 0.0_dp          !! as the SCF reported it, with the field
      real(dp) :: correlation = 0.0_dp
         !! The MP2-family correlation inside `energy`; zero for Hartree-Fock
         !! and Kohn-Sham. `energy - correlation` is the reference's E'.
      real(dp) :: dispersion = 0.0_dp
         !! The empirical dispersion of this fragment's own atoms inside
         !! `energy` and `energy_total`; zero without `fmo_options_t%dispersion`.
      integer :: nelec = 0
      integer :: charge = 0                      !! declared net charge
      integer :: n_caps = 0
         !! Hydrogen caps closing cut bonds, held at the end of `z`, `sym` and
         !! `xyz` and deliberately absent from `atoms`: a cap answers to no
         !! system atom, and `atoms` is used as a scatter index. So
         !! `size(atoms)` counts real atoms and `size(z)` counts what the SCF
         !! sees.
      integer, allocatable :: near(:)            !! fragments close enough for the exact term
   end type fragment_t

   type :: afo_context_t
      !! Everything the system's cut bonds imply, worked out once
      !!
      !! Built before any fragment is solved, because a hybrid is a property of
      !! the bond and its surroundings and not of whoever is being solved. One
      !! model system per cut bond, whatever the fragment count.
      logical :: active = .false.
      logical :: split_nucleus = .false.
         !! Whether a boundary moves a unit of nuclear charge as well as the
         !! electron. Resolved once from `fmo_options_t%cut_nucleus` and the
         !! embedding, so that every group of a run uses one convention and no
         !! assembly has to work it out again.
      integer :: n_cuts = 0
      type(severed_bond_t), allocatable :: cuts(:)
      type(afo_lmo_set_t), allocatable :: sets(:)
         !! Each cut bond's frozen orbitals; see `afo_lmo_set_t`
      character(len=2), allocatable :: sym(:)
         !! System-wide symbols. A group holding the attached end of a bond has
         !! to name the detached atom to ghost it, and that atom is one it does
         !! not own, so its symbol cannot come from any fragment.
   end type afo_context_t

   type :: group_t
      !! One n-mer as it will be handed to an SCF, boundaries included
      integer :: n_real = 0    !! Atoms the group owns; ghosts follow them
      integer :: nelec = 0     !! With the boundary shift already applied
      integer, allocatable :: z(:)
      integer, allocatable :: nuc_charge(:)
         !! The charge each slot presents, which at a boundary need not be its
         !! element's.
         !!
         !! Under the split convention a detached bond divides a nucleus
         !! between the two fragments that describe it: the one owning the
         !! bond-detached atom presents `Z-1` there, and the one carrying that
         !! atom as a ghost presents `+1` rather than a ghost's usual zero.
         !! Inside a group holding both ends the two add back to `Z` and the
         !! bond is whole, which is the rule `cuts_outside_group` applies to
         !! every other boundary object. `sum(nuc_charge)` is then `nelec` and
         !! the group is neutral.
         !!
         !! Under the whole convention nothing moves and this is the elements'
         !! own charges, zero on a ghost, so the two sides of a cut come out
         !! at about plus and minus one. `afo_context_t%split_nucleus` says
         !! which is in force, and `splits_nucleus` says why.
         !!
         !! **The choice does not move an embedded total, exactly**, which is
         !! why it can be made on other grounds. The field a group feels is
         !! `q_all - own_q`, so a unit of charge taken out of a group's own
         !! nucleus reappears in the field it sees at the same point and the
         !! one-electron potential is identical either way; the summed
         !! Mulliken populations that build `q_all` do not move either; and
         !! nuclear repulsion is two-body in the fragments for any assignment,
         !! so it is already exact at level two. Asserted in
         !! `the_charge_convention_does_not_move_an_embedded_total`.
      character(len=2), allocatable :: sym(:)
      real(dp), allocatable :: xyz(:, :)
      logical, allocatable :: ghost(:)
      integer, allocatable :: atom_of(:)
         !! The system atom behind each slot, ghosts included.
         !!
         !! A ghost answers to an atom of the system that this group does not
         !! own, and both the field and the density layout have to know which
         !! one: the atom is described by two fragments at once, and neither may
         !! count the other's share as its own.
      integer :: n_bound = 0   !! Cut bonds this group is still cut across
      integer, allocatable :: bda_slot(:)  !! Where each boundary's BDA sits here
      logical, allocatable :: occupied(:)  !! True when this group gets the bond
      integer, allocatable :: cut_of(:)    !! Which system cut each boundary is
   end type group_t

   real(dp), parameter :: FRAGMENT_NEUTRALITY_TOL = 1.0e-8_dp
      !! How far a fragment's own charges may sum from zero before it is worth
      !! a warning. A Mulliken sum is nuclear charge less `Tr(DS)`, so the only
      !! thing between it and an exact integer is the SCF's own convergence.

   real(dp), parameter :: AFO_SHIFT = 1.0e3_dp
      !! Where a frozen virtual is held, in Hartree.
      !!
      !! Modest on purpose. The blocks are decoupled rather than penalised, so
      !! this has only to lift the frozen virtuals clear of the occupied
      !! manifold, and a larger one costs precision -- the back transform
      !! spreads it over every element, leaving the unfrozen block clean only to
      !! about `shift * epsilon`.

contains

   subroutine run_fmo2(atomic_numbers, symbols, coordinates, owner, opts, res, error, comm)
      !! Run FMO2 over a system already partitioned into whole molecules
      !!
      !! `owner(i)` is the fragment index of atom `i`, numbered 1..n_frag with
      !! no gaps -- what `connected_components` in [[mqc_bond_perception]]
      !! produces. Coordinates are Bohr.
      !!
      !! Two phases, which are the two the distributed path hands out: the
      !! monomers, iterated to self-consistency, then the n-mers once.
      integer, intent(in) :: atomic_numbers(:)
      character(len=2), intent(in) :: symbols(:)
      real(dp), intent(in) :: coordinates(:, :)
      integer, intent(in) :: owner(:)
      type(fmo_options_t), intent(in) :: opts
      type(fmo_result_t), intent(out) :: res
      type(error_t), intent(inout) :: error
      type(comm_t), intent(in), optional :: comm
         !! Spread the fragment work over these ranks. Every rank runs this same
         !! routine on the same geometry and assembles only what it is given, so
         !! only densities and energies are ever sent.

      type(fragment_t), allocatable :: frag(:)
      type(afo_context_t) :: afo
      integer :: n_atoms, n_frag, i

      n_atoms = size(atomic_numbers)
      if (size(owner) /= n_atoms .or. size(coordinates, 2) /= n_atoms) then
         call error%set(ERROR_VALIDATION, "fmo: owner and coordinates must cover "// &
                        "every atom")
         return
      end if
      if (len_trim(opts%basis) == 0) then
         call error%set(ERROR_VALIDATION, "fmo: no orbital basis was named. Every "// &
                        "caller sets it from the deck, so an empty one is a plumbing "// &
                        "fault rather than a request for a default -- and guessing a "// &
                        "basis here would return plausible numbers for a basis "// &
                        "nobody asked for.")
         return
      end if

      if (opts%pieda .and. opts%method%run_mp2 .and. trim(opts%pieda_dispersion) /= "none") then
         call error%set(ERROR_VALIDATION, "fmo: pieda_dispersion adds empirical dispersion "// &
                        "to a pair, and the pair's Edi under an MP2-family method is its "// &
                        "correlation energy, which already holds the dispersion. Both "// &
                        "would count it twice: set keywords.fragmentation.pieda_dispersion "// &
                        "to 'none'.")
         return
      end if

      if (opts%reference_fragment /= 0) then
         if (opts%level /= 2 .or. opts%expansion /= "fmo") then
            call error%set(ERROR_VALIDATION, "fmo: a reference fragment selects the "// &
                           "pairs of FMO2 and nothing else. Above level two a term "// &
                           "holding the reference needs the pair of its other members, "// &
                           "and under the embedded MBE expansion a pair term is not an "// &
                           "interaction energy. Run level 2 with expansion 'fmo'.")
            return
         end if
      end if

      if (dispersion_requested(opts)) then
         if (trim(opts%pieda_dispersion) /= "none") then
            call error%set(ERROR_VALIDATION, "fmo: dispersion adds the empirical "// &
                           "correction to every fragment and n-mer, so a pair's Edi "// &
                           "from pieda_dispersion would count it twice: set "// &
                           "keywords.fragmentation.pieda_dispersion to 'none'.")
            return
         end if
         if (opts%method%run_mp2) then
            call error%set(ERROR_VALIDATION, "fmo: dispersion is added beside a "// &
                           "Kohn-Sham reference and an MP2-family method already "// &
                           "holds it: set keywords.dft.dispersion to 'none'.")
            return
         end if
      end if

      call build_fragments(atomic_numbers, symbols, coordinates, owner, opts, &
                           frag, n_frag, afo, error, comm)
      if (error%has_error()) return

      if (opts%reference_fragment < 0 .or. opts%reference_fragment > n_frag) then
         call error%set(ERROR_VALIDATION, "fmo: reference fragment "// &
                        to_char(opts%reference_fragment)//" is out of range; the "// &
                        "fragments are numbered 1 to "//to_char(n_frag)//".")
         return
      end if

      allocate (res%monomer_energy(n_frag), source=0.0_dp)

      call calculate_monomers(frag, n_frag, atomic_numbers, coordinates, opts, afo, res, &
                              error, comm)
      if (error%has_error()) return

      do i = 1, n_frag
         if (opts%expansion == "mbe") then
            res%monomer_energy(i) = frag(i)%energy_total
         else
            res%monomer_energy(i) = frag(i)%energy
         end if
      end do
      res%monomer_sum = sum(res%monomer_energy)

      call calculate_polymers(frag, n_frag, atomic_numbers, coordinates, opts, afo, res, &
                              error, comm)
      if (error%has_error()) return

      ! `response_sum` is inside `pair_sum` already; it is reported, not added.
      ! A reduced run skipped every pair without the reference, so its sum is
      ! no total and none is given.
      if (opts%reference_fragment == 0) then
         res%energy = res%monomer_sum + res%pair_sum
      else
         res%energy = 0.0_dp
      end if

      ! Reported, not used.
      call report_charges(frag, n_frag, n_atoms, res%charges, res%fragment_charge, error)
      if (error%has_error()) return
      if (allocated(res%fragment_charge)) then
         call log_fragment_charges(res%fragment_charge, real(frag%charge, dp), &
                                   .not. afo%active .or. afo%split_nucleus)
      end if
   end subroutine run_fmo2

   function term_name(members) result(text)
      !! A term as a reader names it: "fragment 3", "pair 10-18", "n-mer 1-2-3"
      integer, intent(in) :: members(:)
      character(len=:), allocatable :: text

      integer :: m

      select case (size(members))
      case (1)
         text = "fragment "
      case (2)
         text = "pair "
      case default
         text = "n-mer "
      end select
      do m = 1, size(members)
         if (m > 1) text = text//"-"
         text = text//to_char(members(m))
      end do
   end function term_name

   subroutine refuse_unconverged(what, stage, scf, error)
      !! Stop the run because one fragment SCF did not converge
      !!
      !! Every other number an FMO run produces is built on every fragment's
      !! SCF, so one that failed is fatal where it happens: no later pass, no
      !! pairs, no total. The error names the term, the stage, how far the SCF
      !! got and the gradient it stopped at. It is set on the rank that failed
      !! and on no other; the layer above ends every rank from there.
      character(len=*), intent(in) :: what, stage
      type(rhf_result_t), intent(in) :: scf
      type(error_t), intent(inout) :: error

      character(len=16) :: grad

      write (grad, "(es10.3)") scf%commutator
      call error%set(ERROR_VALIDATION, "fmo: the SCF of "//what//" did not converge "// &
                     stage//": "//to_char(scf%iterations)//" iterations, orbital "// &
                     "gradient "//trim(adjustl(grad))//" at the last. Every fragment "// &
                     "of an FMO run has to converge; nothing past this is computed.")
   end subroutine refuse_unconverged

   subroutine fmo_guess_kind(opts, kind)
      !! The deck's initial guess for a fragment SCF, as an `SCF_GUESS_*` kind
      !!
      !! **Comes back unallocated when the deck said nothing**, so that it
      !! arrives absent at `run_czt_rhf`'s optional `guess` and the backend
      !! still picks. `auto` and an unparseable spelling both fall back that
      !! way; a guess is a starting point, and refusing a whole fragmented
      !! calculation over one is out of proportion.
      !!
      !! A subroutine filling a local, not a function: an unallocated
      !! allocatable *variable* arrives absent at an optional dummy, where the
      !! same thing as a function *result* segfaults.
      use mqc_czt_atomic_guess, only: parse_guess_name
      use mqc_czt_rhf, only: SCF_GUESS_SAD, SCF_GUESS_SAC, SCF_GUESS_PROJ, SCF_GUESS_MINAO
      type(fmo_options_t), intent(in) :: opts
      integer, allocatable, intent(out) :: kind

      integer :: parsed
      type(error_t) :: guess_error

      if (trim(opts%scf%guess) == "auto" .or. len_trim(opts%scf%guess) == 0) return
      call parse_guess_name(opts%scf%guess, parsed, guess_error)
      if (guess_error%has_error()) then
         call guess_error%clear()
         return
      end if

      ! `sad`, `sac`, `minao` and `projection` need a `guess_density` with the kind,
      ! and a fragment SCF has nobody to build one for it -- `run_czt_rhf`
      ! refuses outright when the kind arrives without the density. Forwarding
      ! them would turn the most natural thing a user writes into a fatal error
      ! on every fragment, which is the opposite of what this routine is for, so
      ! they fall back to the backend's own choice and say so once.
      if (parsed == SCF_GUESS_SAD .or. parsed == SCF_GUESS_SAC .or. &
          parsed == SCF_GUESS_PROJ .or. parsed == SCF_GUESS_MINAO) then
         call logger%warning("  the '"//trim(opts%scf%guess)//"' initial guess needs a "// &
                             "guess density, which a fragment SCF cannot be given yet; "// &
                             "fragments use the backend's default guess instead")
         return
      end if
      allocate (kind, source=parsed)
   end subroutine fmo_guess_kind

   subroutine open_fragment(frag_z, frag_sym, frag_xyz, opts, mol, bounds, error, ghost, &
                            nuc_charge)
      !! A fragment's molecule and Schwarz bounds, built from its geometry
      !!
      !! Called wherever one is needed and discarded straight after, rather than
      !! cached: the basis set behind `build_czt_molecule` is itself cached,
      !! so what remains is arithmetic that parallelises.
      integer, intent(in) :: frag_z(:)
      character(len=2), intent(in) :: frag_sym(:)
      real(dp), intent(in) :: frag_xyz(:, :)
      type(fmo_options_t), intent(in) :: opts
      type(czt_molecule_t), intent(out) :: mol
      real(dp), allocatable, intent(out) :: bounds(:, :)
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: ghost(:)
         !! Atoms whose basis functions are wanted without their nucleus. A
         !! group holding the attached end of a detached bond carries the
         !! detached atom this way: the functions describe the bond region, and
         !! the electrons that are not the bond's stay with the fragment that
         !! owns them.
      integer, intent(in), optional :: nuc_charge(:)
         !! The charge each centre presents, where that is not its element's.
         !! A cut bond splits the detached atom's nucleus, so its owner shows
         !! `Z-1` and the ghost above shows `+1`; see `group_t`.

      ! Both are optional here and optional again in `build_czt_molecule`, so
      ! an absent one arrives absent and needs no branch.
      call build_czt_molecule(frag_z, frag_sym, frag_xyz, trim(opts%basis), mol, &
                              error, ghost=ghost, nuclear_charge=nuc_charge)
      if (error%has_error()) return
      call schwarz_bounds(mol, bounds, error)
   end subroutine open_fragment

   subroutine build_fragments(z, symbols, coords, owner, opts, frag, n_frag, afo, error, comm)
      !! Each fragment, and which of the others it needs the exact term for
      integer, intent(in) :: z(:)
      character(len=2), intent(in) :: symbols(:)
      real(dp), intent(in) :: coords(:, :)
      integer, intent(in) :: owner(:)
      type(fmo_options_t), intent(in) :: opts
      type(fragment_t), allocatable, intent(out) :: frag(:)
      integer, intent(out) :: n_frag
      type(afo_context_t), intent(out) :: afo
      type(error_t), intent(inout) :: error
      type(comm_t), intent(in), optional :: comm

      integer, allocatable :: count_per(:)
      integer :: n_atoms, i, f

      n_atoms = size(z)
      n_frag = maxval(owner)
      if (minval(owner) < 1) then
         call error%set(ERROR_VALIDATION, "fmo: fragment labels start at 1")
         return
      end if
      if (n_frag < 2) then
         call error%set(ERROR_VALIDATION, "fmo: the system is one fragment, so there "// &
                        "is nothing to expand -- run an ordinary SCF")
         return
      end if

      allocate (count_per(n_frag), source=0)
      do i = 1, n_atoms
         count_per(owner(i)) = count_per(owner(i)) + 1
      end do
      if (any(count_per == 0)) then
         call error%set(ERROR_VALIDATION, "fmo: fragment labels have a gap, so one "// &
                        "fragment has no atoms")
         return
      end if
      if (allocated(opts%net_charge)) then
         if (size(opts%net_charge) /= n_frag) then
            call error%set(ERROR_VALIDATION, "fmo: "//to_char(size(opts%net_charge))// &
                           " fragment charges for "//to_char(n_frag)//" fragments")
            return
         end if
      end if

      if (opts%bond_breaking == "none") then
         call refuse_severed_bonds(z, coords, owner, n_atoms, error)
         if (error%has_error()) return
      else if (opts%bond_breaking == "afo") then
         ! Adjusted frozen orbitals, under any field. With an exact field each
         ! neighbour acts through its own nuclei as it presents them -- `Z-1`
         ! and `+1` at a detached atom -- and its own density over its own
         ! basis, ghost functions included, so a detached atom's two shares
         ! arrive from the two fragments that hold them and nothing has to be
         ! taken back out; see `cut_embedding`. That matches how GAMESS's FMOESP
         ! builds it (fmoint.src), against which it was checked.
         if (trim(opts%cut_nucleus) /= "auto" .and. trim(opts%cut_nucleus) /= "split" &
             .and. trim(opts%cut_nucleus) /= "whole") then
            call error%set(ERROR_VALIDATION, "fmo: cut_nucleus='"// &
                           trim(opts%cut_nucleus)//"' is not one of 'auto', 'split' or "// &
                           "'whole'. Refused rather than read as 'auto', because the "// &
                           "two conventions differ by an elementary charge per "// &
                           "fragment and a misspelling would pick one silently")
            return
         end if
         call build_afo_context(z, symbols, coords, owner, opts, afo, error, comm)
         if (error%has_error()) return
         if (afo%active .and. opts%method%run_mp2) then
            ! The frozen virtual is held at a shift rather than removed, which a
            ! Hartree-Fock energy does not see and a correlation energy does: it
            ! would be correlated into like any other virtual. A defensive
            ! guard rather than the user-facing text: `fragment_refusal` in
            ! `mqc_fragment_capabilities` is what a deck actually sees, and it
            ! refuses this combination before any backend work starts.
            call error%set(ERROR_VALIDATION, "fmo: correlation with detached bonds "// &
                           "reached the backend, where only Hartree-Fock and "// &
                           "Kohn-Sham should ever arrive; fragment_refusal should "// &
                           "have refused this deck.")
            return
         end if
      else
         call error%set(ERROR_VALIDATION, "fmo: bond_breaking='"// &
                        trim(opts%bond_breaking)//"' is not implemented for this "// &
                        "expansion. A cap has to be decided per n-mer rather than per "// &
                        "fragment -- a dimer spanning a cut bond must not carry the "// &
                        "caps its monomers needed. Use 'afo', which detaches a bond "// &
                        "with a frozen orbital instead, or the many-body path, which "// &
                        "caps covalent cuts already")
         return
      end if

      allocate (frag(n_frag))
      do f = 1, n_frag
         frag(f)%atoms = pack([(i, i=1, n_atoms)], owner == f)
         frag(f)%z = z(frag(f)%atoms)
         frag(f)%sym = symbols(frag(f)%atoms)
         frag(f)%xyz = coords(:, frag(f)%atoms)
         if (allocated(opts%net_charge)) frag(f)%charge = opts%net_charge(f)
         frag(f)%nelec = sum(frag(f)%z) - frag(f)%charge
         ! A detached bond moves an electron between the two fragments it
         ! joins. Applied here so the closed-shell check below sees the count
         ! the fragment will actually be solved with -- ethane split into two
         ! methyls is 9 and 9 before this and 8 and 10 after it.
         if (afo%active) then
            frag(f)%nelec = frag(f)%nelec + group_electron_shift(afo%cuts, afo%n_cuts, [f])
         end if
         if (mod(frag(f)%nelec, 2) /= 0) then
            call error%set(ERROR_VALIDATION, "fmo: fragment "//to_char(f)//" has an odd "// &
                           "electron count and this is a closed-shell method")
            return
         end if

         call fragment_layout(frag, f, afo, z, coords, opts, error)
         if (error%has_error()) return
      end do

      ! Geometry fixes the near sets, so they are found once rather than each
      ! outer pass.
      do f = 1, n_frag
         call near_fragments(frag, n_frag, [f], effective_resppc(opts), frag(f)%near, error)
         if (error%has_error()) return
      end do
      if (is_leader(comm) .and. opts%esp == "exact" .and. n_frag > 1) then
         ! One line for the whole partition: which fragment "fragment 1" was
         ! depended on nothing, and every rank printed it.
         call logger%info("  fmo: each fragment's field holds "// &
                          to_char(minval([(size(frag(f)%near), f=1, n_frag)]))//" to "// &
                          to_char(maxval([(size(frag(f)%near), f=1, n_frag)]))// &
                          " neighbours exactly (of "//to_char(n_frag - 1)//"), the rest "// &
                          "as point charges")
      end if
   end subroutine build_fragments

   subroutine fragment_layout(frag, which, afo, z, coords, opts, error)
      !! Where a fragment's basis functions are, and whose atoms they sit on
      !!
      !! Taken off a molecule built only to be measured and then dropped, which
      !! is how the basis size has always been learnt here. What changed is that
      !! the molecule is the *group* of one rather than the fragment's own
      !! atoms: a fragment holding the attached end of a detached bond is solved
      !! over an atom it does not own, and its density and its charges are that
      !! size rather than the owned size.
      type(fragment_t), intent(inout) :: frag(:)
      integer, intent(in) :: which
      type(afo_context_t), intent(in) :: afo
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)
      type(fmo_options_t), intent(in) :: opts
      type(error_t), intent(inout) :: error

      type(group_t) :: group
      type(czt_molecule_t) :: probe
      real(dp), allocatable :: probe_bounds(:, :)

      call assemble_group(frag, [which], afo, z, coords, group, error)
      if (error%has_error()) return
      call open_fragment(group%z, group%sym, group%xyz, opts, probe, probe_bounds, &
                         error, ghost=group%ghost, nuc_charge=group%nuc_charge)
      if (error%has_error()) return

      frag(which)%nao_full = probe%nao
      allocate (frag(which)%ao_off(probe%natm), frag(which)%ao_count(probe%natm))
      call atom_ao_blocks(probe, frag(which)%ao_off, frag(which)%ao_count)
      frag(which)%nao = sum(frag(which)%ao_count(:group%n_real))
      frag(which)%mol_atom = group%atom_of
   end subroutine fragment_layout

   subroutine build_cut_context(z, symbols, coords, owner, basis, scf, scf_max_iter, &
                                scf_energy_tol, scf_density_tol, afo, error, comm, &
                                detached)
      !! Every cut bond's frozen orbital, for a caller that is not FMO
      !!
      !! EFMO's entry into `build_afo_context`: the same model systems, the same
      !! refusals and the same hybrids shared from one rank, built Cartesian
      !! because every EFMO molecule is, and with the nucleus always split.
      !! Split because an EFMO fragment's potential is an expansion about its
      !! own charge distribution with nothing to take a net charge back out,
      !! so both sides of a cut have to come out neutral; GAMESS splits too.
      integer, intent(in) :: z(:)
      character(len=2), intent(in) :: symbols(:)
      real(dp), intent(in) :: coords(:, :)
      integer, intent(in) :: owner(:)
      character(len=*), intent(in) :: basis
      type(scf_numerics_t), intent(in) :: scf
      integer, intent(in) :: scf_max_iter
      real(dp), intent(in) :: scf_energy_tol, scf_density_tol
      type(afo_context_t), intent(out) :: afo
      type(error_t), intent(inout) :: error
      type(comm_t), intent(in), optional :: comm
      integer, intent(in), optional :: detached(:)
         !! 1-based detached ends of cut bonds; see `fmo_options_t%detached`

      type(fmo_options_t) :: opts

      opts%basis = basis
      opts%bond_breaking = "afo"
      opts%cut_nucleus = "split"
      opts%scf = scf
      opts%scf_max_iter = scf_max_iter
      opts%scf_energy_tol = scf_energy_tol
      opts%scf_density_tol = scf_density_tol
      if (present(detached)) opts%detached = detached
      call build_afo_context(z, symbols, coords, owner, opts, afo, error, comm, &
                             cartesian=.true.)
   end subroutine build_cut_context

   subroutine assemble_cut_group(z, symbols, coords, owner, members, afo, group, error)
      !! One group of fragments, its ghosts, split nuclei and boundaries
      !!
      !! `assemble_group` for a caller holding a partition rather than FMO's
      !! fragment records, so the rule that a cut belongs to a group and not to
      !! a fragment is applied by the one routine that already applies it.
      integer, intent(in) :: z(:)
      character(len=2), intent(in) :: symbols(:)
      real(dp), intent(in) :: coords(:, :)
      integer, intent(in) :: owner(:)          !! Fragment of each atom, from one
      integer, intent(in) :: members(:)        !! The fragments of the group
      type(afo_context_t), intent(in) :: afo
      type(group_t), intent(out) :: group
      type(error_t), intent(inout) :: error

      type(fragment_t), allocatable :: frag(:)
      integer :: m, f, i

      allocate (frag(maxval(owner)))
      do m = 1, size(members)
         f = members(m)
         frag(f)%atoms = pack([(i, i=1, size(owner))], owner == f)
         frag(f)%z = z(frag(f)%atoms)
         frag(f)%sym = symbols(frag(f)%atoms)
         frag(f)%xyz = coords(:, frag(f)%atoms)
      end do
      call assemble_group(frag, members, afo, z, coords, group, error)
   end subroutine assemble_cut_group

   subroutine build_afo_context(z, symbols, coords, owner, opts, afo, error, comm, &
                                cartesian)
      !! Every cut bond's frozen orbital, worked out once for the system
      !!
      !! A hybrid belongs to a bond and its surroundings, not to whoever is being
      !! solved, so this runs before any fragment does and costs one small SCF
      !! per cut bond however many fragments and n-mers there turn out to be.
      !!
      !! **Solved on one rank and shared, rather than everywhere**, so that every
      !! rank ends up with bit-identical hybrids. Ranks that froze subtly
      !! different orbitals would contribute from subtly different methods to an
      !! allreduced sum -- no crash, nothing in the log. Recomputing would very
      !! probably agree: unequal `OMP_NUM_THREADS` reassociates the BLAS
      !! reductions, and localization is a discrete choice on top of continuous
      !! data, so near-degenerate Jacobi pair gains can flip on a rounding
      !! difference and give a different localized set rather than a perturbed
      !! one.
      !!
      !! **The failure path goes through the collectives, not around them.** A
      !! leader that hits an error and returns leaves every other rank blocked
      !! forever at a reduction nobody reaches, so the leader records what went
      !! wrong as integers, every rank reduces them, and every rank reconstructs
      !! the same message.
      integer, intent(in) :: z(:)
      character(len=2), intent(in) :: symbols(:)
      real(dp), intent(in) :: coords(:, :)
      integer, intent(in) :: owner(:)
      type(fmo_options_t), intent(in) :: opts
      type(afo_context_t), intent(out) :: afo
      type(error_t), intent(inout) :: error
      type(comm_t), intent(in), optional :: comm
      logical, intent(in), optional :: cartesian
         !! Solve the model systems Cartesian; see `afo_options_t%cartesian`

      type(system_geometry_t) :: geom
      type(afo_model_t) :: model
      type(afo_options_t) :: afo_opts
      type(error_t) :: local
      real(dp), allocatable :: flat(:)
      integer, allocatable :: lengths(:)
      integer :: status(3)
      integer :: i, n_on_bond, at, total

      afo%active = .false.
      if (error%has_error()) return

      geom%total_atoms = size(z)
      allocate (geom%element_numbers(size(z)), source=z)
      allocate (geom%coordinates(3, size(z)), source=coords)
      call find_severed_bonds(geom, owner, afo%cuts, afo%n_cuts)
      if (afo%n_cuts == 0) return
      ! Which end is detached, before anything is built from the cut: the
      ! electron shift, the split nucleus, the ghost and the frozen roles all
      ! read `atom_a` as the detached end and `frag_a` as its owner.
      do i = 1, afo%n_cuts
         if (allocated(opts%detached)) then
            call orient_cut(z, coords, afo%cuts(i), error, detached=opts%detached)
         else
            call orient_cut(z, coords, afo%cuts(i), error)
         end if
         if (error%has_error()) return
      end do

      do i = 1, afo%n_cuts
         if (afo%cuts(i)%in_ring) then
            call error%set(ERROR_VALIDATION, "fmo: the partition cuts a ring -- atoms "// &
                           to_char(afo%cuts(i)%atom_a)//" and "// &
                           to_char(afo%cuts(i)%atom_b)//" are still joined by another "// &
                           "path -- so the two fragments meet in more than one place. "// &
                           "A frozen orbital stands in for one detached bond and not "// &
                           "for a ring; fragment so that each pair of fragments is "// &
                           "joined at most once")
            return
         end if
         if (z(afo%cuts(i)%atom_a) == 1 .or. z(afo%cuts(i)%atom_b) == 1) then
            call error%set(ERROR_VALIDATION, "fmo: the partition detaches a bond at a "// &
                           "hydrogen (atoms "//to_char(afo%cuts(i)%atom_a)//" and "// &
                           to_char(afo%cuts(i)%atom_b)//"). A hydrogen has nothing left "// &
                           "to hybridise once its one bond is taken away; cut at a "// &
                           "heavy atom")
            return
         end if
      end do

      if (is_leader(comm)) call warn_adjacent_cuts(afo, z, coords)

      ! The model's convergence is its own, `afo_options_t`'s defaults; only
      ! how its SCF is driven follows the fragments'. What it is solved *with*
      ! follows them too, as GAMESS does: Kohn-Sham at the deck's functional,
      ! grid and settings under DFT. The model supplies orbitals and no energy,
      ! so correlation is switched off -- under MP2 it is the Hartree-Fock
      ! reference.
      afo_opts%basis = opts%basis
      afo_opts%scf = opts%scf
      allocate (afo_opts%method, source=opts%method)
      afo_opts%method%run_mp2 = .false.
      afo_opts%method%run_cc = .false.
      if (present(cartesian)) afo_opts%cartesian = cartesian
      afo_opts%localization = opts%afo_localization
      afo_opts%show_scf = show_inner_scf()
      allocate (afo%sets(afo%n_cuts))
      allocate (afo%sym(size(symbols)), source=symbols)
      allocate (lengths(afo%n_cuts), source=0)
      status = 0

      ! `status` is [what went wrong, which bond, how many orbitals were on it],
      ! filled only by the rank that does the work and reduced below, so the
      ! message every rank raises is the same one.
      if (is_leader(comm)) then
         do i = 1, afo%n_cuts
            call build_bonded_model(z, coords, afo%cuts(i), model, local)
            if (local%has_error()) then
               status = [1, i, 0]
               exit
            end if
            if (afo_opts%show_scf) then
               call logger%verbose("  fmo: model system for the bond between atoms "// &
                                   to_char(afo%cuts(i)%atom_a)//" and "// &
                                   to_char(afo%cuts(i)%atom_b)//", fragments "// &
                                   to_char(afo%cuts(i)%frag_a)//" and "// &
                                   to_char(afo%cuts(i)%frag_b))
            end if
            call bond_lmo_set(model, afo_opts, afo%sets(i), n_on_bond, local)
            if (local%has_error()) then
               status = [2, i, 0]
               exit
            end if
            if (n_on_bond /= 1) then
               status = [3, i, n_on_bond]
               exit
            end if
            lengths(i) = lmo_set_pack_size(afo%sets(i))
         end do
      end if

      if (spread_over(comm)) call allreduce(comm, status, 3, MPI_SUM)
      if (status(1) /= 0) then
         call afo_failure(afo%cuts(status(2)), status(1), status(3), z, coords, &
                          local, error)
         return
      end if

      if (spread_over(comm)) then
         call allreduce(comm, lengths, afo%n_cuts, MPI_SUM)
         total = sum(lengths)
         allocate (flat(total), source=0.0_dp)
         if (is_leader(comm)) then
            at = 0
            do i = 1, afo%n_cuts
               call lmo_set_pack(afo%sets(i), flat(at + 1:at + lengths(i)))
               at = at + lengths(i)
            end do
         end if
         call allreduce(comm, flat, total, MPI_SUM)
         at = 0
         do i = 1, afo%n_cuts
            call lmo_set_unpack(flat(at + 1:at + lengths(i)), afo%sets(i))
            at = at + lengths(i)
         end do
         deallocate (flat)
      end if

      afo%active = .true.
      afo%split_nucleus = splits_nucleus(opts)
      if (.not. is_leader(comm)) return
      call logger%info("  fmo: "//to_char(afo%n_cuts)//" detached bond(s); each "// &
                       "freezes its bond orbital on both sides and the detached "// &
                       "atom's other orbitals where it is a ghost")
      if (afo%split_nucleus) then
         call logger%info("  fmo: a detached bond's nucleus is split -- Z-1 with the "// &
                          "fragment that owns the atom, +1 on the ghost its "// &
                          "neighbour carries there -- so every fragment is a "// &
                          "closed shell carrying only its declared charge. The "// &
                          "field supplies the other half, "// &
                          "and the total is unchanged by the choice.")
      else
         call logger%info("  fmo: a detached bond's nucleus is kept whole with the "// &
                          "fragment that owns the atom, so the two sides of a cut "// &
                          "carry about +1 and -1 beyond their declared charges. "// &
                          "Splitting it needs something to "// &
                          "supply the other half, and with embedding 'none' there "// &
                          "is no field to do it.")
      end if
   end subroutine build_afo_context

   subroutine warn_adjacent_cuts(afo, z, coords)
      !! Warn where one fragment's two detached atoms are bonded to each other
      !!
      !! A residue cut at both C-alpha--C and C-beta--C-gamma is one. The two
      !! fragments across the cuts each hold one of the pair as a ghost, and
      !! their pair term then carries a three-body term with the fragment
      !! between them that FMO2 leaves out: on 2lty about +0.9 Hartree a pair,
      !! which FMO3's trimer takes back to within 3e-2. Not refused, since the
      !! expansion is still well defined; said, since a pair that large reads
      !! as a failed SCF.
      use mqc_atomic_radii, only: covalent_radius_emsley
      type(afo_context_t), intent(in) :: afo
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)

      integer :: i, j, a, b
      real(dp) :: reach

      do i = 1, afo%n_cuts
         do j = i + 1, afo%n_cuts
            a = afo%cuts(i)%atom_a
            b = afo%cuts(j)%atom_a
            if (a == b .or. afo%cuts(i)%frag_a /= afo%cuts(j)%frag_a) cycle
            if (afo%cuts(i)%frag_b == afo%cuts(j)%frag_b) cycle
            reach = 1.2_dp*(covalent_radius_emsley(z(a)) + covalent_radius_emsley(z(b)))
            if (to_angstrom(norm2(coords(:, a) - coords(:, b))) >= reach) cycle
            call logger%warning("  fmo: fragment "//to_char(afo%cuts(i)%frag_a)// &
                                " is detached from fragments "// &
                                to_char(afo%cuts(i)%frag_b)//" and "// &
                                to_char(afo%cuts(j)%frag_b)//" at two bonded atoms (counting from one, "// &
                                to_char(a)//" and "//to_char(b)//"). Their pair term "// &
                                "carries a three-body term with fragment "// &
                                to_char(afo%cuts(i)%frag_a)//" that FMO2 omits, of "// &
                                "the order of a Hartree; level 3, or a cut one bond "// &
                                "further out, avoids it")
         end do
      end do
   end subroutine warn_adjacent_cuts

   pure function splits_nucleus(opts) result(split)
      !! Does a boundary move a unit of nuclear charge as well as the electron?
      !!
      !! `"auto"` splits, with or without a field, which is GAMESS's
      !! convention and the one the frozen set is built for.
      !!
      !! It used to keep the nucleus whole when `esp = "none"`, on the grounds
      !! that nothing supplies the other half, and with the bond orbital alone
      !! frozen that was measured better: propane's MBE(2) error in STO-3G was
      !! 0.180 whole against 0.304 split. With GAMESS's frozen set -- the
      !! detached atom's core and other bonds projected out of the ghost too --
      !! the same numbers are 0.2200 whole and 0.2186 split, and on the
      !! glycine tripeptide with a water, cut at both C-alpha--C bonds, the
      !! whole convention's C-terminal fragment is an anion whose SCF does not
      !! converge while the split one lands 3.1 mHa from the molecule. Only
      !! an atom detached from two neighbours still favours whole nuclei in
      !! vacuo (propane numbered middle-first: 0.046 whole, 0.868 split), and
      !! GAMESS refuses that case outright. `"whole"` remains for it.
      type(fmo_options_t), intent(in) :: opts
      logical :: split

      select case (trim(opts%cut_nucleus))
      case ("split")
         split = .true.
      case ("whole")
         split = .false.
      case default
         split = .true.
      end select
   end function splits_nucleus

   subroutine afo_failure(cut, kind, n_on_bond, z, coords, local, error)
      !! The same message on every rank, rebuilt from the reduced status
      !!
      !! `local` carries the lead rank's own error text, which exists only on
      !! that rank, so the message is reconstructed from integers every rank has
      !! and the leader's own text is logged where it has any.
      !!
      !! `z` and `coords` are the whole system's, and are here only so that a
      !! cut through a protein backbone can name the bond to cut instead. Every
      !! rank holds them, so the reconstruction stays rank-independent.
      type(severed_bond_t), intent(in) :: cut
      integer, intent(in) :: kind, n_on_bond
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)
      type(error_t), intent(inout) :: local
      type(error_t), intent(inout) :: error

      character(len=:), allocatable :: bond, advice

      bond = "the bond between atoms "//to_char(cut%atom_a)//" and "// &
             to_char(cut%atom_b)//" (numbered from one)"
      advice = peptide_bond_advice(z, coords, cut%atom_a, cut%atom_b)

      select case (kind)
      case (1)
         call error%set(ERROR_VALIDATION, "fmo: the model system for "//bond// &
                        " could not be built -- it came out with an odd electron "// &
                        "count, so a cap hydrogen was asked to close a valence "// &
                        "worth more than one electron pair, or the sphere took in "// &
                        "a charged group that is not recognised."//advice)
      case (2)
         call error%set(ERROR_VALIDATION, "fmo: the model system for "//bond// &
                        " could not be solved, so there is no orbital to freeze."// &
                        advice)
      case default
         call error%set(ERROR_VALIDATION, "fmo: "//to_char(n_on_bond)//" localized "// &
                        "orbitals sit on "//bond//", so it is not a single bond. One "// &
                        "frozen orbital stands in for one electron pair; cut at a "// &
                        "single bond."//advice)
      end select
      ! The rank that solved the models knows why; the others only that it
      ! failed.
      if (local%has_error()) then
         call error%set(ERROR_VALIDATION, error%get_message()//" ("// &
                        trim(local%get_message())//")")
      end if
   end subroutine afo_failure

   subroutine assemble_group(frag, members, afo, z, coords, group, error)
      !! One n-mer's geometry, nuclear charges, electron count and boundaries
      !!
      !! The members end to end, then any ghosts they need. **Ghosts go last**,
      !! so every member keeps the contiguous run of basis functions the block
      !! bookkeeping everywhere else assumes.
      !!
      !! The boundary set comes from `cuts_outside_group`, computed from this
      !! group's own members every time. A bond cut between two monomers is
      !! whole inside the dimer that holds both, so that dimer has no boundary
      !! there; inheriting one from its members is the mistake that cost
      !! 11 Hartree when this was tried with caps.
      !!
      !! Where `afo%split_nucleus` is set, each boundary also moves a unit of
      !! nuclear charge, and `sum(group%nuc_charge)` is then `group%nelec`
      !! plus the members' declared charges: a neutral group is neutral. The
      !! electron moves either way.
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: members(:)
      type(afo_context_t), intent(in) :: afo
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)
      type(group_t), intent(out) :: group
      type(error_t), intent(inout) :: error

      integer, allocatable :: outside(:), slot_of(:)
      logical, allocatable :: ghosted(:)
      integer :: n_outside, n_ghost, n_atoms, m, at, n_here, i, c, bda, slot

      if (error%has_error()) return

      group%n_real = 0
      do m = 1, size(members)
         group%n_real = group%n_real + size(frag(members(m))%z)
      end do

      n_outside = 0
      n_ghost = 0
      allocate (ghosted(size(z)), source=.false.)
      if (afo%active) then
         call cuts_outside_group(afo%cuts, afo%n_cuts, members, outside, n_outside)
         do i = 1, n_outside
            c = outside(i)
            ! Holding the attached end means the detached atom is somebody
            ! else's, so its functions have to be brought in without its nucleus.
            if (any(members == afo%cuts(c)%frag_a)) cycle
            ! Counted once per *atom*, not once per boundary. One atom can be
            ! the detached end of two bonds, and a group holding the far end of
            ! both would otherwise bring it in twice -- two copies of one atom's
            ! functions make the overlap exactly singular.
            if (ghosted(afo%cuts(c)%atom_a)) cycle
            ghosted(afo%cuts(c)%atom_a) = .true.
            n_ghost = n_ghost + 1
         end do
         ghosted = .false.
      end if

      n_atoms = group%n_real + n_ghost
      allocate (group%z(n_atoms), group%sym(n_atoms), group%xyz(3, n_atoms))
      allocate (group%ghost(n_atoms), source=.false.)
      allocate (group%atom_of(n_atoms), source=0)
      allocate (group%nuc_charge(n_atoms), source=0)
      allocate (slot_of(size(z)), source=0)

      at = 0
      do m = 1, size(members)
         n_here = size(frag(members(m))%z)
         group%z(at + 1:at + n_here) = frag(members(m))%z
         group%sym(at + 1:at + n_here) = frag(members(m))%sym
         group%xyz(:, at + 1:at + n_here) = frag(members(m))%xyz
         do i = 1, n_here
            slot_of(frag(members(m))%atoms(i)) = at + i
            group%atom_of(at + i) = frag(members(m))%atoms(i)
         end do
         at = at + n_here
      end do

      ! Whole nuclei on the atoms the group owns, nothing on a ghost. The
      ! boundary loop below moves a unit of charge across each cut, where the
      ! convention in force says to.
      group%nuc_charge(:group%n_real) = group%z(:group%n_real)
      group%nelec = sum(group%z(:group%n_real)) - sum(frag(members)%charge)
      group%n_bound = n_outside
      allocate (group%bda_slot(max(n_outside, 1)))
      allocate (group%occupied(max(n_outside, 1)))
      allocate (group%cut_of(max(n_outside, 1)))

      do i = 1, n_outside
         c = outside(i)
         bda = afo%cuts(c)%atom_a
         group%cut_of(i) = c
         if (any(members == afo%cuts(c)%frag_a)) then
            ! We own the detached atom and get nothing of the bond: its hybrid
            ! is frozen empty.
            group%occupied(i) = .false.
            slot = slot_of(bda)
            if (slot == 0) then
               call error%set(ERROR_VALIDATION, "fmo: a detached atom is not among the "// &
                              "atoms of the fragment that owns it")
               return
            end if
         else
            ! We own the attached end and get all of the bond: bring the
            ! detached atom's functions in as a ghost and hold its hybrid full.
            ! One copy per atom -- a second boundary on the same detached atom
            ! puts its hybrid on the copy already there.
            group%occupied(i) = .true.
            if (ghosted(bda)) then
               slot = slot_of(bda)
            else
               at = at + 1
               slot = at
               group%z(slot) = z(bda)
               group%sym(slot) = afo%sym(bda)
               group%xyz(:, slot) = coords(:, bda)
               group%ghost(slot) = .true.
               group%atom_of(slot) = bda
               ghosted(bda) = .true.
               slot_of(bda) = slot
            end if
         end if
         group%bda_slot(i) = slot

         ! Split the nucleus the way the electron pair was split: the owner of
         ! the detached atom keeps `Z-1` there and the fragment across the bond
         ! puts `+1` on the ghost, so each side is neutral and the two add back
         ! to `Z` in any group holding both. Per atom and accumulated rather
         ! than assigned: one atom can be the detached end of two bonds, and
         ! each of them takes its own unit.
         !
         ! The electron moves either way -- that is the `$FMOBND` assignment
         ! and not a convention -- so it is `group_electron_shift` below and
         ! not this loop that counts it. What is conditional is only whether
         ! the nucleus goes with it.
         if (afo%split_nucleus) then
            if (group%occupied(i)) then
               group%nuc_charge(slot) = group%nuc_charge(slot) + 1
            else
               group%nuc_charge(slot) = group%nuc_charge(slot) - 1
            end if
         end if
      end do

      if (afo%active) then
         group%nelec = group%nelec + group_electron_shift(afo%cuts, afo%n_cuts, members)
      end if

      deallocate (slot_of, ghosted)
   end subroutine assemble_group

   subroutine group_projector(group, mol, afo, proj, active, error)
      !! The constraint this group's boundaries imply, if it has any
      type(group_t), intent(in) :: group
      type(czt_molecule_t), intent(in) :: mol
      type(afo_context_t), intent(in) :: afo
      type(fock_projector_t), intent(out) :: proj
      logical, intent(out) :: active
      type(error_t), intent(inout) :: error

      type(afo_lmo_set_t), allocatable :: sets(:)
      real(dp), allocatable :: frozen(:, :), basis(:, :), s(:, :)
      integer, allocatable :: bda(:), baa(:)
      integer :: i, n_frozen_occ, n_mo, n

      active = .false.
      if (error%has_error()) return
      if (group%n_bound == 0) return

      n = group%n_bound
      allocate (sets(n), bda(n), baa(n))
      do i = 1, n
         sets(i) = afo%sets(group%cut_of(i))
         bda(i) = afo%cuts(group%cut_of(i))%atom_a
         baa(i) = afo%cuts(group%cut_of(i))%atom_b
      end do

      ! GAMESS's frozen set: the bond orbital on both sides, and the detached
      ! atom's other orbitals frozen empty where it is a ghost.
      call build_group_frozen_set(mol, group%atom_of, bda, baa, group%occupied(:n), &
                                  sets, frozen, n_frozen_occ, error)
      if (error%has_error()) return

      call mol%overlap(s)
      call build_frozen_basis(frozen, n_frozen_occ, s, basis, n_mo, error)
      if (error%has_error()) return
      call proj%init(basis, s, n_frozen_occ, size(frozen, 2), AFO_SHIFT, error)
      if (error%has_error()) return
      active = .true.
   end subroutine group_projector

   subroutine refuse_severed_bonds(z, coords, owner, n_atoms, error)
      !! Refuse a partition that cuts a covalent bond
      !!
      !! Checked explicitly because the failure is quiet in exactly the cases
      !! that matter: cutting a single bond leaves both fragments with an odd
      !! electron count, which the closed-shell check catches by accident, but
      !! cut an even number per fragment -- a ring, a double bond -- and every
      !! count stays even. Cyclopropane split into three CH2 comes back
      !! 0.28 Hartree low.
      !!
      !! The criterion is the one [[mqc_bond_perception]] uses everywhere else.
      !!
      !! **What is detected and what is reported are not the same pair.** The
      !! connected-component test is the robust trigger -- it fires wherever two
      !! fragments hold pieces of one molecule, however far apart the two atoms
      !! it happens to name are -- but on a peptide the first such pair is two
      !! nitrogens six bonds apart, which tells a reader nothing. So the pair
      !! reported is a directly severed bond where there is one, and there
      !! always is: a component spanning two fragments has some bond crossing
      !! between them.
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)
      integer, intent(in) :: owner(:)
      integer, intent(in) :: n_atoms
      type(error_t), intent(inout) :: error

      type(system_geometry_t) :: geom
      type(severed_bond_t), allocatable :: cuts(:)
      integer, allocatable :: component(:)
      integer :: n_components, n_cuts, i, j, bad_i, bad_j

      geom%total_atoms = n_atoms
      allocate (geom%element_numbers(n_atoms), source=z)
      allocate (geom%coordinates(3, n_atoms), source=coords)
      call connected_components(geom, component, n_components)

      bad_i = 0
      bad_j = 0
      outer: do i = 1, n_atoms
         do j = i + 1, n_atoms
            if (component(i) /= component(j)) cycle
            if (owner(i) == owner(j)) cycle
            bad_i = i
            bad_j = j
            exit outer
         end do
      end do outer
      if (bad_i == 0) return

      ! One offending bond is named rather than all of them.
      call find_severed_bonds(geom, owner, cuts, n_cuts)
      if (n_cuts > 0) then
         bad_i = cuts(1)%atom_a
         bad_j = cuts(1)%atom_b
      end if

      call error%set(ERROR_VALIDATION, "fmo: the partition cuts a covalent "// &
                     "molecule -- atoms "//to_char(bad_i)//" and "//to_char(bad_j)// &
                     " (numbered from one) are covalently connected but were "// &
                     "put in fragments "//to_char(owner(bad_i))//" and "// &
                     to_char(owner(bad_j))//". Nothing represents a cut bond here "// &
                     "unless it is asked to, so either fragment on whole "// &
                     "molecules or set keywords.fragmentation.bond_breaking to "// &
                     "'afo', which detaches the bond with a frozen orbital."// &
                     peptide_bond_advice(z, coords, bad_i, bad_j))
   end subroutine refuse_severed_bonds

   function effective_resppc(opts) result(r)
      !! The cutoff actually in force
      !!
      !! With `esp = "ptc"` every fragment is distant by construction, which is
      !! a cutoff of zero -- so the two ways of asking for an all-point-charge
      !! embedding meet here rather than in two code paths.
      type(fmo_options_t), intent(in) :: opts
      real(dp) :: r

      r = opts%resppc
      if (opts%esp == "ptc") r = 0.0_dp
      if (opts%esp == "none") r = 0.0_dp
   end function effective_resppc

   subroutine all_charges(frag, n_frag, n_atoms, opts, q_all, error)
      !! One partial charge per atom, from the fragment densities on hand
      !!
      !! Needed whenever any fragment is distant enough to be approximated.
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: n_frag, n_atoms
      type(fmo_options_t), intent(in) :: opts
      real(dp), allocatable, intent(out) :: q_all(:)
      type(error_t), intent(inout) :: error

      integer :: f, s

      allocate (q_all(n_atoms), source=0.0_dp)
      if (opts%esp == "none") return
      ! Nothing reads these if distant fragments contribute nothing, and for
      ! CHELPG they are not cheap enough to compute on the off chance.
      if (opts%far_field == "ignore") return
      ! Taken from what each fragment recorded while its molecule existed, not
      ! recomputed, and scattered through `mol_atom` because a fragment's
      ! charges are as long as the molecule its SCF saw rather than as long as
      ! the atoms it owns.
      !
      ! **Added, not assigned.** Every atom but a detached one has exactly one
      ! fragment writing to it. A detached one has two -- its owner, whose
      ! hybrid there is frozen empty, and the fragment holding it as a ghost
      ! with the bond pair in that hybrid -- and both shares are real electrons
      ! of the real system. Assigning would keep whichever came last and lose
      ! the other, and since these charges are what the field is built from,
      ! every fragment would then be embedded in a system carrying a charge the
      ! molecule does not have: one elementary charge per cut bond. Summing is
      ! the only apportionment that leaves `sum(q_all)` the molecular charge,
      ! which is why it is not a tunable.
      !
      ! The alternative -- give the whole atom to one side, as GAMESS's
      ! charge-transfer apportionment schemes do for their own quantity -- also
      ! conserves charge but has to choose a side, and a Mulliken population is
      ! already an apportionment of exactly this kind. Splitting it again on a
      ! second rule would be two conventions where one will do.
      do f = 1, n_frag
         if (.not. allocated(frag(f)%charges)) cycle
         do s = 1, size(frag(f)%mol_atom)
            q_all(frag(f)%mol_atom(s)) = q_all(frag(f)%mol_atom(s)) + frag(f)%charges(s)
         end do
      end do
   end subroutine all_charges

   subroutine group_own_charge(frag, members, afo, n_atoms, shared, own_q)
      !! Which atoms two fragments describe at once, and this group's share of them
      !!
      !! The detached end of a cut bond carries population from two fragments:
      !! its owner, whose hybrid there is frozen empty, and the fragment holding
      !! it as a ghost with the bond pair in that same hybrid. `all_charges`
      !! adds both, because the charges have to account for every electron.
      !!
      !! A group must not then feel its own share of that atom as an external
      !! charge -- the field is by definition the rest of the system -- so its
      !! members' contributions are taken back out here. **What is left is not
      !! zero, and that is the point.** The other fragment's share is genuinely
      !! outside and genuinely there: the detached atom's nucleus and its
      !! owner's electrons attract the bond pair the ghost is holding. Dropping
      !! the whole atom from the field instead -- marking the ghost inside --
      !! would take that term out with the self term and leave every group short
      !! of roughly one elementary charge per cut.
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: members(:)
      type(afo_context_t), intent(in) :: afo
      integer, intent(in) :: n_atoms
      logical, allocatable, intent(out) :: shared(:)
         !! Atoms described by two fragments. Only a detached end ever is.
      real(dp), allocatable, intent(out) :: own_q(:)
         !! What this group's members already contributed to `q_all`, per system
         !! atom. Read only at a shared atom; elsewhere the atom is either
         !! wholly inside, and carries no field term at all, or wholly outside,
         !! and no member wrote to it.

      integer :: m, k, s, c

      allocate (shared(n_atoms), source=.false.)
      allocate (own_q(n_atoms), source=0.0_dp)
      if (.not. afo%active) return

      do c = 1, afo%n_cuts
         shared(afo%cuts(c)%atom_a) = .true.
      end do
      do m = 1, size(members)
         k = members(m)
         if (.not. allocated(frag(k)%charges)) cycle
         do s = 1, size(frag(k)%mol_atom)
            own_q(frag(k)%mol_atom(s)) = own_q(frag(k)%mol_atom(s)) + frag(k)%charges(s)
         end do
      end do
   end subroutine group_own_charge

   subroutine embedding_operator(mol, group_z, group_sym, group_xyz, near, frag, &
                                 n_frag, inside, shared, own_q, z, coords, q_all, &
                                 opts, u, error)
      !! The field the atoms marked `inside` sit in, over `mol`'s basis
      !!
      !! Works for any n-mer -- `inside` and `near` are what change. **Comes
      !! back unallocated when there is no field**, which is how the caller
      !! knows the SCF energy needs no correction.
      !!
      !! Two kinds of outside atom contribute, and `resppc` decides the split. A
      !! near fragment gives its bare nuclei here and its electrons through the
      !! exact Coulomb operator below; a distant one gives a single partial
      !! charge per atom, which carries both, since `q_A = Z_A - population_A`.
      type(czt_molecule_t), intent(in) :: mol
      integer, intent(in) :: group_z(:)
      character(len=2), intent(in) :: group_sym(:)
      real(dp), intent(in) :: group_xyz(:, :)
      integer, intent(in) :: near(:)
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: n_frag
      logical, intent(in) :: inside(:)
      logical, intent(in) :: shared(:)
         !! Atoms whose population is split between two fragments. Such an atom
         !! carries a field term even where the group owns it, because the other
         !! fragment's share of it is outside; see [[group_own_charge]].
      real(dp), intent(in) :: own_q(:)
         !! This group's own contribution to `q_all`, taken back out so that
         !! what is left is the charge the rest of the system puts there.
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)
      real(dp), allocatable, intent(in) :: q_all(:)
      type(fmo_options_t), intent(in) :: opts
      real(dp), allocatable, intent(out) :: u(:, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: matrices(:, :, :), points(:, :), weight(:), j_near(:, :)
      logical, allocatable :: is_near(:)
      integer :: n_atoms, i, k, g, n_out

      if (opts%esp == "none") return
      n_atoms = size(z)
      n_out = count(.not. inside)
      ! Nothing outside at all means every fragment is a member, so no fragment
      ! is left to hold a share of a shared atom either.
      if (n_out == 0) return

      ! Which outside atoms belong to a fragment being treated exactly.
      allocate (is_near(n_atoms), source=.false.)
      do k = 1, size(near)
         is_near(frag(near(k))%atoms) = .true.
      end do

      ! Distant atoms drop out entirely when they are being ignored, so their
      ! integrals are never evaluated rather than evaluated and scaled by zero.
      ! Sized over every atom rather than over `n_out`: a shared atom the group
      ! owns still carries a term, so the count is not the outside count.
      allocate (points(3, n_atoms), weight(n_atoms))
      g = 0
      do i = 1, n_atoms
         if (inside(i) .and. .not. shared(i)) cycle
         if (.not. is_near(i) .and. opts%far_field == "ignore") cycle
         g = g + 1
         points(:, g) = coords(:, i)
         if (is_near(i)) then
            weight(g) = real(z(i), dp)      !! nucleus only; electrons via J below
         else
            ! A shared atom keeps only what the fragments outside this group put
            ! there. Nothing shared ever reaches the near branch above: with a
            ! detached bond and an exact field `cut_embedding` builds the field
            ! instead, so `own_q` is zero whenever `near` has anything in it.
            weight(g) = q_all(i) - own_q(i)  !! nucleus and electrons, approximated
         end if
      end do

      ! Nothing near and nothing distant that counts: no field, said with an
      ! unallocated result rather than a zero matrix.
      if (g == 0 .and. size(near) == 0) return

      allocate (u(mol%nao, mol%nao), source=0.0_dp)
      if (g > 0) then
         ! An electron carries charge -1, so a positive charge lowers its
         ! energy: the operator is -sum_g w_g/|r - R_g|.
         call esp_matrices(mol, points(:, 1:g), matrices, error)
         if (error%has_error()) return
         do i = 1, g
            u = u - weight(i)*matrices(:, :, i)
         end do
      end if
      if (size(near) == 0) return

      call local_coulomb(frag, group_z, group_sym, group_xyz, mol%nao, near, opts, &
                         j_near, error)
      if (error%has_error()) return
      u = u + j_near
   end subroutine embedding_operator

   subroutine cut_embedding(mol, group, members, near, frag, n_frag, afo, z, coords, &
                            opts, u, error)
      !! The field a group sits in when bonds are detached, fragment by fragment
      !!
      !! Every fragment outside the group contributes as itself. A near one --
      !! within `resppc`, which a bonded neighbour always is -- through its
      !! nuclei as its own monomer presents them, `Z-1` on a detached atom it
      !! owns and `+1` on a ghost it holds, and through the Coulomb operator of
      !! its density over its full basis, ghost functions included. A distant
      !! one through its atomic charges, ghost included, at its own centres.
      !! That matches GAMESS, against which it was verified (`FMOESP` in
      !! `fmoint.src`: a connected
      !! pair is at distance zero and so always exact, and each neighbour is
      !! built by `MAKEMOL` with its own split charges and density).
      !!
      !! Nothing is taken back out, because nothing of the group's own is put
      !! in: a detached atom's two shares come from the two fragments that hold
      !! them, and where one of those is a member it is simply not outside.
      !! Comes back unallocated when there is no field.
      type(czt_molecule_t), intent(in) :: mol
      type(group_t), intent(in) :: group     !! This group, ghosts included
      integer, intent(in) :: members(:)
      integer, intent(in) :: near(:)
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: n_frag
      type(afo_context_t), intent(in) :: afo
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)
      type(fmo_options_t), intent(in) :: opts
      real(dp), allocatable, intent(out) :: u(:, :)
      type(error_t), intent(inout) :: error

      type(group_t), allocatable :: nb(:)
      real(dp), allocatable :: points(:, :), weight(:), matrices(:, :, :), j_near(:, :)
      integer :: k, s, g, n_max, kn

      n_max = 0
      do k = 1, n_frag
         if (any(members == k)) cycle
         n_max = n_max + size(frag(k)%mol_atom)
      end do
      if (n_max == 0) return

      allocate (points(3, n_max), weight(n_max), nb(size(near)))
      g = 0
      do k = 1, n_frag
         if (any(members == k)) cycle
         kn = findloc(near, k, dim=1)
         if (kn > 0) then
            call assemble_group(frag, [k], afo, z, coords, nb(kn), error)
            if (error%has_error()) return
            do s = 1, size(nb(kn)%nuc_charge)
               if (nb(kn)%nuc_charge(s) == 0) cycle
               g = g + 1
               points(:, g) = nb(kn)%xyz(:, s)
               weight(g) = real(nb(kn)%nuc_charge(s), dp)
            end do
         else
            if (opts%far_field == "ignore") cycle
            if (.not. allocated(frag(k)%charges)) then
               call error%set(ERROR_VALIDATION, "fmo: a distant fragment has no charges "// &
                              "to stand in for it")
               return
            end if
            do s = 1, size(frag(k)%mol_atom)
               g = g + 1
               points(:, g) = coords(:, frag(k)%mol_atom(s))
               weight(g) = frag(k)%charges(s)
            end do
         end if
      end do
      if (g == 0 .and. size(near) == 0) return

      allocate (u(mol%nao, mol%nao), source=0.0_dp)
      if (g > 0) then
         call esp_matrices(mol, points(:, 1:g), matrices, error)
         if (error%has_error()) return
         do s = 1, g
            u = u - weight(s)*matrices(:, :, s)
         end do
      end if
      if (size(near) == 0) return

      call full_local_coulomb(frag, group, mol%nao, near, nb, opts, j_near, error)
      if (error%has_error()) return
      u = u + j_near
   end subroutine cut_embedding

   subroutine full_local_coulomb(frag, group, group_nao, near, nb, opts, j_near, error)
      !! The Coulomb operator of the near fragments' densities over the group
      !!
      !! `local_coulomb` for fragments that carry ghosts: each near fragment is
      !! laid out as the molecule its SCF saw, ghosts and all, and brings the
      !! density that SCF produced, at that full size.
      type(fragment_t), intent(in) :: frag(:)
      type(group_t), intent(in) :: group
      integer, intent(in) :: group_nao
      integer, intent(in) :: near(:)
      type(group_t), intent(in) :: nb(:)        !! Each near fragment as a group of one
      type(fmo_options_t), intent(in) :: opts
      real(dp), allocatable, intent(out) :: j_near(:, :)
      type(error_t), intent(inout) :: error

      type(czt_molecule_t) :: local
      integer, allocatable :: zl(:), ket_first(:)
      character(len=2), allocatable :: sym(:)
      real(dp), allocatable :: xyz(:, :), d(:, :)
      integer :: k, at, nao_k, expect

      allocate (j_near(group_nao, group_nao), source=0.0_dp)
      if (size(near) == 0) return

      zl = group%z
      sym = group%sym
      xyz = group%xyz
      expect = group_nao
      do k = 1, size(near)
         zl = [zl, nb(k)%z]
         sym = [sym, nb(k)%sym]
         xyz = reshape([xyz, nb(k)%xyz], [3, size(zl)])
         expect = expect + frag(near(k))%nao_full
      end do

      call build_czt_molecule(zl, sym, xyz, trim(opts%basis), local, error)
      if (error%has_error()) return
      if (local%nao /= expect) then
         call error%set(ERROR_VALIDATION, "fmo: the local supersystem has "// &
                        to_char(local%nao)//" basis functions where its parts, ghosts "// &
                        "included, have "//to_char(expect))
         return
      end if

      allocate (d(local%nao, local%nao), source=0.0_dp)
      allocate (ket_first(size(near) + 1))
      at = group_nao
      do k = 1, size(near)
         nao_k = frag(near(k))%nao_full
         if (size(frag(near(k))%density, 1) /= nao_k) then
            call error%set(ERROR_VALIDATION, "fmo: a near fragment's density is not the "// &
                           "size of the molecule its SCF saw")
            return
         end if
         ket_first(k) = at
         d(at + 1:at + nao_k, at + 1:at + nao_k) = frag(near(k))%density
         at = at + nao_k
      end do
      ket_first(size(near) + 1) = at

      call coulomb_from_blocks(local, group_nao, ket_first, d, j_near, error)
   end subroutine full_local_coulomb

   subroutine nmer_term(frag, n_frag, members, z, coords, q_all, opts, afo, &
                        e_internal, e_resp, e_corr, error, comm)
      !! One n-mer, in the field of every fragment outside it
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: n_frag
      integer, intent(in) :: members(:)
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)
      real(dp), allocatable, intent(in) :: q_all(:)
      type(fmo_options_t), intent(in) :: opts
      type(afo_context_t), intent(in) :: afo
      real(dp), intent(out) :: e_internal, e_resp
      real(dp), intent(out) :: e_corr
         !! The n-mer's own MP2-family correlation, inside `e_internal`; zero
         !! for Hartree-Fock and Kohn-Sham
      type(error_t), intent(inout) :: error
      type(comm_t), intent(in), optional :: comm
         !! Only for how the SCF table is printed

      type(czt_molecule_t) :: mol, aux_mol
      type(fragment_request_t) :: request
      type(fragment_outcome_t) :: outcome
      integer, allocatable :: deck_guess
      type(group_t) :: group
      type(fock_projector_t) :: proj
      real(dp), allocatable :: bounds(:, :), d_split(:, :), u(:, :), own_q(:), d_start(:, :)
      type(scf_block_t) :: block
      logical :: show_table
      logical, allocatable :: inside(:), shared(:)
      integer, allocatable :: near(:), ao_off(:), ao_count(:)
      integer :: m, at, nao_m, expect, nelec
      logical :: held, need_aux

      ! The n-mer's geometry: its fragments end to end in the order given, then
      ! whatever ghosts its own boundaries call for.
      expect = 0
      do m = 1, size(members)
         expect = expect + frag(members(m))%nao
      end do

      call assemble_group(frag, members, afo, z, coords, group, error)
      if (error%has_error()) return
      nelec = group%nelec

      call open_fragment(group%z, group%sym, group%xyz, opts, mol, bounds, error, &
                         ghost=group%ghost, nuc_charge=group%nuc_charge)
      if (error%has_error()) return

      ! libcint orders functions by atom and the atoms went in fragment by
      ! fragment, so each member owns a contiguous run and the members' block
      ! leads, whatever ghosts follow. Checked rather than assumed: a silent
      ! mismatch would be a plausible wrong answer rather than a failure.
      ! Counted over the real atoms, not against `mol%nao`, which counts ghosts.
      allocate (ao_off(mol%natm), ao_count(mol%natm))
      call atom_ao_blocks(mol, ao_off, ao_count)
      if (sum(ao_count(:group%n_real)) /= expect) then
         call error%set(ERROR_VALIDATION, "fmo: the n-mer basis is not its fragments' "// &
                        "bases end to end ("//to_char(expect)//" /= "// &
                        to_char(sum(ao_count(:group%n_real)))//")")
         return
      end if

      ! The member densities side by side: what the n-mer's own Coulomb
      ! contribution is removed with, and what dD is measured against.
      allocate (d_split(mol%nao, mol%nao), source=0.0_dp)
      if (afo%active) then
         call scatter_members(frag, members, group, size(z), ao_off, ao_count, &
                              d_split, error)
         if (error%has_error()) return
      else
         at = 0
         do m = 1, size(members)
            nao_m = frag(members(m))%nao
            d_split(at + 1:at + nao_m, at + 1:at + nao_m) = frag(members(m))%density
            at = at + nao_m
         end do
      end if
      deallocate (ao_off, ao_count)

      allocate (inside(size(z)), source=.false.)
      do m = 1, size(members)
         inside(frag(members(m))%atoms) = .true.
      end do

      call near_fragments(frag, n_frag, members, effective_resppc(opts), near, error)
      if (error%has_error()) return

      if (afo%active .and. opts%esp == "exact") then
         call cut_embedding(mol, group, members, near, frag, n_frag, afo, z, coords, &
                            opts, u, error)
      else
         call group_own_charge(frag, members, afo, size(z), shared, own_q)
         call embedding_operator(mol, group%z, group%sym, group%xyz, near, frag, n_frag, &
                                 inside, shared, own_q, z, coords, q_all, opts, u, error)
      end if
      if (error%has_error()) return

      call group_projector(group, mol, afo, proj, held, error)
      if (error%has_error()) return

      ! Unallocated when the deck said nothing or said `auto`.
      call fmo_guess_kind(opts, deck_guess)

      ! Started from its members, as GAMESS starts a dimer: their densities
      ! side by side, which is `d_split`, ghosts and detached atoms placed by
      ! atom. A deck that names a guess keeps it. The backend's own default,
      ! a Wolfsberg-Helmholz Fock matrix, knows nothing of the field or of the
      ! frozen orbitals, and five of 2lty's pairs never left it: a hundred
      ! iterations with occupied orbitals above zero. `d_start` stays
      ! unallocated, and so arrives absent, when the deck's guess is used.
      if (.not. allocated(deck_guess)) then
         allocate (deck_guess, source=SCF_GUESS_PROJ)
         d_start = d_split
      end if

      ! One retry with a level shift, from the same start, if the first does
      ! not converge (`retry_level_shift`). Second-order convergence would be
      ! the usual fallback, but it refuses a Fock projector, which every
      ! fragment next to a detached bond has.
      if (allocated(deck_guess)) request%guess = deck_guess
      if (allocated(d_start)) request%guess_density = d_start
      if (allocated(u)) call move_alloc(u, request%h_extra)
      if (held) request%projector = proj
      request%drive = opts%scf
      request%max_iter = opts%scf_max_iter
      request%energy_tol = opts%scf_energy_tol
      request%density_tol = opts%scf_density_tol
      request%retry_level_shift = .true.
      show_table = show_inner_scf()
      request%verbose = show_table

      ! The n-mer's own real atoms, never a ghost centre or a split nucleus,
      ! and its declared charge: what an isolated molecule of it would be.
      if (dispersion_requested(opts)) then
         request%dispersion = opts%dispersion
         request%dispersion_xyz = group%xyz(:, 1:group%n_real)
         request%dispersion_charge = real(sum(frag(members)%charge), dp)
      end if

      ! RI-MP2's fitting basis, over the same real atoms as `mol` and read the
      ! same way `open_fragment` reads the orbital basis -- no `force_cartesian`,
      ! so a basis file's own declared angular form is kept. `run_mp2` never
      ! coincides with a detached bond (`fragment_refusal`, and the guard in
      ! `build_fragments`), so `mol` carries no ghost and `group%z(1:group%n_real)`
      ! is every atom in it.
      need_aux = opts%method%run_mp2 .and. opts%method%corr_density_fitting
      if (need_aux) then
         call build_czt_molecule(group%z(1:group%n_real), group%sym(1:group%n_real), &
                                 group%xyz(:, 1:group%n_real), correlation_fitting_set(opts%method), &
                                 aux_mol, error)
         if (error%has_error()) return
      end if

      call open_scf_block("  fmo: "//term_name(members)//" SCF, n-mer phase", comm, block)
      if (need_aux) then
         call solve_fragment_method(opts%method, mol, nelec, group%z(1:group%n_real), request, &
                                    outcome, error, aux=aux_mol, label=term_name(members))
         call aux_mol%destroy()
      else
         call solve_fragment_method(opts%method, mol, nelec, group%z(1:group%n_real), request, &
                                    outcome, error, label=term_name(members))
      end if
      call close_scf_block(block)
      if (error%has_error()) return
      if (.not. outcome%converged) then
         call refuse_unconverged(term_name(members), "in the n-mer phase, after a "// &
                                 "level-shifted retry", outcome%scf, error)
         return
      end if

      e_internal = outcome%energy
      e_resp = 0.0_dp
      e_corr = outcome%correlation
      if (allocated(request%h_extra)) then
         if (opts%expansion /= "mbe") then
            e_internal = outcome%internal
            e_resp = sum((outcome%density - d_split)*request%h_extra)
         end if
      end if
   end subroutine nmer_term

   subroutine scatter_members(frag, members, group, n_atoms, ao_off, ao_count, &
                              d_split, error)
      !! The members' densities placed on the group's basis, atom block by atom block
      !!
      !! With no detached bond a member's basis is a contiguous run of the
      !! group's and this is a corner copy, which is what the caller does
      !! instead. With one it is not: a fragment holding the attached end of a
      !! cut was solved over an atom it does not own, and inside a group that
      !! also holds that atom's owner the borrowed block belongs in the *other*
      !! member's run. So the placement goes by atom rather than by fragment.
      !!
      !! **Blocks are added, not assigned**, for the same reason the charges
      !! are: a detached atom is described by both of the fragments that meet
      !! there, and the reference the response term is measured against is the
      !! two of them side by side. A ghost carries the same functions in the
      !! same order as the atom it stands for -- only the nucleus is dropped --
      !! so the two blocks are the same shape, which is checked rather than
      !! assumed.
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: members(:)
      type(group_t), intent(in) :: group
      integer, intent(in) :: n_atoms
      integer, intent(in) :: ao_off(:)    !! First AO of each of the group's atoms, 0-based
      integer, intent(in) :: ao_count(:)  !! How many each of them has
      real(dp), intent(inout) :: d_split(:, :)
      type(error_t), intent(inout) :: error

      integer, allocatable :: slot_of(:)
      integer :: m, k, p, q, gp, gq, np, nq

      allocate (slot_of(n_atoms), source=0)
      do p = 1, size(group%atom_of)
         slot_of(group%atom_of(p)) = p
      end do

      do m = 1, size(members)
         k = members(m)
         do p = 1, size(frag(k)%mol_atom)
            gp = slot_of(frag(k)%mol_atom(p))
            np = frag(k)%ao_count(p)
            if (gp == 0) then
               call error%set(ERROR_VALIDATION, "fmo: a fragment was solved over an "// &
                              "atom the n-mer holding it does not have, so its density "// &
                              "has nowhere to go")
               return
            end if
            if (ao_count(gp) /= np) then
               call error%set(ERROR_VALIDATION, "fmo: one atom has "//to_char(np)// &
                              " basis functions in a fragment and "// &
                              to_char(ao_count(gp))//" in the n-mer containing it")
               return
            end if
            do q = 1, size(frag(k)%mol_atom)
               gq = slot_of(frag(k)%mol_atom(q))
               nq = frag(k)%ao_count(q)
               d_split(ao_off(gp) + 1:ao_off(gp) + np, ao_off(gq) + 1:ao_off(gq) + nq) = &
                  d_split(ao_off(gp) + 1:ao_off(gp) + np, ao_off(gq) + 1:ao_off(gq) + nq) &
                  + frag(k)%density(frag(k)%ao_off(p) + 1:frag(k)%ao_off(p) + np, &
                                    frag(k)%ao_off(q) + 1:frag(k)%ao_off(q) + nq)
            end do
         end do
      end do
   end subroutine scatter_members

   subroutine near_fragments(frag, n_frag, group, resppc, near, error)
      !! Which fragments outside `group` are close enough to need the exact term
      !!
      !! FMO's separation measure: the smallest interatomic distance between the
      !! two fragments, over the sum of those two atoms' van der Waals radii --
      !! a contact distance, so an extended fragment counts as near if any part
      !! of it is.
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: n_frag
      integer, intent(in) :: group(:)
      real(dp), intent(in) :: resppc
      integer, allocatable, intent(out) :: near(:)
      type(error_t), intent(inout) :: error

      logical, allocatable :: keep(:)
      real(dp) :: r, best
      integer :: k, g

      allocate (keep(n_frag), source=.false.)
      do k = 1, n_frag
         if (any(group == k)) cycle
         if (resppc < 0.0_dp) then
            keep(k) = .true.          !! approximation disabled: everything exact
            cycle
         end if

         best = huge(1.0_dp)
         do g = 1, size(group)
            call fragment_separation(frag(group(g)), frag(k), r, error)
            if (error%has_error()) return
            best = min(best, r)
         end do
         keep(k) = best <= resppc
      end do

      near = pack([(k, k=1, n_frag)], keep)
   end subroutine near_fragments

   subroutine unitless_distance(fa, ia, fb, ib, r, error)
      !! |R_A - R_B| / (vdw_A + vdw_B), the separation FMO measures in
      type(fragment_t), intent(in) :: fa, fb
      integer, intent(in) :: ia, ib
      real(dp), intent(out) :: r
      type(error_t), intent(inout) :: error

      ! The formula itself lives in `mqc_czt_efmo_pairs`, because EFMO's dimer
      ! cutoff measures the same separation and two copies of it would drift.
      ! A negative result means an element with no tabulated radius.
      r = vdw_scaled_distance(fa%z(ia), fa%xyz(:, ia), fb%z(ib), fb%xyz(:, ib))
      if (r < 0.0_dp) then
         call error%set(ERROR_VALIDATION, "fmo: no van der Waals radius for element "// &
                        to_char(fa%z(ia))//" or "//to_char(fb%z(ib))//", so the "// &
                        "separation the point-charge cutoff is measured in is undefined")
         return
      end if
   end subroutine unitless_distance

   subroutine local_coulomb(frag, group_z, group_sym, group_xyz, group_nao, near, &
                            opts, j_near, error)
      !! The exact Coulomb operator of the near fragments, on the group's basis
      !!
      !! Built over a molecule holding the group and its near neighbours only,
      !! and only from quartets with `mn` on the group and `ls` inside one
      !! neighbour, so what comes back is `sum_{K near} sum_{ls in K} D^K_ls
      !! (mn|ls)` and nothing else. No subtraction, and no dependence on the
      !! system beyond the neighbourhood.
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: group_z(:)
      character(len=2), intent(in) :: group_sym(:)
      real(dp), intent(in) :: group_xyz(:, :)
      integer, intent(in) :: group_nao
      integer, intent(in) :: near(:)
      type(fmo_options_t), intent(in) :: opts
      real(dp), allocatable, intent(out) :: j_near(:, :)
      type(error_t), intent(inout) :: error

      type(czt_molecule_t) :: local
      integer, allocatable :: z(:), ket_first(:)
      character(len=2), allocatable :: sym(:)
      real(dp), allocatable :: xyz(:, :), d(:, :)
      integer :: k, at, nao_k, expect

      allocate (j_near(group_nao, group_nao), source=0.0_dp)
      if (size(near) == 0) return

      z = group_z
      sym = group_sym
      xyz = group_xyz
      expect = group_nao
      do k = 1, size(near)
         z = [z, frag(near(k))%z]
         sym = [sym, frag(near(k))%sym]
         xyz = reshape([xyz, frag(near(k))%xyz], [3, size(z)])
         expect = expect + frag(near(k))%nao
      end do

      call build_czt_molecule(z, sym, xyz, trim(opts%basis), local, error)
      if (error%has_error()) return
      if (local%nao /= expect) then
         call error%set(ERROR_VALIDATION, "fmo: the local supersystem has "// &
                        to_char(local%nao)//" basis functions where its parts have "// &
                        to_char(expect)//"; the atom ordering is not what the block "// &
                        "layout assumes")
         return
      end if

      ! Only the neighbours carry density, each on its own diagonal block, and
      ! only those blocks are contracted: the group's own density never enters
      ! and needs no removing.
      allocate (d(local%nao, local%nao), source=0.0_dp)
      allocate (ket_first(size(near) + 1))
      at = group_nao
      do k = 1, size(near)
         nao_k = frag(near(k))%nao
         ket_first(k) = at
         d(at + 1:at + nao_k, at + 1:at + nao_k) = frag(near(k))%density
         at = at + nao_k
      end do
      ket_first(size(near) + 1) = at

      call coulomb_from_blocks(local, group_nao, ket_first, d, j_near, error)
   end subroutine local_coulomb

   subroutine solve_fragment(frag, n_frag, which, z, coords, q_all, opts, afo, &
                             stage, error, bare, comm, start_density)
      !! One monomer: build it, field it, solve it, read its charges, drop it
      !!
      !! The whole of a fragment's work for one outer pass, and the unit a rank
      !! is handed. Its molecule exists only inside this call, so the caller
      !! holds nothing heavy and two ranks share nothing but the geometry.
      type(fragment_t), intent(inout) :: frag(:)
      integer, intent(in) :: n_frag, which
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)
      real(dp), allocatable, intent(in) :: q_all(:)
      type(fmo_options_t), intent(in) :: opts
      type(afo_context_t), intent(in) :: afo
      character(len=*), intent(in) :: stage   !! Which pass, for the error if it fails
      type(error_t), intent(inout) :: error
      logical, intent(in), optional :: bare
         !! Solve it in vacuum. True only for the very first pass, where no
         !! fragment has a density yet and so there is no field to solve
         !! against.
      type(comm_t), intent(in), optional :: comm
         !! Only for how the SCF table is printed
      real(dp), intent(in), optional :: start_density(:, :)
         !! Start the SCF here (`SCF_GUESS_PROJ`) instead of the deck's guess;
         !! see [[add_monomer_correlation]].

      type(czt_molecule_t) :: mol
      type(group_t) :: group
      type(fock_projector_t) :: proj
      real(dp), allocatable :: bounds(:, :), u(:, :), q(:), own_q(:)
      logical, allocatable :: inside(:), shared(:)
      logical :: isolated, held

      isolated = .false.
      if (present(bare)) isolated = bare

      ! A monomer is a group of one, through the same assembly as an n-mer so
      ! that its boundaries are decided the same way.
      call assemble_group(frag, [which], afo, z, coords, group, error)
      if (error%has_error()) return

      call open_fragment(group%z, group%sym, group%xyz, opts, mol, bounds, error, &
                         ghost=group%ghost, nuc_charge=group%nuc_charge)
      if (error%has_error()) return

      call group_projector(group, mol, afo, proj, held, error)
      if (error%has_error()) return

      if (.not. isolated) then
         allocate (inside(size(z)), source=.false.)
         inside(frag(which)%atoms) = .true.
         if (afo%active .and. opts%esp == "exact") then
            call cut_embedding(mol, group, [which], frag(which)%near, frag, n_frag, afo, &
                               z, coords, opts, u, error)
         else
            call group_own_charge(frag, [which], afo, size(z), shared, own_q)
            call embedding_operator(mol, frag(which)%z, frag(which)%sym, frag(which)%xyz, &
                                    frag(which)%near, frag, n_frag, inside, shared, own_q, &
                                    z, coords, q_all, opts, u, error)
         end if
         if (error%has_error()) return
      end if

      call inner_scf(frag(which), mol, opts, error, term_name([which]), stage, u, proj, &
                     held, comm, start_density)
      if (error%has_error()) return

      ! The density stays the size the SCF produced it, ghost block and all.
      ! It used to be cut back to the owned corner, which was sound only while
      ! a ghost implied `esp = "none"` and nothing read a monomer density: with
      ! a field, the ghost block holds the bond pair, and both the charges below
      ! and the reference the response term is measured against need it.
      if (opts%esp /= "none") then
         call fragment_charges(mol, frag(which)%density, opts%far_field, q, error)
         if (error%has_error()) return
         frag(which)%charges = q
      end if
   end subroutine solve_fragment

   subroutine calculate_monomers(frag, n_frag, z, coords, opts, afo, res, error, comm)
      !! The outer SCF: every monomer in the field of all the others, iterated
      !!
      !! One pass solves every fragment against the field the previous pass
      !! left. Converged when the monomer energies stop moving, which is when
      !! the densities and the field they make agree.
      !!
      !! Every fragment within a pass is independent -- they all read the
      !! previous pass's densities, none reads this pass's -- so a pass is a bag
      !! of tasks with a barrier after it.
      !!
      !! **Correlation is added once, after this has converged.** Every pass
      !! below solves with `opts_hf`, `opts` with `method%run_mp2` forced off:
      !! computing MP2 on each outer pass would be wasted work and would
      !! perturb `res%outer_change`, the convergence test on the sum of
      !! monomer energies. [[add_monomer_correlation]] then runs the one
      !! correlated pass, under the field this converged to. When
      !! `.not. opts%method%run_mp2`, `opts_hf` is a copy of `opts` with
      !! nothing changed, so this is exactly the Hartree-Fock and Kohn-Sham
      !! path it always was.
      type(fragment_t), intent(inout) :: frag(:)
      integer, intent(in) :: n_frag
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)
      type(fmo_options_t), intent(in) :: opts
      type(afo_context_t), intent(in) :: afo
      type(fmo_result_t), intent(inout) :: res
      type(error_t), intent(inout) :: error
      type(comm_t), intent(in), optional :: comm

      type(fmo_options_t) :: opts_hf
      real(dp), allocatable :: q_all(:)
      real(dp) :: e_sum, e_prev
      integer, allocatable :: owner(:)
      type(fragment_t), allocatable :: prev(:)
      integer :: i, outer, me
      logical :: show_conv

      opts_hf = opts
      opts_hf%method%run_mp2 = .false.

      call monomer_owners(frag, n_frag, comm, owner)
      me = 0
      if (spread_over(comm)) me = comm%rank()

      ! Isolated fragments, to start the field from something.
      call all_charges(frag, n_frag, size(z), opts, q_all, error)
      if (error%has_error()) return
      do i = 1, n_frag
         if (owner(i) /= me) cycle
         call solve_fragment(frag, n_frag, i, z, coords, q_all, opts_hf, afo, &
                             "in vacuo, before the first pass", error, bare=.true., &
                             comm=comm)
         if (error%has_error()) return
      end do
      call exchange_monomers(frag, n_frag, owner, comm)

      if (opts%esp == "none") then
         res%converged = .true.
         res%outer_iterations = 1
         if (opts%method%run_mp2) then
            call add_monomer_correlation(frag, n_frag, z, coords, opts, afo, owner, me, &
                                         .true., error, comm)
         end if
         return
      end if

      e_prev = sum(frag(:)%energy)
      show_conv = show_outer(comm)
      call convergence_header(show_conv, "FMO monomer SCF", &
                              "    iter            monomer sum        change", 45)
      do outer = 1, opts%max_outer
         call all_charges(frag, n_frag, size(z), opts, q_all, error)
         if (error%has_error()) return

         ! Independent within a pass, so who computes which is free. The
         ! exchange after is the barrier.
         !
         ! Each fragment is solved against `prev`, the pass as it began, and
         ! its result swapped into `frag`. Solving in `frag` itself let a
         ! fragment read the densities its rank had already updated this
         ! pass, so the passes depended on the rank count and the order: 2lty's
         ! first pass came out 0.44 Hartree apart on one rank and on four.
         prev = frag
         do i = 1, n_frag
            if (owner(i) /= me) cycle
            call solve_fragment(prev, n_frag, i, z, coords, q_all, opts_hf, afo, &
                                "in SCC pass "//to_char(outer), error, comm=comm)
            if (error%has_error()) return
            call swap_solution(prev(i), frag(i))
         end do
         call exchange_monomers(frag, n_frag, owner, comm)

         e_sum = sum(frag(:)%energy)
         res%outer_iterations = outer
         res%outer_change = abs(e_sum - e_prev)
         call fmo_outer_row(show_conv, outer, e_sum, res%outer_change)
         if (res%outer_change < opts%outer_tol) then
            res%converged = .true.
            call convergence_footer(show_conv, .true., outer, "outer iterations", 45)
            if (opts%method%run_mp2) then
               call add_monomer_correlation(frag, n_frag, z, coords, opts, afo, owner, me, &
                                            .false., error, comm)
            end if
            return
         end if
         e_prev = e_sum
      end do

      call convergence_footer(show_conv, .false., opts%max_outer, "outer iterations", 45)
      call error%set(ERROR_VALIDATION, "fmo: the outer SCF did not settle in "// &
                     to_char(opts%max_outer)//" passes; the monomer sum was still "// &
                     "moving by "//to_char(res%outer_change)//" Hartree")
   end subroutine calculate_monomers

   subroutine add_monomer_correlation(frag, n_frag, z, coords, opts, afo, owner, me, &
                                      isolated, error, comm)
      !! One more monomer pass with correlation, once the outer SCF has settled
      !!
      !! The field (or its absence, under `esp = "none"`) is fixed at its
      !! converged value, and every monomer starts from its own converged
      !! density (`SCF_GUESS_PROJ`), so this typically finishes in a few
      !! iterations. `energy_total`, `energy`, `density` and `charges` become
      !! the monomer's final values, exchanged across ranks exactly as the
      !! outer loop's own passes are.
      type(fragment_t), intent(inout) :: frag(:)
      integer, intent(in) :: n_frag
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)
      type(fmo_options_t), intent(in) :: opts
      type(afo_context_t), intent(in) :: afo
      integer, intent(in) :: owner(:)
      integer, intent(in) :: me
      logical, intent(in) :: isolated   !! `esp = "none"`: no field to converge against
      type(error_t), intent(inout) :: error
      type(comm_t), intent(in), optional :: comm

      real(dp), allocatable :: q_all(:), start(:, :)
      integer :: i

      call all_charges(frag, n_frag, size(z), opts, q_all, error)
      if (error%has_error()) return
      do i = 1, n_frag
         if (owner(i) /= me) cycle
         start = frag(i)%density
         call solve_fragment(frag, n_frag, i, z, coords, q_all, opts, afo, &
                             "with correlation, after the outer SCF", error, &
                             bare=isolated, comm=comm, start_density=start)
         if (error%has_error()) return
      end do
      call exchange_monomers(frag, n_frag, owner, comm)
   end subroutine add_monomer_correlation

   subroutine swap_solution(a, b)
      !! Exchange what a fragment's SCF produced between two copies of it
      !!
      !! The density, the charges, both energies, the correlation and the
      !! dispersion -- the
      !! fields `solve_fragment` writes and `exchange_monomers` shares.
      type(fragment_t), intent(inout) :: a, b

      real(dp), allocatable :: tmp(:, :), tmp_q(:)
      real(dp) :: e

      call move_alloc(a%density, tmp)
      call move_alloc(b%density, a%density)
      call move_alloc(tmp, b%density)
      call move_alloc(a%charges, tmp_q)
      call move_alloc(b%charges, a%charges)
      call move_alloc(tmp_q, b%charges)
      e = a%energy
      a%energy = b%energy
      b%energy = e
      e = a%energy_total
      a%energy_total = b%energy_total
      b%energy_total = e
      e = a%correlation
      a%correlation = b%correlation
      b%correlation = e
      e = a%dispersion
      a%dispersion = b%dispersion
      b%dispersion = e
   end subroutine swap_solution

   subroutine calculate_polymers(frag, n_frag, z, coords, opts, afo, res, error, comm)
      !! Every n-mer from pairs up to the truncation level
      !!
      !! Independent of each other once the monomers have settled, so one bag of
      !! tasks with no barrier inside it -- and the expensive part, the count
      !! being C(N,n) rather than N.
      !!
      !! **The correction each n-mer contributes** is its internal energy less
      !! everything its own subsets already accounted for:
      !!
      !!     dE_S = E'_S - sum over proper non-empty subsets T of S of dE_T
      !!
      !! which unrolls to `E'_IJ - E'_I - E'_J` for a pair and to the usual
      !! three-body expression for a trimer. Summing dE over every subset up to
      !! the level *is* the truncated expansion, so the total is one sum and not
      !! a per-level formula, and when the level reaches the fragment count the
      !! corrections telescope to the supermolecular energy exactly.
      !!
      !! An n-mer's response term is part of that n-mer's correction and sits
      !! inside the recursion; `response_sum` is reported separately but is not
      !! added again.
      type(fragment_t), intent(inout) :: frag(:)
      integer, intent(in) :: n_frag
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)
      type(fmo_options_t), intent(in) :: opts
      type(afo_context_t), intent(in) :: afo
      type(fmo_result_t), intent(inout) :: res
      type(error_t), intent(inout) :: error
      type(comm_t), intent(in), optional :: comm

      real(dp), allocatable :: q_all(:), totals(:)
      integer, allocatable :: terms(:, :), term_size(:)
      real(dp), allocatable :: correction(:), response(:), ees(:), eex(:), pair_corr(:)
      logical, allocatable :: separated(:)
      type(pieda_pair_terms_t) :: pd
      real(dp) :: e_internal, e_resp, e_es, e_corr, e_disp
      integer :: n_terms, t, task, level, n_nmers

      level = min(opts%level, n_frag)
      if (level < 2) return
      ! `keep_reference_terms` keeps a list closed under subsets only at level
      ! two. `run_fmo2` refuses anything else first; held here as well so
      ! that holds for any caller.
      if (opts%reference_fragment > 0 .and. level /= 2) then
         call error%set(ERROR_VALIDATION, "fmo: a reference fragment selects the "// &
                        "pairs of FMO2 and nothing else, and this run is at level "// &
                        to_char(level)//".")
         return
      end if

      call all_charges(frag, n_frag, size(z), opts, q_all, error)
      if (error%has_error()) return

      call enumerate_subsets(n_frag, level, terms, term_size, n_terms)
      ! An interaction energy needs the reference's pairs and the monomers they
      ! difference against; `run_fmo2` has held it to level two, where that
      ! list is closed under subsets. Everything below runs on the shorter list.
      if (opts%reference_fragment > 0) then
         if (is_leader(comm)) then
            call logger%info("  fmo: interaction energy of fragment "// &
                             to_char(opts%reference_fragment)//" (from one, as the pair "// &
                             "table numbers it): computing "// &
                             to_char(n_frag - 1)//" of "// &
                             to_char(count(term_size(1:n_terms) == 2))// &
                             " pairs, after every monomer")
         end if
         call keep_reference_terms(opts%reference_fragment, terms, term_size, n_terms)
      end if
      allocate (correction(n_terms), source=0.0_dp)
      allocate (response(n_terms), source=0.0_dp)
      allocate (ees(n_terms), source=0.0_dp)
      allocate (eex(n_terms), source=0.0_dp)
      allocate (pair_corr(n_terms), source=0.0_dp)

      ! Count the n-mers (size >= 2) so the progress below has a denominator;
      ! the monomers are already solved.
      n_nmers = count(term_size(1:n_terms) >= 2)
      if (is_leader(comm)) then
         call logger%info("  fmo: "//to_char(n_nmers)//" n-mers up to level "// &
                          to_char(level))
      end if

      ! Decided on every rank from the geometry alone, so every rank agrees on
      ! which pairs are separated without being told.
      call separated_pairs(frag, terms, term_size, n_terms, opts, separated, error)
      if (error%has_error()) return
      if (is_leader(comm) .and. any(separated)) then
         call logger%info("  fmo: "//to_char(count(separated))//" of "// &
                          to_char(count(term_size(1:n_terms) == 2))//" pairs are "// &
                          "separated beyond resdim and taken as electrostatics")
      end if

      ! Monomers are level one and already solved; their correction is their
      ! energy, which is what the recursion below subtracts against.
      do t = 1, n_terms
         if (term_size(t) /= 1) cycle
         if (opts%expansion == "mbe") then
            correction(t) = frag(terms(1, t))%energy_total
         else
            correction(t) = frag(terms(1, t))%energy
         end if
      end do

      task = 0
      do t = 1, n_terms
         if (term_size(t) < 2) cycle
         task = task + 1

         ! Coarse progress at info level. On the loop index, not the owned
         ! subset, so it advances smoothly; leader-guarded so it prints once.
         if (is_leader(comm)) then
            if (mod(task, max(1, n_nmers/10)) == 0 .or. task == n_nmers) then
               call logger%info("  fmo: n-mer "//to_char(task)//"/"//to_char(n_nmers))
            end if
         end if

         if (.not. mine(task, comm)) cycle

         if (separated(t)) then
            ! No pair SCF, so no response either: the correction is the two
            ! monomers' energies plus their electrostatic interaction, and the
            ! subtraction below leaves the interaction alone. With
            ! `opts%method%run_mp2` that carries each monomer's own
            ! correlation (already in `frag(*)%energy`) and adds none for the
            ! pair itself -- a separated pair gets no pair-level correlation,
            ! which is GAMESS's FMO-MP2 behaviour too.
            call es_dimer_energy(frag, terms(1, t), terms(2, t), afo, z, coords, opts, &
                                 e_es, error)
            if (error%has_error()) return
            correction(t) = frag(terms(1, t))%energy + frag(terms(2, t))%energy + e_es
            response(t) = 0.0_dp
            ! Dispersion does not vanish at `resdim`, and each monomer's
            ! already carries its own, so what a pair SCF would have added is
            ! the interaction alone.
            ! TODO(mqc): confirm against GAMESS that a separated dimer
            ! (`resdim`) gets `E_D(IJ) - E_D(I) - E_D(J)` at all; its
            ! dimer SCF, which would compute it, is never run.
            if (dispersion_requested(opts)) then
               call pieda_dispersion_term(frag, terms(1, t), terms(2, t), z, coords, opts, &
                                          opts%dispersion, e_disp, error)
               if (error%has_error()) return
               correction(t) = correction(t) + e_disp
            end if
            cycle
         end if

         call nmer_term(frag, n_frag, terms(1:term_size(t), t), z, coords, q_all, &
                        opts, afo, e_internal, e_resp, e_corr, error, comm)
         if (error%has_error()) return
         ! The response goes inside the correction, not alongside it: a larger
         ! n-mer subtracts its subsets' corrections whole, so a response left
         ! outside the recursion is never cancelled. At level two nothing
         ! contains a pair, so the two placements agree there.
         correction(t) = e_internal + e_resp
         ! TODO(mqc): for a pair joined by a detached bond, `e_resp` is not
         ! reproducible run to run: on gly3_water.xyz cut at both C-alpha--C
         ! bonds (HF/STO-3G, exact field, four threads) pair 2-3's response
         ! moves by 1.7e-8 Hartree between identical runs while `correction`
         ! agrees to 1e-11, so the split between E' and Tr(dD u) is not
         ! determined there, and the reported `response` is not either.
         response(t) = e_resp
         res%response_sum = res%response_sum + e_resp

         ! PIEDA is pair-only (design §3), and a connected pair's term
         ! carries the bond itself, so it is reported undecomposed rather
         ! than split into electrostatics and exchange.
         if (opts%pieda .and. term_size(t) == 2 .and. &
             .not. pair_is_connected(afo, terms(1, t), terms(2, t))) then
            call pieda_pair_term(frag, terms(1, t), terms(2, t), z, coords, opts, afo, &
                                 pd, error)
            if (error%has_error()) return
            ees(t) = pd%ees
            eex(t) = pd%eex
            pair_corr(t) = e_corr
         end if
      end do

      if (spread_over(comm)) then
         ! Each rank filled only its own n-mers, the rest left at zero, so a sum
         ! gathers them. Monomer entries were filled by every rank, so they are
         ! zeroed on all but one first or they would be counted size() times.
         if (comm%rank() /= 0) then
            do t = 1, n_terms
               if (term_size(t) == 1) correction(t) = 0.0_dp
            end do
         end if
         ! The per-term responses, and PIEDA's ees/eex and pair correlation,
         ! ride along after the total: each is zero everywhere but the owning
         ! rank, so a sum gathers them exactly as it gathers `correction`.
         allocate (totals(5*n_terms + 1))
         totals(1:n_terms) = correction
         totals(n_terms + 1) = res%response_sum
         totals(n_terms + 2:2*n_terms + 1) = response
         totals(2*n_terms + 2:3*n_terms + 1) = ees
         totals(3*n_terms + 2:4*n_terms + 1) = eex
         totals(4*n_terms + 2:5*n_terms + 1) = pair_corr
         call allreduce(comm, totals, size(totals), MPI_SUM)
         correction = totals(1:n_terms)
         res%response_sum = totals(n_terms + 1)
         response = totals(n_terms + 2:2*n_terms + 1)
         ees = totals(2*n_terms + 2:3*n_terms + 1)
         eex = totals(3*n_terms + 2:4*n_terms + 1)
         pair_corr = totals(4*n_terms + 2:5*n_terms + 1)
      end if

      ! Subtract what the subsets already covered. Ordered by size, so every
      ! subset of a term is final before the term is reduced.
      call subtract_subsets(terms, term_size, n_terms, correction)

      res%pair_sum = 0.0_dp
      do t = 1, n_terms
         if (term_size(t) >= 2) res%pair_sum = res%pair_sum + correction(t)
      end do

      allocate (res%level_sum(level), source=0.0_dp)
      do t = 1, n_terms
         res%level_sum(term_size(t)) = res%level_sum(term_size(t)) + correction(t)
      end do

      ! Every rank holds the reduced terms, so every rank builds the same
      ! pairs from them and nothing about a pair is ever sent. `Edi` needs
      ! only the geometry and the declared charges, which every rank holds,
      ! so it is computed here on every rank alike rather than reduced.
      ! With `opts%dispersion` it is the part of `correction` the n-mer SCFs
      ! already carried, recomputed here for the report.
      res%edi_in_energy = opts%pieda .and. (opts%method%run_mp2 .or. dispersion_requested(opts))
      call collect_pairs(frag, z, coords, afo, opts, terms, term_size, n_terms, correction, &
                         response, separated, ees, eex, pair_corr, res%pairs, error)
      if (error%has_error()) return
      call log_pair_table(res%pairs, opts, comm)
      call log_interaction_table(terms, term_size, n_terms, correction, opts, comm)
      if (opts%pieda) call log_pieda_table(res%pairs, opts, res%edi_in_energy, comm)
   end subroutine calculate_polymers

   subroutine keep_reference_terms(reference, terms, term_size, n_terms)
      !! Drop every term of two or more fragments that does not hold `reference`
      !!
      !! In place, order kept, so the list stays smallest first. Monomers are
      !! all kept. Closed under subsets only at level two, where a kept pair's
      !! subsets are two monomers; the caller holds it there.
      integer, intent(in) :: reference
      integer, intent(inout) :: terms(:, :), term_size(:)
      integer, intent(inout) :: n_terms

      integer :: t, kept

      kept = 0
      do t = 1, n_terms
         if (term_size(t) >= 2) then
            if (.not. any(terms(1:term_size(t), t) == reference)) cycle
         end if
         kept = kept + 1
         if (kept /= t) then
            terms(:, kept) = terms(:, t)
            term_size(kept) = term_size(t)
         end if
      end do
      n_terms = kept
   end subroutine keep_reference_terms

   subroutine separated_pairs(frag, terms, term_size, n_terms, opts, separated, error)
      !! Which terms are pairs beyond `resdim`, to be taken as electrostatics
      !!
      !! Only under the FMO expansion with a field, where a pair's term is an
      !! interaction energy; everywhere else, and at `resdim` zero, none are.
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: terms(:, :), term_size(:)
      integer, intent(in) :: n_terms
      type(fmo_options_t), intent(in) :: opts
      logical, allocatable, intent(out) :: separated(:)   !! (n_terms)
      type(error_t), intent(inout) :: error

      real(dp) :: r
      integer :: t

      allocate (separated(n_terms), source=.false.)
      if (opts%resdim <= 0.0_dp) return
      if (opts%expansion /= "fmo" .or. opts%esp == "none") return
      do t = 1, n_terms
         if (term_size(t) /= 2) cycle
         call fragment_separation(frag(terms(1, t)), frag(terms(2, t)), r, error)
         if (error%has_error()) return
         separated(t) = r > opts%resdim
      end do
   end subroutine separated_pairs

   subroutine fragment_separation(fa, fb, r, error)
      !! FMO's separation of two fragments: the least unitless distance over
      !! every pair of their atoms
      type(fragment_t), intent(in) :: fa, fb
      real(dp), intent(out) :: r
      type(error_t), intent(inout) :: error

      real(dp) :: this
      integer :: ia, ib

      r = huge(1.0_dp)
      do ia = 1, size(fa%atoms)
         do ib = 1, size(fb%atoms)
            call unitless_distance(fa, ia, fb, ib, this, error)
            if (error%has_error()) return
            r = min(r, this)
         end do
      end do
   end subroutine fragment_separation

   subroutine es_dimer_energy(frag, i, j, afo, z, coords, opts, e_es, error)
      !! The electrostatic interaction of two monomers, standing in for their
      !! pair SCF
      !!
      !! `E = Tr(D_I u_J) + Tr(D_J u_I) + sum D_I D_J (mn|ls) + E_nn`: each
      !! monomer's density in the other's nuclei, the two densities' exact
      !! Coulomb repulsion, and the nuclei's. Each monomer enters as its own
      !! SCF saw it -- its density over its full basis, ghosts included, and
      !! its nuclei as it presented them -- which is how the field built them.
      !!
      !! The counterpart of GAMESS's `esdim` (fmo.src), against which it was
      !! checked. Its point-charge form of the repulsion
      !! is a separate cutoff, the second element of RESPPC, that is off by
      !! default, and is not offered here.
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: i, j
      type(afo_context_t), intent(in) :: afo
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)
      type(fmo_options_t), intent(in) :: opts
      real(dp), intent(out) :: e_es                 !! Hartree
      type(error_t), intent(inout) :: error

      type(group_t) :: g(2)
      type(czt_molecule_t) :: mol
      real(dp), allocatable :: matrices(:, :, :), u(:, :), d(:, :), j_mat(:, :)
      integer :: members(2), n_ao(2)
      integer :: side, a, b, s, t

      e_es = 0.0_dp
      members = [i, j]
      do side = 1, 2
         call assemble_group(frag, [members(side)], afo, z, coords, g(side), error)
         if (error%has_error()) return
      end do

      ! Each density in the other monomer's nuclei, on its own basis.
      do side = 1, 2
         a = side
         b = 3 - side
         call build_czt_molecule(g(a)%z, g(a)%sym, g(a)%xyz, trim(opts%basis), mol, error, &
                                 ghost=g(a)%ghost, nuclear_charge=g(a)%nuc_charge)
         if (error%has_error()) return
         n_ao(a) = mol%nao
         if (size(frag(members(a))%density, 1) /= n_ao(a)) then
            call error%set(ERROR_VALIDATION, "fmo: a separated monomer's density is not "// &
                           "the size of the molecule its SCF saw")
            return
         end if
         call esp_matrices(mol, g(b)%xyz, matrices, error)
         if (error%has_error()) return
         allocate (u(n_ao(a), n_ao(a)), source=0.0_dp)
         do s = 1, size(g(b)%nuc_charge)
            u = u - real(g(b)%nuc_charge(s), dp)*matrices(:, :, s)
         end do
         e_es = e_es + sum(frag(members(a))%density*u)
         deallocate (u, matrices)
      end do

      ! The two densities' repulsion, once: J's density in the ket, I's basis
      ! in the bra, over a molecule holding both.
      call build_czt_molecule([g(1)%z, g(2)%z], [g(1)%sym, g(2)%sym], &
                              reshape([g(1)%xyz, g(2)%xyz], &
                                      [3, size(g(1)%z) + size(g(2)%z)]), &
                              trim(opts%basis), mol, error)
      if (error%has_error()) return
      if (mol%nao /= n_ao(1) + n_ao(2)) then
         call error%set(ERROR_VALIDATION, "fmo: a separated pair's basis is not its "// &
                        "monomers' end to end")
         return
      end if
      allocate (d(mol%nao, mol%nao), source=0.0_dp)
      d(n_ao(1) + 1:, n_ao(1) + 1:) = frag(j)%density
      call coulomb_from_blocks(mol, n_ao(1), [n_ao(1), mol%nao], d, j_mat, error)
      if (error%has_error()) return
      e_es = e_es + sum(frag(i)%density*j_mat)

      ! The nuclei, as each monomer presented them.
      do s = 1, size(g(1)%nuc_charge)
         if (g(1)%nuc_charge(s) == 0) cycle
         do t = 1, size(g(2)%nuc_charge)
            if (g(2)%nuc_charge(t) == 0) cycle
            e_es = e_es + real(g(1)%nuc_charge(s)*g(2)%nuc_charge(t), dp)/ &
                   norm2(g(1)%xyz(:, s) - g(2)%xyz(:, t))
         end do
      end do
   end subroutine es_dimer_energy

   pure function pair_is_connected(afo, fi, fj) result(joined)
      !! Whether a detached bond joins fragments `fi` and `fj` directly
      type(afo_context_t), intent(in) :: afo
      integer, intent(in) :: fi, fj
      logical :: joined

      integer :: c

      joined = .false.
      if (.not. afo%active) return
      do c = 1, afo%n_cuts
         if ((afo%cuts(c)%frag_a == fi .and. afo%cuts(c)%frag_b == fj) .or. &
             (afo%cuts(c)%frag_a == fj .and. afo%cuts(c)%frag_b == fi)) then
            joined = .true.
            return
         end if
      end do
   end function pair_is_connected

   pure function pair_is_doubly_cut_neighbor(afo, z, coords, fi, fj) result(flagged)
      !! Whether `fi` and `fj` are the two fragments either side of a third
      !! one cut at two bonded atoms -- `warn_adjacent_cuts`' condition,
      !! evaluated for one candidate pair instead of logged for every one
      use mqc_atomic_radii, only: covalent_radius_emsley
      type(afo_context_t), intent(in) :: afo
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)
      integer, intent(in) :: fi, fj
      logical :: flagged

      integer :: i, j, a, b
      real(dp) :: reach

      flagged = .false.
      if (.not. afo%active) return
      do i = 1, afo%n_cuts
         do j = i + 1, afo%n_cuts
            a = afo%cuts(i)%atom_a
            b = afo%cuts(j)%atom_a
            if (a == b .or. afo%cuts(i)%frag_a /= afo%cuts(j)%frag_a) cycle
            if (afo%cuts(i)%frag_b == afo%cuts(j)%frag_b) cycle
            if (.not. ((afo%cuts(i)%frag_b == fi .and. afo%cuts(j)%frag_b == fj) .or. &
                       (afo%cuts(i)%frag_b == fj .and. afo%cuts(j)%frag_b == fi))) cycle
            reach = 1.2_dp*(covalent_radius_emsley(z(a)) + covalent_radius_emsley(z(b)))
            if (to_angstrom(norm2(coords(:, a) - coords(:, b))) >= reach) cycle
            flagged = .true.
            return
         end do
      end do
   end function pair_is_doubly_cut_neighbor

   subroutine pieda_pair_term(frag, i, j, z, coords, opts, afo, terms, error)
      !! Ees and Eex for one near, unconnected pair -- GAMESS's `IPIEDA=1`
      !!
      !! Read-only: nothing `nmer_term` produced is touched. `terms%ect_mix` is
      !! left for `combine_pieda_terms`, once the pair's `dE_IJ` is final.
      !!
      !! The reference's own energies enter `Eex`: for Kohn-Sham `E'^HL` is the
      !! functional's, from an exchange-correlation quadrature over the pair's
      !! grid, and for an MP2-family method the monomers' `E'` are the
      !! Hartree-Fock ones, `energy - correlation`. Empirical dispersion is in
      !! neither, so it is taken out of the monomers' as well.
      !!
      !! **Next to a cut**, one or both monomers may carry a ghost block, so
      !! the group's basis is not the two monomers' bases end to end; each
      !! monomer's occupied orbitals are scattered into it atom by atom, the
      !! same map `scatter_members` places a density with, and for the same
      !! reason added rather than assigned: a detached atom's functions
      !! belong to two fragments at once.
      !!
      !! `pieda_hl = "gamess"` uses the union as it is; `"projected"` first
      !! removes its frozen-virtual components.
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: i, j
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)
      type(fmo_options_t), intent(in) :: opts
      type(afo_context_t), intent(in) :: afo
      type(pieda_pair_terms_t), intent(out) :: terms
      type(error_t), intent(inout) :: error

      type(group_t) :: group
      type(czt_molecule_t) :: mol
      type(fock_projector_t) :: proj
      type(xc_context_t) :: xc
      real(dp), allocatable :: bounds(:, :)
      real(dp), allocatable :: c_i(:, :), c_j(:, :), c_union(:, :), s(:, :), d_hl(:, :)
      integer, allocatable :: ao_off(:), ao_count(:), slot_of(:)
      integer :: members(2)
      integer :: n_occ_i, n_occ_j, p
      logical :: held
      real(dp) :: e_hl, e_es

      members = [i, j]

      call assemble_group(frag, members, afo, z, coords, group, error)
      if (error%has_error()) return

      call open_fragment(group%z, group%sym, group%xyz, opts, mol, bounds, error, &
                         ghost=group%ghost, nuc_charge=group%nuc_charge)
      if (error%has_error()) return

      call group_projector(group, mol, afo, proj, held, error)
      if (error%has_error()) return

      call cholesky_occupied_orbitals(frag(i)%density, frag(i)%nelec/2, &
                                      "fragment "//to_char(i), c_i, error)
      if (error%has_error()) return
      call cholesky_occupied_orbitals(frag(j)%density, frag(j)%nelec/2, &
                                      "fragment "//to_char(j), c_j, error)
      if (error%has_error()) return

      n_occ_i = size(c_i, 2)
      n_occ_j = size(c_j, 2)

      allocate (ao_off(mol%natm), ao_count(mol%natm))
      call atom_ao_blocks(mol, ao_off, ao_count)
      allocate (slot_of(size(z)), source=0)
      do p = 1, size(group%atom_of)
         slot_of(group%atom_of(p)) = p
      end do

      allocate (c_union(mol%nao, n_occ_i + n_occ_j), source=0.0_dp)
      call scatter_orbital_block(frag(i), slot_of, ao_off, ao_count, c_i, &
                                 c_union(:, 1:n_occ_i), error)
      if (error%has_error()) return
      call scatter_orbital_block(frag(j), slot_of, ao_off, ao_count, c_j, &
                                 c_union(:, n_occ_i + 1:), error)
      if (error%has_error()) return

      call mol%overlap(s)
      if (held .and. trim(opts%pieda_hl) == "projected") then
         call project_out_frozen_virtuals(proj, s, c_union, error)
         if (error%has_error()) return
      end if

      call hl_density_from_orbitals(c_union, s, d_hl, error)
      if (error%has_error()) return
      if (len_trim(opts%method%functional) > 0) then
         call fragment_xc_context(opts%method, mol, xc, error)
         if (error%has_error()) return
         call hl_prime_energy(mol, bounds, d_hl, e_hl, error, xc=xc)
         call xc%destroy()
      else
         call hl_prime_energy(mol, bounds, d_hl, e_hl, error)
      end if
      if (error%has_error()) return

      call es_dimer_energy(frag, i, j, afo, z, coords, opts, e_es, error)
      if (error%has_error()) return

      terms%ees = e_es
      ! `E'^HL` is the functional alone, so the monomers' dispersion, which
      ! is in their `energy`, is taken back out with their correlation.
      terms%eex = e_hl - (frag(i)%energy - frag(i)%correlation - frag(i)%dispersion) &
                  - (frag(j)%energy - frag(j)%correlation - frag(j)%dispersion) - e_es
   end subroutine pieda_pair_term

   subroutine scatter_orbital_block(frag, slot_of, ao_off, ao_count, c_local, c_group, error)
      !! One fragment's occupied orbitals placed into the group's basis,
      !! atom block by atom block -- `scatter_members`'s map, for one factor
      !! of a density rather than the density itself
      !!
      !! Rows scatter; columns (the occupied index) do not, so this is the
      !! same placement with no inner loop over a second atom. Blocks are
      !! added, not assigned: a detached atom's functions belong to two
      !! fragments at once, and the group's row for it must hold both.
      type(fragment_t), intent(in) :: frag
      integer, intent(in) :: slot_of(:)    !! System atom -> group slot, 0 if outside
      integer, intent(in) :: ao_off(:)     !! First AO of each group atom, 0-based
      integer, intent(in) :: ao_count(:)   !! How many each of them has
      real(dp), intent(in) :: c_local(:, :)     !! This fragment's own basis, x n_occ
      real(dp), intent(inout) :: c_group(:, :)  !! The group's basis, x n_occ
      type(error_t), intent(inout) :: error

      integer :: p, gp, np

      do p = 1, size(frag%mol_atom)
         gp = slot_of(frag%mol_atom(p))
         np = frag%ao_count(p)
         if (gp == 0) then
            call error%set(ERROR_VALIDATION, "pieda: a fragment was solved over an atom "// &
                           "the pair holding it does not have, so its orbitals have "// &
                           "nowhere to go")
            return
         end if
         if (ao_count(gp) /= np) then
            call error%set(ERROR_VALIDATION, "pieda: one atom has "//to_char(np)// &
                           " basis functions in a fragment and "//to_char(ao_count(gp))// &
                           " in the pair containing it")
            return
         end if
         c_group(ao_off(gp) + 1:ao_off(gp) + np, :) = &
            c_group(ao_off(gp) + 1:ao_off(gp) + np, :) + &
            c_local(frag%ao_off(p) + 1:frag%ao_off(p) + np, :)
      end do
   end subroutine scatter_orbital_block

   subroutine project_out_frozen_virtuals(proj, s, c, error)
      !! `pieda_hl = "projected"`: `C <- C - V (V^T S C)`, `V` the group's
      !! frozen virtuals
      !!
      !! `V` is `proj%basis`'s frozen-virtual block, S-orthonormal by
      !! construction (`build_frozen_basis`), so `V V^T S` projects onto its
      !! span. A residual `V^T S C` above 1e-8 afterwards is an error.
      type(fock_projector_t), intent(in) :: proj
      real(dp), intent(in) :: s(:, :)
      real(dp), intent(inout) :: c(:, :)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: sv(:, :), vsc(:, :), residual(:, :)
      real(dp) :: worst
      integer :: nfo, nfr, nv

      nfo = proj%n_frozen_occ
      nfr = proj%n_frozen
      nv = nfr - nfo
      if (nv <= 0) return

      sv = proj%sc(:, nfo + 1:nfr)
      allocate (vsc(nv, size(c, 2)))
      vsc = matmul(transpose(sv), c)
      c = c - matmul(proj%basis(:, nfo + 1:nfr), vsc)

      allocate (residual(nv, size(c, 2)))
      residual = matmul(transpose(sv), c)
      worst = maxval(abs(residual))
      if (worst > 1.0e-8_dp) then
         call error%set(ERROR_VALIDATION, "pieda: projecting the frozen virtuals out "// &
                        "of the union orbitals left a residual occupation of "// &
                        to_char(worst)//" -- V is not S-orthonormal, or the "// &
                        "projection above is wrong")
      end if
   end subroutine project_out_frozen_virtuals

   subroutine collect_pairs(frag, z, coords, afo, opts, terms, term_size, n_terms, correction, &
                            response, separated, ees, eex, pair_corr, pairs, error)
      !! The two-member terms, with the distance and connectivity a reader needs
      !!
      !! `correction` must already have had its subsets subtracted, so it is
      !! `dE_IJ` for every pair -- what `ees`/`eex`, filled during the n-mer
      !! phase for a decomposed pair, are closed against here. Under an
      !! MP2-family method `Edi = Ec(IJ) - Ec(I) - Ec(J)` is closed against it
      !! too.
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: z(:)
      real(dp), intent(in) :: coords(:, :)         !! (3, n_atoms), Bohr
      type(afo_context_t), intent(in) :: afo
      type(fmo_options_t), intent(in) :: opts
      integer, intent(in) :: terms(:, :), term_size(:)
      integer, intent(in) :: n_terms
      real(dp), intent(in) :: correction(:), response(:)
      logical, intent(in) :: separated(:)   !! From [[separated_pairs]]
      real(dp), intent(in) :: ees(:), eex(:)
         !! Filled during the n-mer phase for every decomposed pair, zero
         !! elsewhere; meaningless unless `opts%pieda` is true.
      real(dp), intent(in) :: pair_corr(:)
         !! Each pair's own correlation `Ec(IJ)`, filled beside `ees`/`eex`;
         !! read only when `opts%method%run_mp2` is true.
      type(fmo_pair_t), allocatable, intent(out) :: pairs(:)
      type(error_t), intent(inout) :: error

      type(pieda_pair_terms_t) :: pieda_terms
      integer :: t, k, a, b, fi, fj
      real(dp) :: r2, e_disp

      allocate (pairs(count(term_size(1:n_terms) == 2)))
      k = 0
      do t = 1, n_terms
         if (term_size(t) /= 2) cycle
         k = k + 1
         fi = terms(1, t)
         fj = terms(2, t)
         pairs(k)%i = min(fi, fj)
         pairs(k)%j = max(fi, fj)
         pairs(k)%energy = correction(t)
         pairs(k)%response = response(t)
         pairs(k)%separated = separated(t)
         pairs(k)%connected = pair_is_connected(afo, fi, fj)
         pairs(k)%doubly_cut_neighbor = pair_is_doubly_cut_neighbor(afo, z, coords, fi, fj)

         r2 = huge(1.0_dp)
         do a = 1, size(frag(fi)%atoms)
            do b = 1, size(frag(fj)%atoms)
               r2 = min(r2, sum((coords(:, frag(fi)%atoms(a)) &
                                 - coords(:, frag(fj)%atoms(b)))**2))
            end do
         end do
         pairs(k)%distance = to_angstrom(sqrt(r2))

         if (opts%pieda .and. .not. pairs(k)%connected) then
            ! A separated pair's term is its electrostatics and nothing else;
            ! taken whole, so Eex and Ect+mix are zero exactly rather than
            ! the round-off of subtracting the monomers back out.
            ! A separated pair has no pair-level correlation to split off either:
            ! its two monomers' own cancel out of `correction`.
            if (separated(t) .and. dispersion_requested(opts)) then
               ! The separated pair's term carries its dispersion increment
               ! (`calculate_polymers`), so electrostatics is what is left.
               call pieda_dispersion_term(frag, fi, fj, z, coords, opts, opts%dispersion, &
                                          e_disp, error)
               if (error%has_error()) return
               call combine_pieda_terms(correction(t), correction(t) - e_disp, 0.0_dp, &
                                        pieda_terms, edi=e_disp)
            else if (separated(t)) then
               call combine_pieda_terms(correction(t), correction(t), 0.0_dp, pieda_terms)
            else if (dispersion_requested(opts)) then
               ! Inside `correction` already, from the n-mer's own dispersion.
               call pieda_dispersion_term(frag, fi, fj, z, coords, opts, opts%dispersion, &
                                          e_disp, error)
               if (error%has_error()) return
               call combine_pieda_terms(correction(t), ees(t), eex(t), pieda_terms, edi=e_disp)
            else if (opts%method%run_mp2) then
               call combine_pieda_terms(correction(t), ees(t), eex(t), pieda_terms, &
                                        edi=pair_corr(t) - frag(fi)%correlation &
                                        - frag(fj)%correlation)
            else
               call combine_pieda_terms(correction(t), ees(t), eex(t), pieda_terms)
            end if
            pairs(k)%pieda = pieda_terms%decomposed
            pairs(k)%ees = pieda_terms%ees
            pairs(k)%eex = pieda_terms%eex
            pairs(k)%ect_mix = pieda_terms%ect_mix
            pairs(k)%edi = pieda_terms%edi

            ! A separated pair too: dispersion does not vanish at `resdim`.
            if (trim(opts%pieda_dispersion) /= "none") then
               call pieda_dispersion_term(frag, fi, fj, z, coords, opts, &
                                          opts%pieda_dispersion, pairs(k)%edi, error)
               if (error%has_error()) return
            end if
         end if
      end do
   end subroutine collect_pairs

   pure function dispersion_requested(opts) result(requested)
      !! Whether `opts%dispersion` names a correction to add per fragment
      type(fmo_options_t), intent(in) :: opts
      logical :: requested

      requested = trim(opts%dispersion) /= "none"
   end function dispersion_requested

   subroutine pieda_dispersion_term(frag, i, j, z, coords, opts, kind, edi, error)
      !! `Edi = E_D(I union J) - E_D(I) - E_D(J)` at the damping parameters of
      !! `opts%method%functional`, `"hf"` when it is empty, in Hartree
      !!
      !! `kind` is the correction, `"d3bj"` or `"d4"`: `opts%pieda_dispersion`
      !! for PIEDA's own `Edi`, `opts%dispersion` for the increment a
      !! separated pair's term is missing and the one PIEDA reports for a pair
      !! whose SCF already carried it.
      !!
      !! Evaluated on the fragments' real atoms (`frag(*)%atoms`: no ghost, no
      !! cap, element numbers unsplit, taken from the system's `z`), each atom
      !! once. The charge given to
      !! the library is each fragment's declared net charge, `frag(*)%charge`,
      !! and their sum for the union. Needs no SCF result.
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: i, j
      integer, intent(in) :: z(:)             !! (n_atoms), the system's atomic numbers
      real(dp), intent(in) :: coords(:, :)   !! (3, n_atoms), Bohr
      type(fmo_options_t), intent(in) :: opts
      character(len=*), intent(in) :: kind
      real(dp), intent(out) :: edi
      type(error_t), intent(inout) :: error

      integer, allocatable :: z_ij(:)
      real(dp), allocatable :: xyz_ij(:, :)
      real(dp) :: e_i, e_j, e_ij, q_i, q_j
      type(error_t) :: derr
      character(len=:), allocatable :: functional
      integer :: ni, nj

      edi = 0.0_dp
      functional = "hf"
      if (len_trim(opts%method%functional) > 0) functional = trim(opts%method%functional)
      ! A fragment holding one end of a detached bond is still given its
      ! declared charge, not that plus the electron the bond moves: under the
      ! split nucleus its own atoms' populations sum to the declared charge
      ! (`fmo_result_t%fragment_charge`), and D4's charge is a statement about
      ! those atoms.
      q_i = real(frag(i)%charge, dp)
      q_j = real(frag(j)%charge, dp)

      call dispersion_apply(kind, functional, q_i, z(frag(i)%atoms), &
                            coords(:, frag(i)%atoms), e_i, error=derr)
      if (derr%has_error()) then
         call error%set(ERROR_VALIDATION, "fmo: dispersion on fragment "// &
                        to_char(i)//": "//derr%get_message())
         return
      end if
      call dispersion_apply(kind, functional, q_j, z(frag(j)%atoms), &
                            coords(:, frag(j)%atoms), e_j, error=derr)
      if (derr%has_error()) then
         call error%set(ERROR_VALIDATION, "fmo: dispersion on fragment "// &
                        to_char(j)//": "//derr%get_message())
         return
      end if

      ni = size(frag(i)%atoms)
      nj = size(frag(j)%atoms)
      allocate (z_ij(ni + nj))
      z_ij(1:ni) = z(frag(i)%atoms)
      z_ij(ni + 1:) = z(frag(j)%atoms)
      allocate (xyz_ij(3, ni + nj))
      xyz_ij(:, 1:ni) = coords(:, frag(i)%atoms)
      xyz_ij(:, ni + 1:) = coords(:, frag(j)%atoms)
      call dispersion_apply(kind, functional, q_i + q_j, z_ij, xyz_ij, e_ij, &
                            error=derr)
      if (derr%has_error()) then
         call error%set(ERROR_VALIDATION, "fmo: dispersion on pair "// &
                        to_char(i)//"-"//to_char(j)//": "//derr%get_message())
         return
      end if

      edi = e_ij - e_i - e_j
   end subroutine pieda_dispersion_term

   subroutine log_pair_table(pairs, opts, comm)
      !! The pairs at info level, strongest first, connected pairs apart
      !!
      !! Sorted by magnitude, so a protein's map is read from the top. A pair
      !! joined by a detached bond is listed after the rest under its own
      !! heading and never under "interaction energies": its term carries the
      !! bond itself.
      type(fmo_pair_t), intent(in) :: pairs(:)
      type(fmo_options_t), intent(in) :: opts
      type(comm_t), intent(in), optional :: comm

      integer, allocatable :: order(:)
      character(len=160) :: line
      integer :: k, p

      if (.not. is_leader(comm)) return
      if (size(pairs) == 0) return

      ! Under the FMO expansion a pair's term is its interaction energy; under
      ! the embedded MBE one it is a correction, and with no field the two
      ! expansions are the same.
      if (opts%expansion == "fmo" .or. opts%esp == "none") then
         call logger%info("  fmo: pair interaction energies, strongest first")
      else
         call logger%info("  fmo: pair terms of the embedded expansion, strongest "// &
                          "first -- corrections, not interaction energies")
      end if
      call logger%info("  fmo:     pair  R/Angstrom          dE/Hartree   "// &
                       "dE/kcal/mol    Tr(dD u)/Hartree")

      order = pairs_by_strength(pairs, .false.)
      do k = 1, size(order)
         p = order(k)
         write (line, "(a,i5,'-',i0,t17,f10.3,es20.10,f14.4,es20.10)") "  fmo: ", &
            pairs(p)%i, pairs(p)%j, pairs(p)%distance, pairs(p)%energy, &
            pairs(p)%energy*HARTREE_TO_KCALMOL, pairs(p)%response
         ! GAMESS's `D=S`: no pair SCF, the term is electrostatics alone.
         if (pairs(p)%separated) line = trim(line)//"  ES"
         call logger%info(trim(line))
      end do
      if (any(pairs%separated)) then
         call logger%info("  fmo: ES marks a separated pair, taken as the electrostatic "// &
                          "interaction of its monomers")
      end if

      order = pairs_by_strength(pairs, .true.)
      if (size(order) == 0) return
      call logger%info("  fmo: joined by a detached bond -- each term carries the "// &
                       "bond and is not an interaction energy")
      do k = 1, size(order)
         p = order(k)
         write (line, "(a,i5,'-',i0,t17,f10.3,es20.10,t61,es20.10)") "  fmo: ", &
            pairs(p)%i, pairs(p)%j, pairs(p)%distance, pairs(p)%energy, &
            pairs(p)%response
         call logger%info(trim(line))
      end do
   end subroutine log_pair_table

   subroutine log_pieda_table(pairs, opts, edi_in_energy, comm)
      !! Ees, Eex and Ect+mix at info level, in the same order as the pair table
      !!
      !! kcal/mol, as the interaction-energy table already reports; a pair not
      !! marked `pieda` is skipped rather than printed with zeros that would
      !! read as a real result. Named `ect_mix` throughout: the residual holds
      !! the response term and orbital mixing along with any charge transfer,
      !! and is never called plain "charge transfer".
      !!
      !! With `opts%pieda_dispersion` on, or `edi_in_energy`, two more columns,
      !! `Edi` and `Total`, and a line summing `Edi` over the pairs shown.
      !! `Total` is `energy + edi` for the empirical `Edi`, which is in no
      !! energy, and `energy` for a correlation `Edi`, which is already in it.
      type(fmo_pair_t), intent(in) :: pairs(:)
      type(fmo_options_t), intent(in) :: opts
      logical, intent(in) :: edi_in_energy   !! `fmo_result_t%edi_in_energy`
      type(comm_t), intent(in), optional :: comm

      character(len=160) :: line
      character(len=:), allocatable :: label, reference
      integer, allocatable :: order(:)
      real(dp) :: edi_sum, total
      integer :: k, p
      logical :: has_edi

      if (.not. is_leader(comm)) return
      if (.not. any(pairs%pieda)) return

      has_edi = edi_in_energy .or. trim(opts%pieda_dispersion) /= "none"

      if (has_edi) then
         call logger%info("  fmo: PIEDA, kcal/mol -- Ees electrostatics, Eex exact "// &
                          "exchange, Ect+mix the residual (charge transfer, mixing "// &
                          "and the response together)")
         if (edi_in_energy .and. dispersion_requested(opts)) then
            call logger%info("  fmo: Edi is the empirical "//trim(opts%dispersion)// &
                             " dispersion interaction E_D(IJ) - E_D(I) - E_D(J), inside "// &
                             "the pair energy; Total = Ees + Eex + Ect+mix + Edi = dE")
         else if (edi_in_energy) then
            call logger%info("  fmo: Edi is the correlation interaction Ec(IJ) - Ec(I) - "// &
                             "Ec(J), inside the pair energy; Total = Ees + Eex + Ect+mix "// &
                             "+ Edi = dE")
         else
            label = "HF"
            reference = "HF"
            if (len_trim(opts%method%functional) > 0) then
               label = trim(opts%method%functional)
               reference = "Kohn-Sham"
            end if
            call logger%info("  fmo: Edi is empirical "//label//"-"// &
                             trim(opts%pieda_dispersion)//" dispersion, in no "// &
                             reference//" number; Total = Ees + Eex + Ect+mix + Edi")
         end if
         call logger%info("  fmo:     pair            Ees            Eex        "// &
                          "Ect+mix            Edi          Total")
      else
         call logger%info("  fmo: PIEDA, kcal/mol -- Ees electrostatics, Eex exact "// &
                          "exchange, Ect+mix the residual (charge transfer, mixing "// &
                          "and the response together)")
         call logger%info("  fmo:     pair            Ees            Eex        Ect+mix")
      end if

      edi_sum = 0.0_dp
      order = pairs_by_strength(pairs, .false.)
      do k = 1, size(order)
         p = order(k)
         if (.not. pairs(p)%pieda) cycle
         if (has_edi) then
            edi_sum = edi_sum + pairs(p)%edi
            total = pairs(p)%energy
            if (.not. edi_in_energy) total = total + pairs(p)%edi
            write (line, "(a,i5,'-',i0,t17,f14.4,f15.4,f15.4,f15.4,f15.4)") "  fmo: ", &
               pairs(p)%i, pairs(p)%j, pairs(p)%ees*HARTREE_TO_KCALMOL, &
               pairs(p)%eex*HARTREE_TO_KCALMOL, pairs(p)%ect_mix*HARTREE_TO_KCALMOL, &
               pairs(p)%edi*HARTREE_TO_KCALMOL, total*HARTREE_TO_KCALMOL
         else
            write (line, "(a,i5,'-',i0,t17,f14.4,f15.4,f15.4)") "  fmo: ", &
               pairs(p)%i, pairs(p)%j, pairs(p)%ees*HARTREE_TO_KCALMOL, &
               pairs(p)%eex*HARTREE_TO_KCALMOL, pairs(p)%ect_mix*HARTREE_TO_KCALMOL
         end if
         call logger%info(trim(line))
      end do
      if (has_edi) then
         write (line, "(f14.4)") edi_sum*HARTREE_TO_KCALMOL
         call logger%info("  fmo: sum of Edi over "//to_char(count(pairs%pieda))// &
                          " decomposed pair(s): "//trim(adjustl(line))//" kcal/mol")
      end if
   end subroutine log_pieda_table

   function pairs_by_strength(pairs, connected) result(order)
      !! Positions of the pairs whose `connected` matches, largest `|energy|` first
      type(fmo_pair_t), intent(in) :: pairs(:)
      logical, intent(in) :: connected
      integer, allocatable :: order(:)

      integer, allocatable :: pick(:)
      integer(int_index), allocatable :: idx(:)
      real(dp), allocatable :: key(:)
      integer :: k

      pick = pack([(k, k=1, size(pairs))], pairs%connected .eqv. connected)
      allocate (order(size(pick)))
      if (size(pick) == 0) return
      key = abs(pairs(pick)%energy)
      allocate (idx(size(pick)))
      call sort_index(key, idx, reverse=.true.)
      order = pick(idx)
   end function pairs_by_strength

   subroutine log_interaction_table(terms, term_size, n_terms, correction, opts, comm)
      !! Every term of three or more fragments, one line each
      !!
      !! Pairs are in the table `log_pair_table` prints at info level; this is
      !! what that table leaves out above level two.
      !!
      !! **What the column is depends on which expansion is running**, and the
      !! header says which rather than leaving it to be assumed.
      !!
      !! On the FMO expansion each term is built from *internal* energies, so
      !! a pair's is `E'_IJ - E'_I - E'_J` plus that pair's response to the
      !! field: the pair interaction energy FMO calls an IFIE, and the number a
      !! protein-ligand analysis is after. It is the same difference MBE's
      !! `delta_energy` column carries, only between fragments polarized by the
      !! rest of the system rather than in vacuum.
      !!
      !! On the MBE expansion with a field -- EE-MBE -- each term is built from
      !! *total* embedded energies, and a monomer's already holds its
      !! electrostatic interaction with every other fragment. The pair term
      !! therefore carries that interaction back out with the opposite sign and
      !! is a correction, not an interaction energy. Read it as one and a
      !! distant ligand pair comes out tens of kcal/mol from nothing. Use the
      !! FMO expansion for pair analysis; with no field at all the two agree,
      !! there being nothing to double count.
      !!
      !! A pair whose two fragments share a detached bond is not an interaction
      !! energy under any expansion: the monomers hold a split nucleus and a
      !! frozen orbital that the pair restores, so the difference carries the
      !! bond itself.
      !!
      !! Gated at verbose and leader-guarded: the count is `C(N,n)` and the
      !! numbers are the reduced ones, identical on every rank.
      integer, intent(in) :: terms(:, :), term_size(:)
      integer, intent(in) :: n_terms
      real(dp), intent(in) :: correction(:)
      type(fmo_options_t), intent(in) :: opts
      type(comm_t), intent(in), optional :: comm

      character(len=120) :: line
      character(len=:), allocatable :: members
      integer :: t, m

      if (.not. is_leader(comm)) return
      if (.not. any(term_size(1:n_terms) >= 3)) return

      if (opts%expansion == "mbe" .and. opts%esp /= "none") then
         call logger%info("  fmo: n-mer terms of the embedded expansion, Hartree "// &
                          "-- corrections, not interaction energies: a monomer's "// &
                          "own energy already holds its electrostatics with every "// &
                          "other fragment")
      else
         call logger%info("  fmo: many-body terms above pairs, Hartree")
      end if
      call logger%info("  fmo:   fragments                     dE")
      do t = 1, n_terms
         if (term_size(t) < 3) cycle
         members = to_char(terms(1, t))
         do m = 2, term_size(t)
            members = members//"-"//to_char(terms(m, t))
         end do
         write (line, "(a,a20,f24.12)") "  fmo: ", adjustl(members), correction(t)
         call logger%info(trim(line))
      end do
   end subroutine log_interaction_table

   function spread_over(comm) result(many)
      !! Whether there is more than one rank to spread over
      type(comm_t), intent(in), optional :: comm
      logical :: many

      many = .false.
      if (.not. present(comm)) return
      many = comm%size() > 1
   end function spread_over

   subroutine monomer_owners(frag, n_frag, comm, owner)
      !! The rank that solves each monomer: costliest first, each onto the least
      !! loaded rank
      !!
      !! A pass is one bag of monomers with a barrier after it, so its wall time
      !! is the busiest rank's, and a protein's fragments differ in cost by more
      !! than an order of magnitude. The cost is estimated from the partition
      !! alone, identically on every rank, so the table needs no communication
      !! and which rank solves a fragment changes nothing in its answer.
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: n_frag
      type(comm_t), intent(in), optional :: comm
      integer, allocatable, intent(out) :: owner(:)   !! 0-based rank per fragment

      ! What one unit of n^3, the fragment's own SCF, costs against one unit of
      ! n^2 n_K^2, its near-field Coulomb build: 1e-5 s against 2.5e-8 s on
      ! 2lty in HF/STO-3G, a fit that follows the measured monomer times to a
      ! correlation of 0.997.
      integer(int64), parameter :: SCF_WEIGHT = 400_int64
      integer(int64), allocatable :: cost(:), key(:), load(:)
      integer(int_index), allocatable :: order(:)
      integer(int64) :: n, near_sq
      integer :: f, k, n_rank, pick

      allocate (owner(n_frag), source=0)
      if (.not. spread_over(comm)) return
      n_rank = comm%size()

      allocate (cost(n_frag), order(n_frag), load(0:n_rank - 1))
      do f = 1, n_frag
         n = int(frag(f)%nao_full, int64)
         near_sq = 0_int64
         if (allocated(frag(f)%near)) then
            do k = 1, size(frag(f)%near)
               near_sq = near_sq + int(frag(frag(f)%near(k))%nao_full, int64)**2
            end do
         end if
         cost(f) = n*n*near_sq + SCF_WEIGHT*n**3
      end do
      ! A copy is sorted, because `sort_index` reorders its argument in place.
      key = cost
      call sort_index(key, order, reverse=.true.)

      load = 0_int64
      do k = 1, n_frag
         f = int(order(k))
         pick = minloc(load, dim=1) - 1
         owner(f) = pick
         load(pick) = load(pick) + cost(f)
      end do
   end subroutine monomer_owners

   function mine(task, comm) result(owned)
      !! Whether this rank owns an n-mer, round robin
      !!
      !! Static rather than handed out on demand. The n-mers are many against
      !! the ranks, which evens their sizes out; the monomers are few, and are
      !! placed by [[monomer_owners]] instead.
      integer, intent(in) :: task
      type(comm_t), intent(in), optional :: comm
      logical :: owned

      owned = .true.
      if (.not. spread_over(comm)) return
      owned = mod(task - 1, comm%size()) == comm%rank()
   end function mine

   function is_leader(comm) result(leads)
      !! Whether this rank should emit the run's shared log lines
      !!
      !! The outer-convergence and progress lines report reduced totals and are
      !! identical on every rank. The per-fragment SCF tables are deliberately
      !! *not* gated this way, since each rank solves a different set. Absent
      !! `comm` is a single rank, which always leads.
      type(comm_t), intent(in), optional :: comm
      logical :: leads

      leads = .true.
      if (.not. spread_over(comm)) return
      leads = comm%rank() == 0
   end function is_leader

   subroutine open_scf_block(header, comm, block)
      !! Start a fragment SCF's verbose output: its header, and on more than one
      !! rank a place to hold the table until it is complete
      !!
      !! A rank prints only what it computed. With several ranks printing at
      !! once their tables would interleave line by line, so each one is
      !! written to a file of the rank's own through the logger's file output,
      !! the console silenced meanwhile, and [[close_scf_block]] prints it as
      !! one write. Always paired with that, before any return: the console
      !! stays silent until it is called.
      use pic_logger, only: error_level
      character(len=*), intent(in) :: header
      type(comm_t), intent(in), optional :: comm
      type(scf_block_t), intent(out) :: block

      if (.not. show_inner_scf()) return
      if (.not. spread_over(comm)) then
         call logger%verbose(header)
         return
      end if
      block%active = .true.
      call logger%configuration(level=block%console_level)
      block%path = "mqc_fmo_scf_rank"//to_char(comm%rank())//".tmp"
      call logger%configure_file_output(block%path, level=block%console_level)
      call logger%configure(level=error_level - 1)
      call logger%verbose(header)
   end subroutine open_scf_block

   subroutine close_scf_block(block)
      !! Print a held SCF table in one write, and give the console back
      character(len=:), allocatable :: text
      type(scf_block_t), intent(inout) :: block

      character(len=512) :: line
      integer :: unit, ios

      if (.not. block%active) return
      call logger%close_log_file()
      call logger%configure(level=block%console_level)
      block%active = .false.

      text = ""
      open (newunit=unit, file=block%path, status="old", action="read", iostat=ios)
      if (ios /= 0) return
      do
         read (unit, "(a)", iostat=ios) line
         if (ios /= 0) exit
         if (len(text) > 0) text = text//new_line("a")
         text = text//trim(line)
      end do
      close (unit, status="delete")
      if (len(text) > 0) call logger%verbose(text)
   end subroutine close_scf_block

   function show_inner_scf() result(show)
      !! Whether to print each fragment's per-iteration SCF table
      !!
      !! At verbose, as an unfragmented SCF prints its own table, each headed by
      !! the term and the stage it belongs to; see [[open_scf_block]].
      logical :: show
      integer :: level

      call logger%configuration(level=level)
      show = level >= verbose_level
   end function show_inner_scf

   function show_outer(comm) result(show)
      !! Whether to print the FMO outer-loop (monomer SCF) convergence table
      !!
      !! Leader-guarded -- the monomer sum is a reduced total -- and shown at
      !! info, with the pair table and the totals. The level travels in this
      !! flag rather than in the logger call because the shared table frame
      !! prints through `logger%info`.
      type(comm_t), intent(in), optional :: comm
      logical :: show
      integer :: level

      call logger%configuration(level=level)
      show = is_leader(comm) .and. level >= info_level
   end function show_outer

   subroutine fmo_outer_row(show, iter, monomer_sum, change)
      !! One outer iteration's line: the monomer energy sum and how far it moved
      !!
      !! The FMO loop's row for the shared convergence table; the frame around it
      !! is `convergence_header`/`convergence_footer`.
      logical, intent(in) :: show
      integer, intent(in) :: iter
      real(dp), intent(in) :: monomer_sum, change

      character(len=100) :: line

      if (.not. show) return
      write (line, "(i8,f23.12,es14.3)") iter, monomer_sum, change
      call logger%info(trim(line))
   end subroutine fmo_outer_row

   subroutine exchange_monomers(frag, n_frag, owner, comm)
      !! Share what each rank computed this pass with every other
      !!
      !! A sum-reduce over buffers that are zero where a rank computed nothing,
      !! which makes it a gather needing no displacements for fragments of
      !! different sizes. Densities, energies, correlations, dispersions and charges only --
      !! the things the next pass reads.
      type(fragment_t), intent(inout) :: frag(:)
      integer, intent(in) :: n_frag
      integer, intent(in) :: owner(:)   !! From [[monomer_owners]]
      type(comm_t), intent(in), optional :: comm

      real(dp), allocatable :: buf(:)
      integer :: f, at, n, total

      if (.not. spread_over(comm)) return

      ! Sized from `nao_full`, so a fragment carrying somebody else's atom
      ! sends the block that describes it. Every length here is fixed by the
      ! geometry and the partition, which is what makes the layout -- and so the
      ! answer -- independent of how many ranks filled it.
      total = 0
      do f = 1, n_frag
         total = total + frag(f)%nao_full*frag(f)%nao_full + 4 + size(frag(f)%mol_atom)
      end do
      allocate (buf(total), source=0.0_dp)

      at = 0
      do f = 1, n_frag
         n = frag(f)%nao_full*frag(f)%nao_full
         if (owner(f) == comm%rank()) then
            if (allocated(frag(f)%density)) buf(at + 1:at + n) = reshape(frag(f)%density, [n])
            buf(at + n + 1) = frag(f)%energy
            buf(at + n + 2) = frag(f)%energy_total
            buf(at + n + 3) = frag(f)%correlation
            buf(at + n + 4) = frag(f)%dispersion
            ! A charge per atom of the molecule the SCF saw, ghosts included:
            ! the ghost block is where a detached bond's pair lives, and
            ! `all_charges` needs its share to make the charges add up.
            if (allocated(frag(f)%charges)) then
               buf(at + n + 5:at + n + 4 + size(frag(f)%mol_atom)) = frag(f)%charges
            end if
         end if
         at = at + n + 4 + size(frag(f)%mol_atom)
      end do

      call allreduce(comm, buf, size(buf), MPI_SUM)

      at = 0
      do f = 1, n_frag
         n = frag(f)%nao_full*frag(f)%nao_full
         if (.not. allocated(frag(f)%density)) then
            allocate (frag(f)%density(frag(f)%nao_full, frag(f)%nao_full))
         end if
         frag(f)%density = reshape(buf(at + 1:at + n), [frag(f)%nao_full, frag(f)%nao_full])
         frag(f)%energy = buf(at + n + 1)
         frag(f)%energy_total = buf(at + n + 2)
         frag(f)%correlation = buf(at + n + 3)
         frag(f)%dispersion = buf(at + n + 4)
         if (.not. allocated(frag(f)%charges)) then
            allocate (frag(f)%charges(size(frag(f)%mol_atom)))
         end if
         frag(f)%charges = buf(at + n + 5:at + n + 4 + size(frag(f)%mol_atom))
         at = at + n + 4 + size(frag(f)%mol_atom)
      end do
   end subroutine exchange_monomers

   subroutine inner_scf(f, mol, opts, error, what, stage, u, proj, held, comm, start_density)
      !! The inner SCF: this fragment's orbitals, against a fixed external field
      type(fragment_t), intent(inout) :: f
      type(czt_molecule_t), intent(in) :: mol
      type(fmo_options_t), intent(in) :: opts
      type(error_t), intent(inout) :: error
      character(len=*), intent(in) :: what, stage   !! For the error if it fails
      real(dp), allocatable, intent(in), optional :: u(:, :)
      type(fock_projector_t), intent(in), optional :: proj
         !! The boundary constraint, when this fragment has a detached bond
      logical, intent(in), optional :: held
         !! Whether `proj` carries anything. Separate from its presence because
         !! a fragment with no boundary still has a projector object.
      type(comm_t), intent(in), optional :: comm
         !! Only for how the SCF table is printed; see [[open_scf_block]]
      real(dp), intent(in), optional :: start_density(:, :)
         !! Present only for [[add_monomer_correlation]]'s pass: overrides the
         !! deck's guess with `SCF_GUESS_PROJ` from this density, so a fragment
         !! already converged without correlation re-converges in a few
         !! iterations rather than starting over.

      type(fragment_request_t) :: request
      type(fragment_outcome_t) :: outcome
      type(czt_molecule_t) :: aux_mol
      type(scf_block_t) :: block
      logical :: show_table
      integer, allocatable :: deck_guess
      logical :: embedded, constrained, need_aux

      embedded = .false.
      if (present(u)) embedded = allocated(u)
      constrained = .false.
      if (present(held)) constrained = held

      ! `fmo_guess_kind` leaves `deck_guess` unallocated when the deck said
      ! nothing or said `auto`, and then the backend's own default is used.
      call fmo_guess_kind(opts, deck_guess)
      if (allocated(deck_guess)) request%guess = deck_guess
      if (present(start_density)) then
         request%guess = SCF_GUESS_PROJ
         request%guess_density = start_density
      end if
      if (embedded) request%h_extra = u
      if (constrained) request%projector = proj
      request%drive = opts%scf
      request%max_iter = opts%scf_max_iter
      request%energy_tol = opts%scf_energy_tol
      request%density_tol = opts%scf_density_tol

      ! Asked before the block opens: it silences the console, which is what
      ! `show_inner_scf` reads.
      show_table = show_inner_scf()
      request%verbose = show_table

      ! The fragment's own real atoms and declared charge; `f%z` and `f%xyz`
      ! hold no ghost and no cap.
      if (dispersion_requested(opts)) then
         request%dispersion = opts%dispersion
         request%dispersion_xyz = f%xyz
         request%dispersion_charge = real(f%charge, dp)
      end if

      ! RI-MP2's fitting basis, over this fragment's own real atoms -- `f%z`,
      ! `f%sym` and `f%xyz`, the same atoms `f%z` already names as `real_z`
      ! below. A monomer never carries a ghost under `run_mp2` (`fragment_refusal`,
      ! and the guard in `build_fragments`), so those are every atom the SCF saw.
      need_aux = opts%method%run_mp2 .and. opts%method%corr_density_fitting
      if (need_aux) then
         call build_czt_molecule(f%z, f%sym, f%xyz, correlation_fitting_set(opts%method), &
                                 aux_mol, error)
         if (error%has_error()) return
      end if

      call open_scf_block("  fmo: "//what//" SCF, "//stage, comm, block)
      if (need_aux) then
         call solve_fragment_method(opts%method, mol, f%nelec, f%z, request, outcome, error, &
                                    aux=aux_mol, label=what)
         call aux_mol%destroy()
      else
         call solve_fragment_method(opts%method, mol, f%nelec, f%z, request, outcome, error, &
                                    label=what)
      end if
      call close_scf_block(block)
      if (error%has_error()) return
      if (.not. outcome%converged) then
         call refuse_unconverged(what, stage, outcome%scf, error)
         return
      end if

      ! The internal energy: what the SCF reported, less its interaction with
      ! the field. `h_extra` enters H linearly, so that interaction is exactly
      ! Tr(D u) and nothing else has to be unpicked.
      f%energy_total = outcome%energy
      f%energy = outcome%internal
      f%correlation = outcome%correlation
      f%dispersion = outcome%dispersion
      f%density = outcome%density
   end subroutine inner_scf

   subroutine fragment_charges(mol, density, scheme, q, error)
      !! Atomic charges for a fragment whose density is already converged
      !!
      !! Taken while the molecule is in hand: the overlap and the ESP grid both
      !! need it, and it is about to be thrown away.
      type(czt_molecule_t), intent(in) :: mol
      real(dp), intent(in) :: density(:, :)
      character(len=*), intent(in) :: scheme
      real(dp), allocatable, intent(out) :: q(:)
      type(error_t), intent(inout) :: error

      real(dp), allocatable :: s(:, :)

      if (trim(scheme) == "chelpg") then
         call chelpg_charges(mol, density, q, error)
      else
         call mol%overlap(s)
         call mulliken_charges(mol, density, s, q, error)
      end if
   end subroutine fragment_charges

   subroutine report_charges(frag, n_frag, n_atoms, charges, fragment_charge, error)
      !! Mulliken charges over the whole system, for the result record
      type(fragment_t), intent(in) :: frag(:)
      integer, intent(in) :: n_frag, n_atoms
      real(dp), allocatable, intent(out) :: charges(:)
      real(dp), allocatable, intent(out) :: fragment_charge(:)
         !! Each fragment's own charges added up, before they are scattered
         !! over the system. Left unallocated when no fragment has charges.
      type(error_t), intent(inout) :: error

      integer :: f, s, n_with

      ! Gathered exactly as `all_charges` gathers the field's, so that what is
      ! reported is what was used: added through `mol_atom`, which puts both
      ! shares of a detached atom on that atom and leaves the total equal to the
      ! molecular charge.
      allocate (charges(n_atoms), source=0.0_dp)

      ! `esp = "none"` computes no charges at all, and an array of zeros would
      ! then read as a run that measured every fragment and found it neutral.
      n_with = 0
      do f = 1, n_frag
         if (allocated(frag(f)%charges)) n_with = n_with + 1
      end do
      if (n_with == 0) return

      allocate (fragment_charge(n_frag), source=0.0_dp)
      do f = 1, n_frag
         if (.not. allocated(frag(f)%charges)) cycle
         ! Before the scatter, not after: once both shares of a detached atom
         ! are on one system atom there is no telling them apart again, and
         ! whether each fragment is separately neutral is the question the
         ! system total cannot answer.
         fragment_charge(f) = sum(frag(f)%charges)
         do s = 1, size(frag(f)%mol_atom)
            charges(frag(f)%mol_atom(s)) = charges(frag(f)%mol_atom(s)) + frag(f)%charges(s)
         end do
      end do
   end subroutine report_charges

   subroutine log_fragment_charges(fragment_charge, declared, expect_declared)
      !! Say what each fragment was left carrying, and complain if it should not
      !!
      !! A fragment at a detached bond carries its declared charge when the
      !! bond's nucleus was split the same way its electron pair was, and about
      !! plus or minus one more when it was not. Both are deliberate and
      !! `splits_nucleus` says which was asked for; what is worth a warning is
      !! the first one failing to come out, because a stray monopole is
      !! invisible in the total and lands in whatever is built from the
      !! fragment afterwards.
      real(dp), intent(in) :: fragment_charge(:)
      real(dp), intent(in) :: declared(:)
         !! What the deck said each fragment carries; zero unless it said
      logical, intent(in) :: expect_declared
         !! True where the run split its nuclei, or has no cut bonds at all.

      character(len=100) :: line
      integer :: f

      do f = 1, size(fragment_charge)
         write (line, "(a,i0,a,f12.8)") "  fmo: fragment ", f, " carries net charge ", &
            fragment_charge(f)
         call logger%verbose(trim(line))
      end do
      if (.not. expect_declared) return
      if (maxval(abs(fragment_charge - declared)) > FRAGMENT_NEUTRALITY_TOL) then
         write (line, "(a,f12.8)") "  fmo: a fragment does not carry the charge it "// &
            "was declared with -- the largest difference is ", &
            maxval(abs(fragment_charge - declared))
         call logger%warning(trim(line))
      end if
   end subroutine log_fragment_charges

end module mqc_czt_fmo
