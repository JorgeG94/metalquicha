# Fragmentation, the MBE and how a run is distributed

What an expansion is, how a covalent bond is cut, the types a fragment and a
result are held in, and how the work goes over MPI. Read from `AGENTS.md`, which says when.

## Many-body expansion (MBE)
- Breaks system into fragments (monomers, dimers, trimers...)
- E_MBE = ΣE_I - ΣΔE_IJ + ΣΔE_IJK - ...
- Truncate at level N for O(N^k) scaling

## Generalized MBE (GMBE)
- Handles overlapping fragments
- Uses Principle of Inclusion-Exclusion (PIE)
- Automatically computes intersection terms

## Cutting a covalent bond

`keywords.fragmentation.bond_breaking` is `"none"` by default and refuses a
partition that severs one. `"afo"` detaches it with an adjusted frozen orbital
instead: a model system around the bond is solved and localized, the orbital on
the bond is reduced to the detached atom's own basis functions, and that hybrid
is frozen -- empty in the fragment that gets nothing of the bond, occupied in
the one that gets all of it. Runs with `embedding = "none"` and `"ptc"`, and is
refused with `"exact"`.

**Under a field the detached atom's nucleus is split along with the bond
pair** -- `Z-1` with the fragment that owns the atom, `+1` on the ghost centre
its neighbour already carries there -- so both fragments are neutral closed
shells. That is what a fragment *potential* needs: a net charge per fragment is
a monopole of order 1/R on every adjacent-residue pair. It leaves an embedded
FMO total *exactly* unchanged, because the field a group feels is
`q_all - own_q` and the charge reappears in it at the same point; that
invariance is asserted by a test rather than believed. With `embedding =
"none"` the nucleus stays whole, because nothing would supply the other half.
See `mqc_docs/source/fmo.rst`.

The bookkeeping rule that matters: **a cut belongs to a group, not a fragment.**
A bond severed between two monomers is whole again inside the dimer holding both
ends, so that dimer carries no ghost, no frozen orbital and no electron shift
there. Deciding it per fragment and inheriting it is what made an earlier capped
version 11 Hartree wrong. See `mqc_czt_afo.f90` and `mqc_docs/source/fmo.rst`.

## Hydrogen capping
- Broken covalent bonds get H-cap atoms
- Forces/Hessian elements redistributed to original heavy atoms
- Implemented in `mqc_physical_fragment.f90`

## Distance screening
- Filter fragments by inter-monomer distance
- Per-level cutoffs (dimer, trimer, etc.)
- 5-10x speedup for large systems

## Key Types

```fortran
! Main result container (src/core/mqc_result_types.f90)
type :: calculation_result_t
  type(energy_t) :: energy           ! SCF, MP2, CC energies
  real(dp), allocatable :: gradient(:,:)
  real(dp), allocatable :: hessian(:,:)
  real(dp) :: dipole(3)
  logical :: has_energy, has_gradient, has_hessian, has_error
end type

! Fragment representation (src/fragmentation/mqc_physical_fragment.f90)
type :: physical_fragment_t
  integer :: n_atoms
  integer, allocatable :: element_numbers(:)    ! Atomic numbers (Z)
  real(dp), allocatable :: coordinates(:,:)     ! (3, n_atoms) in Bohr
  integer :: charge, multiplicity, nelec
  integer :: n_caps                             ! Number of H-caps
  integer, allocatable :: cap_replaces_atom(:)  ! Original atom each cap replaces
  integer, allocatable :: local_to_global(:)    ! Map to system indices
end type

! System geometry (src/fragmentation/mqc_physical_fragment.f90)
type :: system_geometry_t
  integer :: n_monomers, total_atoms
  integer, allocatable :: element_numbers(:)
  real(dp), allocatable :: coordinates(:,:)     ! (3, total_atoms) in Bohr
  integer :: charge, multiplicity
end type

! QC method base class (src/methods/dispatch/mqc_method_base.f90)
type, abstract :: qc_method_t
contains
  procedure(calc_energy_interface), deferred :: calc_energy
  procedure(calc_gradient_interface), deferred :: calc_gradient
  procedure(calc_hessian_interface), deferred :: calc_hessian
end type
```

## Calculation Types

- `CALC_TYPE_ENERGY` - Single-point energy
- `CALC_TYPE_GRADIENT` - First derivatives
- `CALC_TYPE_HESSIAN` - Second derivatives + vibrational analysis
- `CALC_TYPE_INTERACTION_ENERGY` - `driver: "InteractionEnergy"`: the MBE
  terms containing `keywords.fragmentation.reference_fragment` (0-based), from
  a term list reduced to their closure under subsets. Fragments run as
  energies; the output has an `interaction_energy` block and **no**
  `total_energy`. Under `method: "fmo"` at level 2 (FMO2, PIEDA allowed) every
  monomer is still solved and only the reference's pairs follow; FMO3, EE-MBE
  and EFMO are refused. See `mqc_docs/source/interaction_energy.rst`

## MPI Architecture

- **Global coordinator**: Distributes fragments across nodes
- **Node coordinator**: Manages workers within a node
- **Workers**: Compute individual fragments
- Tags defined in `src/parallel/mqc_mpi_tags.f90`
- **Hessian parallelization**: an analytic Hessian is never split. For one
  molecule rank 0 asks the backend (`try_analytic_hessian`) and broadcasts the
  answer; only a declined one is distributed as displacements. In the MBE and
  GMBE queues `expects_analytic_hessian` keeps a fragment whole. That is an
  estimate made before the SCF: a wrong yes is differenced on one rank, correct
  and slower. `hessian.method = "semi-numerical"` always distributes. The ranks
  once distributed every Hessian, analytic or not, with one line in the log.
- **A coordinator's loop ends on results received, not on workers dismissed.** A
  worker's last result and its next request carry different tags, so a probe
  can see the request after missing the result. The distributed Hessian once
  left on the dismissal alone: about one two-rank water run in twenty was
  assembled with a zero gradient, and a mode came out at 10594 cm-1.

## Output Format

JSON output (`output_<basename>.json`) contains:
- Total energy and per-fragment breakdown
- Gradients (if requested)
- Hessian (if requested)
- Vibrational frequencies and thermochemistry
- GMBE coefficients and intersection terms

## Choosing where to cut (learnt with `tools/fragmenter`)

Measured on a 1721-atom silica nanoparticle, GFN2, MBE-2 with hydrogen caps,
against the unfragmented energy. Six partitions, one hand-made over a year.

- **One cut bond per atom, at most.** An atom with two is replaced by two caps
  in the dimer that holds both of its severed neighbours. At the default
  `cap_scale` of 1.0 they sit at the same point and the energy diverges
  (4.5e15 Eh, exit 0, for a branched alcohol in HF/STO-3G); in GFN2 on silica
  the SCF simply did not converge. It shows only at level 2: every monomer is
  fine.
- **The error follows the number of fragment pairs joined by a cut bond**, not
  the number of bonds cut. A partition with 167 cuts and 60 such pairs was
  twice as wrong as one with 196 cuts and 30.
- **Fragment size is the large lever.** 82-atom fragments were about 220
  kcal/mol off, 143-atom ones about 45, for hand-made and automatic alike.
- **Slices along one coordinate beat compact blobs** for a rod or a ring:
  each slice then touches two others. Recursive bisection turns to cut across
  a weak link once a piece gets short and builds a brick pattern instead.
- A fragment of a hydroxyl by itself is a cut that buys nothing; the
  fragmenter fixes any bond that would leave one.

## Moving geometries: optimization and dynamics

Both drive `mqc_step_engine`, and rank 0 owns both the motion and the frozen
term list. Workers sit in `serve`; every path out of a run, an error included,
owes them `stop_workers`, and a refusal has to be broadcast before they enter it.

- The command broadcast before a geometry is the calculation type itself, so a
  new kind of step needs no new command.
- A restarted trajectory freezes its terms where the run that wrote the file last
  chose them (`md_reference_t`, stored in it), not where it stopped, or it would
  continue on a different surface.
- `quiet` also clears `method_config%verbose`: tblite prints its iteration table
  past the logger, and a 3 ps xTB trajectory wrote 5.7 MB of it.
- The restart file holds no gradient. It is recomputed, which is also how a deck
  that now names another method is noticed.
- Halving the timestep must quarter the conserved energy's error. On the water
  dimer (MBE(2), HF/STO-3G, 20 fs) 0.5, 0.25 and 0.125 fs gave 1.02e-4, 2.47e-5
  and 6.1e-6 Hartree. A gradient that is not the derivative of the energy breaks
  that ratio, so it is a cheap check on a new gradient too.
- Every thermostat and barostat books `K_after - K_before` as its work, so
  `md_conserved_energy` means the same in every ensemble. New ones should too.
- With the centre of mass at rest an ideal gas under a barostat has
  `rho(V) ~ V^(N-1) exp(-pV/kT)`: mean `N kT/p`, variance `N (kT/p)^2`. That is the
  exact answer `crescale` is tested against, and `<P> = p` holds for any potential.
- Andersen redraws against a centre of mass with a thermal velocity of its own.
  Redrawing and then removing the drift is cold, visibly so for a few atoms.

## Periodic cells

`system_geometry_t%cell`, and `monomer_images` once the images are frozen.

- Coordinates are **never wrapped**. `build_fragment_core` moves each monomer to its
  image beside the term's lowest-numbered one; the gradient needs no undoing, since a
  translation does not change it.
- Only xTB on the whole cell wraps, just before tblite, whose lattice sums run over
  cells about the origin.
- Whole-cell xTB is **refused before tblite 0.8.0**, and the pin is 0.6.0. The wiring
  agrees with tblite 0.6.0's own Python wheel to 1e-10, and that answer is wrong: a
  doubled cell differs from two cells by 1.5e-4 Hartree in GFN2 (5e-5 in 0.7.0, 2e-8 in
  0.8.0). Its gradient *is* the derivative of its energy, so no finite difference sees
  this; double the cell. A build against 0.8.0 agrees with its wheel to 1e-11. Moving the pin needs s-dftd3 1.7.0 and
  dftd4 4.3.1 with it, and `cpcm_input` / `cpcm_solvation` are gone from
  `tblite_solvation`, so our CPCM has to be ported first.
- The virial is assembled per term in the term's own frame,
  `sum c_T sum_i g_i (x) r_i`. `sigma` is dE/d(strain) in Hartree, tblite's
  convention, not a stress.
- Freezing the images with the term list is what makes the energy a smooth function
  of the coordinates *and* of the cell. `refresh_terms` chooses both again.
- A cutoff under half the width does not stop a monomer reaching two copies of another:
  it has a size. `check_single_copies` tests the atoms, at the start and as a run goes.
- `check_periodic_terms` needs all three of: cutoff at most half the smallest width,
  one copy of a pair within the cutoff, and images that close round a trimer
  (`n12 + n23 = n13`). The last fails first in a small cell at level 3.

## Checkpoints and the fingerprint

`system.checkpoint` reuses an energy when `calculation_fingerprint` matches, and
nothing else looks at what the energy is of.

- **A setting that changes a number has to be hashed**, in `mqc_fingerprint`. None
  of `keywords.mcscf` was: a water dimer's CAS(4,4) energies were reused for a
  CAS(8,6), 1.2 millihartree off and marked reused. A new key goes into
  `add_mcscf`, `add_correlation` or the block it belongs to, and into the test that
  changes each setting alone.
- Tag it, and hash it only where it is set, if the method had checkpoints before:
  `a_fixed_calculation_keeps_its_hash` holds that a deck without the key keeps its
  hash. Where an old file could not have said what it holds, hash always, so that
  it is refused. A mismatch ends the run; nothing is overwritten.
- Not hashed: how the SCF gets there (`second_order`, `gdm`, `level_shift`, the
  accelerator), `allow_crap_scf`, and which backend ran. What a backend does to
  the number is: cuEST fits every reference, so a deck that reaches it hashes as
  a fitted one (`reference_is_fitted`), `auto` on a GPU build among them, and
  under `auto` the MP2 and coupled cluster decks `hf_run` sends there too. That
  branch has only been run in a unit test, there being no GPU where it was made.
- A stored row says whether its SCF converged. `checkpoint%lookup` hands an
  unconverged one back only under `allow_crap_scf`: a run without the flag used
  to reuse such energies and exit 0 where a fresh one stops. Whatever builds a
  result out of several SCFs has to pass the status on (`carry_scf_status`); the
  finite-difference Hessians did not, and were stored as "did not say". The one
  assembled from displacements over MPI does so too, but that has only been
  compiled. GMBE carries and reports no status, for any driver.
- Two limits of that. HDF5 Hessian rows from before 09ec3f8 say "unknown" and are
  still reused, converged or not. And a text file written then with a positive
  `small_rho_cutoff` carries the hash of a deck without one, which still resumes
  it: a water dimer in PBE at 1e-3 gave -150.44908139 for a fresh -150.44908889.
- **A cut last line must not be gone on from.** A record appended to it was read
  with it as one, with the cut energy, and marked converged: three waters came out
  at -76.46 for -224.88 on the second resume. The open that appends ends such a line
  with a word that is no number, a line without its end is not read, and a record
  has to have as many entries as were written and the level of its own term, which
  also refuses what older versions merged. HDF5 is not open to it: a record goes to
  a numbered row, and rows past `n_valid` are overwritten.
- `mcscf.orbital_convergence_set` is hashed beside the value because it changes a
  number: the bonding analysis tightens a threshold nobody named.

## Caps or frozen orbitals (measured, small)

Same fragments, HF/STO-3G, level 2, four neutral peptides of 3 to 9 fragments
cut on the backbone; decks and energies in
`tools/fragmenter/experiments/afo_vs_caps/`.

- Up to six fragments a hydrogen cap at a C-H distance (`cap_scale` 0.71) was
  as good as or better than AFO in the exact field, all within 1.3 kcal/mol.
- At nine fragments caps were off by about 4 kcal/mol at either cap position
  and AFO in the exact field by 2.6.
- AFO with `embedding = "none"` overbound every time. Its error was larger
  than with the exact field on three systems and smaller on one, and at nine
  fragments it already beat both caps, so these runs do not say whether the
  gain over caps comes from the field or from the frozen orbital.
- This rests on one nine-fragment system in a minimal basis. Do not quote it
  as a trend before it has been rerun larger.
