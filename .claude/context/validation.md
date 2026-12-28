# The validation suite

Where the decks live, how they are generated, how to run them, and what a
manifest entry can pin. Read from `AGENTS.md`, which says when.

## Validation Tests

Decks live under `validation/inputs/<hardware>/<engine>/<method>/`, with the
geometries shared at `validation/inputs/sample_inputs/` and reached from a deck
with `../../../`. The CPU suite is **generated** - edit
`tools/cpu_validation/gen_cpu_validation.py` and rerun it; a deck added by hand
under `cpu/mqc/` is deleted by the next regeneration.

Validation categories under `cpu/mqc/` are `bond_orders ccsd ccsd-t charges cosx counterpoise
df-dft df-hf df-uhf dft dh dlpno-mp2 ecp efmo efp fmo fukui gdm gradient hessian interaction_energy
makefp mcscf mp2 neo nmr optimize pcm quao raman rhf ri-ccsd ri-ccsd-t ri-mp2 sapt scs-mp2
rohf soscf sos-mp2 tddft udft uhf` -- worth checking against before assuming
something is untested. That list is `ls validation/inputs/cpu/mqc/`; it went stale twice
because it was maintained by hand, so check the directory rather than this
line if something is missing from it.

Examples, all under `validation/inputs/cpu/tblite/gfn1/`:
- `h3o.json` - Unfragmented hydronium
- `prism.json` - Water prism MBE(2)
- `overlapping_gly3.json` - Glycine tripeptide GMBE(1)
- `w20_isomer.json` - Water 20-mer MBE(2)

The CPU ab initio suite is the bulk of 355 decks under `cpu/mqc/`: RHF across H-Ar
and eight basis sets, UHF, density fitting, MP2, RI-MP2, CCSD(T) and RI-CCSD(T),
and one fragmented case. References are PySCF fed this repository's own basis
JSON, not PySCF's internal tables - those differ in the eighth decimal on Pople
sets, which looks exactly like a bug in whichever code you are checking.

### Running it

`validation/run_validation.py`, and it has to be run **from inside
`validation/`** -- `--exe` defaults to `../build/mqc` and `--validation-dir` to
`.`, so it finds nothing from the repository root. There are two manifests and
the default is the smaller one:

```bash
cd validation
python3 run_validation.py                                       # validation_tests.json, 23 cases
python3 run_validation.py --manifest validation_tests_cpu.json  # 347 cases, the ab initio suite
python3 run_validation.py -t water_sto-3g                       # substring filter on the test name
python3 run_validation.py --mpi --np 4                          # fragmented on 4 ranks
```

**The bonding analysis does write to the output**, `quao_bond_index.matrix` and
`.kinetic_bond_order_kcal_mol`, and the decks that name a minimal basis pin
both (`MINIMAL_BASIS_CASES`, `--only-minimal-basis`). The older `quao` decks
pin the energy alone, from when it wrote nothing. `--only-minimal-basis`
splices its entries into the manifest as text (`splice_entries_in_place`):
the other `--only-*` branches load and dump it, which reflows every entry
that was written compactly -- 600 lines of diff for two new cases. **It
recomputes every case's PySCF energy, and the two X2C ones do not come back
the same**: HBr moved by 3.8e-11 and CuCl by 1.1e-11 on a rerun that was only
meant to add a water deck. Both are inside their tolerances and neither is a
better reference than the one committed, so after a regeneration read the
manifest's diff for `expected_energy` lines and put back any that moved
without a reason. The two RI-MP2 water decks on `caambs` and `caambs-scf`
also pin `bonding_correlating`, this program's own numbers like the bond
index; one thread and four agree on them to 1e-14. **An X2C
total energy above a thousand hartree is not reproducible to 1e-9**: CuCl in
cc-pVTZ differs by 1.06e-9 between one thread and four, so that entry carries
1e-8, with the measurement beside it in the generator.

**A deck that leaves `eri_path` out tests the default, `hybrid`, and nothing
else.** While the default was `rys`, the other integral paths ignored range
separation, 6.4 hartree on water in wB97X, and all 547 cases passed.
`ERI_PATH_CASES` repeats a few decks on `rys` against the same PySCF reference,
and `ERI_EVERY_PATH_CASES` repeats 6-311G** ones on every named path
(`--only-eri-path`); a change to a path needs a case that runs it.

**A case that pins only the energy says nothing about a property.** What
`properties` asks for changes no energy, so a deck that requests one and a
manifest entry holding `expected_energy` alone pass whether the property is
right, wrong or absent: Hartree-Fock Raman activities were 33.8 for 45.8 for
a day with the suite green. `expected_output` maps a path into the output to
its value -- `atomic_charges.atoms[*].charge`, `stability.lowest_curvature`
-- and a missing path is a failure; `expected_nmr_isotropic` and
`expected_raman_activities` are the two with their own keys. Every property
deck that writes its result pins it. Those pins are this program's own
numbers, there to catch drift and absence; the comparison with another
program is in the unit test each `reference_note` names. The runner checks
every entry's keys before it runs anything, so a misspelt key is an error
and not a check that never happens. **The quasi-atomic orbital-pair tables
are printed and not written to the output file**, so the seven older decks
still pin the energy alone. The resolution of the energy of formation is written
(`bonding_formation`), and its three decks pin every row and every per-atom
step against `tools/cpu_validation/ieda_formation_reference.py` -- PySCF's
numbers, not this program's.

**A build without tblite skips most of the default manifest, and skips are not
failures.** `-t h3o` on such a build runs zero tests and prints a green summary.
Check the "Total tests" line, not the colour. `validation_tests_cpu.json` is the
one that exercises a build with the CPU integrals and no tblite.

The runner deletes every `output_*.json` in `validation/` before it starts.
Those are working outputs rather than references, but do not leave anything you
want under that name.

**A check of "the same number by two routes" needs one thread.** Under an
OpenMP team the Fock build's reductions sum in a different order each run, so
an SCF energy moves by a few ulps: about 1e-13 per fragment on 228 Eh, never
the same twice. `check_fmo` compares point charges ignored against no
embedding, and the default cutoff against point charges everywhere, at 1e-12.
On one thread both agree to exactly zero; on four they drifted 1e-13 to
6e-13, and a CI runner drew 1.05e-12 on a PR that touched no FMO code. The
fix was `ENVIRONMENT OMP_NUM_THREADS=1` on that test
(`backends/cenzontle/validation.cmake`), not a wider bound. A test whose
comparison is exact by construction should set the same property.

## Running under MPI

- With `run_validation.py --mpi`, unfragmented tests still use `np=1` while fragmented tests use several ranks. To test a parallel Hessian on an unfragmented system, mark the test `"type": "fragmented"`. Its displacements are distributed only if the method has no analytic Hessian there, or the deck sets `keywords.hessian.method` to `"semi-numerical"`; otherwise rank 0 does it all.
- GitHub Actions has 2 cores, so CI's MPI validation uses `--np 2`. Run it by hand with a higher `--np` locally.
