# bond_scan

Resolves the energy of formation along a bond coordinate: two rigid fragments
are moved apart along the line joining two named atoms, metalquicha runs on
each geometry, and the seven rows of the `bonding_formation` section, each with
its E, T and V, are collected against distance and drawn.

It needs Python 3, numpy, and matplotlib for the figures.

## Running

```bash
cd tools/bond_scan
./bond_scan.py run examples/h2_casscf.json --atoms 0 1 \
    --range 0.4 2.0 0.05 --range 2.2 6 0.2 \
    --mqc ../../build/mqc --threads 2 --out /scratch/h2_casscf
./plot_scan.py /scratch/h2_casscf/h2_casscf.json
```

The template is an ordinary unfragmented deck with `adaptation_split` on; its
geometry fixes the direction and everything that does not move. `--atoms FIXED
MOVING` names the two atoms, from 0. `--move` lists the atoms of the moving
fragment, `MOVING` among them, when it is more than that one atom; the rest
stay put. `--distances` takes a list and `--range START STOP STEP` a grid; both
may be given together.

Every point has its own directory, `R_<distance>/`, with the deck, the log and
the output. A point is run again only if its deck changed or, with
`--retry-failed`, if it failed. So repeating a command continues an interrupted
scan, and repeating it with more distances refines one: everything in the
directory is collected. `./bond_scan.py collect --out DIR` collects without
running.

A failed point keeps the program's message in the `error` column, and the scan
goes on. That includes a run that exits 0 with its analysis dropped by a
warning.

**Leave `mcscf.orbital_convergence` out, or set it to 1e-8 or below** as the
example decks do: the rows are first order in the orbitals. Left out it is 1e-8
for this table; a looser value is used, with a warning.

## What is checked

At every point the rows' E, T and V must each sum to the energy of formation's,
every row's T + V to its E, and the energy less the free atoms to the energy of
formation, all to 1e-8 hartree. A point where one does not is marked
`inconsistent`, with the sum in `failed_checks`.

`possible kink` lines name the points that a cubic through their four
neighbours misses by more than `--kink` millihartree (default 0.5), by five
times the usual miss nearby, and with a neighbour missing to the other side. It
says where to look, and it cannot see the first two or last two points, or a
curve that is smooth and wrong.

## Columns of the CSV

Energies are hartree, distances Angstrom. The JSON holds the same numbers, and
also the full per-atom tables, the lines of each log that look like warnings,
the kinks, and the distances at which the interference and formation curves
change sign (interpolated linearly).

| Column | Meaning |
|---|---|
| `distance`, `status` | the coordinate; `ok`, `failed` or `inconsistent` |
| `energy`, `energy_no_sharing` | E(Psi) and E(Psi0) of the wave functions resolved. On a Hartree-Fock deck E(Psi) is the full valence CI, not the SCF energy |
| `neutral_weight`, `s2` | squared norm of Psi in the neutral determinants; `<S^2>` of Psi |
| `adapted_overlap`, `free_atom_overlap` | the two correspondence diagnostics, 1 when unambiguous |
| `free_atoms` | sum of the free atoms' energies |
| `<row>_E`, `_T`, `_V` | the seven rows: `configurational_promotion`, `orbital_modification`, `antisymmetry_exclusion`, `coulombic_interaction`, `sharing_intra_atomic`, `sharing_coulombic`, `interference` |
| `no_sharing_*`, `sharing_*`, `formation_*` | rows one to four, rows five to seven, and all seven |
| `atom<i>_free_atom`, `atom<i>_quasi_atom` | energy of atom i free, and as the quasi-atom of Psi0 |
| `atom<i>_<step>_E`, `_T` | atom i's part of the first three rows |
| `scf_energy`, `scf_iterations` | the reference SCF, from the log. A step in the energy is another solution |
| `vv_smallest_kept`, `vv_largest_rejected` | singular values either side of the valence-virtual cut (CASSCF decks) |
| `casscf_other_s2` | `<S^2>` of the state the CASSCF optimised, when it was not of the deck's multiplicity: the analysis then resolves the lowest state that is, over another state's orbitals, and the curve can jump. Empty otherwise |
| `casscf_iterations`, `casscf_gradient`, `casscf_curvature` | last macro-iteration, its largest orbital gradient, and the lowest curvature. Below about 1e-3 hartree the rows are poorly determined |
| `wall_seconds`, `threads` | cost of the point |
| `failed_checks`, `error` | what did not add up; why it failed |

## The figure

`plot_scan.py` makes one figure of four panels: the seven rows' E; E, T and V
of the interference row; E, T and V of the energy of formation; and the energy
curve. A failed point is a gap in the curves and a cross on the axis. The
vertical ranges are fitted to distances beyond 0.8 of the minimum's, since the
repulsive wall would flatten the rest; `--focus 0` shows all of it.

## Examples

`examples/` has the decks, and the CSV and figure of each scan. Those with
crosses in the figure show where the program stops; what is behind them is in
`.claude/context/properties.md`.

| Scan | Coordinate |
|---|---|
| `h2_casscf`, `h2_hf` | cc-pVTZ, `--atoms 0 1` |
| `h2_cation_hf` | H2+ in cc-pVTZ against H and H+, `--atoms 0 1` |
| `n2_casscf`, `n2_hf`, `f2_casscf`, `f2_hf` | cc-pVDZ, `--atoms 0 1` |
| `hf_casscf`, `hf_hf` | hydrogen fluoride, cc-pVDZ, `--atoms 0 1`; the second name is the molecule on Hartree-Fock orbitals |
| `ch4_casscf` | cc-pVDZ, one hydrogen of methane, the CH3 fixed as in methane, `--atoms 0 1`. The energy of formation counts all four bonds |
