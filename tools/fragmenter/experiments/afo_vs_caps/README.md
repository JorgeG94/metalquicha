# Hydrogen caps against adjusted frozen orbitals, on the same fragments

A small experiment, kept so it can be rerun at scale. The question: on one
partition and one method, which way of closing the cut bonds lands closest to
the unfragmented energy?

## What was run

Four neutral peptides, built from their sequences with RDKit and relaxed with
MMFF. Fragments from `mqc-fragmenter --afo -m 30` (`-m 11` for the first), so
every cut is a backbone C(alpha)-C(=O) bond. Hartree-Fock in STO-3G, level 2.

| File stem | Sequence | Atoms | Fragments | Cuts |
|---|---|---|---|---|
| `gly3` | GGG | 24 | 3 | 2 |
| `pep6w` | AWPCYM | 100 | 5 | 4 |
| `pep8` | GASVLKDF | 120 | 6 | 5 |
| `pep12` | GASVLKDFTNEQ | 181 | 9 | 8 |

Five decks for each, all naming the same fragments:

| Deck | Expansion | Cut bonds closed by |
|---|---|---|
| `_full` | none | nothing is cut: the reference |
| `_caps` | MBE | a hydrogen where the removed atom was (`cap_scale` 1.0, the default) |
| `_caps071` | MBE | a hydrogen at 0.71 of the bond, a C-H distance |
| `_afo_none` | FMO | a frozen orbital, no embedding field |
| `_afo_exact` | FMO | a frozen orbital, the exact field |

```bash
./build/mqc tools/fragmenter/experiments/afo_vs_caps/pep12_afo_exact.json
```

## Result

Error against the unfragmented energy, kcal/mol. The energies themselves are
in `energies.csv`.

| System | Fragments | Caps | Caps at C-H | AFO, no field | AFO, exact field |
|---|---|---|---|---|---|
| `gly3` | 3 | +0.33 | +0.13 | -0.95 | +0.30 |
| `pep6w` | 5 | +1.26 | +0.81 | -1.67 | +0.88 |
| `pep8` | 6 | +0.86 | +0.44 | -0.67 | +1.25 |
| `pep12` | 9 | +4.01 | +4.35 | -3.17 | +2.57 |

- Up to six fragments, caps at a C-H distance are best or level, and the
  frozen orbitals with the exact field do not beat them.
- At nine fragments the caps error is about 4 kcal/mol whichever way the cap
  is placed, and the frozen orbitals with the exact field are the best at 2.6.
- The frozen orbitals without a field are the only scheme that overbinds. In
  size of error they are the worst on the two smallest systems and not on
  the other two: on `pep8` they beat the frozen orbitals in the exact field,
  and on `pep12` they beat both caps. The field lowers their error on three
  of the four systems and raises it on `pep8`.

## What it does not show

One system carries the crossover. The basis is minimal, the peptides are
neutral, and the geometries come from a force field. It does not show what
the field contributes and what the frozen orbital does: on `pep12` the frozen
orbitals beat caps with no field at all. Caps in a point-charge field on
`pep12` would separate the two, and has not been run.

Each fragmented `pep12` run took about an hour on one core; with MPI across
fragments the whole set is minutes.
