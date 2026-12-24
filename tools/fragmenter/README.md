# mqc-fragmenter

Reads a geometry, decides what the fragments are, and writes a metalquicha
deck. It is its own CMake project: it builds without metalquicha, and its only
dependency is [pic](https://github.com/JorgeG94/pic).

```bash
cmake -S tools/fragmenter -B build-fragmenter && cmake --build build-fragmenter
ctest --test-dir build-fragmenter

build-fragmenter/mqc-fragmenter cluster.xyz                    # one fragment per molecule
build-fragmenter/mqc-fragmenter cluster.xyz --fragments 20     # group molecules into 20 fragments
build-fragmenter/mqc-fragmenter protein.xyz --max-atoms 40     # cut covalent bonds, at most 40 atoms each
build-fragmenter/mqc-fragmenter particle.xyz -m 110 -g 110     # cut the big molecule, group the solvent
build-fragmenter/mqc-fragmenter protein.xyz -m 40 --afo        # the same, for adjusted frozen orbitals
build-fragmenter/mqc-fragmenter --help
```

The deck is written to `fragments.json` unless `-o` says otherwise. `-v` lists
every bond cut and every atom that carries a formal charge.

## What it does

1. **Bonds** from covalent radii (Pyykko single-bond radii, scaled by
   `--bond-scale`). Two metals bond only inside the unscaled sum, and an alkali
   or alkaline-earth atom is never bonded: it is a bare ion.
2. **Molecules** are the connected components. With no size given, each is a
   fragment and nothing is cut.
3. **Formal charges** from an octet count over a Lewis structure. Pi bonds are
   placed by matching: atoms short of their valence pair up first, carbons
   with carbons before anything else. A carbon still short then takes one
   lone pair from a neighbour (an iminium, a pyridinium). An oxygen or
   nitrogen still short keeps a negative charge, as in nitrite, a peroxide,
   an azolate or an N-oxide, except where a known group is written the other
   way: nitro, ozone and sulfur dioxide, an azoxy group, and a linear
   nitrogen as in an azide. A fragment's charge is the sum over its atoms.
4. **Cuts.** A bond may be cut only if it belongs to a named class; every
   other bond is fixed, and the atoms fixed bonds join are a unit no cut
   separates.

   | Class | Cost | |
   |---|---|---|
   | C(sp3)-C(sp3) | 1.0 | not in a ring of 8 atoms or fewer |
   | peptide C(alpha)-C(=O) | 0.5 | alpha carbon bearing N, to an amide carbon |
   | C(sp3)-C(unsaturated) | 1.5 | |
   | Si-O | 2.0 | four-coordinate Si, two-coordinate O |
   | Si-C(sp3) | 1.5 | |
   | Si-Si | 1.0 | |
   | C(sp3)-N/O/S | 3.0 | only with `--allow-polar-cuts` |

   A molecule larger than `--max-atoms` is split into connected pieces within
   the bound at the lowest total cost, and among equally cheap splits the most
   even one. When the units form a tree, which they do for most organic
   molecules, the answer is exact (dynamic programming). When they form rings,
   as in silica, three partitions are made and one is kept: parts merged
   greedily, recursive bisection across each piece's longest axis, and slabs
   along one coordinate (a straight axis, or the distance along the bonds from
   one end, which follows a bent or closed shape). The one kept has the
   fewest pairs of fragments joined by a cut bond; among equals, the cheapest
   cut wins. Measured on a silica nanoparticle with GFN2, the error of a
   capped two-body expansion followed that count and not the number of bonds
   cut.

   A bond is never cut if that would leave a hydroxyl or a methyl as a
   fragment by itself.

   No atom is left with more than one cut bond. An atom with two would be
   replaced by two caps in any dimer that holds both of its severed
   neighbours, at the same point with metalquicha's default cap placement,
   and that calculation diverges. Units are moved between fragments until the
   rule holds, past the size bound if nothing else works; the claim of an
   exact answer is dropped when that moved anything. If an atom is still left
   with two cut bonds the run stops and no deck is written.
5. **Groups.** `--group-atoms` merges whole molecules that touch, closest
   first, up to that many atoms. It is done two ways and the better kept:
   filled to the bound, and filled to nine tenths of it with molecules left
   alone then let into a group beside them. Fewer molecules left as
   fragments of their own wins, then fewer groups. On the hydrated silica
   particle the second way leaves no single water where the first left 19. `--fragments N` searches for a size bound
   that gives as many fragments as possible without passing N, cutting and
   grouping as needed; it is given without `--max-atoms` or `--group-atoms`.
   The count does not fall steadily as the bound grows, so the search tries
   the bounds around where it first drops to N and keeps the best. Molecules
   that touch nothing are never grouped, so more than N can remain; the
   summary then says so.

Costs are whole numbers internally and every tie is broken by atom order, so
the same input always gives the same fragments.

## Adjusted frozen orbitals

`--afo` writes the deck for metalquicha's fragment molecular orbital
expansion with `bond_breaking: "afo"` and not for hydrogen caps. What changes:

- **Only cuts with an sp3 carbon to detach**: the peptide backbone bond and
  the two other carbon-carbon classes. Si-O and the rest are fixed, since
  nothing here has shown a frozen orbital closes them.
- **No cut on a ring bond.** metalquicha refuses a cut on any bond whose two
  atoms are joined another way, so every bond that is not a bridge of the
  bond graph is fixed. A disulfide closes a ring through the backbone, so a
  disulfide loop stays whole: crambin, with three, keeps a 303-atom fragment.
- **No two cuts at bonded atoms.** Two atoms bonded inside a fragment may not
  both carry a cut, as the alpha and beta carbons of one residue would if its
  backbone and its side chain were both cut. metalquicha runs such a deck
  with a warning and its two-body energy is wrong by more than a hartree.
  Units are moved between fragments until no such pair is left, and the run
  stops if one remains.
- **`detached_atoms` is written out**: for each cut its four-coordinate atom,
  and where both ends are, the lower-numbered one. That is the alpha carbon
  on a backbone cut, and it is metalquicha's own default; naming it keeps the
  two programs from disagreeing about a neighbour.
- **The deck asks for `"method": "fmo"`** and `"embedding": "exact"`
  (`--embedding ptc` or `none` to change it), with `hf` and `sto-3g` unless
  `--method` and `--basis` say otherwise. A tight-binding or correlated
  method is refused, and so is `--embedding` without `--afo`.

`fragment_charges` are the same in both modes: each fragment's charge with
its cut bonds closed.

On the glycine tripeptide it gives the three fragments of metalquicha's own
`afo3_gly3` deck, and FMO2 in HF/STO-3G lands 0.30 kcal/mol from the
unfragmented energy.

metalquicha can still refuse a cut the fragmenter allows: one whose
surroundings hold a charged group other than an ammonium, a guanidinium or a
carboxylate.

## What it refuses

- **A charge it cannot know.** The octet count has no answer for a transition
  metal, a multi-centre bond (a bridging hydrogen, a five-coordinate carbon),
  a two- or three-coordinate carbon left short of a pi partner (a cation, an
  anion and a radical look alike), a halogen or noble gas with several
  neighbours that are not all oxygens, or sulfur with three oxygens and nothing
  else. One such fragment takes whatever charge the rest leave over, but
  only from a `--charge` that was actually given: it absorbs any error in the
  others, and the summary says what they added up to. With two or more the
  run stops and asks for `--fragment-charge atom:charge`.
- **Charges that do not add up** to `--charge`.
- **An odd electron count**, unless `--allow-open-shell`. If the count is odd
  because the charge found is wrong, state it with `--fragment-charge`.
- **A geometry it cannot trust**: atoms named by number (metalquicha does not
  read those), a coordinate that is not a number, two atoms at one place.
- **A deck that would overwrite the geometry**, however the two paths are
  spelt. A deck in another directory names the geometry by its full path.

An even electron count is written as a singlet. That is wrong for O2 and may
be for a fragment holding a transition metal; the summary warns about both,
and `--fragment-multiplicity atom:multiplicity` states the right one.
- **A cut outside the table.** A unit larger than the bound stays whole and is
  reported as oversized; it is never broken to fit.

## Not there yet

- **Two species the graph cannot tell apart.** A bond graph fits both a form
  and the one two electrons richer whenever the atoms can pair up either
  way: a viologen is read as its neutral reduced form (it is +2), squarate
  as the neutral tetraone (it is -2). Alone, each is refused because the
  total disagrees. Together in one structure the two errors cancel and the
  deck is wrong; `--xtb`, on the branch that has it, flags both.

- Bond orders and charges from tblite, to replace the classes and the octet
  count with computed numbers.
- Any input but xyz, and overlapping fragments.
- Cutting a bond to a metal. A polyoxometalate is one fragment.
- The pi matching ignores blossoms, so an odd ring can come out one pi bond
  short. A carbon left short makes the fragment's charge unknown; an oxygen
  or nitrogen left short shows as a total that is off by two.

`frg_spatial` (fixed-radius neighbour search), `frg_disjoint_set` (union-find)
and `frg_partition` (size-bounded graph partitioning) know nothing about
chemistry and are written to move into pic.
