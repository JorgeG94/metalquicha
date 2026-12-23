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
   first, up to that many atoms. `--fragments N` searches for a size bound
   that gives as many fragments as possible without passing N, cutting and
   grouping as needed; it is given without `--max-atoms` or `--group-atoms`.
   The count does not fall steadily as the bound grows, so the search tries
   the bounds around where it first drops to N and keeps the best. Molecules
   that touch nothing are never grouped, so more than N can remain; the
   summary then says so.

Costs are whole numbers internally and every tie is broken by atom order, so
the same input always gives the same fragments.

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

## With tblite

Configure with `-DFRG_WITH_TBLITE=ON` and pass `--xtb`: one GFN2-xTB single
point on the whole structure gives Wiberg-Mayer bond orders and Mulliken
charges. A build without tblite refuses the flag by name.

- **Charges the octet count cannot place** are taken from the atomic charges,
  summed over the fragment and rounded. The Keggin anion and the carbonium
  ion beside it come out as -1 and +1 with no `--fragment-charge`.
- **Formal charges are checked** against the same sums, with an allowance
  per cut bond, and a disagreement is reported.
- **A bond the rules call single** but whose order is more than 0.25 from one
  is fixed.
- **The summary lists the range of bond orders** in each cuttable class.

`--xtb-costs` also replaces each class cost by `1 + 10 |order - 1|`. That is
there to experiment with and is off by default, because it did not help: on
six systems at GFN2, MBE-2 with caps, the error was unchanged on three,
slightly better on one and worse on two (a silica slice went from -26 to -43
kcal/mol). Within a cuttable class the orders all lie between about 0.9 and
1.0, so they say little about which cut is better, and they rate the peptide
backbone bond (0.94) below a side-chain C-C bond (0.99).

The single point is the cost: seconds up to a few hundred atoms, minutes at
a thousand, and it must converge on the whole structure in the gas phase.

## Not there yet

- **Two species the graph cannot tell apart.** A bond graph fits both a form
  and the one two electrons richer whenever the atoms can pair up either
  way: a viologen is read as its neutral reduced form (it is +2), squarate
  as the neutral tetraone (it is -2). Alone, each is refused because the
  total disagrees. Together in one structure the two errors cancel and the
  deck is wrong; `--xtb` flags both.
- Adjusted frozen orbitals: the deck asks for `bond_breaking: "caps"`.
- Any input but xyz, and overlapping fragments.
- Cutting a bond to a metal. A polyoxometalate is one fragment.
- xTB in a solvent model, and any use of bond orders to decide what may be
  cut beyond the one check above.
- The pi matching ignores blossoms, so an odd ring can come out one pi bond
  short. A carbon left short makes the fragment's charge unknown; an oxygen
  or nitrogen left short shows as a total that is off by two.

`frg_spatial` (fixed-radius neighbour search), `frg_disjoint_set` (union-find)
and `frg_partition` (size-bounded graph partitioning) know nothing about
chemistry and are written to move into pic.
