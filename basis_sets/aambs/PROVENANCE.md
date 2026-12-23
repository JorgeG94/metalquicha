# AAMBS — accurate atomic minimal basis sets

The free-atom minimal bases that the quasi-atomic orbital (QUAO) analysis
projects onto. One file per set; `properties.bonding_analysis.minimal_basis`
names one by its file stem.

| file | what | from |
|---|---|---|
| `aambs.json` | non-relativistic, H–Xe; **the default** | transcribed from GAMESS, with permission |
| `caambs.json`, `caambs-correlating.json` | `aambs.json`'s shells for H–Ar, plus atomic correlating shells from the correlated free atom | generated, `tools/aambs/generate_caambs.py` |
| `caambs-natural.json`, `caambs-natural-correlating.json` | the same with the valence shells replaced by the correlated atom's dominant natural shells | generated, same tool |

The first section below is about `aambs.json` and is unchanged by the others
existing: nothing generated is ever written over it. Each generated set has a
section of its own further down, saying how it was made, what it was checked
against, and what was *not* checked.

`aambs.json` is the free-atom minimal basis that the quasi-atomic orbital (QUAO)
analysis projects onto. It is **tracked**, unlike everything else under
`basis_sets/`, which is extracted from the Basis Set Exchange bundle at configure
time. That is also why it lives in a subdirectory: `mqc_extract_basis_sets()`
globs `basis_sets/*.json` and deletes anything `MQC_BASIS_SETS` does not name, and
`.gitignore` ignores the same pattern. Neither reaches into here.

## Where it came from

Transcribed from GAMESS, `source/modf77_aambs.src`, `module aambsnorel`
(lines 10943–15353). The data is tabulated there as Fortran `DATA` statements —
nothing is computed at runtime — so this is transcription rather than
regeneration. Element and shell bookkeeping comes from `AAMBS_ATOM`
(`aambs.src`), `ETSHELL` (`vvos.src`), `NVVOS_NUMCOR` (`vvos.src:1166`) and
`LOCAL_NUMVAL` (`locsvd.src:1148`).

**Used with permission.** This is the one piece of GAMESS data carried in this
repository, and it is included with the permission of the GAMESS developers
(ISUQCG). Everywhere else GAMESS was used only as a reference to validate
against; no GAMESS source is incorporated. Work that uses this basis should cite
GAMESS:

- G. M. J. Barca *et al.*, *J. Chem. Phys.* **152**, 154102 (2020)

and the papers the data itself rests on, listed below.

Upstream provenance, from the comment block at `modf77_aambs.src:11501`:

- **Exponents, H–Ar**: even-tempered, Schmidt & Ruedenberg, *J. Chem. Phys.* **71**,
  3951 (1979). Verified here — carbon's s-exponent ratios are constant at
  2.578990 to 1e-9.
- **Exponents, K onwards**: well-tempered, Huzinaga & Klobukowski, *Chem. Phys.
  Lett.* **212**, 260 (1993); Huzinaga & Miguel, *CPL* **175**, 289 (1990).
- **Coefficients**: spherically-averaged free-atom calculations, method varying by
  element — ROHF (H, Li, N, Na, P, K, Rb), RHF (He, Be, Ne, Mg, Ar, Ca, Kr, Sr,
  Xe), GVB (B, C, O, F, Al, Si, S, Cl), ORMAS (Ga–Br, In–I), and state-averaged
  MCSCF for the transition metals.

The exponents were generated on the fly until 2022, when they were frozen into
`DATA` arrays; some coefficients were then recomputed against the fixed-precision
exponents. The superseded values survive as 14 commented-out `DATA` blocks, which
the extraction skips — taking them would silently select the wrong Cl/Ar 3p data.

## Format

Basis Set Exchange schema, with two additions per element that the algorithm
cannot run without:

- `n` on each shell — the principal quantum number. BSE shells are unlabelled,
  but the core/valence split downstream is index arithmetic over shells in a
  specific order, so the label has to survive.
- `n_core_orbitals` / `n_valence_orbitals` — *chemical* core (semicore counted as
  core, unlike an ordinary frozen-core count) and the valence remainder.

This is a **general contraction**: per element and angular momentum there is one
exponent set, and every shell of that L is a separate contraction over it. Carbon
is `1s`, `2s` (14 shared s primitives) and `2p` (7 p primitives).

**Shell order is not simply by (n, l), and it matters.** Sc–Zn are ordered
`1s 2s 2p 3s 3p 4s 3d` — 4s *before* 3d — while Ga–Kr are `... 3p 3d 4s 4p`. The
swap exists so that each atom's chemical core is always a contiguous prefix of
that atom's block, which is the invariant the core/valence split relies on.

## What was checked

All 54 elements (Z = 1–54), 376 shells:

- every contracted shell normalizes to 1 — worst deviation 2.5e-6, on Ru 3p,
  which GAMESS itself special-cases with a relaxed tolerance;
- `n_core + n_valence` equals the total spherical orbital count;
- the derived valence count agrees with `LOCAL_NUMVAL` for every element;
- `n_core` falls on a shell boundary, i.e. the core really is a whole number of
  leading shells.

## Two things to know before trusting it

**Zn and Xe are not internally orthogonal.** These are free-atom SCF orbitals and
same-L shells on one atom should be orthonormal. Almost all are, to ~1e-6. But
the outermost valence shell of two elements is not:

| pair | overlap |
|---|---|
| Zn 1s–4s | 0.638 |
| Zn 3s–4s | 0.534 |
| Xe 2p–5p | 0.627 |
| Xe 4p–5p | 0.449 |

Both are the last element of their block, which smells like a regeneration slip
upstream. It is transcribed verbatim rather than quietly orthogonalized, because
a "fixed" file would silently disagree with the code it came from. It matters
because Paper I's construction assumes the AAMBS are orthonormal within an atom
(the SVD alignment theorem needs both bases orthonormal). GAMESS's VVO path is
immune — it Löwdin-orthogonalizes the whole AAMBS overlap including intra-atomic
blocks — but its QUAO path reads the un-rotated overlap and is not. **Anything
touching Zn or Xe should be treated as suspect until this is resolved upstream.**

**The relativistic set is not here yet.** `module aambsrel` covers Z = 1–86 and
extracts cleanly (886 shells, all norms within 8e-7), but the lanthanide shell
order is not `(n, l)`: for Z = 57–70 the core count of 27 only lands on a shell
boundary if 5s and 5p precede 4f, mirroring the 4s-before-3d rule. That branch of
`ETSHELL` has not been read carefully enough to commit the file. It is deferred
regardless — it needs a relativistic Hamiltonian, and this code has none.

**Ga–Kr carry three wrong s exponents each.** The s lists of Z = 31–36 open
with their three *most diffuse* exponents, repeated, where the three tightest
belong: krypton's list begins `0.2722, 0.1421, 0.0741, 1.4946e6, ...` and ends
`..., 0.2722, 0.1421, 0.0741`. Twenty-six are listed and twenty-three are
distinct; the twenty-three follow one well-tempered sequence to 3e-9
(`tools/aambs/exponents.py`), and the coefficients on the three repeated ones
are those of tight functions (1e-8 to 4e-7). So the shells are evaluated with
three diffuse primitives carrying the weight three tight ones should, which
moves nothing a bonding analysis can see -- the weights are that small -- and
leaves three exact linear dependencies in the primitive set. Whether the slip
is in the GAMESS `DATA` statements or in the transcription has not been
established. Transcribed as found, for the same reason as Zn and Xe.

**How closed shells of one angular momentum are divided is a convention.** For
the atoms GAMESS solved by ROHF with two or more closed s shells (N, Na, P)
the tabulated `1s` and `2s` diagonalise `-1/2 F_alpha + 3/2 F_beta` in the
closed space -- Roothaan's single-matrix canonicalisation, GAMESS's ROHF
default -- and not the average Fock operator: against PySCF's own ROHF
canonicalisation nitrogen's `1s` and `2s` each differ by 3.8e-5 in squared
overlap, while the two shells together span the same space to 1e-15. This is
inferred numerically (the off-diagonal elements of `F_alpha`, `F_beta` and
their average between the tabulated shells are in the ratio 3:1:2) and was not
read from the GAMESS source. The atoms GAMESS solved by GVB or MCSCF follow the
average operator.

## Coverage

Z = 1–54. Beyond that, GAMESS silently abandons VVO generation (as it does when
ECPs are present); we should refuse loudly instead.

# Generated sets

Written by the tools under `tools/aambs/`, in Python on PySCF, never by hand.
`mqc_docs/source/developer_aambs_generation.rst` is the design. An element
whose atom could not be done is left out of a set and listed here with the
reason; it is not filled in from another route, and the program refuses a
molecule containing it with the set and the element named.

Two fields at the top of a generated file are read by the program:
`relativistic` (`none` or `sfx2c1e`; the analysis refuses a set whose value is
not the molecule's Hamiltonian) and, in a correlated set, `correlating_basis`
(the stem of the companion file holding its correlating shells). Each element
also carries `free_atom`, the free atom the shells were made from.

## `caambs` and `caambs-natural` — correlated, H–Ar

### What they are

For a free neutral atom in its ground Russell–Saunders term:

1. reference orbitals: the tabulated shells of `aambs.json`;
2. primitives: the tabulated ones plus even-tempered correlating functions for
   every angular momentum up to two above the valence — the members
   `k_c - 1 ... k_c + 2` of the atom's own even-tempered sequence around the
   exponent of the single Gaussian with each valence shell's `<r^2>`;
3. frozen-core UCCSD on one real determinant of the ground term built from the
   reference orbitals, and its unrelaxed one-particle density from the Lambda
   equations (full CI for two valence electrons);
4. the density averaged over rotations, which for a state inside one term is
   the equal-weight average over the term's `M_L` components, and diagonalised
   for each angular momentum.

The **core** shells are the tabulated ones, verbatim: they are frozen. The
**valence** shells are the tabulated ones in `caambs` and the dominant natural
shells in `caambs-natural`. The **correlating** shells, in the companion file,
are the next natural shell for every angular momentum up to one above the
valence — `2s 2p` for He, `3s 2p` for Be, `3s 3p 3d` for B–Ne, `4s 3p` for Mg,
`4s 4p 3d` for Al–Ar — made orthogonal to the minimal shells of their own set.

This is the atomic-natural-orbital contraction of Almlöf and Taylor, *J. Chem.
Phys.* **86**, 4070 (1987), with the density averaging of Widmark, Malmqvist
and Roos, *Theor. Chim. Acta* **77**, 291 (1990), cut at the minimal basis and
with one more shell kept so that a molecule's correlating orbitals have an atom
to belong to. The minimal basis, its primitives and the analysis it serves are
Ruedenberg's and co-workers', as cited above and in the design page.

### Why two, and which to use

Correlation barely moves the minimal shells. The dominant natural shells differ
from the tabulated ones by 1 − ⟨a|b⟩² of 4e-6 (He 1s) to 2.4e-3 (Al 3p), and
typically 1e-5 to 1e-4:

| | H | He | Li | Be | B | C | N | O | F | Ne | Na | Mg | Al | Si | P | S | Cl | Ar |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| largest valence shift | 0 | 3.7e-6 | 0 | 8.0e-4 | 5.4e-4 | 4.4e-5 | 1.8e-5 | 4.5e-5 | 6.1e-5 | 6.7e-5 | 0 | 5.0e-4 | 2.4e-3 | 3.8e-4 | 7.9e-5 | 4.5e-5 | 3.9e-5 | 3.8e-5 |

Which terms are averaged moves the 2p shell of carbon and nitrogen 3 to 30
times more than correlation does. In N2, H2O, CO and F2 the per-atom singular
values of the valence space change in the fourth decimal and in both
directions. So `caambs` keeps the tabulated valence shells: one minimal basis
for a Hartree–Fock and a correlated analysis of the same molecule, so that a
difference between the two is the wave function's and not the ruler's. Its
bonding tables are `aambs`'s to every digit printed. `caambs-natural` is the
set with correlation in the minimal shells themselves, for anyone who wants to
measure what that changes; on N2 and H2O at RI-MP2/cc-pVTZ it changes bond
orders in the fourth decimal and kinetic bond orders by about one kcal/mol in
seventy-five.

What the correlated sets add is the correlating shell. After the minimal
shells the natural occupations of the free atom fall by a factor of 7 to 25
before the next tier, which is what makes "one more shell per angular
momentum" a definition rather than a threshold. In N2, H2O, CO, F2 and H2S
(CCSD/cc-pVTZ) the minimal basis plus this tier spans 94–96 % of the weakly
occupied part of the density, against 36–62 % for the minimal basis alone, and
leaves 0.011–0.017 electrons outside — fewer than ANO-RCC `[3s2p1d]` or
cc-pVDZ of the same size.

### What was checked

By `generate_caambs.py`'s own checks, on the work file and on the installed
pairs, all 18 elements passing:

- every shell normalised to 1.2e-8 or better, and all shells of one atom —
  minimal and correlating together — orthonormal to 1.7e-8 or better (the
  limit is ten-digit coefficients and the tabulated core shells' own
  normalisation);
- core and valence orbital counts equal to `aambs.json`'s, minimal shells in
  its order, core shells equal to it coefficient by coefficient;
- natural occupations summing to Z to 1e-8;
- the tabulated shells are the term-averaged SCF orbitals of their primitives:
  span defect below 1e-11 and the energy of the reference determinant equal to
  the recomputed term-averaged SCF energy to 1e-12, for every element;
- the rotationally averaged reference density is the same from a second
  component of the term.

Against other methods, in the study the definition came from: UCISD, UCCSD and
full CI (in a truncated space) agree on the correlating shells to 4e-4 or
better; UCCSD equals full CI to 1e-8 for He, Be and Mg. An unrelaxed MP2
density does not qualify — it differs by 1e-3 to 1e-2 in the correlating
shells.

In the program: `test_mqc_aambs` (counts, coverage, companion, carbon's free
atom at −37.7838845033 hartree), `test_mqc_correlating` (the shells on water),
and the bonding tables of N2 and H2O at RI-MP2/cc-pVTZ with `aambs`, `caambs`
and `caambs-natural` side by side.

### What was not, and what to know

- **The correlated densities were read from `study_atoms.py`'s results, not
  recomputed by the run that wrote the files.** The UCCSD Lambda equations
  above about 100 orbitals need 6–10 GB, which the machine that made these
  files did not have free, so all fifteen correlated elements were installed
  with `generate_caambs.py --from-study`, which reads the natural shells
  `study_atoms.py` wrote with the same PySCF calls. The generator's own UCCSD
  was run for He–Mg and agrees with the study to 5e-10; **for Al–Ar it was
  never completed**, so those six rest on the study run alone. Each element's
  `provenance` records where its density came from. The work file the two
  installed pairs were written from is `tools/aambs/data/caambs.work.json`.
- **H, Li and Na have no correlating shell.** One valence electron has no
  valence correlation. They are in the minimal files with their tabulated
  shells, so a molecule containing them can be analysed, and are left out of
  the correlating files; the analysis lists such an atom as having no
  correlating shells and whatever it would have held stays in the remainder.
  The anion is not a substitute: its dominant orbital is 15 % away from the
  neutral atom's.
- **Frozen core only.** With the core correlated, core-correlating shells of
  similar occupation interleave with the valence-correlating ones and the
  first correlating s shell changes by 0.04 (Be) to 0.33 (Mg) in
  1 − overlap².
- **Primitive convergence of the correlating shells is about 2e-3** in
  1 − overlap² with the default window; the minimal shells are converged to
  1e-5.
- **Nothing past argon.** From potassium on the primitives are well-tempered,
  so "the atom's own even-tempered sequence" is undefined, and the transition
  metals need multi-term references a single-determinant UCCSD cannot
  represent.
- **Non-relativistic**, like the table they extend.
- Only one-particle quantities were tested in molecules. Whether the energy
  resolution carries through with correlating orbitals — it needs the
  two-particle density in the larger set — is open.

Generated with PySCF 2.15.1. To regenerate:

```bash
python3 tools/aambs/study_atoms.py 2 4 5 6 7 8 9 10 12 13 14 15 16 17 18   # hours; 6-10 GB for Al-Ar
python3 tools/aambs/generate_caambs.py --elements 1-18 --allow-uncorrelated \
        --from-study results --work tools/aambs/data/caambs.work.json
python3 tools/aambs/generate_caambs.py --install tools/aambs/data/caambs.work.json \
        --set caambs --install-minimal table
python3 tools/aambs/generate_caambs.py --install tools/aambs/data/caambs.work.json \
        --set caambs-natural
```
