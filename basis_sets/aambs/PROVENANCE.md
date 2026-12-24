# AAMBS — accurate atomic minimal basis sets

The free-atom minimal bases that the quasi-atomic orbital (QUAO) analysis
projects onto. One file per set; `properties.bonding_analysis.minimal_basis`
names one by its file stem.

| file | what | from |
|---|---|---|
| `aambs.json` | non-relativistic, H–Xe; **the default** | transcribed from GAMESS, with permission |
| `aambs-nr.json` | the same sets regenerated, H–Xe, with the table's defects repaired | generated, `tools/aambs/generate_aambs.py` |
| `aambs-x2c.json` | scalar-relativistic (sf-X2C-1e), **full valence**, H–Xe | generated, same tool |
| `caambs.json`, `caambs-correlating.json` | correlated, H–Ar: `aambs.json`'s core, the correlated free atom's dominant natural shells as valence shells, plus its atomic correlating shells | generated, `tools/aambs/generate_caambs.py` |
| `caambs-scf.json`, `caambs-scf-correlating.json` | the same correlating shells beside `aambs.json`'s valence shells unchanged | generated, same tool |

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
`ETSHELL` has not been read carefully enough to commit the file. When this was
written the code had no relativistic Hamiltonian to use such a set with. It has
one now, sf-X2C-1e (`model.relativistic: "sfx2c1e"`), and the scalar-relativistic
set that ships is `aambs-x2c`, generated with it and described below; the
transcribed `aambsrel` table is still not here, for the shell-order reason above.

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

## How the term-averaged sets are made

`aambs-nr` and `aambs-x2c` come from one engine, `tools/aambs/aambs_atom.py`:
a state-averaged MCSCF on a single atom in an uncontracted spherical primitive
set, with PySCF 2.15.1 supplying the integrals, the X2C Hamiltonian and the
orbital optimiser. Three things make it an *atomic* calculation:

- every orbital is a radial vector times one real spherical harmonic, rotations
  are confined to pairs with the same `(l, m)`, and after convergence the
  radial functions are read off the `m`-averaged projectors and the energy
  recomputed with them, so the shells written are exactly radially equivalent;
- the CI is dense, and its roots are sorted by diagonalising `L^2` (from the
  `r × ∇` integrals) and `S^2`; whole terms are averaged, every `M_L` component
  of a term with the same weight, each term with the weight the recipe gives;
- shells that are empty in the ground state are optimised in a second step
  with everything from the first frozen.

The recipe of each element — shells, configurations, terms, weights,
canonicalisation, added primitives — is data, in `tools/aambs/recipes/nr.json`
and `sfx2c1e.json`, written by `make_recipes.py`. What each element's
calculation actually did is in `<set>.provenance.json` beside the set: terms
and their energies, the electrons each term holds in each shell, convergence,
sphericity, the primitives added and why, and the PySCF version. Each
element's `free_atom` block in the set itself is its lowest term in the set's
orbitals, for the program to read.

The classification of CI roots was checked where the answer is known exactly
(`tools/aambs/verify_terms.py`): for one open shell with common orbitals the
term energies obey Slater–Condon ratios — `(1S−1D)/(1D−3P) = 3/2` for p² and
p⁴, `2/3` for p³, the Racah relations for d² — and the multiplet sizes and
integer `L`, `S` follow. Every class of element was also recomputed by a
second route that shares as little as it can with the first
(`tools/aambs/crosscheck.py`): PySCF's own RHF and ROHF; its state-averaged
CASSCF over the three high-spin determinants of a p shell, with no term
selection and no restriction of the rotations; `state_average_mix_` of two
spin-pure solvers for the transition metals; each term in its own `M_S = S`
space; and, for the frozen second step, an eigenvalue problem that uses no
orbital optimiser. Over the 39 cases run, energies agree to 5e-12 hartree or
better and shells to 2e-13.

The per-element calculations behind the two files were run by these scripts
once, each element in its own process on one thread, and their results kept;
the files here were assembled from those results by `generate_aambs.py`, which
skips an element it already has. Ten elements (H, C, N, O, Na, Sc
non-relativistic; Li, C, K, Sc relativistic) were recomputed from nothing with
the scripts as committed and reproduce the files to every digit written.

## `aambs-nr` — the transcribed table, regenerated

Non-relativistic, over the exponents of `aambs.json`, with the state averages
that reproduce it. For 50 of the 54 elements every shell agrees with the
transcribed one:

| 1 − ⟨transcribed\|regenerated⟩², worst shell | elements |
|---|---|
| ≤ 1e-12 | 35 |
| ≤ 1e-10 | H, Sc, Ti, V, Mn, Fe, Ni, Sb |
| ≤ 2.3e-9 | Ge 2.2e-10, As 3.9e-10, Y 2.3e-9, Nb 2.4e-10, Mo 3.3e-10, Rh 6.5e-10, Ag 1.3e-10 |
| different, by design or unexplained | Zn, Cd, Xe, Ru |

The third row is the convergence of the tabulated calculations, not of these:
there the orbital *space* differs at the same level as the shells, and the
gradients here are converged far below it. `aambs-nr.comparison.json` has
every shell of every element.

What reproduces the table, by class:

- H, Li, Na, K, Rb (²S) and N, P (⁴S): ROHF, with the closed shells divided by
  Roothaan's single-matrix canonicalisation (see above).
- He, Be, Ne, Mg, Ar, Ca, Zn, Kr, Sr, Cd, Xe: RHF.
- every other p-block element: the ground term alone, ²P, ³P, ³P, ²P across a
  row, averaged over its `M_L` components.
- transition metals: an average in the *complete* `(ns, (n−1)d)` active space
  of the ground term and one excited term — Sc ²D + ⁴F, Ti ³F + ⁵F, V ⁴F + ⁶D,
  Cr ⁷S + ⁵D, Mn ⁶S + ⁶D, Fe ⁵D + ⁵F, Co both ⁴F, Ni ³F + ³D, Cu ²S + ²D,
  Y ²D + ⁴F, Zr ³F + ⁵F, Nb ⁶D + ⁴F, Tc ⁶S + ⁶D, Rh ⁴F + ²D, Pd ¹S + ³D,
  Ag ²S + ²D, each term weighted equally — and the ground term alone for Mo
  (⁷S) and Ru (⁵F).

The four that differ:

- **Zn 4s and Xe 5p are repaired.** RHF reproduces every other shell of both
  atoms to round-off, so the tabulated doubly occupied space is the RHF one,
  and the defective shell lies entirely inside it: the tabulated Zn "4s" is
  `−0.638 1s + 0.079 2s + 0.534 3s + 0.550 4s` in the canonical shells and the
  Xe "5p" is `−0.627 2p − 0.020 3p + 0.449 4p + 0.636 5p`, each normalised.
  That is what an MCSCF leaves when a shell that is full in every state is put
  in the active space: its rotation into the other doubly occupied shells of
  its angular momentum is redundant and nothing fixes it. Here both atoms are
  plain RHF with every shell canonical, orthonormal to 3e-11; the regenerated
  Zn 4s and Xe 5p have squared overlap 0.302 and 0.404 with the tabulated
  ones.
- **Cd has the same defect in a form an orthonormality check cannot see.** Its
  tabulated shells are orthonormal and span the RHF space to 1e-13, but are
  not the canonical ones: the tabulated "4d" is `0.99502 4d + 0.09966 3d` — a
  rotation of 0.100 rad between a valence and a core shell — and the "5s"
  carries 0.7 % of the core s shells. Canonical here.
- **Ru is not reproduced.** No state average tried gives the tabulated 5s: ⁵F
  alone leaves 1.5e-4 on 5s and 3.5e-6 on 4d; ⁵F + ⁵P 2.2e-4 and 2.2e-7; ⁵F +
  ⁵D, ⁵F + ³F and ⁵F + ⁵D + ⁵P 3e-3 to 4e-3. The tabulated 5s is a converged
  orbital of some other average: it is normalised and orthogonal to 1s–4s to
  1e-10, and the s span differs by as much as the shell does. The file carries
  the ⁵F ground term. (Ru's tabulated 3p is also 1.4e-8 off in every run, with
  a norm off by 2.5e-6: a digit-level flaw of that entry.)
- **Ga–Kr use the corrected s exponents.** The three wrong ones are replaced
  by the well-tempered values, taken from the `WTBS` entry of the Basis Set
  Exchange bundle this repository ships, which agrees with every other K–Xe
  exponent of the table; with them Ga–Kr reproduce to 4e-10 or better, which
  confirms both the diagnosis and the values. The correction is data in the
  recipe (`exponent_overrides`).

So `aambs-nr` is not a file that changes nothing: it differs from `aambs` for
Zn, Cd, Xe and Ru, and where it agrees it agrees to the table's own precision
— the bonding tables of water and HCl are the same to the sixth decimal.
Checked by `check_aambs.py`: 54 elements, 376 shells, none failing; every atom
orthonormal to 3e-11; all converged, worst orbital gradient 7e-7, worst
departure of the optimiser's orbitals from exact radial equivalence 6e-11.

## `aambs-x2c` — scalar-relativistic, full valence

Tables 1–3 of Schoendorff, West, Schmidt, Ruedenberg, Wilson and Gordon,
*J. Phys. Chem. A* **121**, 3588 (2017), run with the spin-free one-electron
X2C Hamiltonian and a point nucleus. **Not IOTC**, which that paper used: both
decouple the one-electron Dirac Hamiltonian exactly and neglect the picture
change of the two-electron operator, but they are not identical in a finite
basis and nothing here measures the difference.

- p block: the ground term alone, as in the paper.
- transition metals, step one: the ground and excited terms of Table 1 in the
  union of the configurations it names (a range of `ns` occupations, not the
  complete active space — the paper is explicit that d⁹ is left out for Co),
  each term weighted equally.
- transition metals, step two: every term of `(n−1)dˣ nsʸ⁻¹ np¹` at the
  highest `M_S`, the first step frozen (Table 2), with the paper's two
  exceptions: d⁰s²p¹ for Y and d⁹s⁰p¹ for Pd.
- s block: ground state by ROHF or RHF; then `np`, and from K on `(n−1)d`,
  from the ²P and ²D (or ³P and ³D) terms with everything else frozen
  (Table 3).

`n_valence_orbitals` is 1 for H and He, 4 for Li–Ne, Na–Ar, Ga–Kr and In–Xe,
and 9 for K–Zn and Rb–Cd. The chemical core is the transcribed table's for
every element.

Where the paper can be read two ways: a term is the k-th lowest root of its
symmetry and the configuration it is named by is nominal (where the root found
is not dominated by that configuration the provenance says so — Zr's ³P holds
1.67 electrons in 5s where the label has 2, Rh's ²D 0.93 where it has 0);
Table 2 lists five terms for Ni's d⁸s¹p¹ and the configuration has six, all
averaged; Mo's step one is ⁷S and ⁵D as printed, though Cr has ⁵S as well. For
Pd the ³D root lies 0.064 hartree below ¹S in the averaged orbitals, so the
`free_atom` of Pd is ³D; the average is the same four terms either way.

**Primitives.** The exponents of `aambs.json` (even-tempered for H–Ar, where
the paper used well-tempered sets throughout), extended one function at a time
by the paper's rule, 1 microhartree (`tools/aambs/saturate_primitives.py`):
tight functions for every angular momentum the ground state occupies, diffuse
ones for the shells of step two, each candidate the next member of the atom's
own sequence. What was added, and the gain of every candidate, is in the
recipe and the provenance file. Three things to know:

- tight functions are needed everywhere under X2C with a point nucleus, not
  only for Rb–Xe as the paper reports for IOTC: the first tight s is worth
  8 (K) to 110 (Zn) microhartree. They matter for the energy and not for the
  shape of the shells — for Ar, eight more s and five more p move the shells
  by 1e-11 to 8e-9.
- **for Rb–Xe the 1 microhartree criterion is not met in s.** No exponent
  above 1e11 is added, because beyond that the X2C core Hamiltonian in double
  precision carries noise of the size being converged; that cap, not the
  criterion, ends the tight s series for Fe, Co, Ni, Zn and everything from Ga
  on. The recorded energies of Rb–Xe are above the point-nucleus limit of
  their basis by an estimated 6–45 microhartree.
- diffuse p functions for the empty `np` shell are indispensable (the first is
  worth 0.03–0.3 hartree for Na, K, Sc, Zn); three to five are needed.

**What it was checked against.** There is no external reference: the
relativistic GAMESS table (`aambsrel`) was not available and neither was the
paper's Supporting Information with its primitive sets. What stands behind
the set is that the same code reproduces the non-relativistic table; the
second routes above, which include the frozen second step; its own checks
(`check_aambs.py`: 54 elements, 408 shells, none failing, every atom
orthonormal to 1.5e-11, all converged, worst orbital gradient 3e-9); and one
published result it was not fitted to. Cuprous chloride at RHF/cc-pVTZ under
sf-X2C-1e, analysed with this set, gives the oriented quasi-atomic orbitals of
the paper's Figure 1B:

| | paper (IOTC, cc-pVTZ-DK) | here (sf-X2C-1e, cc-pVTZ) |
|---|---|---|
| σ bond order, occupations Cu / Cl | 0.76, 0.35 / 1.65 | 0.762, 0.352 / 1.648 |
| second σ | 0.31, 0.05 / 1.95 | 0.307, 0.048 / 1.952 |
| π (two) | 0.40, 0.08 / 1.92 | 0.400, 0.083 / 1.917 |
| Cu σ hybrid, % s / p / d | 72 / 26 / 2 | 70.9 / 26.8 / 2.3 |

and with the copper 4p left out (`aambs-nr`, non-relativistic) one σ bond of
order 0.675 where the paper's truncated analysis has 0.69. Scandium
monofluoride reproduces the paper's Figure 2 in kind and not to the digit: σ
0.71 and π 0.49 here against 0.68 and 0.45, and 0.65 and 0.43 against 0.61
and 0.38 without the 4p — every bond order 0.03–0.05 higher, the gain from the
4p shell the same. The cause was not found; the basis (a non-relativistic
contraction used under X2C) and the Hamiltonian are the two differences from
the paper's calculation. Nickel silicide needs a CASSCF wave function, which
the program does not run under sf-X2C-1e; it was not attempted.

No spin–orbit coupling, no two-electron picture change, no finite nucleus.

To regenerate either set (each element in its own process; up to 5 GB each
for Rb–Xe):

```bash
python3 tools/aambs/make_recipes.py
python3 tools/aambs/generate_aambs.py --recipe tools/aambs/recipes/nr.json \
        --out basis_sets/aambs/aambs-nr.json --compare basis_sets/aambs/aambs.json
python3 tools/aambs/saturate_primitives.py --recipe tools/aambs/recipes/sfx2c1e.json \
        --primitives basis_sets/aambs/aambs.json --elements 1-54
python3 tools/aambs/generate_aambs.py --recipe tools/aambs/recipes/sfx2c1e.json \
        --out basis_sets/aambs/aambs-x2c.json
python3 tools/aambs/check_aambs.py basis_sets/aambs/aambs-x2c.json \
        --provenance basis_sets/aambs/aambs-x2c.provenance.json
```

## `caambs` and `caambs-scf` — correlated, H–Ar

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
**valence** shells are the dominant natural shells in `caambs` and the
tabulated ones in `caambs-scf`. The **correlating** shells, in the companion file,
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
directions. `caambs` is the set with correlation in the minimal shells
themselves, its valence and correlating shells the natural orbitals of one
atomic density; on N2 and H2O at RI-MP2/cc-pVTZ it changes bond orders in the
fourth decimal and kinetic bond orders by about one kcal/mol in seventy-five
against `aambs`. `caambs-scf` keeps the tabulated valence shells: one minimal
basis for a Hartree–Fock and a correlated analysis of the same molecule, so
that a difference between the two is the wave function's and not the ruler's.
Its bonding tables are `aambs`'s to every digit printed. The owner chose which
of the two carries the unsuffixed name.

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
and the bonding tables of N2 and H2O at RI-MP2/cc-pVTZ with `aambs`,
`caambs-scf` and `caambs` side by side.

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
        --set caambs
python3 tools/aambs/generate_caambs.py --install tools/aambs/data/caambs.work.json \
        --set caambs-scf --install-minimal table
```
