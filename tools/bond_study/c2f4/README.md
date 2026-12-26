# The energy of formation of C2F4

Decks for one machine with 104 cores and 512 GB. The table that is wanted is the
resolution of C2F4's energy of formation (Del Angel Cruz, Gordon and Ruedenberg,
JACS 147, 42262 (2025)) in that paper's basis, 6-311++G(3df,3pd), with electrons let
out of the twelve fluorine lone pairs. The full valence space has 18 billion
determinants, so a run allows at most `h` holes in the lone pairs instead, and holds
each lone pair to its own atom (`lone_pair_partition: "atomic"`).

In this order:

1. [Build](#1-build).
2. [STO-3G sizing runs](#2-sto-3g-how-many-holes), which decide how many holes are
   enough, and nothing else.
3. [The geometry](#3-the-geometry), in the paper's basis. It has been run and is in the
   kit as `c2f4_paper_opt.xyz`, so this step can be left out.
4. [The production runs](#4-production), in the paper's basis at that geometry.

then [what to look at](#5-what-to-look-at-in-an-output), [after a kill](#6-after-a-kill)
and [what to send back](#7-send-back).

| Deck | Basis | Holes | Lone pairs | Core | Determinants |
|---|---|---|---|---|---|
| `c2f4_sto3g_h0_energy` | STO-3G | 0 | full | held | 853,776 |
| `c2f4_sto3g_h2_atomic` | STO-3G | 2 | on their atoms | held | 169,117,344 |
| `c2f4_sto3g_h2_energy` | STO-3G | 2 | chosen by the energy | held | 169,117,344 |
| `c2f4_sto3g_h3_atomic` | STO-3G | 3 | on their atoms | held | 879,551,904 |
| `c2f4_sto3g_h3_energy` | STO-3G | 3 | chosen by the energy | held | 879,551,904 |
| `c2f4_sto3g_h4_atomic` | STO-3G | 4 | on their atoms | held | 2,927,242,164 |
| `c2f4_paper_opt` | paper's | 0 | full | relaxed | 853,776 |
| `c2f4_paper_h0_relaxed` | paper's | 0 | full | relaxed | 853,776 |
| `c2f4_paper_h0_frozen` | paper's | 0 | full | held | 853,776 |
| `c2f4_paper_h2_atomic` | paper's | 2 | on their atoms | held | 169,117,344 |
| `c2f4_paper_h3_atomic` | paper's | 3 | on their atoms | held | 879,551,904 |
| `c2f4_paper_h4_atomic` | paper's | 4 | on their atoms | held | 2,927,242,164 |

The Hartree-Fock core is held only where a lone pair may have a hole, which would
otherwise leave the core undetermined, and in the zero-hole partners of those runs.

**Why not STO-3G throughout.** T of an energy of formation is `-E` at the minimum of a
wave function that is also stationary when it is scaled as a whole. A minimal basis
of fixed exponents is not, at any geometry: with no hole T of formation is -2334
millihartree at `c2f4.xyz`, the wrong sign, for an E of -675. From Hartree-Fock atoms it
is -2351 there and -2742 at the STO-3G minimum, and at the same `c2f4.xyz`, which is no
minimum of either, `-V/T` of formation is 1.51 in 6-31G and 1.76 in cc-pVDZ, where it is
to be 2. In the paper's basis at its own minimum it is 2.06 (section 3). The number of
determinants does not depend on the basis, so STO-3G still says what holes cost and buy.

### The free atom

Every deck that makes a table has `"free_atom": "mcscf_cartesian"`: the full valence
MCSCF of the atom's ground term, averaged over its orbital components, in the Cartesian
form of its basis functions. It reproduces the free atoms of the paper's Table 2, and with
it E, T and V of formation of ethane are the paper's to 1 millihartree. The first two
rows, promotion and orbital modification, and the total are measured from the free atom.
The program's default, `"uhf"`, is another atom, and `"mcscf"` is the paper's kind in the
functions the molecule has. CF2 (1.32 Angstrom, 104.5 degrees) in the paper's basis with
two holes, in millihartree:

| `free_atom` | Promotion, E and T | Orbital modification, E and T | Energy of formation, E and T |
|---|---|---|---|
| `"mcscf_cartesian"` | 543.8, -378.1 | 1170.1, 2521.5 | -346.4, 291.7 |
| `"mcscf"` | 543.2, -376.3 | 1165.4, 2503.0 | -351.7, 275.0 |
| `"uhf"` | 543.2, -411.0 | 1166.4, 2534.7 | -350.7, 272.0 |

The check on `-V/T` in section 5 rests on it too. T + E of an atom is zero only as far as
its basis lets it be, and so is T + E of formation at the molecule's minimum. Measured,
`c2f4_paper_h0_relaxed` at the geometry of section 3, in millihartree:

| `free_atom` | E of formation | T | V | T + E | `-V/T` |
|---|---|---|---|---|---|
| `"mcscf_cartesian"` | -764.224 | 724.331 | -1488.555 | -39.9 | 2.0551 |
| `"mcscf"` | -774.833 | 690.962 | -1465.795 | -83.9 | 2.1214 |
| `"uhf"` | -772.896 | 685.046 | -1457.941 | -87.9 | 2.1282 |

The Cartesian atoms come closest, and none gives 2: this basis leaves 40 millihartree of
the virial theorem open in C2F4, where it left 4 in ethane.

**It does not enter `E(ORMAS-SCF)`**, so the choice of holes in section 2 does not depend
on it, and an STO-3G run made before the decks had this line stands for that. The other
rows of its table stand as well. To have the first two and the total again from another
atom, change the line and run the deck again in the same directory: it starts from its
`.orb` file. **That is not free.** The minimum is proved again and the lone pairs are tried
again, which is two fifths to a half of a run with holes: HOF with two took 160 CI products
for the first run's 401, and 383 for 779 at a fixed CI vector. With no hole it took 2
minutes for 8.5. So decide on the atom before three or four holes. For C and F the atoms
themselves take seconds.

## 1. Build

`feat/bond-formation-study`, with gfortran and MKL:

```bash
git clone https://github.com/JorgeG94/metalquicha && cd metalquicha
git checkout feat/bond-formation-study
source /opt/intel/oneapi/setvars.sh        # or `module load`: sets MKLROOT
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMQC_ENABLE_MPI=OFF \
      -DMQC_ENABLE_DLFIND=ON \
      -DCMAKE_Fortran_COMPILER=gfortran -DMQC_BLA_VENDOR=Intel10_64lp
cmake --build build -j 32
ldd build/mqc | grep -E "mkl|omp|dlfind"
./build/mqc --version                       # the features line has to name dlfind
ctest --test-dir build -R "ormas|davidson|mcscf|ci_transform|atomic" --output-on-failure
```

- `MQC_ENABLE_DLFIND` is the geometry optimizer, which is off by default. The
  configure step clones it.
- `Intel10_64lp` is MKL's **LP64** interface over its **threaded** layer. The `ldd`
  line should show one OpenMP library, `libgomp`; `libiomp5` or `libomp` beside it is
  two runtimes and wrong answers. How many threads MKL may use is set for each kind
  of run below: one in STO-3G, more in the paper's basis, where a run with holes
  diagonalises a matrix of 4896 rows once for every round of an orbital step.
- Not `Intel10_64ilp`. The program hands the BLAS 32-bit integers, and none of them is
  a number of determinants.
- gfortran and not `ifx`: the CI solver's sums are compensated, and Intel's default
  floating-point model is allowed to take that out.

Without MKL, `-DMQC_BLA_VENDOR=OpenBLAS`, with `MKLROOT` unset. An OpenBLAS has to be
built for at least 104 threads (`NUM_THREADS`).

Then, in the shell every run starts from:

```bash
export OMP_NUM_THREADS=104       # one for each physical core
export OMP_PLACES=cores
export OMP_PROC_BIND=close
export OMP_STACKSIZE=64M
export MKL_NUM_THREADS=1         # see section 4 for the paper's basis
export GFORTRAN_UNBUFFERED_PRECONNECTED=y   # the log as it is written, not in blocks
ulimit -s unlimited
MQC=../../../build/mqc           # from this directory
```

**Say how much memory a job has** if it runs under a batch system. Add it to the deck,
in gigabytes and 20 to 30 under what was asked of the scheduler, and at most 480 here:

```json
"system": {"memory_gb": 480, "logger": {"level": "Verbose"}}
```

Without it a run plans on 95 per cent of what the machine has free, or of what the
job's control group has left where the kernel lets it be read; the line `memory at the
peak` says which. A scheduler that keeps its limit elsewhere cannot be seen, and kills
the job hours later. The plan is of the CI alone, is made once, before the first
vector, and holds for the whole run. What does not fit is refused then, with the
number it needs. Run one deck at a time.

The figure is a limit and not a request. A run plans the same with it as without, so one
that needs less can be given less. On 104 threads, in GB:

| Deck | plans, with `memory_gb` 480 or without | least `memory_gb` it runs with |
|---|---|---|
| any `h0`, `opt` | 2 | 2 |
| `sto3g_h2_atomic` | 62 | 35 |
| `sto3g_h2_energy` | 211 | 70 |
| `sto3g_h3_atomic` | 288 | 148 |
| `sto3g_h3_energy` | 330 | 331 |
| `sto3g_h4_atomic` | 449 | 450 |
| `paper_h2_atomic` | 212 | 36 |
| `paper_h3_atomic` | 337 | 155, see [four holes](#four-holes) |
| `paper_h4_atomic` | 473 | 473 |

Less than what it plans costs iterations and no accuracy: three molecules in 6-31G with
two holes ended on the same energy to the last digit from the least memory up, within
three per cent of the CI products.

## 2. STO-3G: how many holes

Holding a lone pair to its atom costs energy, and holes bring that down. With one hole
over C2F4's twelve lone pairs it was 93 millihartree, which made the table useless. In
CF4, with twelve as well, it is 18.6 with two and 3.0 with three. Each `_atomic` deck
but the last has an `_energy` partner that lets the energy choose, and the cost is the
difference of the two `E(ORMAS-SCF)`.

```bash
$MQC c2f4_sto3g_h0_energy.json >> c2f4_sto3g_h0_energy.log 2>&1     # minutes
nohup $MQC c2f4_sto3g_h2_atomic.json >> c2f4_sto3g_h2_atomic.log 2>&1 &
```

then `h2_energy`, `h3_atomic`, `h3_energy`. If the cost is **under 10 millihartree**
with two holes, two are enough and three are the check on it. If it is more, three are
needed. `h4_atomic` says what the energy and the table still change by from three holes,
and is worth its hours only if three cost more than a few millihartree. Four holes can be
followed into the paper's basis on 512 GB, for days (section 4).

| Deck | CI memory at the peak | Time | |
|---|---|---|---|
| `h0_energy` | under 1 GB | minutes | |
| `h2_atomic` | 62 GB | 0.3 to 1.5 h | |
| `h2_energy` | 211 GB, 70 at the least | 1 to 4 h | |
| `h3_atomic` | 288 GB | 1.5 to 7 h | |
| `h3_energy` | 330 GB | 6 to 24 h | |
| `h4_atomic` | 449 GB | 7 to 40 h | six vectors in the CI solver for its usual 16 |

The memory is what the program counts for 104 threads. **Four holes fit with little to
spare**: from 441 in the `available` column of `free -g`, and from 487 with a seventh
vector (496 GB). The times are counted arithmetic at a speed-up of 35 to 75 over one
core. Nothing above one hole has been run to its end in C2F4, and nothing on more than
four cores.

**The first table tells the time.** Each CI solve prints a row for every product of the
Hamiltonian, whose last column is its seconds. Let `t` be the usual value in the first
table of `h2_atomic`. The run is about `350 t`: one hole took 234 products to settle, and
trying the lone pairs afterwards (`lone pairs turned a little, to see whether they come
back`) takes half as many again. Three holes cost 5 to 7 times as much a row and four 17
to 29:

| `t` | `h2_atomic` | `h3_atomic` | `h4_atomic` |
|---|---|---|---|
| 3 s | 20 min | 1.8 h | 8 h |
| 6 s | 35 min | 3.5 h | 16 h |
| 12 s | 1.2 h | 7 h | 1.3 days |

Above 20 s something is wrong with the threads: `top` should show the process at close
to 10400 per cent.

**Try 52 threads against 104 before the long runs.** Past one socket the gain is in
doubt: a product reads the CI vector from all over the memory, its threads' buffers are
added up in a time that grows with their number, and none of it has been run on two
sockets. Let `h2_atomic` print ten rows, stop it, move its `.orb` file away, and do the
same with

```bash
OMP_NUM_THREADS=52 numactl --cpunodebind=0 --interleave=all $MQC c2f4_sto3g_h2_atomic.json
```

(`lscpu` says which cores are which node.) Keep the faster. Fewer threads also need less
memory: 13 GB with four holes.

## 3. The geometry

**It is in the kit**, `c2f4_paper_opt.xyz`, from this deck on four cores: ten gradients,
two hours, from the cc-pVDZ minimum below.

| paper's basis, no hole, core relaxed | |
|---|---|
| C-C | 1.33076 Angstrom |
| C-F | 1.31811 Angstrom |
| F-C-C | 123.554 degrees |
| E | -473.760636910086 hartree |
| largest component of the gradient | 8.4e-7 hartree/bohr |

D2h symmetry is not asked for, and was kept to 2e-9 Angstrom. **Every production deck
reads `c2f4_paper_opt.xyz`** and refuses to start without it.

To make it again, as a check of the build:

```bash
nohup $MQC c2f4_paper_opt.json >> c2f4_paper_opt.log 2>&1 &
```

It starts from `c2f4.xyz` (C-C 1.31, C-F 1.32 Angstrom, F-C-C 123.5 degrees, round
numbers near experiment) and follows the gradient of the zero-hole wave function with
its core relaxed; with the core held there is no gradient. When it has finished,

```bash
head -2 output_c2f4_paper_opt_optimized.xyz   # has to say `converged`, not `NOT CONVERGED`
```

and its energy should be the one above to 1e-8 hartree and its lengths to 1e-4
Angstrom. `output_c2f4_paper_opt_optimization.json` has the same as `converged`,
`final_energy` and `final_gradient_max`, with the whole path.

**The tolerance** is 1e-5 hartree/bohr on the largest component, for the default 4.5e-4.
Away from a minimum `2T + V` is minus the sum of every nucleus's position times the
gradient there, so what is left of the gradient goes into the virial ratio: up to some
20 millihartree at the default and under 0.5 at 1e-5, for an energy of formation near
-750. `orbital_convergence` is 1e-7, so that the gradient is good to that.

The deck was run in cc-pVDZ as well, from `c2f4.xyz`: ten gradients, to a largest
component of 5e-7.

| cc-pVDZ, no hole | C-C | C-F | F-C-C | E |
|---|---|---|---|---|
| this deck, core relaxed | 1.33345 | 1.32994 | 123.534 | -473.608170 |
| by energies alone, core held | 1.33345 | 1.32995 | 123.534 | -473.608138 |

There `-V/T` of formation is 1.935 with the core relaxed and 1.926 with it held, from 1.76
at `c2f4.xyz`, all from Hartree-Fock atoms. What is missing from 2 is the basis. (From the
Cartesian atoms it would be some 1.7: in cc-pVDZ those have more functions than the
molecule by an s on every atom, which the paper's basis has less need of.)

**The geometry is the minimum of the zero-hole wave function, and not of the ones with
holes.** Those have no gradient here. **`-V/T` of formation is not 2 there in this basis,
and that is measured and no fault of a run:**

| at `c2f4_paper_opt.xyz`, Cartesian atoms | E(ORMAS-SCF) | E of formation | T | V | `-V/T` |
|---|---|---|---|---|---|
| `c2f4_paper_h0_relaxed` | -473.760636910086 | -764.224 | 724.331 | -1488.555 | 2.0551 |
| `c2f4_paper_h0_frozen` | -473.760600875004 | -764.188 | 752.189 | -1516.377 | 2.0160 |

The gradient is under 1e-6 and the wave function is variational, so the 40 millihartree
by which T misses `-E` are the basis, whose exponents are fixed. For scale: the
molecule's Hartree-Fock energy at this geometry has a `-V/T` of 2.0013, which is 600
millihartree of T + E in 473 hartree, and the paper's carbon atom misses by 8. Ethane in
this basis missed by 4 in its energy of formation. Holding the core moves T and V by 28
where it moves the energy by 0.04, as it moved them by 22 in ethane. In the hole runs
`-V/T` differs from the 2.016 of `h0_frozen` by how far their own minimum is, which is a
result to report.

## 4. Production

```bash
export MKL_NUM_THREADS=104       # MKL keeps to one inside the program's own threads
nohup $MQC c2f4_paper_h0_relaxed.json >> c2f4_paper_h0_relaxed.log 2>&1 &
```

then `h0_frozen`, `h2_atomic` and `h3_atomic`, and `h4_atomic` if section 2 asks for it.

- `h0_relaxed`: the whole table at the level the geometry belongs to. Start with it:
  it is short, and touches all the others do but a CI with holes.
- `h0_frozen`: the same with the core held, the partner of the hole runs. What
  changes from here to `h2_atomic` is the holes and the atomic lone pairs.
- `h2_atomic`, `h3_atomic`: the tables that are wanted. Section 2 says which.

**Memory, in GB, on 104 threads**, for 234 basis functions and 30 occupied and active
orbitals:

| | `opt`, `h0_*` | `h2_atomic` | `h3_atomic` | `h4_atomic` |
|---|---|---|---|---|
| CI | under 1 | 212 | 337 | 473 |
| CI, at the least | under 1 | 36 | 154 | 473 |
| CI, at the least with coupled steps | | 71 | 337 | 1082 |
| beside it, AO integrals held throughout | 6 | 6 | 6 | 6 |
| beside it, MO blocks, orbital Hessian | 2 | 4 | 4 | 4 |
| instead of it, before every orbital step | | 151 | 191 | 235 |

### Four holes

In STO-3G the only orbitals outside the active space are the core, so holding the core
and the lone pairs leaves the energy no rotation to decide. Here there are 204 virtual
orbitals. The orbitals and the CI vector are stepped together, and a step holds at least
45 CI vectors: 1082 GB with four holes. **What does not fit is stepped at a fixed CI
vector instead**, which holds 19, and the log says so in its first lines:

```
the orbitals are stepped at a fixed CI vector and not together with it: coupled steps need 1081.65 GB of the 480.00 GB there are
```

It ends in the same place, held to the same thresholds: CF4 with two holes in 6-31G on
-435.609943480525 for -435.609943480457, after 30 macro-iterations for 28 and 635 CI
products for 440 and 73 transition densities. No CI vector follows the orbitals there, so
whether they are at a minimum is found by turning them a little some 15 ways and solving
the CI at each. That is the `curvature` in the line where the gradient has vanished, and
about half of the products. `the gradient has vanished at a saddle point` there is not a
fault.

**What it costs beside coupled steps** differs from molecule to molecule. In 70 pairs of
runs on small molecules, in cc-pVDZ and 6-311++G(2d,2p), 64 took 1.1 to 2.1 times the CI
products. Two things make it more:

- A saddle on the way. Formaldehyde with two holes meets one in a basis with polarization
  functions, and took 2.1 to 4.2 times the products and 64 to 85 macro-iterations for 33.
- A minimum that is nearly flat, which takes many turns to tell from a saddle. CH2F2 with
  two holes has a lowest curvature of 1.5e-3, met no saddle, and took 2994 products for
  686, 2418 of them on the curvature.

Neither can be told beforehand for C2F4. The paper's decks with holes allow 300
macro-iterations for the usual 100. **A run that reaches the limit is not lost**: it says
`Raise keywords.mcscf.max_macro_iter`, and the same command goes on from its `.orb` file.

`h4_atomic` needs 473 GB on 104 threads and 460 on 52, of the machine's 512 GiB, 550 GB.
Beside them come the 6 GB of integrals, some 2 GB of matrices and the program, so **480 GB
have to be free, and `free -g` should have 464 or more in `available`**: without
`memory_gb` the plan goes by 95 per cent of that. With it, give 480 and see that the job
has 495. On 52 threads 451 in `available` are enough, and with less it cannot be run. The
orbital Hessian's buffers, 142 GB on 104 threads, are there between the CI
solves, when four CI vectors are, and do not add to it.

It can start from three holes, `cp c2f4_paper_h3_atomic.orb c2f4_paper_h4_atomic.orb`,
which saves a part of the way (section 6). `"coupled_steps": false` in the `ormas` block
asks for these steps where the others would fit, with three holes in 154 to 295 GB, and
no gain in time to be expected.

The 6 GB are one array of 27,495 by 27,495 orbital pairs. One zero-hole gradient has been
run in this basis, at `c2f4.xyz`: it came to 8 GB in all, on two threads. **The plan does
not count what is beside the CI.** It leaves aside the 5 per cent it does not plan on, 25
GB, but nothing where the deck has `memory_gb`, so give that 20 to 30 less than the job
has. The last row is the orbital Hessian at a fixed CI vector: every thread holds the
two-electron integrals of 48 rotations while it is built, 1.36 GB, so 142 on 104 threads
and 71 on 52. The step's vectors do not exist then, and it adds to four to seven CI
vectors and not to the peak. Where that is more than there is, fewer threads build it, and
the log says how many: `h2_atomic` with `memory_gb` 100 takes 66.

**Time.** A CI product costs what it costs in STO-3G, since the determinants are the
same, and a run that steps the orbitals takes more of them: CF4 with two holes took 239
products in STO-3G and 440 in 6-31G, with 73 transition densities at two or three
products' time each. So count on `700 t` for two holes, with the `t` of section 2, and on
five to seven times that for three. Four holes are stepped at a fixed CI vector: 1.4 to 2
times CF4's 440 products and a density for each of some 60 CI solves, `800 t` to `1000 t`,
each 17 to 29 times as long, and a fifth more for the smaller subspace of its CI solver.
With a saddle or a flat minimum on the way it can be `2200 t`, the last column:

| `t` | `h2_atomic` | `h3_atomic` | `h4_atomic` | `h4_atomic`, at the worst |
|---|---|---|---|---|
| 3 s | 35 min | 3 to 4 h | 14 to 29 h | 2.7 days |
| 6 s | 1.2 h | 6 to 8 h | 1.1 to 2.4 days | 5.3 days |
| 12 s | 2.3 h | 12 to 16 h | 2.3 to 4.8 days | 11 days |

On top, the orbital Hessian's 4896 rows are diagonalised once a round, some hundred rounds
a run: by operation count half a minute to a minute each on one MKL thread, an hour or
two with 103 cores idle, which is why MKL is given its threads here. Expect 1 to 5 h for
two holes, 4 to 30 for three and half a day to five days for four, twice that if it is one
of the hard ones. No run with holes has
been made in this basis, and none with four in any. A killed one goes on from its `.orb`
file (section 6).

The optimisation is ten gradients and a zero-hole table one CASSCF. On two threads a
table took 8.5 minutes, and 2 more from another free atom out of its `.orb` file; on
four the optimisation took two hours. So these are minutes each on 104.

## 5. What to look at in an output

- **`virial ratio of formation`**, `-V/T`, under the table. 2.0551 for `h0_relaxed` and
  2.0160 for `h0_frozen`, with the energies of section 3 to 1e-8 hartree: these two are
  the check of the build and the geometry before a run with holes. They are not 2
  because of the basis (section 3). For the runs with holes see there too.
- **The cost of the atomic split**, `E(ORMAS-SCF)` of an `_atomic` run less that of its
  `_energy` partner. Only STO-3G has the partners.
- **`lone pairs held: the energy still changes by up to`**: the slope that is left as a
  lone pair turns into a bond. It is no error, and falls as holes are added.
- **`and they came back`** at the end of an optimisation with atomic lone pairs: the
  lone pairs were turned a little and settled where they had been. `that was no place to
  rest` on the way is the same test finding a false minimum and going on.
- **The same rows for like atoms.** With lone pairs held to their atoms the minimum can
  have less symmetry than the molecule: formaldehyde with two holes does in
  6-311++G(2d,2p), 1.8 millihartree under the symmetric point, and the orbital
  modification of its two hydrogens is 552 and 108 millihartree. The four fluorines and
  the two carbons should agree to 0.01. If they do not, the total rows stand and those of
  single atoms are one of several equal choices.
- **Warnings.** `did not reach` or `did not settle` is no result: the run had its 300
  macro-iterations. Run the deck again and it goes on (section 6).
- **`stopped improving`** is no result either, and not a fault of the deck. A step that
  should have lowered the energy raised it by more than the energy is uncertain by, and so
  did shorter ones. With lone pairs on their atoms that uncertainty is 1e-10 hartree or so,
  from the angles that hold them, and not rounding alone. **Run the same deck again**: it
  starts from the `.orb` file with steps of any length allowed. **Do not raise
  `orbital_convergence`**, since the table is first order in what is left of the gradient.
  If it stops at the same place a second time, send the log.
- `the bonding analysis could not run` is a good energy without a table, and the line says
  why.
- A finished run ends with the table `resolution of the energy of formation` and
  `Total processing time`.

## 6. After a kill

Every deck but the optimisation has a `checkpoint`: `<deck>.orb` holds the orbitals and
is replaced at the start of every macro-iteration, though not while the lone pairs are
being tried, when it has the state the run would go back to. **Run the same command
again**, in the same directory. The log then has `starting from the orbitals of ...`.
What is lost is the CI solve that was running and up to one more, 20 to 40 rows of the
table each, or the trial. If the job died in the analysis, the orbitals are the converged
ones.

To start again from Hartree-Fock, move the `.orb` file away. Three holes can start from
two in the same basis,

```bash
cp c2f4_paper_h2_atomic.orb c2f4_paper_h3_atomic.orb
```

which saves some of the iterations. The log notes that the file is of a run with other
limits, because the minimum found that way need not be the one a fresh start finds: two
holes in water from the file of one ended 1.6e-6 hartree lower. An `_atomic` run takes an
`_energy` run's file too, with a note. A file of another basis or geometry is refused.

**The optimisation has no checkpoint and starts over.** Its log prints every
geometry it computed at, under `Coordinates in Angstroms`: put the last in a file such as
`c2f4_paper_start.xyz`, name that in the deck, and it goes on from there.

## 7. Send back

For every deck that was run, whether it finished or not:

- `c2f4_*.log`
- `output_c2f4_*.json` and `output_c2f4_paper_opt_*.xyz`
- `c2f4_paper_opt.xyz`
- `c2f4_*.orb`

and `lscpu > machine.txt; free -g >> machine.txt; git rev-parse HEAD >> machine.txt`.
They are small.
