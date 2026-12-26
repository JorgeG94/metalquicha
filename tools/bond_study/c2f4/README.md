# C2F4 with two, three and four lone-pair holes

Decks for one machine with 104 cores and 512 GB. The molecule is C2F4 in
STO-3G at the geometry of `c2f4.xyz`, the one the DMRG runs use: C-C 1.31 and C-F
1.32 Angstrom and an F-C-C angle of 123.5 degrees, round numbers near experiment and
not the minimum of the zero-hole wave function (see
[the geometry](#the-geometry-is-an-open-choice)). The twelve fluorine lone pairs are
one subspace, which may lose at most `h` electrons, and the other twelve orbitals are
the second. The Hartree-Fock core is held in all of them.

| Deck | Holes | Lone pairs | Determinants |
|---|---|---|---|
| `c2f4_h0_energy.json` | 0 | no hole, so full | 853,776 |
| `c2f4_h2_atomic.json` | 2 | held to their atoms | 169,117,344 |
| `c2f4_h2_energy.json` | 2 | chosen by the energy | 169,117,344 |
| `c2f4_h3_atomic.json` | 3 | held to their atoms | 879,551,904 |
| `c2f4_h3_energy.json` | 3 | chosen by the energy | 879,551,904 |
| `c2f4_h4_atomic.json` | 4 | held to their atoms | 2,927,242,164 |
| `c2f4_h4_energy.json` | 4 | chosen by the energy | 2,927,242,164 |

The `_atomic` decks make the tables. The `_energy` ones say what holding the lone
pairs to their atoms costs, by the difference of the two `E(ORMAS-SCF)`.

**The `_atomic` decks need `keywords.mcscf.ormas.lone_pair_partition`**, which is
on `feat/ormas-atomic-lone-pairs`. A build without it refuses them by that key
before it computes anything.

## What to expect

Memory is what the program counts itself, for 104 threads, and prints before it
starts. Times are a range from counted arithmetic and four-core timings, for a
speed-up of 35 to 75 over one core. Nothing above one hole has been run to the end
in C2F4, and nothing on more than four cores.

| Deck | Peak memory | Time | |
|---|---|---|---|
| `h0_energy` | under 1 GB | minutes | |
| `h2_atomic` | 60 GB | 0.2 to 1 h | go or no-go, see below |
| `h2_energy` | 210 GB | 1 to 4 h | |
| `h3_atomic` | 281 GB | 1 to 5 h | |
| `h3_energy` | 331 to 500 GB | 6 to 24 h | |
| `h4_atomic` | 473 GB | 5 to 30 h | with 7 vectors in the CI solver for its usual 16 |
| `h4_energy` | 1058 GB | none | refused in its first second on 512 GB |

Run one at a time. If the machine has less free than a run needs, it stops at once
and says how much it wanted. `h4_atomic` needs at least 420 in the `available`
column of `free -g`, and gets its seven vectors from 465.

**Under a batch system, say how much memory the job has.** Add it to the deck, in
gigabytes and a little under what was asked of the scheduler:

```json
"system": {"memory_gb": 480, "logger": {"level": "Verbose"}}
```

Without it a run plans on 95 per cent of what the machine has free, or of what the
job's control group has left where the kernel lets it be read, and the line `memory
at the peak` says which of the two it went by. A scheduler that counts a job's
memory itself, or keeps its limits elsewhere, cannot be seen, and kills the job hours
later instead. The plan is made once, before the first vector, and holds for the
whole run: nothing is refused for memory after it.

## The geometry is an open choice

The virial argument of the paper this study follows (Del Angel Cruz, Gordon and
Ruedenberg, JACS 147, 42262 (2025)) is for the energy of formation at the wave
function's own equilibrium geometry, where T = -E and V = 2 E. `c2f4.xyz` is not
that, and `c2f4_h0_min.xyz` is the D2h minimum of the zero-hole wave function of
`c2f4_h0_energy.json`, STO-3G with its core held. No deck uses it. Which of the two
the production runs take has not been decided; to use the second, change `xyz` in the
deck and start without the other geometry's `.orb` file, which would be refused.

| Zero holes | `c2f4.xyz` | `c2f4_h0_min.xyz` |
|---|---|---|
| C-C, Angstrom | 1.3100 | 1.3733 |
| C-F, Angstrom | 1.3200 | 1.4011 |
| F-C-C, degrees | 123.50 | 123.44 |
| E, hartree | -467.058908 | -467.089696 |

Energy of formation, in millihartree:

| | `c2f4.xyz` | | | `c2f4_h0_min.xyz` | | |
|---|---|---|---|---|---|---|
| | E | T | V | E | T | V |
| configurational promotion | 576.7 | -620.0 | 1196.7 | 486.0 | -565.6 | 1051.5 |
| orbital modification | 1457.7 | -982.2 | 2439.9 | 1100.5 | -1132.7 | 2233.2 |
| antisymmetry exclusion | 5726.7 | 8672.8 | -2946.1 | 4600.7 | 7320.7 | -2719.9 |
| Coulombic interaction | -4037.7 | | -4037.7 | -3242.2 | | -3242.2 |
| intra-atomic energy change | 885.6 | 1062.3 | -176.6 | 1060.9 | 1009.4 | 51.5 |
| Coulombic interaction change | 8.0 | | 8.0 | -137.9 | | -137.9 |
| interference | -5333.1 | -10484.0 | 5150.9 | -4614.9 | -9373.6 | 4758.6 |
| energy of formation | -716.1 | -2351.1 | 1635.0 | -746.9 | -2741.7 | 1994.8 |
| **T + E, zero by the virial theorem** | | **-3067.2** | | | **-3488.6** | |

**The minimum does not mend the virial theorem here.** T of formation has the wrong
sign at both geometries, and T + E is a little further from zero at the minimum. The
theorem needs a wave function that is also stationary when it is scaled as a whole,
and a minimal basis of fixed exponents (with its core held besides) is not, at any
geometry. So in STO-3G the choice is one of comparison, not of whether the theorem
holds. It moves single rows by up to 1.1 hartree in E.

## Build

Check out `feat/bond-formation-study` once both `feat/ormas-atomic-lone-pairs` and
`feat/ormas-large-ci-readiness` are merged into it. `git log --oneline | head`
should show both. With gfortran and MKL:

```bash
git clone https://github.com/JorgeG94/metalquicha && cd metalquicha
git checkout feat/bond-formation-study
source /opt/intel/oneapi/setvars.sh        # or `module load`: sets MKLROOT
cmake -B build -DCMAKE_BUILD_TYPE=Release -DMQC_ENABLE_MPI=OFF \
      -DCMAKE_Fortran_COMPILER=gfortran -DMQC_BLA_VENDOR=Intel10_64lp_seq
cmake --build build -j 32
ldd build/mqc | grep -E "mkl|omp"
ctest --test-dir build -R "ormas|davidson|mcscf|ci_transform" --output-on-failure
```

- `Intel10_64lp_seq` is MKL's **LP64** interface over its **sequential** layer
  (`libmkl_gf_lp64`, `libmkl_sequential`, `libmkl_core`), and what the build takes
  by itself where `MKLROOT` is set. The `ldd` line should show those and one
  OpenMP library, `libgomp`; `libiomp5` or `libomp` beside it is two runtimes and
  wrong answers.
- Not `Intel10_64ilp`. The program hands the BLAS 32-bit integers, and none of
  them is a number of determinants, so the four-hole run does not need ILP64.
- Sequential, because every large multiply here is already split over the
  program's own threads. The threaded layer (`Intel10_64lp`) gives the same: MKL
  goes sequential inside a parallel region.
- gfortran and not `ifx`: the CI solver's sums are compensated, and Intel's
  default floating-point model is allowed to take that out.

Without MKL, `-DMQC_BLA_VENDOR=OpenBLAS` instead, with `MKLROOT` unset. An OpenBLAS
has to be built for at least 104 threads (`NUM_THREADS`), or it stops or slows when
that many call it.

## Settings

```bash
export OMP_NUM_THREADS=104       # one for each physical core
export OMP_PLACES=cores
export OMP_PROC_BIND=close
export OMP_STACKSIZE=64M
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1    # for OpenBLAS
ulimit -s unlimited
```

**Try 52 against 104 before the long runs.** Past one socket the gain is in doubt:
a product reads the CI vector from all over the memory, its threads' buffers are
added up in a time that grows with their number, and none of it has been run on two
sockets. Start `h2_atomic`, let it print ten rows of its first CI table, stop it,
move its `.orb` file away, and do the same with

```bash
OMP_NUM_THREADS=52 numactl --cpunodebind=0 --interleave=all $MQC c2f4_h2_atomic.json
```

(`lscpu` says which cores are which node.) Compare the `time` columns and keep the
faster. The long vectors are written first by all the threads, so their pages lie on
both sockets without `numactl`; `numactl --interleave=all` with 104 threads is a
third thing to try, not a recommendation.

## Run

From this directory, in this order:

```bash
MQC=../../../build/mqc
$MQC c2f4_h0_energy.json >> c2f4_h0_energy.log 2>&1
nohup $MQC c2f4_h2_atomic.json >> c2f4_h2_atomic.log 2>&1 &
```

then `h2_energy`, `h3_atomic`, and `h4_atomic` or `h3_energy`.

### The two-hole run decides the rest

**The time.** Each CI solve prints a table with a row for every product of the
Hamiltonian, and its last column is the seconds that row took. Take the usual value
in the first table, `t`. The whole of `h2_atomic` is about `270 t`. Three holes cost
5 to 7 times as much a row and four 17 to 29 times:

| `t` | `h2_atomic` | `h3_atomic` | `h4_atomic` |
|---|---|---|---|
| 3 s | 15 min | 1.5 h | 7 h |
| 6 s | 30 min | 3 h | 14 h |
| 12 s | 1 h | 6 h | 1.2 days |

Above 20 s something is wrong with the threads: check that `top` shows the process
at close to 10400 per cent, and that the BLAS is held to one thread.

**The chemistry.** Subtract `E(ORMAS-SCF)` of `h2_energy` from that of `h2_atomic`.
With one hole it was 93 millihartree, which made the table useless. In CF2 it fell
from 20 to 2.6 with a second hole over six lone pairs, and in CF4, which has twelve
as C2F4 has, it is 18.6 with two and 3.0 with three. So expect to need three. If it
is under 10
millihartree here, the two-hole table can be read and three holes are the check on
it. If it is more, three holes are needed, and four if the drop from two to three
says so. `h4` without a reason from `h3` is days for nothing.

A finished run ends with the table `resolution of the energy of formation` and
`Total processing time`. If there is a line `the bonding analysis could not run`, the
energy is good and the table is missing: send the log, the line says why.

## After a kill

Every deck has a `checkpoint`: `<deck>.orb` holds the orbitals and is replaced at
the start of every macro-iteration. **Run the same command again**, in the same
directory. The log then has `starting from the orbitals of ...`. What is lost is the CI
solve that was running and up to one more, 20 to 40 rows of the table each. If the
job died in the analysis, the orbitals are the converged ones, and the second run
is one or two CI solves and the analysis.

To start again from Hartree-Fock, move the `.orb` file away. Three holes can start
from two:

```bash
cp c2f4_h2_atomic.orb c2f4_h3_atomic.orb
```

saves some of the iterations, and four can start from three the same way. The log
notes that the file is of a run with other limits, because the minimum found that
way need not be the one a fresh start finds: two holes in water from the file of one
ended 1.6e-6 hartree lower. A file whose orbitals are divided in another way, such as
that of a complete CASSCF, is refused, and so is one with a number in it that is not
finite.

## Send back

For every deck that was run, whether it finished or not:

- `c2f4_*.log`
- `output_c2f4_*.json`
- `c2f4_*.orb`

and `lscpu > machine.txt; free -g >> machine.txt; git rev-parse HEAD >> machine.txt`.
They are small.
