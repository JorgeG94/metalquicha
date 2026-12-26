# dmrg_bonding

The energy of formation of a full valence CASSCF wave function, resolved into the
rows of `properties.bonding_analysis.adaptation_split` (Del Angel Cruz, Gordon
and Ruedenberg, *J. Am. Chem. Soc.* **147**, 42262 (2025)), for molecules whose
full valence space is past exact CI. The wave function is a matrix product state
found by DMRG, with the core and the valence space optimised for it.

It exists for C2F4, whose full valence space is CAS(36,24), 18,116,083,216
determinants. Setting its lone pairs apart to make the space smaller makes the
table reflect the partition; a matrix product state has none.

## Status

**Not finished, and not to be used for a published table.** Work on it has
stopped. A review confirmed the definitions, the projection on neutral atoms and
the DMRG: every covalent molecule it tried agrees with metalquicha's own table.
It also found the following, and **none of it is fixed**:

- **The orbital optimiser can stop on a saddle point, silently.** Nothing tests
  the curvature or a rising energy. LiF in 6-31G, CAS(8,5), "converged" to a
  gradient of 7e-8 at -106.920924 hartree, 14.3 millihartree above metalquicha's
  -106.935196 and above its own start, with a full table and exit code 0. Other
  runs of it stopped elsewhere. Do not trust an ionic molecule, and check the
  energy of any other against another program where one can be run.
- **A missed orbital gradient is not an error.** It is one line in the log; the
  table is printed and the exit code is 0. The default target of 1e-7 is not
  reliably reached in a large basis: CF2 in 6-311++G(3df,3pd) stopped at 1.8e-7
  and ethane at bond dimension 250 at 1.2e-6. Why is not known.
- **`--keep` with another `--orbitals` prints a wrongly labelled table.** Only the
  spin, the electrons of the neutral atoms and the orthonormality of the kept
  orbitals are checked. CF2 asked for with `hartree-fock` on a directory kept
  from a relaxed run gave the relaxed orbitals' rows, 169 millihartree out in
  exclusion. Use one directory for one set of options.
- **Restarting does not work as described below.** The same command is refused
  after a kill once the kept state is past its first bond dimension. With that
  one struck from the list it goes on, and `--json` then loses the earlier bond
  dimensions: give it another file name.
- **metalquicha's refusals of a meaningless table are missing.** It refuses a free
  atom whose orbitals overlap the molecule-adapted ones by less than 0.5, as in
  LiF, and a core more than 0.035 outside the Hartree-Fock one that lies worse in
  the atoms' core shells. Here the first is not tested and the second is only a
  warning. The table by shell, where a core that moved shows, is not printed.
- **PySCF's memory limit is never set.** It stays at PySCF's default of 4 GB, which
  counts block2's memory too. Past it the integrals are recomputed at every step
  of the orbital optimisation, and the transformation goes to PySCF's own
  temporary directory and not to `--scratch`.
- **Smaller ones.** There is no option for the random seed. The projection check
  passes for a projection on wrong electron counts. A basis with effective core
  potentials (HI in def2-SVP) ends in a bare `AssertionError`.

Three statements further down are to be read with this in mind:

- T + E of formation measures the basis before it measures the geometry. Ethane at
  the paper's geometry gives -3825 millihartree in STO-3G and +4.3 in the paper's
  basis. In a large basis it checks the geometry; in STO-3G it says nothing.
- The agreement of 0.02 millihartree between two starts is at bond dimension 375.
  At 250 three starts differ by up to 0.155 in a row and 0.037 in the energy.
- The 250 column of the relaxed C2F4 table comes from a different run than the
  other three.

C2F4 has not been run in the paper's basis, nor past bond dimension 1000, and no
second independent run confirms its table. The settings for a larger machine are
an extrapolation.

## How it works

The analysis needs three things of the wave function: its density matrices, and
the squared norm and density matrices of `Psi0`, the part in which every atom
has the electrons of the neutral atom.

- The state is solved in the quasi-atomic orbitals, one a site, with each atom's
  orbitals contiguous on the chain. The electron number left of a bond is a label
  of the state, so `Psi0` is what remains when every block with another number is
  struck out at the bonds between atoms. That is exact for the stored state,
  takes about a second, and its bond dimension is no larger. The tool checks that
  what it cut out is a projection: `<Psi0|Psi> = <Psi0|Psi0>`.
- Everything else is `tools/cpu_validation/ieda_formation_reference.py`, called
  through its `solver` argument and not copied. That script is what the Fortran
  tests are pinned to, so a change of definition there reaches this tool.
- The orbitals are optimised by Newton steps on the orbital Hessian at the
  state's density matrices, mixed by Anderson's method. New quasi-atomic orbitals
  are made of every valence space tried, turned inside each atom to follow the
  old ones, and the state is carried over.
- Reflections that move no nucleus (one plane for a planar molecule, two for a
  linear one) are used as symmetries. Every symmetry is solved at a small bond
  dimension first and the lowest kept.

## Running

```bash
pip install block2        # 0.5.4 was used; GPL-3.0, see below
python3 tools/dmrg_bonding/dmrg_bonding.py c2f4.xyz --basis sto-3g \
    --bond-dimensions 250,500,750,1000 --relax-up-to 750 \
    --threads 4 --memory 10 --scratch /scratch --json c2f4.json
python3 tools/dmrg_bonding/self_check.py       # 15 s; skips without block2
```

`--help` lists the options. The ones that need a word:

- `--bond-dimensions`: each is started from the one before. The table is printed
  for the largest, and every row against all of them. `--json` is rewritten after
  each, so a long run that is stopped keeps what it finished.
- `--orbitals`: `relaxed` (default) is the full valence CASSCF, `frozen-core`
  holds the Hartree-Fock core as `mcscf.freeze_core` does, `hartree-fock`
  optimises nothing, as a Hartree-Fock deck.
- `--relax-up-to M`: larger bond dimensions keep the orbitals of `M`. The
  gradient they leave is printed.
- `--free-atom`: `uhf`, `mcscf`, `mcscf_cartesian` (default), as in a deck. The
  last reproduces the paper's Table 2.
- `--compare OUTPUT.json`: the differences from metalquicha's own table.
- `--keep DIRECTORY`: the state and the orbitals stay there, and a later call with the
  same directory goes on from them, after a kill as well.
- `--memory`: block2's stack. It is reserved, and used only as far as needed.

Set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS` to the thread count.

**The geometry is the xyz file's and nothing else's.** T + E of formation is printed:
by the virial theorem it is zero at an optimised geometry in a complete basis, so
a large value says the geometry is not one, or the basis is small.

**Basis files** come from `basis_sets/`. A Pople set is there once CMake has
extracted it.

## Supported and refused

Supported: closed and open shells of any multiplicity (the state is an
eigenstate of `S^2` by construction), any basis the reference takes, and an ion
measured against neutral atoms and bare protons through `--atom-charges`.

Refused by name: a missing `block2`; a charged molecule without `--atom-charges`,
or with ones that do not add up to its charge or charge anything but a hydrogen;
a multiplicity the electron count does not allow; a single atom; a
multiconfigurational free atom outside an *ns* or *ns np* valence shell;
a basis of Cartesian d functions; a state with no neutral
part. No effective core potentials, no solvent, no occupation-restricted spaces:
there is no option for them.

The lowest state is looked for in every reflection symmetry, and in each from one
random start. That nothing lies lower in the same symmetry is not proved.

## Against exact CI

Full valence CASSCF with a relaxed core, `mcscf_cartesian` free atoms, compared
with **metalquicha's own table** for the same deck
(`mcscf.full_valence`, `orbital_convergence` 1e-9). The largest difference in E, T
or V of any row, energy of formation included, in millihartree:

| molecule | space | determinants | bond dimension: largest difference | all within 0.01 at |
|---|---|---|---|---|
| water, STO-3G | (8,6) | 225 | 10: 0.031, 20: 0.001, 40: 0.001 | 20 |
| water, 6-31G | (8,6) | 225 | 10: 0.092, 20: 0.003, 40: 0.001 | 20 |
| F2, 6-31G | (14,8) | 64 | 10: 0.005, 20: 0.002, 40: 0.004 | 10 |
| O2 triplet, 6-31G | (12,8) | 448 | 10: 1101, 20: 22, 40: 0.002, 80: 0.001 | 40 |
| CH2 triplet, 6-31G | (6,6) | 225 | 10: 625, 20: 0.001, 40: 0.000, 80: 0.001 | 20 |
| CH3 doublet, 6-31G | (7,7) | 1,225 | 10: 1173, 20: 1171, 40: 0.004, 80: 0.001 | 40 |
| CF2, STO-3G | (18,12) | 48,400 | 25: 176, 50: 2.97, 100: 0.015, 150: 0.000, 250: 0.000 | 150 |
| CH2O, STO-3G | (12,10) | 44,100 | 25: 125, 50: 4.81, 100: 0.060, 150: 0.000, 250: 0.000 | 150 |
| CH2O, 6-31G | (12,10) | 44,100 | 25: 2504, 50: 44, 100: 0.42, 150: 0.003, 250: 0.002 | 150 |
| C2H4, STO-3G | (12,12) | 853,776 | 50: 115, 100: 1.59, 200: 0.34, 300: 0.10, 400: 0.061, 500: 0.008 | 500 |
| ethane, STO-3G | (14,14) | 11,778,624 | 100: 2.69, 250: 0.28, 500: 0.062, 750: 0.013, 1000: 0.001 | 1000 |
| ethane, STO-3G, frozen core | (14,14) | 11,778,624 | 250: 0.24, 500: 0.064, 1000: 0.001 | 1000 |

The atoms' individual steps agree as closely. What is left at convergence, a few
thousandths, is the orbital gradient: the rows are first order in the orbitals
and move by about 0.05 millihartree for a gradient of 1e-6.

**Ethane in the paper's basis**, 6-311++G(3df,3pd), CAS(14,14), relaxed core,
`mcscf_cartesian`, at bond dimension 500, beside metalquicha and the paper's
Table 4 (millihartree):

| row | DMRG | metalquicha | paper |
|---|---|---|---|
| configurational promotion, E | 534.55 | 534.58 | 621.8 |
| orbital modification, E | 925.00 | 924.98 | 837.4 |
| antisymmetry exclusion, E | 3802.68 | 3802.68 | 3801.5 |
| Coulombic interaction, E | -888.00 | -888.00 | -887.6 |
| the two sharing changes, E | 913.86 | 913.84 | 914.0 |
| interference, E | -6293.10 | -6293.11 | -6292.0 |
| interference, T | -11501.93 | -11501.97 | -11500.2 |
| energy of formation, E | -1005.01 | -1005.02 | -1005.0 |
| energy of formation, T | 1009.35 | 1009.34 | 1008.4 |
| energy of formation, V | -2014.37 | -2014.36 | -2013.4 |

T + E of formation is 4.34, at the paper's geometry. No row differs from metalquicha's by more than 0.10. The
paper divides the first two rows differently (`ethane_casscf_table.py`); their
sum is the same.

**What the bond dimension does to the rows.** T and V converge more slowly than E,
and the rows more slowly than the energy: ethane in STO-3G at bond dimension 500
is 0.004 millihartree from its energy and 0.06 from its rows.

**The extrapolation does not help.** The rows are not linear in the discarded
weight. Over ethane, C2H4 and CH2O, cut off after each bond dimension in turn,
the value extrapolated to zero was usually further from exact CI than the value at the
largest bond dimension. What did bound the error of the last value, in ten
cases of eleven and in the eleventh to within 6 per cent, is the largest spread
of any row. Read that column, over the whole table and not row by row.

## C2F4

**The geometry of these runs is not an optimum**: CC 1.31, CF 1.32 Å, FCC 123.5
degrees, round numbers near experiment, where STO-3G's own minimum is longer. So
T + E of formation, zero at an optimised geometry in a complete basis, is
-3214 millihartree here, and no conclusion about bonding is to be drawn from the
rows. **T + E is the check on a geometry**, and the tool prints it. What the runs
show is how the rows converge.

STO-3G, `mcscf_cartesian` free atoms, four threads, 15 GB. Millihartree; the last
column is the change over the last step.

**Hartree-Fock core** (`frozen-core`; in a minimal basis nothing else is left to
optimise):

| row | | 250 | 500 | 750 | 1000 | change |
|---|---|---|---|---|---|---|
| discarded weight | | 1.5e-05 | 1.7e-06 | 4.8e-07 | 1.8e-07 | |
| configurational promotion | E | 1274.28 | 1273.71 | 1273.67 | 1273.65 | -0.021 |
|  | T | -691.67 | -691.35 | -691.33 | -691.32 | +0.013 |
|  | V | 1965.95 | 1965.07 | 1965.00 | 1964.97 | -0.035 |
| orbital modification | E | 1403.80 | 1403.69 | 1403.68 | 1403.67 | -0.004 |
|  | T | -1263.03 | -1263.28 | -1263.30 | -1263.31 | -0.007 |
|  | V | 2666.82 | 2666.96 | 2666.98 | 2666.98 | +0.003 |
| antisymmetry exclusion | E | 3221.45 | 3221.87 | 3221.90 | 3221.92 | +0.018 |
|  | T | 10969.80 | 10971.31 | 10971.45 | 10971.51 | +0.055 |
|  | V | -7748.35 | -7749.44 | -7749.55 | -7749.59 | -0.037 |
| Coulombic interaction | E | -1042.35 | -1042.59 | -1042.62 | -1042.63 | -0.011 |
| intra-atomic energy change | E | 1835.04 | 1835.67 | 1835.72 | 1835.73 | +0.014 |
|  | T | 642.09 | 639.74 | 639.53 | 639.45 | -0.074 |
|  | V | 1192.95 | 1195.93 | 1196.19 | 1196.28 | +0.088 |
| Coulombic interaction change | E | -939.59 | -939.59 | -939.59 | -939.58 | +0.005 |
| interference | E | -6491.75 | -6492.42 | -6492.48 | -6492.49 | -0.010 |
|  | T | -12129.27 | -12130.57 | -12130.64 | -12130.65 | -0.010 |
|  | V | 5637.52 | 5638.15 | 5638.17 | 5638.17 | -0.000 |
| energy of formation | E | -739.13 | -739.66 | -739.71 | -739.71 | -0.009 |
|  | T | -2472.08 | -2474.15 | -2474.29 | -2474.31 | -0.022 |
|  | V | 1732.94 | 1734.49 | 1734.58 | 1734.60 | +0.013 |
| T + E of formation | | -3211.21 | -3213.81 | -3214.00 | -3214.03 | -0.031 |
| E(Psi), hartree | | -467.122592 | -467.123120 | -467.123166 | -467.123176 | -0.009 |

**Relaxed core**, optimised again at every bond dimension:

| row | | 250 | 500 | 750 | 1000 | change |
|---|---|---|---|---|---|---|
| discarded weight | | 1.5e-05 | 1.7e-06 | 4.8e-07 | 1.8e-07 | |
| configurational promotion | E | 1277.28 | 1276.78 | 1276.75 | 1276.74 | -0.019 |
|  | T | -693.41 | -693.12 | -693.11 | -693.10 | +0.012 |
|  | V | 1970.70 | 1969.90 | 1969.87 | 1969.83 | -0.031 |
| orbital modification | E | 1164.29 | 1163.14 | 1163.13 | 1163.21 | +0.081 |
|  | T | -1257.88 | -1252.14 | -1251.13 | -1250.94 | +0.187 |
|  | V | 2422.17 | 2415.28 | 2414.26 | 2414.15 | -0.106 |
| antisymmetry exclusion | E | 3502.54 | 3499.96 | 3499.18 | 3499.00 | -0.178 |
|  | T | 11203.73 | 11198.83 | 11197.62 | 11197.40 | -0.220 |
|  | V | -7701.19 | -7698.87 | -7698.43 | -7698.39 | +0.042 |
| Coulombic interaction | E | -1073.81 | -1069.75 | -1068.95 | -1068.85 | +0.101 |
| intra-atomic energy change | E | 1833.68 | 1834.47 | 1834.55 | 1834.56 | +0.015 |
|  | T | 654.10 | 651.14 | 650.82 | 650.73 | -0.089 |
|  | V | 1179.58 | 1183.33 | 1183.73 | 1183.83 | +0.104 |
| Coulombic interaction change | E | -934.29 | -934.25 | -934.25 | -934.25 | +0.005 |
| interference | E | -6508.86 | -6510.07 | -6510.18 | -6510.19 | -0.014 |
|  | T | -12377.81 | -12378.08 | -12377.71 | -12377.62 | +0.088 |
|  | V | 5868.95 | 5868.01 | 5867.53 | 5867.43 | -0.103 |
| energy of formation | E | -739.15 | -739.72 | -739.77 | -739.78 | -0.009 |
|  | T | -2471.26 | -2473.37 | -2473.51 | -2473.53 | -0.021 |
|  | V | 1732.11 | 1733.65 | 1733.75 | 1733.76 | +0.012 |
| T + E of formation | | -3210.42 | -3213.09 | -3213.28 | -3213.31 | -0.031 |
| E(Psi), hartree | | -467.122614 | -467.123181 | -467.123227 | -467.123237 | -0.009 |

**What is converged at 1000.** With the Hartree-Fock core every row changed by
less than 0.1 over the last step, 0.02 in E; the largest spread is 0.14, so the E
column is converged to 0.1 and T and V about to it. With the core relaxed
the largest change is 0.22 and the largest spread 0.43: every row is converged to
1, and orbital modification, exclusion and the Coulombic row are not to 0.1.
Promotion, the two sharing rows, interference and the energy of formation changed
by 0.1 or less. These are judgements from the changes: there is no exact answer
for C2F4.

The energy, -467.12324 hartree, is 222.9 millihartree below Hartree-Fock, 64.3
below the zero-hole occupation-restricted wave function and 14.2 below the
one-hole one with a frozen core.

**The core is soft.** Relaxing it lowers the energy by 0.06 millihartree and moves
the exclusion row by 277 and orbital modification by 241, which is
what nearly full lone pairs would do: mixing one with a 1s costs nearly nothing. The
core has 9e-4 of an orbital outside the Hartree-Fock one, well inside what
metalquicha accepts. The rows then follow the orbitals: a gradient of 1e-7 is
wanted, and the orbitals have to be optimised at the bond dimension the table is
read at.

**Order of the atoms.** The lone pairs and bonds of a CF2 group belong together.
Discarded weight, Hartree-Fock orbitals:

| order | 125 | 250 | 375 | E at 375 |
|---|---|---|---|---|
| F F C C F F (found by the annealing) | 1.8e-4 | 1.5e-5 | 4.3e-6 | -467.123024 |
| F C F F C F | 6.8e-4 | 1.7e-4 | 4.4e-5 | -467.122297 |
| C C F F F F | 3.6e-3 | 2.4e-3 | 4.1e-3 | -467.020158 |

Two runs in the best order from different random starts agree to 0.02
millihartree in every row at 375.

### A larger machine: 104 cores, 512 GB

Measured on four threads, Hartree-Fock core and orbitals:

| bond dimension | 125 | 250 | 375 | 500 | 750 | 1000 |
|---|---|---|---|---|---|---|
| seconds a two-site sweep | 3.4 | 9.0 | 16 | 27 | 59 | 100 (a) |
| peak memory, GB | 0.6 | 1.0 | 1.6 | 2.4 | 4.7 | 8.3 |
| scratch, GB | 0.03 | 0.12 | 0.26 | 0.45 | 0.95 | 1.6 |

(a) From processor time: the machine was shared by then, and 1000 took 1.7 times
the processor time of 750.

With `m` the bond dimension in thousands, memory is `0.46 + 7.7 m^2` GB and
scratch `0.03 + 1.6 m^2` GB, both to 0.1 over the whole range. The time of a sweep fits
`22 m + 42 m^2 + 45 m^3` seconds; its exponent was 1.9 between 500 and 750 and goes
to 3. Everything below is extrapolated from those fits:

| bond dimension | memory, GB | scratch, GB | discarded weight | 4 threads, s a sweep | 104 cores, s a sweep |
|---|---|---|---|---|---|
| 1500 | 18 | 4 | 3e-8 to 5e-8 | 220 to 340 | 15 to 50 |
| 2000 | 31 | 7 | 1e-8 to 2e-8 | 400 to 800 | 30 to 120 |
| 3000 | 70 | 15 | 2e-9 to 6e-9 | 900 to 2700 | 70 to 400 |
| 4000 | 124 | 26 | 4e-10 to 2e-9 | 1600 to 6400 | 120 to 1000 |

The times take the exponent between 2 and 3 from 1000 on. **The last column rests
on an assumption that was not measured**: that 104 cores do the work of 25 to 50,
a parallel efficiency of a quarter to a half. Memory was measured with four
threads; each thread has work space of its own, so allow half as much again.

**What C2F4 needs.** The rows follow the discarded weight closely enough to
estimate by: about 0.13 millihartree is left at 1000 with a relaxed core (0.22 for
a fall of 3.0e-7, 1.8e-7 remaining), more by the spread. Every row to 0.1 wants
about 1500, and 2000 to show it, by the change from 1500. That is 31 GB, or some
50 with the threads' own space. An optimised bond dimension costs about 12
two-site sweeps and half as much again for the one-site sweeps and the density
matrices: 10 to 35 minutes for 2000 and 20 minutes to 2 hours for 3000. The
schedule below is 1 to 5 hours. Memory and disk are no limit there: 512 GB would
hold 6000 by the fit, and time is what ends the schedule. None of it depends on
the geometry, except that longer bonds are more correlated and want more.

Settings:

```bash
export OMP_NUM_THREADS=104 OMP_PROC_BIND=spread OMP_PLACES=cores
export MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 tools/dmrg_bonding/dmrg_bonding.py c2f4.xyz --basis sto-3g \
    --bond-dimensions 500,1000,1500,2000,3000 --tolerance 1e-9 --gradient 1e-7 \
    --threads 104 --memory 200 --scratch /local/scratch --keep /local/c2f4 \
    --json c2f4.json
```

The `block2` wheel already calls MKL, one thread a call from inside its own
OpenMP threads, so MKL is to stay at one thread; a build of block2 against the
machine's own MKL replaces the wheel without a change here. Time one sweep at 1000
with 26, 52 and 104 threads first: on two sockets half the cores, bound to one of
them, can be as fast.

**6-31G has the same active space.** The sweeps, memory and scratch are those above.
What grows is the orbital optimisation, with 24 functions past the valence space
in place of none: the integral transformation is small at 54 functions, but the
orbitals take more rounds, and each is a new state. Ethane took up to 4 rounds a
bond dimension in STO-3G, and 5 to 16 in 6-311++G(3df,3pd), 186 functions, where
the whole run took 6 GB. Allow two to three times the time. Not run for C2F4.

## block2

DMRG is done by block2: H. Zhai and G. K.-L. Chan, *J. Chem. Phys.* **154**,
224116 (2021); H. Zhai *et al.*, *J. Chem. Phys.* **159**, 234801 (2023). Cite
them for a result made with this tool, beside the paper above.

**block2 is GPL-3.0 and metalquicha is MIT**, so it is not bundled, linked or
copied from: the user installs it and this script imports it. Without it the tool
stops with a message that names it.
