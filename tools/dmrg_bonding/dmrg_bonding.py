#!/usr/bin/env python3
"""The energy of formation resolved for a full valence space past exact CI.

The table of `properties.bonding_analysis.adaptation_split`, for a molecule
whose full valence CASSCF has too many determinants to be solved: the wave
function is a matrix product state over the quasi-atomic orbitals (`chain.py`),
with the core and the valence space optimised for it. Everything else, from the
quasi-atomic orbitals to the free atoms, is
`tools/cpu_validation/ieda_formation_reference.py`, called and not copied.

    python3 tools/dmrg_bonding/dmrg_bonding.py c2f4.xyz --basis sto-3g \\
        --bond-dimensions 250,500,750 --threads 4 --memory 6

One invocation runs every bond dimension, each started from the one before, and
prints every row against bond dimension and discarded weight, the value linear
in the discarded weight at zero, and the spread as an error estimate. `README.md`
has what is supported, what is refused, and how the results compare with exact
CI. Needs PySCF and the optional package `block2`.
"""

import argparse
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
from pyscf import mcscf
from scipy.sparse.linalg import LinearOperator, cg

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "cpu_validation")]
import chain as mps  # noqa: E402
import ieda_formation_reference as ref  # noqa: E402

MILLI = 1000.0

#: The rows: the name in the reference, the name metalquicha prints, and the one
#: in its JSON output.
ROWS = (
    ("configurational promotion", "configurational promotion", "configurational_promotion"),
    ("orbital modification", "orbital modification", "orbital_modification"),
    ("antisymmetry exclusion", "antisymmetry exclusion", "antisymmetry_exclusion"),
    ("no-sharing Coulomb", "Coulombic interaction", "coulombic_interaction"),
    ("sharing, intra-atomic", "intra-atomic energy change", "sharing_intra_atomic"),
    ("sharing, Coulomb", "Coulombic interaction change", "sharing_coulombic"),
    ("interference", "interference", "interference"),
)
FORMATION = "energy of formation"

#: The three steps of an atom in the reference, and in the JSON output.
STEPS = (("conf", "promotion", "configurational_promotion"),
         ("orb", "orbital modification", "orbital_modification"),
         ("excl", "exclusion", "antisymmetry_exclusion"))

#: Discarded weight below which the state is exact and the weight is rounding.
EXACT_WEIGHT = 1.0e-13

#: How much of an orbital the core may have outside the Hartree-Fock core before
#: it is not one, as in `mqc_czt_core_space`.
CORE_OUTSIDE = 0.035

#: Discarded weight above which the orbitals are not optimised: density matrices
#: that poor lead the orbitals away, and the next bond dimension brings them back.
WEIGHT_TO_RELAX = 1.0e-4

ORBITALS = ("relaxed", "frozen-core", "hartree-fock")


# ---------------------------------------------------------------------------
# orbitals: DMRG-SCF
# ---------------------------------------------------------------------------

class Solver:
    """What `ieda_formation_reference.formation` asks in place of its CI.

    `orbitals` alternates the matrix product state with a Newton step on the
    orbitals at its density matrices, until the orbital gradient is below
    `gradient`; `state` hands over the last state and its projection. The
    quasi-atomic orbitals are made anew from every valence space tried, and the
    state is always one over those of the space returned.
    """

    def __init__(self, chain, orbitals, gradient, tolerance, relax_up_to, max_iterations=40):
        self.chain, self.kind = chain, orbitals
        self.wanted, self.tolerance = gradient, tolerance
        self.relax_up_to, self.max_iterations = relax_up_to, max_iterations
        self.dimension = None
        self.mo, self.relaxed_at = chain.kept_orbitals
        self.record = {}

    def orbitals(self, mol, mf, core, space, rest, quasi_atomic):
        chain = self.chain
        nc, nv = core.shape[1], space.shape[1]
        hartree_fock_core = core
        if self.mo is None:
            self.mo = np.hstack([core, space, rest])
        elif self.mo.shape[0] != mol.nao or not np.allclose(
                self.mo.T @ mol.intor("int1e_ovlp") @ self.mo, np.eye(self.mo.shape[1]), atol=1e-8):
            raise SystemExit("the kept state is of another geometry or basis")
        n_el = int(chain.neutral.sum())
        nelec = ((n_el + chain.spin) // 2, (n_el - chain.spin) // 2)
        optimiser = mcscf.CASSCF(mf, nv, nelec, ncore=nc)
        optimiser.verbose = 0
        if self.kind == "frozen-core":
            optimiser.frozen = nc
        movable = self.kind != "hartree-fock" and (
            nc > 0 and self.kind == "relaxed" or rest.shape[1] > 0)
        relax = movable and self.dimension <= self.relax_up_to
        overlap = mol.intor("int1e_ovlp")
        steps, places = [], []
        place = None
        size, best, idle = None, np.inf, 0
        for iteration in range(1, self.max_iterations + 1):
            core, space = self.mo[:, :nc], self.mo[:, nc:nc + nv]
            quao, atom_of = quasi_atomic(space)
            chain.place(mol, mf, core, quao, atom_of)
            # Far from the optimum the state need not be better than the orbitals.
            tolerance = self.tolerance
            if relax and iteration == 1 and self.relaxed_at is None:
                tolerance = max(tolerance, 1e-6)
            elif relax and size is not None:
                tolerance = max(tolerance, min(1e-6, 1e-2 * size * size))
            chain.solve(self.dimension, tolerance)
            chain.save(self.mo, self.relaxed_at)
            _, energy, one, two = chain.density_matrices(chain.ground)
            self.last = (energy, one, two)
            if not movable:
                size = None
                break
            to_sites = space.T @ overlap @ chain.sites
            dm1 = to_sites @ one @ to_sites.T
            dm2 = two
            for _ in range(4):
                dm2 = np.tensordot(dm2, to_sites, axes=(0, 1))
            gradient, _, hessian, diagonal = mcscf.mc1step.gen_g_hop(
                optimiser, self.mo, 1, dm1, dm2, optimiser.ao2mo(self.mo))
            size = float(np.linalg.norm(gradient))
            chain.log(f"    M {self.dimension}  orbitals {iteration}  E {energy:.9f}  "
                      f"gradient {size:.1e}  discarded {chain.discarded_weight:.1e}  "
                      f"{chain.sweeps} sweeps of {chain.sweep_seconds:.1f} s")
            if relax and chain.discarded_weight > WEIGHT_TO_RELAX:
                chain.log("  orbitals not optimised: the state discards "
                          f"{chain.discarded_weight:.1e}, more than {WEIGHT_TO_RELAX:.0e}")
                relax = False
            if not relax or (size < self.wanted and tolerance <= self.tolerance):
                break
            if size < self.wanted:
                continue
            idle = 0 if size < 0.7 * best else idle + 1
            best = min(best, size)
            if idle == 6 or iteration == self.max_iterations:
                chain.log(f"  the orbitals stopped at a gradient of {size:.1e}, "
                          f"not {self.wanted:.0e}")
                break
            step, _ = cg(LinearOperator((gradient.size,) * 2, matvec=hessian), -gradient,
                         rtol=1e-3, maxiter=200,
                         M=LinearOperator((gradient.size,) * 2, dtype=float,
                                          matvec=lambda x, d=diagonal: x / np.fmax(abs(d), 0.05)))
            step *= min(1.0, 0.3 / np.linalg.norm(step))
            place = np.zeros_like(step) if place is None else place
            step, place = self.mix(steps, places, step, place, size)
            self.mo = self.mo @ optimiser.update_rotate_matrix(step)
        if relax or not movable:
            self.relaxed_at = self.dimension
        outside = 0.0
        if nc:
            kept = np.linalg.svd(hartree_fock_core.T @ overlap @ self.mo[:, :nc])[1].min()
            outside = max(0.0, 1.0 - kept**2)
        if outside > CORE_OUTSIDE:
            chain.log(f"  WARNING: {outside:.3f} of an orbital of the core lies outside the "
                      "Hartree-Fock core. It is not a core, and no row means anything")
        self.record = {"size": size, "iterations": iteration, "core_outside": outside}
        return self.mo[:, :nc], self.mo[:, nc:nc + nv]

    @staticmethod
    def mix(steps, places, step, place, size):
        """Anderson's combination of the Newton steps, which at fixed density
        matrices converge linearly and miss what the state does in answer."""
        if size > 3e-2:
            return step, place + step
        steps.append(step)
        places.append(place)
        del steps[:-6], places[:-6]
        if len(steps) > 1:
            ds = np.diff(np.array(steps), axis=0).T
            dx = np.diff(np.array(places), axis=0).T
            weights = np.linalg.lstsq(ds, step, rcond=1e-8)[0]
            mixed = step - (dx + ds) @ weights
            if np.linalg.norm(mixed) < 10.0 * np.linalg.norm(step):
                step = mixed
        return step, place + step

    def state(self, overlap, quao, atom_of, neutral):
        chain = self.chain
        if list(neutral) != list(chain.neutral):
            raise SystemExit("the analysis and the chain count the neutral atoms' electrons apart")
        back = chain.sites.T @ overlap @ quao
        if np.abs(back.T @ back - np.eye(len(back))).max() > 1e-9:
            raise SystemExit("the state is over another valence space than the analysis")
        energy, one, two = self.last

        def turned(first, second):
            for _ in range(4):
                second = np.tensordot(second, back, axes=(0, 0))
            return back.T @ first @ back, second

        kept, energy_0, one_0, two_0 = chain.density_matrices(chain.no_sharing())
        self.record["energy_no_sharing"] = energy_0
        return energy, *turned(one, two), kept, *turned(one_0, two_0)


# ---------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------

def rows_of(result):
    """The table as `{row: (E, T, V)}` in millihartree, by metalquicha's names."""
    table = {shown: MILLI * np.asarray(result["rows"][name]) for name, shown, _ in ROWS}
    table[FORMATION] = MILLI * np.asarray(result["total"])
    return table


def rows_of_output(path):
    """The same table and the atoms' steps out of metalquicha's JSON output."""
    entry = next(e for e in json.loads(Path(path).read_text()).values()
                 if isinstance(e, dict) and "bonding_formation" in e)["bonding_formation"]
    found = {r["name"]: r for r in entry["rows"]}

    def etv(item):
        potential = item["potential"] if "potential" in item \
            else item["nuclear_attraction"] + item["electron_repulsion"]
        return MILLI * np.array([item["energy"], item["kinetic"], potential])

    table = {shown: etv(found[key]) for _, shown, key in ROWS}
    table[FORMATION] = etv(entry["energy_of_formation"])
    atoms = [{shown: etv(atom[key]) for _, shown, key in STEPS} for atom in entry["atoms"]]
    return entry["energy"], table, atoms


def atom_steps(result):
    """Each atom's three steps, `(E, T, V)` in millihartree."""
    steps = []
    for a in range(len(result["symbols"])):
        mine = {}
        for name, shown, _ in STEPS:
            t, n, e = MILLI * result[name][a].sum(axis=1)
            mine[shown] = np.array([t + n + e, t, n + e])
        steps.append(mine)
    return steps


def populations_of(result, core_counts):
    """Electrons on each atom's quasi-atomic orbitals, the core's included."""
    valence, atom_of = np.diag(result["g1"]), result["atom_v"]
    return np.array([2.0 * nc + valence[atom_of == a].sum() for a, nc in enumerate(core_counts)])


def print_table(result, populations, charges):
    """What metalquicha prints for the same analysis."""
    table = rows_of(result)

    def line(name, value, indent=5):
        print(f"{' ' * indent}{name:{45 - indent}s}" + "".join(f"{x:13.3f}" for x in value))

    print("\n  atoms\n     atom      population      charge")
    for a, symbol in enumerate(result["symbols"]):
        held = populations[a]
        print(f"    {symbol:2s}{a + 1:<4d} {held:12.6f} {charges[a] - held:11.6f}")
    print("\n  resolution of the energy of formation, millihartree")
    print(f"     {'interaction':40s}{'E':>13s}{'T':>13s}{'V':>13s}")
    for name, value in table.items():
        if name == FORMATION:
            both = table["intra-atomic energy change"] + table["Coulombic interaction change"]
            line("the two sharing changes together", both)
        line(name, value)
    print(f"\n     E(Psi)  {result['e_psi']:.10f}   E(Psi0) {result['e_zero']:.10f}   "
          f"free atoms {result['free_energy'].sum():.10f} hartree")
    print(f"     T + E of formation {table[FORMATION][0] + table[FORMATION][1]:.3f} millihartree: zero "
          "at an optimised geometry in a complete basis (virial theorem)")
    print(f"     Psi0 holds {100 * result['recovered']:.4f}% of the squared norm\n")
    print("  intra-atomic adaptation, free atom to quasi-atom of Psi0, millihartree")
    print(f"    {'atom':6s}{'step':24s}"
          + "".join(f"{part:>13s}" for part in ("E", "T", "V", "V(n-e)", "V(e-e)")))
    for a, symbol in enumerate(result["symbols"]):
        total = np.zeros(3)
        for name, shown, _ in STEPS:
            t, n, e = MILLI * result[name][a].sum(axis=1)
            total += (t, n, e)
            print(f"    {symbol + ' ' + str(a + 1):6s}{shown:24s}"
                  + "".join(f"{x:13.3f}" for x in (t + n + e, t, n + e, n, e)))
        t, n, e = total
        print(f"    {'':6s}{'free atom to quasi-atom':24s}"
              + "".join(f"{x:13.3f}" for x in (t + n + e, t, n + e, n, e)))


def extrapolate(weights, values):
    """The line through the last points at discarded weight zero, and a spread.

    Through the last three, or two where there are no more. The spread is the
    range of that value, the line through the last two, and the last two values.
    Where nothing is discarded any more, the last value and its last change.

    The rows are not linear in the discarded weight as the energy is, and the
    line is no nearer to exact CI than the last value (README): the spread is
    the number to read.
    """
    weights, values = np.asarray(weights), np.asarray(values)
    if len(weights) < 2:
        return values[-1], np.nan
    if weights[-1] < EXACT_WEIGHT or not weights[-1] < 0.999 * weights[-2]:
        return values[-1], abs(values[-1] - values[-2])
    two = np.polyfit(weights[-2:], values[-2:], 1)[1]
    line = np.polyfit(weights[-3:], values[-3:], 1)[1]
    return line, np.ptp([two, line, values[-1], values[-2]])


def print_convergence(runs, exact=None):
    """Every row against bond dimension and discarded weight.

    A bond dimension whose orbitals were never optimised is starred and is not
    extrapolated from: its rows are first order in what is left.
    """
    usable = [k for k, r in enumerate(runs) if r["orbitals_optimised_at"] is not None]
    dims = [r["bond_dimension"] for r in runs]
    weights = [r["discarded_weight"] for r in runs]
    print("\n  each row against bond dimension, millihartree")
    print(f"    {'bond dimension':33s}" + "".join(
        f"{str(d) + ('' if k in usable else '*'):>13s}" for k, d in enumerate(dims))
          + f"{'extrapolated':>14s}{'spread':>9s}" + (f"{'exact':>13s}" if exact else ""))
    print(f"    {'discarded weight':33s}" + "".join(f"{w:13.2e}" for w in weights))
    summary = {}
    for name in runs[0]["rows"]:
        for k, part in enumerate("ETV"):
            values = [r["rows"][name][k] for r in runs]
            if not any(values):
                continue
            value, spread = (np.nan, np.nan) if not usable else extrapolate(
                [weights[k] for k in usable], [values[k] for k in usable])
            summary[f"{name}, {part}"] = [value, spread]
            print(f"    {name:30s} {part} " + "".join(f"{x:13.4f}" for x in values)
                  + f"{value:14.4f}{spread:9.4f}"
                  + (f"{exact[name][k]:13.4f}" if exact else ""), flush=True)
    virial = [r["rows"][FORMATION][0] + r["rows"][FORMATION][1] for r in runs]
    print(f"    {'T + E of formation':33s}" + "".join(f"{x:13.4f}" for x in virial))
    return summary


def print_deviations(runs, path):
    """Each bond dimension's largest difference from metalquicha's own table."""
    energy, table, atoms = rows_of_output(path)
    print(f"\n  against metalquicha, {path}, millihartree")
    for run in runs:
        off = {f"{n}, {'ETV'[k]}": run["rows"][n][k] - table[n][k] for n in table for k in range(3)}
        worst = max(off, key=lambda n: abs(off[n]))
        step = max(abs(np.array(mine[s]) - theirs[s]).max()
                   for mine, theirs in zip(run["atoms"], atoms) for s in theirs)
        largest = {part: max(abs(v) for n, v in off.items() if n.endswith(part)) for part in "ETV"}
        run["deviations"], run["largest_deviation"] = off, abs(off[worst])
        print(f"    M {run['bond_dimension']:5d}  E(Psi) {MILLI * (run['energy'] - energy):+10.6f}   "
              f"largest in E {largest['E']:.5f}  T {largest['T']:.5f}  V {largest['V']:.5f}  "
              f"({worst})   atoms' steps {step:.5f}")
    return table


# ---------------------------------------------------------------------------
# one molecule
# ---------------------------------------------------------------------------

def read_xyz(path):
    lines = Path(path).read_text().splitlines()
    try:
        count = int(lines[0].split()[0])
        atoms = [(f[0].capitalize(), tuple(float(x) for x in f[1:4]))
                 for f in (line.split() for line in lines[2:2 + count])]
    except (IndexError, ValueError) as wrong:
        raise SystemExit(f"{path} is not an xyz file") from wrong
    if len(atoms) != count:
        raise SystemExit(f"{path} names {count} atoms and lists {len(atoms)}")
    return atoms


def refuse(atoms, basis, charge, multiplicity, atom_charges, free_atom):
    """The cases the analysis has no meaning or no reference for, by name."""
    electrons = sum(ref.gto.charge(s) for s, _ in atoms) - charge
    if multiplicity < 1 or (electrons - multiplicity + 1) % 2:
        raise SystemExit(f"{electrons} electrons cannot have multiplicity {multiplicity}")
    if len(atoms) < 2:
        raise SystemExit("one atom has no bond to analyse")
    if sum(atom_charges) != charge:
        raise SystemExit(f"a molecule of charge {charge} is measured against atoms whose charges "
                         "sum to it: name them with --atom-charges")
    if ref.molecule_form(basis, {s for s, _ in atoms}) == ref.CARTESIAN:
        raise SystemExit(f"{basis} is a basis of Cartesian d functions, for which no free atom "
                         "is implemented")
    if free_atom not in ref.FREE_ATOMS:
        raise SystemExit(f"--free-atom is one of {', '.join(ref.FREE_ATOMS)}")


def analyse(atoms, basis, dimensions, charge=0, multiplicity=1, free_atom="mcscf_cartesian",
            atom_charges=None, orbitals="relaxed", gradient=1e-7, tolerance=1e-10,
            relax_up_to=None, atom_order=None, threads=4, memory=2.0, scratch=None,
            one_site_sweeps=4, keep=None, log=print):
    """The analysis at each bond dimension of `dimensions`, coordinates in Angstrom.

    Returns one dictionary a bond dimension; rows and steps are in millihartree.
    `atom_order` is the order of the atoms on the chain, 0-based. `gradient` is
    the orbital gradient to reach, `tolerance` the sweeps' change of energy,
    both in hartree. `relax_up_to` is the last bond dimension at which the
    orbitals are optimised. `keep` is a directory the state stays in, and is
    taken up from by a later call.
    """
    atom_charges = [0] * len(atoms) if atom_charges is None else list(atom_charges)
    if len(atom_charges) != len(atoms):
        raise SystemExit("--atom-charges has one charge an atom")
    refuse(atoms, basis, charge, multiplicity, atom_charges, free_atom)
    if orbitals not in ORBITALS:
        raise SystemExit(f"--orbitals is one of {', '.join(ORBITALS)}")
    if atom_order is not None and sorted(atom_order) != list(range(len(atoms))):
        raise SystemExit("--atom-order names every atom once")
    dimensions = sorted(set(dimensions))
    tables = ref.aambs_tables()
    core_counts = [ref.aambs_shells(s, tables)[2] for s, _ in atoms]
    nuclear = [ref.gto.charge(s) for s, _ in atoms]
    neutral = [z - 2 * nc - q for z, nc, q in zip(nuclear, core_counts, atom_charges)]
    atoms, mirrors = mps.face_the_axes(atoms)
    own = tempfile.mkdtemp(prefix="dmrg_", dir=scratch) if keep is None else keep
    Path(own).mkdir(parents=True, exist_ok=True)
    chain = mps.Chain(own, multiplicity - 1, neutral, mirrors, threads, memory,
                      atom_order, one_site_sweeps, keep is not None, log)
    solver = Solver(chain, orbitals, gradient, tolerance,
                    np.inf if relax_up_to is None else relax_up_to)
    if dimensions[0] < chain.dimension:
        raise SystemExit(f"{own} keeps a state of bond dimension {chain.dimension}, "
                         f"more than {dimensions[0]}")
    runs, solved = [], {}
    try:
        for dimension in dimensions:
            started = time.time()
            mps.reset_peak()
            solver.dimension = dimension
            result = ref.formation(atoms, basis, verbose=False, unit="Angstrom",
                                   free_atoms=free_atom, spin=multiplicity - 1,
                                   atom_charges=atom_charges, solver=solver, solved=solved)
            chain.save(solver.mo, solver.relaxed_at)
            runs.append({
                "bond_dimension": dimension, "energy": result["e_psi"],
                "two_site_energy": chain.two_site_energy, "scf_energy": result["e_scf"],
                "energy_no_sharing": result["e_zero"], "neutral_weight": result["recovered"],
                "discarded_weight": chain.discarded_weight,
                "orbital_gradient": solver.record["size"],
                "orbitals_optimised_at": solver.relaxed_at,
                "core_outside_hartree_fock": solver.record["core_outside"],
                "orbital_iterations": solver.record["iterations"],
                "sweep_seconds": chain.sweep_seconds,
                "sweep_cpu_seconds": chain.sweep_cpu_seconds,
                "wall_seconds": time.time() - started,
                "peak_gigabytes": mps.peak_gigabytes(), "scratch_gigabytes": chain.scratch,
                "rows": {k: list(v) for k, v in rows_of(result).items()},
                "atoms": [{k: list(v) for k, v in a.items()} for a in atom_steps(result)],
            })
            r = runs[-1]
            left = r["orbital_gradient"]
            left = "" if left is None else f"   gradient {left:.1e}"
            log(f"  M {dimension}  E {r['energy']:.9f}  two-site {r['two_site_energy']:.9f}  "
                f"discarded {r['discarded_weight']:.2e}{left}   "
                f"core outside HF {r['core_outside_hartree_fock']:.1e}   "
                f"{r['sweep_seconds']:.1f} s a sweep ({r['sweep_cpu_seconds']:.0f} of processor)   "
                f"wall {r['wall_seconds']:.0f} s   "
                f"peak {r['peak_gigabytes']:.2f} GB   scratch {r['scratch_gigabytes']:.2f} GB")
            yield runs, result, core_counts, nuclear
    finally:
        chain.close()


def whole_numbers(text):
    try:
        return [int(x) for x in text.split(",")]
    except ValueError as wrong:
        raise argparse.ArgumentTypeError(f"{text} is not a list of whole numbers") from wrong


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("xyz", help="geometry, Angstrom")
    parser.add_argument("--basis", required=True, help="a basis of basis_sets/, as in a deck")
    parser.add_argument("--charge", type=int, default=0)
    parser.add_argument("--multiplicity", type=int, default=1)
    parser.add_argument("--atom-charges", type=whole_numbers,
                        help="charge of each atom an ion is measured against, as in a deck")
    parser.add_argument("--free-atom", default="mcscf_cartesian", help=", ".join(ref.FREE_ATOMS))
    parser.add_argument("--orbitals", default="relaxed",
                        help="relaxed (default): the full valence CASSCF; frozen-core: the "
                             "Hartree-Fock core held; hartree-fock: nothing optimised")
    parser.add_argument("--bond-dimensions", type=whole_numbers, default=[250, 500])
    parser.add_argument("--tolerance", type=float, default=1e-10,
                        help="change of energy the sweeps stop at, hartree")
    parser.add_argument("--gradient", type=float, default=1e-7,
                        help="orbital gradient the optimisation stops at, hartree")
    parser.add_argument("--relax-up-to", type=int, metavar="M",
                        help="keep the orbitals of this bond dimension at larger ones")
    parser.add_argument("--atom-order", type=whole_numbers,
                        help="atoms along the chain, 0-based; annealed if absent")
    parser.add_argument("--one-site-sweeps", type=int, default=4,
                        help="sweeps that finish the state the density matrices come from")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--memory", type=float, default=2.0, help="block2's own stack, GB")
    parser.add_argument("--scratch", help="where block2 keeps its operators; removed afterwards")
    parser.add_argument("--keep", metavar="DIRECTORY",
                        help="keep the state there, and start from the one that is there")
    parser.add_argument("--compare", metavar="OUTPUT.json",
                        help="metalquicha's output for the same molecule")
    parser.add_argument("--json", help="write every number here, after each bond dimension")
    a = parser.parse_args()
    mps.import_block2()
    print(f"  {a.xyz}  {a.basis}  charge {a.charge}  multiplicity {a.multiplicity}  "
          f"{a.orbitals} orbitals  {a.free_atom} free atoms", flush=True)
    runs = []
    for runs, result, core_counts, nuclear in analyse(
            read_xyz(a.xyz), a.basis, a.bond_dimensions, a.charge, a.multiplicity, a.free_atom,
            a.atom_charges, a.orbitals, a.gradient, a.tolerance, a.relax_up_to, a.atom_order,
            a.threads, a.memory, a.scratch, a.one_site_sweeps, a.keep,
            log=lambda text: print(text, flush=True)):
        runs[-1]["populations"] = populations_of(result, core_counts).tolist()
        if a.json:
            Path(a.json).write_text(json.dumps(runs, indent=1) + "\n")
    print_table(result, runs[-1]["populations"], nuclear)
    exact = print_deviations(runs, a.compare) if a.compare else None
    summary = print_convergence(runs, exact)
    if a.json:
        everything = {"runs": runs, "extrapolated": summary}
        Path(a.json).write_text(json.dumps(everything, indent=1) + "\n")


if __name__ == "__main__":
    main()
