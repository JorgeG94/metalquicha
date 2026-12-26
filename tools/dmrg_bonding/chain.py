"""A matrix product state over the quasi-atomic orbitals, and its no-sharing part.

The full valence ground state is solved by DMRG with one quasi-atomic orbital a
site and each atom's orbitals contiguous on the chain. `Psi0`, the part of it in
which every atom has the electrons of the neutral atom, is then read off the
state: the electron number to the left of a bond is a label of the matrix
product state, so striking out the wrong labels at the bonds between atoms is the
projection, exact for the stored state and no larger than it.

block2 is GPL-3.0 and is not part of this repository. It is imported if the user
has installed it, and nothing of it is copied here.
"""

import collections
import resource
import shutil
import time
from pathlib import Path

import numpy as np
from pyscf import ao2mo, scf

BLOCK2_MISSING = (
    "tools/dmrg_bonding needs the package `block2`, which is not installed. It is "
    "GPL-3.0 and is not distributed with metalquicha: install it with "
    "`pip install block2` (0.5.4 is the version this was tested with)."
)

#: Largest element an orbital's reflection may have outside the diagonal for the
#: reflection to be used as a symmetry of the chain.
MIRROR_TOLERANCE = 1.0e-7

#: How far the squared norm of `Psi0` may be from its overlap with `Psi`.
PROJECTION_TOLERANCE = 1.0e-9

#: What `Chain.save` writes beside the state itself.
KEPT_FILE = "kept.npz"

#: The random state `widen` adds: its bond dimension and its amplitude.
SPARE_BOND_DIMENSION, SPARE_AMPLITUDE = 50, 1.0e-3

#: Bond dimension at which the ground state's symmetry is looked for.
SCAN_BOND_DIMENSION = 100


def import_block2():
    """`DMRGDriver`, `SymmetryTypes` and `MPSTools`, or a refusal naming block2."""
    try:
        from pyblock2.algebra.io import MPSTools
        from pyblock2.driver.core import DMRGDriver, SymmetryTypes
    except ImportError as missing:
        raise SystemExit(BLOCK2_MISSING) from missing
    return DMRGDriver, SymmetryTypes, MPSTools


def peak_gigabytes():
    """The largest resident set since `reset_peak`, or since the start."""
    try:
        for line in Path("/proc/self/status").read_text().splitlines():
            if line.startswith("VmHWM"):
                return int(line.split()[1]) / 1048576.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1048576.0


def reset_peak():
    """Start the peak of `peak_gigabytes` again, where the kernel allows it."""
    try:
        Path("/proc/self/clear_refs").write_text("5")
    except OSError:
        pass


def scratch_gigabytes(directory):
    return sum(f.stat().st_size for f in Path(directory).rglob("*") if f.is_file()) / 1024.0**3


# ---------------------------------------------------------------------------
# reflections that leave every nucleus where it is
# ---------------------------------------------------------------------------

def face_the_axes(atoms):
    """The molecule turned so that its nuclei lie along x, or in the xy plane.

    Returns the atoms and the reflections that move no nucleus: `z` for a planar
    molecule, `y` and `z` for a linear one, none for any other.
    """
    points = np.array([xyz for _, xyz in atoms], dtype=float)
    centred = points - points.mean(axis=0)
    _, spread, axes = np.linalg.svd(centred, full_matrices=True)
    spread = np.concatenate([spread, np.zeros(3 - len(spread))])
    if np.linalg.det(axes) < 0.0:
        axes[2] *= -1.0
    flat = spread < 1.0e-6
    if not flat[2]:
        return atoms, ()
    turned = centred @ axes.T
    turned[:, flat] = 0.0
    mirrors = ("y", "z") if flat[1] else ("z",)
    return [(s, tuple(xyz)) for (s, _), xyz in zip(atoms, turned)], mirrors


def reflection_signs(mol, mirror):
    """+1 or -1 for each basis function under the reflection of one coordinate."""
    signs = []
    axis = "xyz".index(mirror)
    for shell in range(mol.nbas):
        l = mol.bas_angular(shell)
        if mol.cart:
            powers = [(lx, ly, l - lx - ly) for lx in range(l, -1, -1)
                      for ly in range(l - lx, -1, -1)]
            one = [(-1) ** p[axis] for p in powers]
        elif l == 1:
            one = [-1 if k == axis else 1 for k in range(3)]
        elif mirror == "z":
            one = [(-1) ** (l + m) for m in range(-l, l + 1)]
        else:
            one = [-1 if m < 0 else 1 for m in range(-l, l + 1)]
        signs += one * mol.bas_nctr(shell)
    return np.array(signs, dtype=float)


def mirror_labels(mol, mirrors, orbitals, atom_of):
    """Each atom's orbitals turned into ones every reflection keeps or negates.

    Returns the rotation, block diagonal over the atoms, and one integer an
    orbital with a bit for each reflection that negates it; or the identity and
    zeros where the orbitals do not divide that way.
    """
    n = orbitals.shape[1]
    overlap = mol.intor("int1e_ovlp")
    reflections = [orbitals.T @ overlap @ (reflection_signs(mol, m)[:, None] * orbitals)
                   for m in mirrors]
    turn = np.eye(n)
    for a in np.unique(atom_of):
        mine = np.ix_(atom_of == a, atom_of == a)
        mixed = sum((2.0**k * r[mine] for k, r in enumerate(reflections)),
                    np.zeros((np.sum(atom_of == a),) * 2))
        turn[mine] = np.linalg.eigh(mixed)[1]
    labels = np.zeros(n, dtype=int)
    for k, r in enumerate(reflections):
        turned = turn.T @ r @ turn
        sign = np.sign(np.diag(turned))
        if np.abs(turned - np.diag(sign)).max() > MIRROR_TOLERANCE:
            return np.eye(n), np.zeros(n, dtype=int)
        labels |= (sign < 0).astype(int) << k
    return turn, labels


# ---------------------------------------------------------------------------
# which orbital of an atom, and in what order
# ---------------------------------------------------------------------------

def orient(density, atom_of, labels, sweeps=200):
    """Rotations inside each atom that give one hybrid to each bond.

    Maximises the sum of `density[i, j]**4` over orbitals on different atoms,
    among orbitals of one label. No row of the analysis depends on it; the bond
    dimension does.
    """
    n = len(atom_of)
    turn = np.eye(n)
    angles = np.linspace(-np.pi / 2, np.pi / 2, 361)
    c, s = np.cos(angles), np.sin(angles)
    for _ in range(sweeps):
        moved = False
        for i in range(n):
            for j in range(i):
                if atom_of[i] != atom_of[j] or labels[i] != labels[j]:
                    continue
                away = atom_of != atom_of[i]
                here = (turn.T @ density @ turn)[:, away]
                value = ((np.outer(c, here[i]) + np.outer(s, here[j]))**4
                         + (np.outer(c, here[j]) - np.outer(s, here[i]))**4).sum(axis=1)
                k = value.argmax()
                if value[k] > value[len(angles) // 2] + 1e-10:
                    a, b = turn[:, i].copy(), turn[:, j].copy()
                    turn[:, i], turn[:, j] = c[k] * a + s[k] * b, c[k] * b - s[k] * a
                    moved = True
        if not moved:
            break
    return turn


def arrange(weight, atom_of, atoms=None, seed=1, steps=60000):
    """An order of the orbitals with every atom's together.

    Annealed on `sum_ij weight[i, j] (i - j)**2`; with `atoms`, only the order
    inside each atom is. Returns the order and its cost.
    """
    rng = np.random.default_rng(seed)
    n, n_atoms = len(atom_of), atom_of.max() + 1
    distance = np.subtract.outer(np.arange(n), np.arange(n))**2.0

    def cost(order):
        return float((weight[np.ix_(order, order)] * distance).sum())

    best_cost, best = np.inf, None
    for _ in range(4):
        chain = list(rng.permutation(n_atoms)) if atoms is None else list(atoms)
        inside = [list(np.where(atom_of == a)[0]) for a in range(n_atoms)]
        now = cost([p for a in chain for p in inside[a]])
        for step in range(steps // 4):
            heat = 3.0 * (1.0 - 4.0 * step / steps)**2 + 1e-3
            if atoms is None and rng.random() < 0.5:
                row = chain
            else:
                row = inside[rng.integers(n_atoms)]
            i, j = rng.integers(len(row), size=2)
            row[i], row[j] = row[j], row[i]
            order = [p for a in chain for p in inside[a]]
            new = cost(order)
            if new < now or rng.random() < np.exp((now - new) / heat):
                now = new
            else:
                row[i], row[j] = row[j], row[i]
                continue
            if now < best_cost:
                best_cost, best = now, order
    if best is None:                       # one atom of one orbital: nothing to move
        best = [p for a in range(n_atoms) for p in np.where(atom_of == a)[0]]
    return np.array(best), best_cost


# ---------------------------------------------------------------------------
# the state
# ---------------------------------------------------------------------------

class Chain:
    """The matrix product state of one molecule, kept from one solve to the next.

    `spin` is the number of unpaired electrons, `neutral` each atom's valence
    electrons in `Psi0`. The state is an eigenstate of `S^2` by construction.
    """

    def __init__(self, directory, spin, neutral, mirrors, threads, memory, atom_order=None,
                 one_site_sweeps=4, keep=False, log=print):
        self.driver_type, self.symmetry_types, self.tools = import_block2()
        self.directory = Path(directory)
        self.keep = keep
        self.spin, self.neutral = spin, np.asarray(neutral)
        self.mirrors, self.threads, self.memory = mirrors, threads, memory
        self.atom_order, self.one_site_sweeps = atom_order, one_site_sweeps
        self.log = log
        self.sites = None       # the orbitals on the chain, over basis functions
        self.driver = None
        self.state = self.ground = None
        self.kept, self.kept_orbitals = None, (None, None)
        self.dimension = 0
        self.timings = collections.Counter()
        if keep and (self.directory / KEPT_FILE).exists():
            self.resume()

    # --- a run that can be taken up again ------------------------------------

    def save(self, orbitals, relaxed_at):
        """Put the state and the orbitals where the next run finds them."""
        if not self.keep:
            return
        # Two sets of files by turns, and the record that names one last: a run
        # killed while it writes leaves the other.
        self.kept = "KEPT-B" if self.kept == "KEPT-A" else "KEPT-A"
        self.driver.copy_mps(self.state, tag=self.kept)
        fresh = self.directory / f"new-{KEPT_FILE}"
        np.savez(fresh, tag=self.kept, orbitals=orbitals, relaxed_at=relaxed_at or 0,
                 sites=self.sites, atom_of=self.atom_of, labels=self.labels, irrep=self.irrep,
                 dimension=self.dimension, spin=self.spin, neutral=self.neutral)
        fresh.replace(self.directory / KEPT_FILE)

    def resume(self):
        """Take up the state a run before this one saved."""
        with np.load(self.directory / KEPT_FILE) as kept:
            if int(kept["spin"]) != self.spin or list(kept["neutral"]) != list(self.neutral):
                raise SystemExit(f"{self.directory} keeps the state of another molecule")
            self.sites, self.atom_of = kept["sites"], kept["atom_of"]
            self.labels, self.dimension = kept["labels"], int(kept["dimension"])
            self.kept_orbitals = kept["orbitals"], int(kept["relaxed_at"]) or None
            irrep, self.kept = int(kept["irrep"]), str(kept["tag"])
        self.start_driver(irrep)
        self.state = self.driver.load_mps(self.kept)
        self.log(f"  taken up from {self.directory} at bond dimension {self.dimension}")

    # --- orbitals and integrals ---------------------------------------------

    def place(self, mol, mf, core, quao, atom_of):
        """Put a set of quasi-atomic orbitals on the chain and make its Hamiltonian.

        The first call chooses the hybrids and the order, from the Hartree-Fock
        density. Later ones, for orbitals that have moved a little, turn each
        atom's so that they follow the ones the state is written in.
        """
        overlap = mol.intor("int1e_ovlp")
        if self.sites is None:
            turn, labels = mirror_labels(mol, self.mirrors, quao, atom_of)
            half = overlap @ quao @ turn
            density = half.T @ mf.make_rdm1().reshape(-1, mol.nao, mol.nao).sum(axis=0) @ half
            better = orient(density, atom_of, labels)
            turn, density = turn @ better, better.T @ density @ better
            order, cost = arrange(density**2, atom_of, self.atom_order)
            self.sites = quao @ turn[:, order]
            self.atom_of, self.labels = atom_of[order], labels[order]
            self.log(f"  chain: atoms {' '.join(self.atom_names(mol))}   order cost {cost:.1f}   "
                     f"reflections kept {len(self.mirrors) if labels.any() else 0}")
        else:
            follow = quao.T @ overlap @ self.sites
            follow[atom_of[:, None] != self.atom_of[None, :]] = 0.0
            for a in np.unique(atom_of):
                block = np.ix_(atom_of == a, self.atom_of == a)
                u, _, vt = np.linalg.svd(follow[block])
                follow[block] = u @ vt
            self.sites = quao @ follow
        self.mol, self.overlap = mol, overlap
        dm = 2.0 * core @ core.T
        vj, vk = scf.hf.get_jk(mol, dm)
        h_ao = mf.get_hcore()
        field = h_ao + vj - 0.5 * vk
        n = self.sites.shape[1]
        self.constant = mol.energy_nuc() + 0.5 * np.sum(dm * (h_ao + field))
        self.one = self.sites.T @ field @ self.sites
        self.two = ao2mo.restore(1, ao2mo.kernel(mol, self.sites, compact=False), n)
        # What the reflections forbid is zero to rounding, and is made so.
        odd = np.bitwise_xor.outer(self.labels, self.labels)
        self.one[odd != 0] = 0.0
        self.two[np.bitwise_xor.outer(odd, odd) != 0] = 0.0
        self.hamiltonian = None

    def atom_names(self, mol):
        seen = dict.fromkeys(int(a) for a in self.atom_of)
        return [f"{mol.atom_symbol(a)}{a + 1}" for a in seen]

    def start_driver(self, irrep):
        if self.driver is None:
            self.driver = self.driver_type(
                scratch=str(self.directory), symm_type=self.symmetry_types.SU2,
                n_threads=self.threads, stack_mem=int(self.memory * 1024**3))
        self.driver.initialize_system(
            n_sites=len(self.atom_of), n_elec=int(self.neutral.sum()), spin=self.spin,
            pg_irrep=int(irrep), orb_sym=[int(x) for x in self.labels])
        self.irrep = int(irrep)
        self.hamiltonian = None

    def operator(self):
        if self.hamiltonian is None:
            self.hamiltonian = self.driver.get_qc_mpo(
                h1e=self.one, g2e=self.two, ecore=self.constant, iprint=0)
            self.identity = self.driver.get_identity_mpo()
        return self.hamiltonian

    def tensors_of(self, state):
        """A block2 state as tensors whose blocks carry their quantum numbers."""
        copy = self.driver.adjust_mps(self.driver.copy_mps(state, tag="READ"), dot=1)[0]
        if copy.center == copy.n_sites - 1 and copy.canonical_form[-1] == "K":
            # `adjust_mps` puts a centre at the left end into the form the reader
            # expects, and leaves one at the right end.
            copy.flip_fused_form(copy.center, None, self.driver.prule)
            copy.save_data()
        return self.tools.from_block2(copy)

    def state_of(self, tensors, tag):
        """The block2 state of a set of tensors, centred on the first site."""
        # The spin put to the left is not left to `to_block2` to infer: from what
        # the projection leaves of the first site it reads the wrong one.
        return self.tools.to_block2(
            tensors, [collections.Counter(b) for b in self.driver.basis], center=0, tag=tag,
            left_vacuum=self.driver.left_vacuum)

    def widen(self):
        """Mix every quantum number the chain can have back into the state.

        A truncated state has lost the sectors of least weight, and sweeps with
        noise do not bring back one that is missing on several bonds in a row:
        the sweeps then converge, discard nothing, and are wrong.
        """
        if self.dimension == 0:
            return
        spare = self.driver.get_random_mps(tag="SPARE", bond_dim=SPARE_BOND_DIMENSION, nroots=1)
        mixed = self.tensors_of(self.state) + self.tensors_of(spare) * SPARE_AMPLITUDE
        self.state = self.driver.adjust_mps(self.state_of(mixed, "WIDE"), dot=2)[0]

    # --- the ground state -----------------------------------------------------

    def look_for_ground_state(self, dimension):
        """Solve every symmetry the reflections allow at a small bond dimension
        and keep the lowest."""
        found = {}
        dimension = min(dimension, SCAN_BOND_DIMENSION)
        for irrep in range(1 << (len(self.mirrors) if self.labels.any() else 0)):
            self.start_driver(irrep)
            try:
                state = self.driver.get_random_mps(tag=f"SCAN{irrep}", bond_dim=dimension, nroots=1)
                found[irrep] = float(self.driver.dmrg(
                    self.operator(), state, n_sweeps=10, bond_dims=[dimension] * 10, tol=1e-6,
                    noises=[1e-4] * 4 + [1e-5] * 3 + [0.0] * 3, thrds=[1e-7] * 10, iprint=0))
            except (RuntimeError, AssertionError, IndexError):
                continue                   # no state of this symmetry
        if not found:
            raise SystemExit("no matrix product state of the spin asked for could be built")
        lowest = min(found, key=found.get)
        if len(found) > 1:
            gap = 1e3 * (sorted(found.values())[1] - found[lowest])
            self.log(f"  lowest symmetry {lowest} of {len(found)}, the next "
                     f"{gap:.1f} millihartree above, at bond dimension {dimension}")
        self.start_driver(lowest)
        self.operator()
        self.state = self.driver.load_mps(f"SCAN{lowest}")
        self.dimension = dimension

    def solve(self, dimension, tolerance=1e-8, sweeps=30):
        """The state at one bond dimension, from the one before.

        Two-site sweeps to `tolerance` in the energy, which give the discarded
        weight, then one-site sweeps on a copy. The copy is a stationary point
        among states of this bond dimension and is what the density matrices are
        taken from; the two-site state is truncated after its last optimisation
        and is not one.
        """
        if self.driver is None:
            self.look_for_ground_state(dimension)
        started = time.time()
        # A larger space is opened by noise; a state that only follows its
        # orbitals needs none.
        noises = []
        if dimension > self.dimension:
            self.widen()
            noises = [1e-5, 1e-5, 1e-6, 1e-6]
        swept, used = time.time(), time.process_time()
        noises += [0.0] * (sweeps - len(noises))
        mpo = self.operator()
        self.driver.clean_scratch = False
        self.driver.dmrg(mpo, self.state, n_sweeps=sweeps, bond_dims=[dimension] * sweeps,
                         tol=tolerance, noises=noises, thrds=[1e-10] * sweeps, iprint=0)
        _, weights, energies = self.driver.get_dmrg_results()
        self.scratch = scratch_gigabytes(self.directory)
        self.driver._dmrg.me.remove_partition_files()
        self.driver.clean_scratch = True
        done = len(energies)
        if done == sweeps:
            self.log(f"  bond dimension {dimension}: {sweeps} sweeps did not reach {tolerance:.0e}")
        self.dimension = dimension
        self.discarded_weight = float(weights[-1])
        self.two_site_energy = float(energies[-1][0])
        self.sweep_seconds = (time.time() - swept) / done
        # What a shared machine does not distort.
        self.sweep_cpu_seconds = (time.process_time() - used) / done
        self.sweeps = done
        self.ground = self.state
        if self.one_site_sweeps:
            copy = self.driver.copy_mps(self.state, tag="GROUND")
            copy, forward = self.driver.adjust_mps(copy, dot=1)
            n = self.one_site_sweeps
            self.driver.dmrg(mpo, copy, n_sweeps=n, bond_dims=[dimension] * n,
                             tol=0.1 * tolerance, noises=[0.0] * n, thrds=[1e-11] * n, iprint=0,
                             forward=forward)
            self.ground = copy
        self.timings["dmrg"] += time.time() - started

    # --- density matrices -------------------------------------------------------

    def density_matrices(self, state):
        """Squared norm, energy and spin-traced density matrices over the sites."""
        started = time.time()
        norm = self.driver.expectation(state, self.identity, state)
        one = np.asarray(self.driver.get_1pdm(state)) / norm
        # block2 orders <c+_i c+_j c_k c_l>; here [ij|kl] order.
        two = np.asarray(self.driver.get_2pdm(state)).transpose(0, 3, 1, 2) / norm
        energy = np.sum(one * self.one) + 0.5 * np.sum(two * self.two) + self.constant
        self.timings["density matrices"] += time.time() - started
        return float(norm), float(energy), one, two

    def no_sharing(self):
        """`Psi0`: the ground state with only neutral atoms, not normalised."""
        tensors = self.tensors_of(self.ground)
        n = len(self.atom_of)
        # An open shell is coupled to a singlet with a spin put to its left, which
        # carries an electron of its own where the spin is half-integral.
        for i in range(n - 1):
            if self.atom_of[i] == self.atom_of[i + 1]:
                continue
            whole = np.unique(self.atom_of[:i + 1])
            left = self.driver.left_vacuum.n + self.neutral[whole].sum()
            for site, leg in ((i, -1), (i + 1, 0)):
                tensor = tensors.tensors[site]
                tensor.blocks = [b for b in tensor.blocks if b.q_labels[leg].n == left]
                if not tensor.blocks:
                    raise SystemExit("the state has no part in which every atom is neutral")
        cut = self.state_of(tensors, "NEUTRAL")
        kept = self.driver.expectation(cut, self.identity, cut)
        shared = self.driver.expectation(cut, self.identity, self.ground)
        if abs(kept - shared) > PROJECTION_TOLERANCE:
            raise SystemExit(f"what was cut out of the state is not a projection of it: its "
                             f"squared norm is {kept:.10f} and its overlap with it {shared:.10f}")
        return cut

    def close(self):
        if not self.keep:
            shutil.rmtree(self.directory, ignore_errors=True)
