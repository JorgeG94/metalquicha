"""Reference energies for orbitals optimised in an occupation-restricted space.

PySCF has no ORMAS-SCF. For a small molecule one can be written in a page: the
energy of a set of orbitals is the lowest eigenvalue over the determinants the
windows allow, picked out of PySCF's full CI, its derivative with respect to
the orbitals is the generalised Fock matrix of that state's density matrices,
and SciPy's BFGS minimises it. The CI is solved to convergence at every set of
orbitals, so this is the energy itself being minimised and not a model of it.

It shares no code with the Fortran and no method either: no orbital Hessian, no
response of the CI vector, no determinant addressing. Several starting points
are taken, and the spread between them is printed, since nothing promises one
minimum.

A state with one of another spin below it is asked for by its spin: a multiple
of `S^2 - S(S+1)`, by PySCF's own operator, is added to the Hamiltonian for the
eigensolver alone. It is zero on the state wanted, so the energy and its
derivative are the Hamiltonian's.

A frozen core (``keywords.mcscf.freeze_core``) is the same minimisation without
the rotations of the lowest orbitals.

Lone pairs held to their atoms (``keywords.mcscf.ormas.lone_pair_partition:
"atomic"``) are the same energy over fewer orbitals (`AtomicLonePairs`). Only the
rotations that move the valence space are variables. After each one the
quasi-atomic orbitals of the new valence space are found again by the Jacobi
sweeps of ``ieda_formation_reference.py``, and every atom's lone pairs and
bonding orbitals are the closest ones in its own. How they follow is
differentiated numerically, where the Fortran solves the linear equations of
the constraint. When that has settled, each atom's lone pairs become the fullest
natural orbitals of its block of the density, and it starts again, until
nothing turns. With no hole allowed them every choice of an atom's lone pairs
has them full, and their rotations into its bonding orbitals are variables too.

Windows that exclude nothing have to give PySCF's CASSCF; that is checked first.

Run from anywhere: ``python3 tools/ormas_reference/ormas_scf_reference.py``. With a
checkpoint file of CF4 for an argument it computes at those orbitals and minimises
nothing (`carbon_tetrafluoride_at`).
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from pyscf import ao2mo, gto, mcscf, scf
from pyscf.fci import cistring, direct_spin1, selected_ci, spin_op
from scipy.linalg import expm
from scipy.optimize import minimize
from scipy.sparse.linalg import LinearOperator, eigsh

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cpu_validation"))
from gen_cpu_validation import bse_to_pyscf  # noqa: E402
import ieda_formation_reference as formation  # noqa: E402


#: Hartree on `S^2 - S(S+1)` where a spin is asked for
SPIN_SHIFT = 1.0


class RestrictedEnergy:
    """E(C), the restricted CI energy as a function of the orbitals, and dE/dC."""

    def __init__(self, mol, n_inactive, n_active, electrons, first, low, high, hold_spin,
                 frozen=0):
        self.n_inactive, self.n_active, self.electrons = n_inactive, n_active, electrons
        # S(S+1) of `M_S = S`, the lowest spin the two counts allow.
        half = 0.5 * abs(electrons[0] - electrons[1])
        self.wanted = half * (half + 1.0) if hold_spin else None
        self.h = mol.intor("int1e_kin") + mol.intor("int1e_nuc")
        self.eri, self.nuclear = mol.intor("int2e"), mol.energy_nuc()
        edges = [*first, n_active + 1]
        subspace = [k for k in range(len(first)) for _ in range(edges[k], edges[k + 1])]
        strings = [[int(s) for s in cistring.make_strings(range(n_active), n)]
                   for n in electrons]

        def count(string, k):
            return sum(string >> i & 1 for i in range(n_active) if subspace[i] == k)

        allowed = np.array([[all(lo <= count(a, k) + count(b, k) <= hi
                                 for k, (lo, hi) in enumerate(zip(low, high)))
                             for b in strings[1]] for a in strings[0]])
        self.shape, self.where = allowed.shape, np.nonzero(allowed)
        label = [-1] * n_inactive + subspace + [99] * (mol.nao - n_inactive - n_active)
        self.pairs = [(p, q) for q in range(frozen, mol.nao) for p in range(q + 1, mol.nao)
                      if label[p] != label[q]]
        self.guess = None

    def lowest(self, h1, eri):
        """The lowest state over the allowed determinants, as a rectangle."""
        folded = direct_spin1.absorb_h1e(h1, eri, self.n_active, self.electrons, 0.5)

        def apply(x):
            full = np.zeros(self.shape)
            full[self.where] = np.ravel(x)
            image = direct_spin1.contract_2e(folded, full, self.n_active, self.electrons)
            if self.wanted is not None:
                image = image + SPIN_SHIFT * (
                    spin_op.contract_ss(full, self.n_active, self.electrons).reshape(self.shape)
                    - self.wanted * full)
            return image.reshape(self.shape)[self.where]

        size = len(self.where[0])
        if self.guess is None:
            diagonal = direct_spin1.make_hdiag(h1, eri, self.n_active, self.electrons)
            self.guess = np.full(size, 1e-3)
            self.guess[np.argmin(diagonal.reshape(self.shape)[self.where])] = 1.0
        w, v = eigsh(LinearOperator((size, size), matvec=apply, dtype=float), k=1,
                     which="SA", v0=self.guess, tol=1e-13, ncv=min(size - 1, 30))
        self.guess = v[:, 0]
        full = np.zeros(self.shape)
        full[self.where] = v[:, 0]
        if self.wanted is not None:
            found = spin_op.spin_square(full, self.n_active, self.electrons)[0]
            if abs(found - self.wanted) > 1e-6:
                raise SystemExit(f"the state has <S^2> = {found:.6f} and not {self.wanted}")
        return w[0], full

    def __call__(self, orbitals):
        """The energy and its derivative over `pairs`, C -> C exp(kappa)."""
        core, occupied = self.n_inactive, self.n_inactive + self.n_active
        active = slice(core, occupied)
        density = 2.0 * orbitals[:, :core] @ orbitals[:, :core].T
        fock = (self.h + np.einsum("pqrs,rs->pq", self.eri, density)
                - 0.5 * np.einsum("prqs,rs->pq", self.eri, density))
        constant = self.nuclear + 0.5 * np.sum(density * (self.h + fock))
        fock = orbitals.T @ fock @ orbitals
        occ = orbitals[:, :occupied]
        eri = np.einsum("pqrs,pi,qj,rk,sl->ijkl", self.eri, orbitals, occ, occ, occ,
                        optimize=True)
        energy, state = self.lowest(fock[active, active], eri[active, active, active, active])
        d1, d2 = self.densities(state)
        self.d1 = d1
        mean = (np.einsum("nitu,tu->ni", eri[:, :core, active, active], d1)
                - 0.5 * np.einsum("ntiu,tu->ni", eri[:, active, :core, active], d1))
        general = np.zeros_like(fock)
        general[:core] = 2.0 * (fock[:, :core] + mean).T
        general[active] = ((fock[:, active] @ d1).T
                           + np.einsum("tuvw,nuvw->tn", d2, eri[:, active, active, active]))
        slope = 2.0 * (general.T - general)
        return energy + constant, np.array([slope[p, q] for p, q in self.pairs])

    def densities(self, state):
        return direct_spin1.make_rdm12(state, self.n_active, self.electrons)

    def antisymmetric(self, values, n):
        kappa = np.zeros((n, n))
        for (p, q), x in zip(self.pairs, values):
            kappa[p, q], kappa[q, p] = x, -x
        return kappa

    def minimise(self, orbitals, threshold=2e-7):
        """BFGS over kappa from these orbitals, restarted at what it reaches."""
        n = orbitals.shape[1]

        def along(x):
            kappa = self.antisymmetric(x, n)
            energy, slope = self(orbitals @ expm(kappa))
            # From d/d(dkappa) of exp(kappa) exp(dkappa) to d/dkappa: the series
            # of the exponential's differential, transposed.
            term = 0.5 * self.antisymmetric(slope, n)
            total = term.copy()
            for k in range(1, 40):
                term = (kappa @ term - term @ kappa) / (k + 1)
                total += term
            return energy, np.array([2.0 * total[p, q] for p, q in self.pairs])

        for _ in range(8):
            found = minimize(along, np.zeros(len(self.pairs)), jac=True, method="BFGS",
                             options={"gtol": 1e-7, "maxiter": 500})
            orbitals = orbitals @ expm(self.antisymmetric(found.x, n))
            energy, slope = self(orbitals)
            if abs(slope).max() < threshold:
                return energy, abs(slope).max()
        return energy, abs(slope).max()


class FewHoles(RestrictedEnergy):
    """The same for a closed shell whose first subspace is nearly full, in holes.

    Every active electron is a hole that is not there: with `E_pq` for electrons
    and `H_pq` for holes, `E_pq = 2 delta_pq - H_qp`. Where the active space is
    mostly full there are few of them, only those strings are written down that a
    determinant may have, and the Hamiltonian over them is PySCF's selected CI's.
    """

    def __init__(self, mol, n_inactive, n_active, electrons, n_pairs, holes, frozen=0):
        self.n_inactive, self.n_active, self.electrons = n_inactive, n_active, electrons
        self.h = mol.intor("int1e_kin") + mol.intor("int1e_nuc")
        self.eri, self.nuclear = mol.intor("int2e"), mol.energy_nuc()
        self.empty = tuple(n_active - n for n in electrons)
        first = (1 << n_pairs) - 1
        self.strings = [np.array([s for s in cistring.make_strings(range(n_active), n)
                                  if (int(s) & first).bit_count() <= holes])
                        for n in self.empty]
        counts = [np.array([(int(s) & first).bit_count() for s in chosen])
                  for chosen in self.strings]
        allowed = counts[0][:, None] + counts[1] <= holes
        self.shape, self.where = allowed.shape, np.nonzero(allowed)
        self.links = selected_ci._all_linkstr_index(self.strings, n_active, self.empty)
        label = [-1] * n_inactive + [0] * n_pairs + [1] * (n_active - n_pairs) \
            + [99] * (mol.nao - n_inactive - n_active)
        self.pairs = [(p, q) for q in range(frozen, mol.nao) for p in range(q + 1, mol.nao)
                      if label[p] != label[q]]
        self.guess = None

    def vector(self, full):
        return selected_ci._as_SCIvector(full, self.strings)

    def lowest(self, h1, eri):
        n = self.n_active
        mean = 2.0 * np.einsum("pqrr->pq", eri) - np.einsum("prrq->pq", eri)
        constant = 2.0 * np.trace(h1) + np.trace(mean)
        h1 = -(h1 + mean)
        folded = ao2mo.restore(1, direct_spin1.absorb_h1e(h1, eri, n, self.empty, 0.5), n)

        def apply(x):
            full = np.zeros(self.shape)
            full[self.where] = np.ravel(x)
            image = selected_ci.contract_2e(folded, self.vector(full), n, self.empty, self.links)
            return np.asarray(image).reshape(self.shape)[self.where]

        size = len(self.where[0])
        if self.guess is None:
            diagonal = selected_ci.make_hdiag(h1, eri, self.strings, n, self.empty)
            self.guess = np.full(size, 1e-3)
            self.guess[np.argmin(np.reshape(diagonal, self.shape)[self.where])] = 1.0
        w, v = eigsh(LinearOperator((size, size), matvec=apply, dtype=float), k=1,
                     which="SA", v0=self.guess, tol=1e-13, ncv=30)
        self.guess = v[:, 0]
        full = np.zeros(self.shape)
        full[self.where] = v[:, 0]
        return w[0] + constant, full

    def densities(self, state):
        one = np.eye(self.n_active)
        h1 = selected_ci.make_rdm1(self.vector(state), self.n_active, self.empty)
        h2 = selected_ci.make_rdm2(self.vector(state), self.n_active, self.empty)
        d1 = 2.0 * one - h1.T
        # <E_pq E_rs>, less what is contracted: PySCF's d2 is <p+ r+ s q>.
        d2 = (4.0 * np.einsum("pq,rs->pqrs", one, one) - 2.0 * np.einsum("pq,sr->pqrs", one, h1)
              - 2.0 * np.einsum("rs,qp->pqrs", one, h1) + h2.transpose(1, 0, 3, 2)
              + np.einsum("ps,qr->pqrs", one, h1) - np.einsum("qr,ps->pqrs", one, d1))
        return d1, d2


class AtomicLonePairs:
    """Orbitals of the lowest energy with every lone pair on one atom.

    The orbitals are the core, held; the lone pairs, `n_pairs` of them; the rest
    of the valence space; and the others. The lone pairs are the first of the
    problem's two subspaces.
    """

    #: Radians, to differentiate how an atom's orbitals follow the valence space
    STEP = 1e-4

    def __init__(self, problem, mol, atoms, n_pairs, unit="Bohr", holes=1):
        tables = formation.aambs_tables()
        minimal = formation.build_minimal(atoms, tables, unit=unit)
        order = formation.minimal_file_order(minimal, atoms, tables)
        self.problem, self.n_pairs = problem, n_pairs
        self.overlap = mol.intor("int1e_ovlp")
        self.mixed = gto.intor_cross("int1e_ovlp", mol, minimal)[:, order]
        self.ranges, offset = [], 0
        for symbol, _ in atoms:
            _, _, core, valence = formation.aambs_shells(symbol, tables)
            self.ranges.append((offset + core, valence))
            offset += core + valence
        self.first = problem.n_inactive
        self.last = problem.n_inactive + problem.n_active
        self.moves = [(p, q) for p in range(self.last, mol.nao)
                      for q in range(self.first, self.last)]
        self.home, self.holes = None, holes

    @staticmethod
    def closest(vectors):
        u, _, vt = np.linalg.svd(vectors, full_matrices=False)
        return u @ vt

    def quasi_atoms(self, orbitals):
        _, atom_of, turn = formation.quasi_atomic(orbitals[:, self.first:self.last],
                                                  self.mixed, self.ranges)
        return atom_of, turn

    def seat(self, orbitals):
        """Put lone pairs that are nearly atomic on the atoms that have most of them."""
        atom_of, turn = self.quasi_atoms(orbitals)
        n, active = self.last - self.first, np.zeros((self.last - self.first,) * 2)
        share = np.array([[np.sum(turn[i, atom_of == a] ** 2) for a in range(len(self.ranges))]
                          for i in range(self.n_pairs)])
        where = share.argmax(axis=1)
        home, at = [-1] * n, [0, self.n_pairs]
        for a in range(len(self.ranges)):
            mine = turn[:, atom_of == a]
            pairs = self.closest(mine[:self.n_pairs][where == a].T)
            left = np.linalg.svd(np.eye(mine.shape[1]) - pairs @ pairs.T)[0]
            left = left[:, :mine.shape[1] - pairs.shape[1]]
            for kind, block in enumerate((pairs, left)):
                for column in (mine @ block).T:
                    active[:, at[kind]], home[at[kind]] = column, a
                    at[kind] += 1
        self.home = np.array(home)
        out = orbitals.copy()
        out[:, self.first:self.last] = orbitals[:, self.first:self.last] @ active
        return out

    def keep(self, orbitals):
        """Each atom's lone pairs and bonding orbitals, the closest its atom has."""
        atom_of, turn = self.quasi_atoms(orbitals)
        active = np.zeros_like(turn)
        for a in range(len(self.ranges)):
            mine = turn[:, atom_of == a]
            here = np.where(self.home == a)[0]
            pairs, rest = here[here < self.n_pairs], here[here >= self.n_pairs]
            inside = self.closest(mine[pairs].T)
            active[:, pairs] = mine @ inside
            other = mine[rest].T
            active[:, rest] = mine @ self.closest(other - inside @ (inside.T @ other))
        out = orbitals.copy()
        out[:, self.first:self.last] = orbitals[:, self.first:self.last] @ active
        return out

    def natural(self, orbitals):
        """Each atom's lone pairs its fullest natural orbitals, and how far they turned."""
        out, turned = orbitals.copy(), 0.0
        for a in range(len(self.ranges)):
            here = np.where(self.home == a)[0]
            n = int(np.sum(here < self.n_pairs))
            if n in (0, len(here)):
                continue
            _, vectors = np.linalg.eigh(-self.problem.d1[np.ix_(here, here)])
            block = np.zeros_like(vectors)
            block[:, :n] = vectors[:, :n] @ self.closest(vectors[:n, :n].T)
            block[:, n:] = vectors[:, n:] @ self.closest(vectors[n:, n:].T)
            turned = max(turned, abs(block[n:, :n]).max())
            out[:, self.first + here] = orbitals[:, self.first + here] @ block
        return out, turned

    def moved(self, orbitals, x):
        kappa = np.zeros((orbitals.shape[1],) * 2)
        for (p, q), value in zip(self.moves, x):
            kappa[p, q], kappa[q, p] = value, -value
        return self.keep(orbitals @ expm(kappa))

    def slope(self, orbitals, x):
        """The energy and its derivative along `moves`, what follows them included."""
        here = self.moved(orbitals, x)
        energy, partial = self.problem(here)
        total = np.zeros(len(x))
        for k in range(len(x)):
            step = np.zeros(len(x))
            step[k] = self.STEP
            change = (self.moved(orbitals, x + step) - self.moved(orbitals, x - step)) \
                / (2.0 * self.STEP)
            kappa = here.T @ self.overlap @ change
            total[k] = sum(g * 0.5 * (kappa[p, q] - kappa[q, p])
                           for g, (p, q) in zip(partial, self.problem.pairs))
        return energy, total

    def minimise(self, orbitals, threshold=1e-9, verbose=True, kick=0.0):
        """The energy and the orbitals, from a reference with its lone pairs in front.

        BFGS on the energy goes to the minimum, and has no digits left near it.
        The gradient has, and the rows of a table are first order in it, so from
        there on its zero is looked for with one Hessian, by differences.

        `kick` turns the start by up to that many radians along every variable, at
        random. Without it a symmetric start ends on the symmetric point, which
        may be a saddle and is then refused.
        """
        x = kick * (2.0 * np.random.default_rng(0).random(len(self.moves)) - 1.0)
        turn = np.zeros((orbitals.shape[1],) * 2)
        for (p, q), value in zip(self.moves, x):
            turn[p, q], turn[q, p] = value, -value
        orbitals, hessian = self.seat(orbitals @ expm(turn)), None
        if not self.holes:
            self.moves += [(self.first + p, self.first + q) for q in range(self.n_pairs)
                           for p in range(self.n_pairs, len(self.home))
                           if self.home[p] == self.home[q]]
        nothing = np.zeros(len(self.moves))
        for cycle in range(60):
            slope = 0.0
            if self.moves and hessian is None:
                found = minimize(lambda x: self.slope(orbitals, x), nothing, jac=True,
                                 method="BFGS", options={"gtol": 1e-5, "maxiter": 200})
                orbitals = self.moved(orbitals, found.x)
                hessian = np.array([(self.slope(orbitals, x)[1] - self.slope(orbitals, -x)[1])
                                    / 2e-3 for x in 1e-3 * np.eye(len(self.moves))])
                if np.linalg.eigvalsh(0.5 * (hessian + hessian.T))[0] < 0.0:
                    raise SystemExit("BFGS stopped at a saddle point")
            for _ in range(30 if self.moves else 0):
                along = self.slope(orbitals, nothing)[1]
                slope = abs(along).max()
                if slope < threshold:
                    break
                orbitals = self.moved(orbitals, -np.linalg.solve(hessian, along))
            energy, _ = self.problem(orbitals)
            turned_orbitals, turned = self.natural(orbitals) if self.holes else (orbitals, 0.0)
            if verbose:
                print(f"   cycle {cycle}: {energy:.12f}   largest gradient {slope:.1e}   "
                      f"lone pairs to turn by {turned:.1e}", flush=True)
            if max(turned, slope) < threshold:
                return energy, orbitals
            orbitals = turned_orbitals
        raise SystemExit("the lone pairs did not settle on their atoms")


def reference(atoms, basis, n_inactive, n_active, electrons, first, low, high, starts=4,
              kick=0.2, unit="Angstrom", hold_spin=False, frozen=0):
    mol = gto.M(atom=atoms, unit=unit, verbose=0,
                basis={s: bse_to_pyscf(basis, s) for s in {a[0] for a in atoms}})
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-13
    mf.kernel()
    energies = []
    for start in range(starts):
        problem = RestrictedEnergy(mol, n_inactive, n_active, electrons, first, low, high,
                                   hold_spin, frozen)
        x = kick * (2.0 * np.random.default_rng(start).random(len(problem.pairs)) - 1.0)
        turn = expm(problem.antisymmetric(x if start else 0.0 * x, mol.nao))
        energy, slope = problem.minimise(mf.mo_coeff @ turn)
        print(f"   start {start}: {energy:.12f}   largest gradient {slope:.1e}", flush=True)
        energies.append(energy)
    return mf, min(energies)


N2_STRETCHED = [("N", (0.0, 0.0, 0.0)), ("N", (0.0, 0.0, 1.6))]


WATER = [("O", (0.0, 0.0, 0.0)), ("H", (0.0, 1.43, 1.11)), ("H", (0.0, -1.43, 1.11))]
FLUORINE = [("F", (0.0, 0.0, 0.0)), ("F", (0.0, 0.0, 1.412))]


def water_on_its_atoms(holes):
    """Water with its two lone pairs held to the oxygen, from Hartree-Fock orbitals."""
    mol = gto.M(atom=WATER, unit="Bohr", verbose=0,
                basis={s: bse_to_pyscf("6-31g", s) for s in "OH"})
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-13
    mf.kernel()
    problem = RestrictedEnergy(mol, 1, 6, (4, 4), [1, 3], [4 - holes, 4], [4, 4 + holes],
                               False, frozen=1)
    held = AtomicLonePairs(problem, mol, WATER, 2, holes=holes)
    # The two virtual orbitals most like the free atoms', and among the four
    # valence occupied ones those with the most of the oxygen in front.
    c = mf.mo_coeff
    weight = c[:, 5:].T @ held.mixed @ np.linalg.inv(held.mixed.T @ np.linalg.solve(
        held.overlap, held.mixed)) @ held.mixed.T @ c[:, 5:]
    turn = np.linalg.eigh(-weight)[1]
    c = np.hstack([c[:, :5], c[:, 5:] @ turn])
    _, atom_of, rotation = formation.quasi_atomic(c[:, 1:7], held.mixed, held.ranges)
    on_oxygen = rotation[:4, atom_of == 0]
    order = np.linalg.eigh(-on_oxygen @ on_oxygen.T)[1]
    c[:, 1:5] = c[:, 1:5] @ order
    return held.minimise(c)[0]


def fluorine_on_its_atoms(distance, promoted=False):
    """F2 in 6-31G with one hole in six lone pairs held to their atoms.

    Every atom starts with its two pi orbitals and its 2s for lone pairs and the
    2p along the axis for its bond, turned out of that by 0.05 every way.

    The Hartree-Fock core is kept, so the energy depends on whose core it is, by
    3e-6 hartree. From 1.95 Angstrom the generalised Wolfsberg-Helmholz guess
    ends on a determinant with two electrons promoted from a pi* orbital into
    sigma*, 0.05 to 0.14 hartree above the lowest; `promoted` takes that one.
    """
    atoms = [("F", (0.0, 0.0, 0.0)), ("F", (0.0, 0.0, distance))]
    mol = gto.M(atom=atoms, unit="Angstrom", verbose=0,
                basis={"F": bse_to_pyscf("6-31g", "F")})
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-13
    mf.kernel()
    if promoted:
        kept, overlap = np.delete(mf.mo_coeff[:, :10], 7, axis=1), mol.intor("int1e_ovlp")

        def most_like_the_kept(energies=None, orbitals=None):
            share = np.sum((kept.T @ overlap @ orbitals) ** 2, axis=0)
            occupations = np.zeros(len(share))
            occupations[np.argsort(-share)[:9]] = 2.0
            return occupations

        mf = scf.RHF(mol)
        mf.conv_tol, mf.max_cycle, mf.get_occ = 1e-13, 200, most_like_the_kept
        mf.kernel(2.0 * kept @ kept.T)
        mf.mo_coeff = mf.mo_coeff[:, np.argsort(-mf.mo_occ, kind="stable")]
    print(f"   Hartree-Fock {mf.e_tot:.12f}")
    problem = RestrictedEnergy(mol, 2, 8, (7, 7), [1, 7], [11, 0], [12, 3], True, frozen=2)
    held = AtomicLonePairs(problem, mol, atoms, 6, unit="Angstrom")
    c = mf.mo_coeff.copy()
    inside = np.linalg.solve(held.mixed.T @ np.linalg.solve(held.overlap, held.mixed),
                             held.mixed.T @ c[:, 9:])
    c[:, 9:] = c[:, 9:] @ np.linalg.eigh(-c[:, 9:].T @ held.mixed @ inside)[1]
    _, atom_of, turn = formation.quasi_atomic(c[:, 2:10], held.mixed, held.ranges)
    pairs, bonds = [], []
    generator = np.array([[0, 1, -1, 1], [-1, 0, 1, 1], [1, -1, 0, 1], [-1, -1, -1, 0]])
    for a, (offset, count) in enumerate(held.ranges):
        mine = c[:, 2:10] @ turn[:, atom_of == a]
        # 2s, 2px, 2py and 2pz of this atom, as orthonormal orbitals of it.
        own = mine @ held.closest(mine.T @ held.mixed[:, offset:offset + count])
        own = own @ expm(0.05 * generator)
        bonds.append(own[:, 3])
        pairs += [own[:, k] for k in range(3)]
    c[:, 2:10] = np.column_stack(pairs + bonds)
    return held.minimise(c)[0]


def kept_orbitals(path, mol, atoms, basis):
    """The orbitals of a `keywords.mcscf.checkpoint` file, over PySCF's functions.

    The file has them in the order of the basis JSON, whose shells of s and p
    together PySCF takes apart, all s first. Orbitals put in the wrong order are
    not orthonormal.
    """
    from gen_cpu_validation import basis_file

    lines = Path(path).read_text().split("\n")
    at = next(i for i, line in enumerate(lines) if line.startswith("orbitals"))
    n_ao, n_mo = (int(x) for x in lines[at].split()[1:])
    values = np.array([float(x) for line in lines[at + 1:] for x in line.split()])
    orbitals = values.reshape(n_mo, n_ao).T
    shells, order, start = json.loads(basis_file(basis).read_text())["elements"], [], 0
    for symbol, _ in atoms:
        momenta = [m for shell in shells[str(gto.charge(symbol))]["electron_shells"]
                   for m in shell["angular_momentum"]]
        if max(momenta) > 1:
            raise SystemExit("the order of functions past p is not known here")
        offsets = np.concatenate([[0], np.cumsum([2 * m + 1 for m in momenta])])
        for k in sorted(range(len(momenta)), key=lambda k: momenta[k]):
            order += [start + offsets[k] + i for i in range(2 * momenta[k] + 1)]
        start += offsets[-1]
    orbitals = orbitals[order]
    left = orbitals.T @ mol.intor("int1e_ovlp") @ orbitals - np.eye(n_mo)
    if abs(left).max() > 1e-8:
        raise SystemExit("the file's orbitals are not of this molecule and basis")
    return orbitals


CARBON_TETRAFLUORIDE = [("C", (0.0, 0.0, 0.0))] + [
    ("F", tuple(0.77942286340599 * x for x in signs))
    for signs in ((1, 1, 1), (-1, -1, 1), (1, -1, -1), (-1, 1, -1))]


def carbon_tetrafluoride_at(path):
    """CF4 in 6-31G, one hole in twelve lone pairs, at the orbitals a run ended on.

    A minimisation is too much for a page of Python. What is computed is the energy
    of the run's orbitals and whether they are where this script would stop: its own
    gradient, by how much each atom's lone pairs are from its fullest natural
    orbitals, and how far the frozen core is outside PySCF's Hartree-Fock one. No
    curvature is taken, so nothing here says that the point is a minimum.
    """
    mol = gto.M(atom=CARBON_TETRAFLUORIDE, unit="Angstrom", verbose=0,
                basis={s: bse_to_pyscf("6-31g", s) for s in "CF"})
    problem = FewHoles(mol, 5, 20, (16, 16), 12, 1, frozen=5)
    held = AtomicLonePairs(problem, mol, CARBON_TETRAFLUORIDE, 12, unit="Angstrom")
    kept = kept_orbitals(path, mol, CARBON_TETRAFLUORIDE, "6-31g")
    # The core is frozen, so no gradient here says whether it is the right one.
    mf = scf.RHF(mol)
    mf.conv_tol, mf.conv_tol_grad = 1e-13, 1e-9
    mf.kernel()
    core = mf.mo_coeff[:, :5]
    outside = kept[:, :5] - core @ (core.T @ mol.intor("int1e_ovlp") @ kept[:, :5])
    orbitals = held.seat(kept)
    energy, along = held.slope(orbitals, np.zeros(len(held.moves)))
    print(f"   {energy:.12f}   largest gradient {abs(along).max():.1e}   "
          f"lone pairs to turn by {held.natural(orbitals)[1]:.1e}   "
          f"core outside PySCF's Hartree-Fock one by {np.linalg.norm(outside):.1e}")


def c2(distance):
    return [("C", (0.0, 0.0, 0.0)), ("C", (0.0, 0.0, distance))]


if __name__ == "__main__":
    if sys.argv[1:]:
        # The checkpoint of validation's cpu_cf4_6-31g_ormas_scf_one_hole_atomic
        print("CF4 6-31G, one hole in twelve lone pairs held to their atoms, at the orbitals "
              f"of {sys.argv[1]}")
        carbon_tetrafluoride_at(sys.argv[1])
        raise SystemExit
    print("N2 STO-3G at 1.6 A, (10,8), windows that exclude nothing")
    mf, everything = reference(N2_STRETCHED, "sto-3g", 2, 8, (5, 5), [1, 2], [0, 0], [2, 10],
                               starts=1)
    cas = mcscf.CASSCF(mf, 8, 10)
    cas.conv_tol, cas.conv_tol_grad = 1e-12, 1e-7
    cas.verbose = 0
    print(f"   PySCF CASSCF {cas.kernel()[0]:.12f}, difference "
          f"{everything - cas.e_tot:.1e}")
    print("N2 STO-3G at 1.6 A, (10,8), the first active orbital allowed one hole")
    _, one_hole = reference(N2_STRETCHED, "sto-3g", 2, 8, (5, 5), [1, 2], [1, 8], [2, 9])
    print(f"   reference {one_hole:.12f}")
    # Without the penalty both end on a triplet.
    for distance in (2.9, 3.4):
        print(f"C2 STO-3G at {distance} bohr, (8,8), one hole in the first active orbital, "
              "the singlet")
        _, singlet = reference(c2(distance), "sto-3g", 2, 8, (4, 4), [1, 2], [1, 6], [2, 7],
                               unit="Bohr", hold_spin=True)
        print(f"   reference {singlet:.12f}")
    for name, frozen in (("free", 0), ("frozen", 1)):
        print(f"Water 6-31G, (8,6), one hole in the first two active orbitals, the core {name}")
        mf, one_hole = reference(WATER, "6-31g", 1, 6, (4, 4), [1, 3], [3, 0], [4, 8],
                                 unit="Bohr", frozen=frozen)
        print(f"   reference {one_hole:.12f}")
    print("Water 6-31G, (8,6), windows that exclude nothing, the core frozen")
    mf, everything = reference(WATER, "6-31g", 1, 6, (4, 4), [1, 3], [0, 0], [4, 8], starts=1,
                               unit="Bohr", frozen=1)
    cas = mcscf.CASSCF(mf, 6, 8)
    cas.frozen, cas.verbose = 1, 0
    cas.conv_tol, cas.conv_tol_grad = 1e-12, 1e-7
    print(f"   PySCF CASSCF {cas.kernel()[0]:.12f}, difference "
          f"{everything - cas.e_tot:.1e}")
    print("F2 6-31G at 1.412 A, (14,8), one hole in the lone pairs, the core frozen")
    _, one_hole = reference(FLUORINE, "6-31g", 2, 8, (7, 7), [1, 7], [11, 0], [12, 3],
                            frozen=2)
    print(f"   reference {one_hole:.12f}")
    for holes in (1, 0):
        print(f"Water 6-31G, (8,6), {holes} holes in two lone pairs held to the oxygen, "
              "the core frozen")
        print(f"   reference {water_on_its_atoms(holes):.12f}")
    for distance in (1.95, 2.35, 2.4, 2.55):
        for promoted in (False, True):
            print(f"F2 6-31G at {distance} A, (14,8), one hole in six lone pairs held to "
                  "their atoms, the core frozen, from the "
                  f"{'promoted' if promoted else 'lowest'} determinant")
            print(f"   reference {fluorine_on_its_atoms(distance, promoted):.12f}")
