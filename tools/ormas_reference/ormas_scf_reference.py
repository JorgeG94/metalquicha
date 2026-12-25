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

Windows that exclude nothing have to give PySCF's CASSCF; that is checked first.

Run from anywhere: ``python3 tools/ormas_reference/ormas_scf_reference.py``
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from pyscf import gto, mcscf, scf
from pyscf.fci import cistring, direct_spin1, spin_op
from scipy.linalg import expm
from scipy.optimize import minimize
from scipy.sparse.linalg import LinearOperator, eigsh

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cpu_validation"))
from gen_cpu_validation import bse_to_pyscf  # noqa: E402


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
        d1, d2 = direct_spin1.make_rdm12(state, self.n_active, self.electrons)
        mean = (np.einsum("nitu,tu->ni", eri[:, :core, active, active], d1)
                - 0.5 * np.einsum("ntiu,tu->ni", eri[:, active, :core, active], d1))
        general = np.zeros_like(fock)
        general[:core] = 2.0 * (fock[:, :core] + mean).T
        general[active] = ((fock[:, active] @ d1).T
                           + np.einsum("tuvw,nuvw->tn", d2, eri[:, active, active, active]))
        slope = 2.0 * (general.T - general)
        return energy + constant, np.array([slope[p, q] for p, q in self.pairs])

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


def c2(distance):
    return [("C", (0.0, 0.0, 0.0)), ("C", (0.0, 0.0, distance))]


if __name__ == "__main__":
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
