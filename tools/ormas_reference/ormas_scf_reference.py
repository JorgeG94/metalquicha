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

Windows that exclude nothing have to give PySCF's CASSCF; that is checked first.

Run from anywhere: ``python3 tools/ormas_reference/ormas_scf_reference.py``
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from pyscf import gto, mcscf, scf
from pyscf.fci import cistring, direct_spin1
from scipy.linalg import expm
from scipy.optimize import minimize
from scipy.sparse.linalg import LinearOperator, eigsh

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "cpu_validation"))
from gen_cpu_validation import bse_to_pyscf  # noqa: E402


class RestrictedEnergy:
    """E(C), the restricted CI energy as a function of the orbitals, and dE/dC."""

    def __init__(self, mol, n_inactive, n_active, electrons, first, low, high):
        self.n_inactive, self.n_active, self.electrons = n_inactive, n_active, electrons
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
        self.pairs = [(p, q) for q in range(mol.nao) for p in range(q + 1, mol.nao)
                      if label[p] != label[q]]
        self.guess = None

    def lowest(self, h1, eri):
        """The lowest state over the allowed determinants, as a rectangle."""
        folded = direct_spin1.absorb_h1e(h1, eri, self.n_active, self.electrons, 0.5)

        def apply(x):
            full = np.zeros(self.shape)
            full[self.where] = np.ravel(x)
            image = direct_spin1.contract_2e(folded, full, self.n_active, self.electrons)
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
              kick=0.2):
    mol = gto.M(atom=atoms, unit="Angstrom", verbose=0,
                basis={s: bse_to_pyscf(basis, s) for s in {a[0] for a in atoms}})
    mf = scf.RHF(mol)
    mf.conv_tol = 1e-13
    mf.kernel()
    energies = []
    for start in range(starts):
        problem = RestrictedEnergy(mol, n_inactive, n_active, electrons, first, low, high)
        x = kick * (2.0 * np.random.default_rng(start).random(len(problem.pairs)) - 1.0)
        turn = expm(problem.antisymmetric(x if start else 0.0 * x, mol.nao))
        energy, slope = problem.minimise(mf.mo_coeff @ turn)
        print(f"   start {start}: {energy:.12f}   largest gradient {slope:.1e}", flush=True)
        energies.append(energy)
    return mf, min(energies)


N2_STRETCHED = [("N", (0.0, 0.0, 0.0)), ("N", (0.0, 0.0, 1.6))]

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
