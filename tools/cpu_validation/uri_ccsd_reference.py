#!/usr/bin/env python3
"""Reference energies for unrestricted RI-CCSD and RI-CCSD(T), by two routes.

Both take an exact-integral UHF reference and this repository's own basis JSON
for the orbital and the auxiliary set, which is what a deck asking for
`ri-ccsd` on an open shell computes.

`gen_cpu_validation.pyscf_uri_cc` is PySCF's spin-blocked UCCSD over a fitted ERI
object. It is what the validation manifest is generated from.

`spin_orbital` shares nothing with it past the mean field. It fits the
integrals itself, expands them to the whole antisymmetrised spin-orbital tensor
<pq||rs>, and hands that to PySCF's *general* spin-orbital CCSD, whose equations
have no spin cases in them to get wrong. It also takes what PySCF's own does not:
a spin with no electrons left outside the frozen core. n^4 in spin orbitals, so
small cases only.

Run it to compare the two and print the constants the unit tests carry::

    python tools/cpu_validation/uri_ccsd_reference.py
"""

from __future__ import annotations

import numpy as np

from gen_cpu_validation import bse_to_pyscf, pyscf_uri_cc

#: (label, atoms in Angstrom, basis, auxiliary basis, frozen core, multiplicity, charge)
CASES = [
    ("OH", [("O", 0, 0, 0), ("H", 0, 0, 0.9697)], "sto-3g", "cc-pvdz-rifit", 0, 2, 0),
    ("OH", [("O", 0, 0, 0), ("H", 0, 0, 0.9697)], "6-31g", "cc-pvdz-rifit", 0, 2, 0),
    ("OH", [("O", 0, 0, 0), ("H", 0, 0, 0.9697)], "6-31g", "cc-pvdz-rifit", 1, 2, 0),
    ("NH2", [("N", 0, 0, 0), ("H", 0, 0.8, 0.6), ("H", 0, -0.8, 0.6)], "6-31g",
     "cc-pvdz-rifit", 1, 2, 0),
    ("O2", [("O", 0, 0, 0), ("O", 0, 0, 1.2075)], "6-31g", "cc-pvdz-rifit", 0, 3, 0),
    ("O2", [("O", 0, 0, 0), ("O", 0, 0, 1.2075)], "6-31g", "cc-pvdz-rifit", 2, 3, 0),
    ("Li, one beta", [("Li", 0, 0, 0)], "cc-pvdz", "def2-svp-rifit", 0, 2, 0),
    ("Li, large basis", [("Li", 0, 0, 0)], "cc-pvtz", "def2-tzvp-rifit", 0, 2, 0),
    ("Li, no beta", [("Li", 0, 0, 0)], "cc-pvdz", "def2-svp-rifit", 1, 2, 0),
    ("H2 triplet", [("H", 0, 0, 0), ("H", 0, 0, 1.4)], "cc-pvdz", "cc-pvdz-rifit", 0, 3, 0),
    ("Be+ quartet", [("Be", 0, 0, 0)], "6-31g", "def2-svp-rifit", 0, 4, 1),
]


def unrestricted_reference(atoms, basis, multiplicity, charge=0, cart=False):
    """A converged exact-integral UHF over this repository's basis."""
    from pyscf import gto, scf

    symbols = {a[0] for a in atoms}
    mol = gto.M(atom=[(s, (x, y, z)) for s, x, y, z in atoms], unit="Angstrom",
                basis={s: bse_to_pyscf(basis, s) for s in symbols},
                charge=charge, spin=multiplicity - 1, cart=cart, verbose=0)
    mf = scf.UHF(mol)
    mf.conv_tol = 1e-13
    mf.conv_tol_grad = 1e-9
    mf.max_cycle = 200
    mf.kernel()
    if not mf.converged:
        raise SystemExit(f"PySCF UHF did not converge for {basis}")
    return mol, mf


def spin_orbital(mf, atoms, aux, frozen):
    """(CCSD correlation, (T), MP2) from the general spin-orbital equations."""
    import scipy.linalg
    from pyscf import df, gto, scf
    from pyscf.cc import gccsd, gccsd_t

    mol = mf.mol
    symbols = {a[0] for a in atoms}
    auxmol = df.addons.make_auxmol(mol, {s: bse_to_pyscf(aux, s) for s in symbols})
    nao = mol.nao
    three = df.incore.aux_e2(mol, auxmol).reshape(nao*nao, -1)
    factor = np.linalg.cholesky(auxmol.intor("int2c2e"))
    b_ao = scipy.linalg.solve_triangular(factor, three.T, lower=True).reshape(-1, nao, nao)

    # Spin orbitals in the order occupied alpha, occupied beta, virtual alpha,
    # virtual beta, with the fitted tensor zero between unlike spins.
    n = nao - frozen
    n_occ = [k - frozen for k in mol.nelec]
    order = ([(0, p) for p in range(n_occ[0])] + [(1, p) for p in range(n_occ[1])]
             + [(0, p) for p in range(n_occ[0], n)] + [(1, p) for p in range(n_occ[1], n)])
    b = np.zeros((b_ao.shape[0], 2*n, 2*n))
    for spin in (0, 1):
        c = mf.mo_coeff[spin][:, frozen:]
        block = np.einsum("Pmn,mp,nq->Ppq", b_ao, c, c, optimize=True)
        where = [k for k, (s, _) in enumerate(order) if s == spin]
        which = [p for s, p in order if s == spin]
        b[np.ix_(range(b.shape[0]), where, where)] = block[:, which][:, :, which]
    energies = np.array([mf.mo_energy[s][frozen + p] for s, p in order])
    chemists = np.einsum("Ppq,Prs->pqrs", b, b, optimize=True)
    v = chemists.transpose(0, 2, 1, 3) - chemists.transpose(0, 2, 3, 1)

    no = sum(n_occ)
    o, w = slice(0, no), slice(no, None)
    fake = gto.M(verbose=0)
    fake.nelectron = no
    fake.incore_anyway = True
    mycc = gccsd.GCCSD(scf.GHF(fake), mo_coeff=np.eye(2*n),
                       mo_occ=np.r_[np.ones(no), np.zeros(2*n - no)])
    eris = gccsd._PhysicistsERIs()
    eris.mol, eris.nocc, eris.orbspin = fake, no, None
    eris.fock, eris.mo_energy = np.diag(energies), energies
    eris.oooo, eris.ooov, eris.oovv = v[o, o, o, o], v[o, o, o, w], v[o, o, w, w]
    eris.ovov, eris.ovvo, eris.ovvv = v[o, w, o, w], v[o, w, w, o], v[o, w, w, w]
    eris.vvvv = v[w, w, w, w]
    mycc.conv_tol = 1e-12
    mycc.conv_tol_normt = 1e-8
    mycc.max_cycle = 200
    # Its mean field is a stand-in with no integrals to rebuild an energy from.
    mycc.get_e_hf = lambda *args, **kwargs: 0.0
    e_mp2, t1, t2 = mycc.init_amps(eris)
    mycc.kernel(t1, t2, eris)
    if not mycc.converged:
        raise SystemExit("PySCF GCCSD over fitted integrals did not converge")
    e_t = gccsd_t.kernel(mycc, eris, mycc.t1, mycc.t2, verbose=0)
    return float(mycc.e_corr), float(e_t), float(e_mp2)


def main():
    """Print both routes for every case, and their difference."""
    for label, atoms, basis, aux, frozen, mult, charge in CASES:
        mol, mf = unrestricted_reference(atoms, basis, mult, charge)
        ccsd, triples, mp2 = spin_orbital(mf, atoms, aux, frozen)
        print(f"{label} {basis}/{aux} frozen={frozen} mult={mult} nelec={mol.nelec}")
        print(f"   UHF {mf.e_tot:.12f}  MP2 {mp2:.12f}  CCSD {ccsd:.12f}  (T) {triples:.13f}")
        if min(mol.nelec) - frozen < 1:
            print("   dfuccsd: a spin has no active electrons, not run")
            continue
        escf, other, other_t, _ = pyscf_uri_cc(atoms, basis, aux, frozen, mult, charge)
        print(f"   dfuccsd differs by {escf - mf.e_tot:.1e} in UHF, {other - ccsd:.1e} in "
              f"CCSD and {other_t - triples:.1e} in (T)")


if __name__ == "__main__":
    main()
