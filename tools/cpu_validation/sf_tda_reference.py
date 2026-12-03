#!/usr/bin/env python3
"""Reference numbers for collinear spin-flip TDA, made with PySCF.

    python3 sf_tda_reference.py <xyz> <basis> <2S> <hf|functional> [n_roots] [--brute]

    python3 sf_tda_reference.py ../../validation/inputs/sample_inputs/ch2_triplet.xyz sto-3g 2 hf 4 --brute

What the spin-flip decks under validation/inputs/cpu/mqc/sf-tda/ and
test/test_mqc_czt_sf_tda.f90 are pinned to. The reference is a high-spin UHF or
UKS state; the spin-flip matrix over alpha-occupied to beta-virtual pairs,

    A_{ia,jb} = delta_ij delta_ab (e^b_a - e^a_i) - c_x (ij|ab)

(plus a range-separated hybrid's attenuated exchange), is written out from
PySCF's four-index integrals over this repository's basis JSON and diagonalised
with NumPy. Nothing here is shared with the integral-direct operator in
backends/cenzontle/derivatives/mqc_czt_sf_tda.f90 but the formula.

<S^2> is made two ways. `s2_formula` is the closed expression the program
uses. `s2_brute` (--brute) writes the state out over Slater determinants of
one orthonormal basis, applies S+ and takes the norm; it is exponential in the
basis and is there to check the formula, which it does to 1e-8 on methylene in
STO-3G.

pyscf-forge's `pyscf.sftda` (TDA_SF, extype = 1, collinear_samples = -1) gives
the same roots as `sf_tda` to 1e-14 hartree for HF, BHandHLYP, CAM-B3LYP,
wB97X, TPSSh and PBE. It is not needed to run this file.
"""
import sys, itertools, json
import numpy as np
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent))
import gen_cpu_validation as g
from pyscf import gto, scf, dft, ao2mo

def mol_for(xyz, basis, spin, charge=0):
    lines = open(xyz).read().split('\n'); n = int(lines[0])
    atoms = [(l.split()[0], tuple(float(x) for x in l.split()[1:4])) for l in lines[2:2+n]]
    b = {s: g.bse_to_pyscf(basis, s) for s in {a[0] for a in atoms}}
    return gto.M(atom=atoms, basis=b, unit='Angstrom', cart=False, verbose=0, spin=spin, charge=charge)

def reference(mol, xc, grid=3):
    mf = scf.UHF(mol) if xc is None else dft.UKS(mol)
    if xc is not None:
        mf.xc = xc; mf.grids.level = grid
    mf.conv_tol = 1e-12; mf.conv_tol_grad = 1e-8; mf.max_cycle = 200
    mf.kernel(); assert mf.converged
    return mf

def sf_tda(mf, xc):
    mol = mf.mol
    ca, cb = mf.mo_coeff; ea, eb = mf.mo_energy
    na, nb = mol.nelec
    co, cv = ca[:, :na], cb[:, nb:]
    no, nv = co.shape[1], cv.shape[1]
    if xc is None:
        hyb, alpha, omega = 1.0, 0.0, 0.0
    else:
        omega, alpha, hyb = mf._numint.rsh_and_hybrid_coeff(xc, spin=mol.spin)
    # (ij|ab): i,j alpha occupied, a,b beta virtual
    ijab = ao2mo.general(mol, (co, co, cv, cv), compact=False).reshape(no, no, nv, nv)
    k = hyb * ijab
    if abs(omega) > 1e-12:
        with mol.with_range_coulomb(omega):
            lr = ao2mo.general(mol, (co, co, cv, cv), compact=False).reshape(no, no, nv, nv)
        k = k + (alpha - hyb) * lr
    a = -np.einsum('ijab->iajb', k).reshape(no*nv, no*nv)
    a[np.diag_indices(no*nv)] += (eb[nb:][None, :] - ea[:na][:, None]).ravel()
    w, v = np.linalg.eigh(a)
    return w, v.reshape(no, nv, -1)

def s2_formula(mf, x):
    """<S^2> of sum_ia X_ia b+_a a_i |0>, X normalised; O = C_a^T S C_b"""
    mol = mf.mol; ca, cb = mf.mo_coeff; na, nb = mol.nelec
    o = ca.T @ mf.get_ovlp() @ cb
    oo, ov = o[:na, :nb], o[:na, nb:]
    vo, vv = o[na:, :nb], o[na:, nb:]
    ms = 0.5*(na - nb) - 1.0
    return (ms*(ms + 1.0) + np.sum(ov*x)**2 + np.sum((x @ vv.T)**2)
            + np.sum((oo.T @ x)**2) + np.sum(vo**2))

def s2_brute(mf, x):
    """The same number from the state written out over determinants of one orthonormal basis"""
    mol = mf.mol; ca, cb = mf.mo_coeff; na, nb = mol.nelec
    n = ca.shape[1]
    o = ca.T @ mf.get_ovlp() @ cb          # beta MOs in the alpha-MO basis
    astr = list(itertools.combinations(range(n), na - 1))
    bstr = list(itertools.combinations(range(n), nb + 1))
    bidx = {s: k for k, s in enumerate(bstr)}
    psi = {}                                # (alpha string, beta string) -> coefficient
    for i in range(na):
        alpha = tuple(p for p in range(na) if p != i)
        sgn_a = (-1)**(na - 1 - i)          # a_i on |1..na>, operators ordered alpha then beta
        for a in range(n - nb):
            if abs(x[i, a]) < 1e-14: continue
            cols = list(range(nb)) + [nb + a]
            for bs in bstr:
                minor = np.linalg.det(o[np.ix_(bs, cols)])
                if abs(minor) < 1e-15: continue
                # a_i acts first, then b+_a appends to the beta part: passing the na-1 alpha
                # operators is a sign common to every term of this (i), kept explicit
                key = (alpha, bs)
                psi[key] = psi.get(key, 0.0) + x[i, a]*sgn_a*minor
    norm = sum(c*c for c in psi.values())
    # S+ = sum_p a+_p(alpha) a_p(beta) in the orthonormal basis; strings sorted, alpha before beta
    out = {}
    for (al, be), c in psi.items():
        for p in be:
            if p in al: continue
            kb = be.index(p)
            sgn = (-1)**(len(al) + kb)      # move a_p(beta) to its place past all alpha
            newb = tuple(q for q in be if q != p)
            ka = sum(1 for q in al if q < p)
            sgn *= (-1)**ka                  # insert a+_p(alpha)
            newa = tuple(sorted(al + (p,)))
            key = (newa, newb)
            out[key] = out.get(key, 0.0) + sgn*c
    spsm = sum(c*c for c in out.values())/norm
    ms = 0.5*(na - nb) - 1.0
    return ms*(ms + 1.0) + spsm, norm

if __name__ == '__main__':
    xyz, basis, spin, xc = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    xc = None if xc == 'hf' else xc
    mol = mol_for(xyz, basis, spin)
    mf = reference(mol, xc)
    w, v = sf_tda(mf, xc)
    print('E_ref', repr(mf.e_tot), 'S2_ref', mf.spin_square()[0])
    nshow = int(sys.argv[5]) if len(sys.argv) > 5 else 6
    for k in range(nshow):
        line = '%2d  w=%.10f  S2=%.8f' % (k, w[k], s2_formula(mf, v[:, :, k]))
        if '--brute' in sys.argv:
            b, nrm = s2_brute(mf, v[:, :, k]); line += '  brute=%.8f (norm %.8f)' % (b, nrm)
        print(line)
