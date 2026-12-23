#!/usr/bin/env python3
"""Reference RI-MP2-F12 and RI-CCSD(T)-F12 energies, in numpy.

No package this suite can install computes what `ri-mp2-f12` does: PySCF's
`mp2f12_slow` has no coupling term, and Psi4's `mp2-f12` replaces the Slater
geminal by six Gaussians, which moves water by 4e-5 hartree. So the reference is
this script: ansatz 3C(FIX), CABS+, the exact geminal exp(-z r)/(-z).

It shares no algorithm with the Fortran. Here every intermediate is a full
four-index tensor over all occupied pairs, assembled from the operator
expressions; there, two elements per pair come out of one matrix. Its equations
were checked against Psi4 on four hydrogens in an s-only basis, where both can
use the same Gaussian fit in closed form: the two agree to 1e-9.

The coupled cluster correction takes its amplitudes from PySCF. It contracts the
kernels with them over the atomic orbitals; the Fortran works per pair in the
molecular ones.

The Slater integrals come from libfint, which is what the program uses too, so
an integral error would be common to both. They were checked separately: s
functions against numerical quadrature, and the zero-exponent Yukawa kernel
against PySCF's Coulomb integrals.

Build the shim once, from a build configured with -DMQC_ENABLE_F12=ON::

    gfortran -O2 -fopenmp -fPIC -shared -o libf12_shim.so \\
        tools/cpu_validation/f12_shim.f90 -J /tmp \\
        -I build/_deps/libfint-build/include \\
        -Wl,--whole-archive build/_deps/libfint-build/src/libfint.a -Wl,--no-whole-archive

and point F12_SHIM at it. That needs a libfint compiled with
-DCMAKE_POSITION_INDEPENDENT_CODE=ON.

Run directly, it prints the energies the unit test pins::

    F12_SHIM=./libf12_shim.so python tools/cpu_validation/ri_f12_reference.py
"""

from __future__ import annotations

import ctypes
import os
from types import SimpleNamespace

import numpy as np
from scipy.linalg import eigh
from pyscf import gto, scf

_SHIM = None

#: Eigenvalues of the projected complementary overlap kept, as in the program.
CABS_THRESHOLD = 1e-8

ENV_F12_ZETA = 9


def shim():
    global _SHIM
    if _SHIM is None:
        path = os.environ.get("F12_SHIM")
        if not path:
            raise SystemExit("set F12_SHIM to the library built from f12_shim.f90")
        _SHIM = ctypes.CDLL(os.path.abspath(path))
    return _SHIM


def geminal(mol, yukawa, zeta, slices):
    """(ij|k|kl) for the Slater or the Yukawa kernel, over PySCF shell slices."""
    env = mol._env.copy()
    env[ENV_F12_ZETA] = zeta
    loc = mol.ao_loc_nr().astype(np.int32)
    shape = [int(loc[slices[2*k + 1]] - loc[slices[2*k]]) for k in range(4)]
    out = np.empty(shape)
    ptr = lambda a: a.ctypes.data_as(ctypes.c_void_p)
    keep = [np.array(slices, np.int32), mol._atm.astype(np.int32).ravel(),
            mol._bas.astype(np.int32).ravel()]
    shim().f12_fill(ctypes.c_int(yukawa), ptr(keep[0]), ctypes.c_int(mol.natm),
                    ctypes.c_int(mol.nbas), ctypes.c_int(env.size), ptr(keep[1]),
                    ptr(keep[2]), ptr(env), ptr(loc), *map(ctypes.c_int, shape), ptr(out))
    return out


def ghosts(mol, basis):
    """`basis` on the atoms of `mol`, with no nuclear charge."""
    atoms = [("ghost-" + mol.atom_symbol(i), tuple(mol.atom_coord(i))) for i in range(mol.natm)]
    return gto.M(atom=atoms, unit="Bohr", verbose=0,
                 basis={"ghost-" + s: b for s, b in basis.items()})


def unit_shell(mol):
    """One s function equal to one everywhere, on the first atom."""
    unit = gto.M(atom=[("ghost-H", tuple(mol.atom_coord(0)))], unit="Bohr", verbose=0,
                 basis={"ghost-H": [[0, [1.0, 1.0]]]})
    unit._env[unit._bas[0, 5]] = 0.0
    unit._env[unit._bas[0, 6]] = np.sqrt(4*np.pi)
    return unit


def intermediates(mol, cabs_basis, zeta, frozen=0, aux_basis=None, conv_tol=1e-13):
    """The reference, the union space, and every two-electron block over it.

    `aux_basis` None keeps the integrals exact; otherwise each is replaced by
    its robust density fit. Tensors are indexed [i, j, P, Q] = <ij|op|PQ>.
    """
    mf = scf.RHF(mol)
    mf.conv_tol = conv_tol
    mf.conv_tol_grad = 1e-9
    mf.kernel()
    n, no = mol.nao, mol.nelectron // 2
    c = mf.mo_coeff
    union = mol + ghosts(mol, cabs_basis)
    nu, nb, nbu = union.nao, mol.nbas, union.nbas

    # Complementary orbitals: what is left once the orbitals are projected out.
    s = union.intor("int1e_ovlp")
    w, y = eigh(s[n:, n:] - s[n:, :n] @ c @ c.T @ s[:n, n:])
    keep = w > CABS_THRESHOLD
    y = y[:, keep]/np.sqrt(w[keep])
    cu = np.zeros((nu, n + keep.sum()))
    cu[:n, :n] = c
    cu[:n, n:] = -c @ (c.T @ s[:n, n:] @ y)
    cu[n:, n:] = y

    ca = c[:, frozen:no]

    if aux_basis is None:
        def ao(yukawa, z):
            return geminal(union, yukawa, z, (0, nbu, 0, nb, 0, nbu, 0, nb))

        def half(yukawa, z):
            g = np.einsum("PiQj,ia,jb->PaQb", ao(yukawa, z), ca, ca, optimize=True)
            return np.einsum("PaQb,PR,QS->abRS", g, cu, cu, optimize=True)
    else:
        full = union + ghosts(mol, aux_basis)
        unit = full + unit_shell(mol)
        na = full.nbas
        xx = (nbu, na, na, na + 1)

        def three_ao(yukawa, z):
            return geminal(unit, yukawa, z, (0, nbu, 0, nb) + xx)[..., 0]

        def three(yukawa, z):
            return np.einsum("PmA,PR,mi->iRA", three_ao(yukawa, z), cu, ca, optimize=True)

        def two(yukawa, z):
            return geminal(unit, yukawa, z, xx + xx)[:, 0, :, 0]

        d = np.linalg.solve(two(1, 0.0), three(1, 0.0).transpose(0, 2, 1)).transpose(0, 2, 1)

        def ao(yukawa, z):
            fit = np.linalg.solve(two(1, 0.0), three_ao(1, 0.0).reshape(nu*n, -1).T).T
            g = three_ao(yukawa, z).reshape(nu*n, -1) - 0.5*fit @ two(yukawa, z)
            t = fit @ g.T
            return (t + t.T).reshape(nu, n, nu, n)

        def half(yukawa, z):
            g = three(yukawa, z) - 0.5*d @ two(yukawa, z)
            t = np.einsum("iPA,jQA->ijPQ", d, g, optimize=True)
            return t + t.transpose(1, 0, 3, 2)

    def on_pairs(yukawa, z, tau):
        """The kernel on pair functions tau[i, j, m, n] over the atomic orbitals."""
        return np.einsum("PmQn,ijmn,PR,QS->ijRS", ao(yukawa, z), tau, cu, cu, optimize=True)

    # J and K over the union are exact in either case.
    dm = 2*c[:, :no] @ c[:, :no].T
    h = union.intor("int1e_kin") + union.intor("int1e_nuc")
    j = np.einsum("PQkl,kl->PQ", union.intor("int2e", shls_slice=(0, nbu, 0, nbu, 0, nb, 0, nb))
                  .reshape(nu, nu, n, n), dm, optimize=True)
    k = 0.5*np.einsum("PkQl,kl->PQ", union.intor("int2e", shls_slice=(0, nbu, 0, nb, 0, nbu, 0, nb))
                      .reshape(nu, n, nu, n), dm, optimize=True)
    hj = cu.T @ (h + j) @ cu
    k = cu.T @ k @ cu
    act = slice(frozen, no)
    f2 = half(0, 2*zeta)/zeta**2
    return SimpleNamespace(
        mf=mf, e=mf.mo_energy, n=n, no=no, nr=cu.shape[1], frozen=frozen, zeta=zeta,
        hj=hj, k=k, f=hj - k, cu=cu, on_pairs=on_pairs,
        F=-half(0, zeta)/zeta, G=half(1, 0.0), F2=f2,
        FG=-half(1, zeta)[:, :, act, act]/zeta)


def swap(a):
    """Exchange the two electrons in both bra and ket."""
    return a.transpose(1, 0, 3, 2)


def con(a, b):
    return np.einsum("ijPQ,klPQ->ijkl", a, b, optimize=True)


def f12_tensors(m):
    """V, X, B and the coupling C of ansatz 3C, over all active pairs."""
    o, v, p, x = slice(0, m.no), slice(m.no, m.n), slice(0, m.n), slice(m.n, m.nr)
    act = slice(m.frozen, m.no)
    F, f = m.F, m.f

    def projected(a, b):
        t = con(a[:, :, x, o], b[:, :, x, o])
        return con(a[:, :, p, p], b[:, :, p, p]) + t + swap(t)

    def one(spectator, left, right, op):
        t = np.einsum("ijPS,PR,klRS->ijkl", F[:, :, left, spectator], op[left, right],
                      F[:, :, right, spectator], optimize=True)
        t = 0.5*(t + t.transpose(2, 3, 0, 1))
        return t + swap(t)

    every = slice(0, m.nr)
    V = m.FG - projected(F, m.G)
    X = m.F2[:, :, act, act] - projected(F, F)
    Q = np.einsum("ijPl,Pk->ijkl", m.F2[:, :, :, act], m.hj[:, act], optimize=True)
    Q = Q + swap(Q)
    B = m.F2[:, :, act, act]*m.zeta**2 + 0.5*(Q + Q.transpose(2, 3, 0, 1))
    B = (B - one(every, every, every, m.k) - one(o, every, every, f) + one(x, o, o, f)
         - one(v, p, p, f) - 2*one(x, o, every, f) - 2*one(v, x, p, f))
    C = np.einsum("ijax,xb->ijab", F[:, :, v, x], f[x, v], optimize=True)
    return V, X, B, C + swap(C)


def cabs_singles(m):
    f = m.f[m.no:, m.no:]
    w, u = np.linalg.eigh(f)
    return float(2*((m.f[:m.no, m.no:] @ u)**2/(m.e[:m.no, None] - w)).sum())


def ri_mp2_f12(mol, cabs_basis, zeta, frozen=0, aux_basis=None):
    """The energy and its parts, hartree."""
    m = intermediates(mol, cabs_basis, zeta, frozen, aux_basis)
    V, X, B, C = f12_tensors(m)
    eo, ev = m.e[m.frozen:m.no], m.e[m.no:m.n]
    na = len(eo)
    g = m.G[:, :, m.no:m.n, m.no:m.n]
    dn = 1/(ev[:, None] + ev - eo[:, None, None, None] - eo[:, None, None])
    V = V - np.einsum("ijab,ijab,klab->klij", g, dn, C, optimize=True)
    singlet = triplet = 0.0
    for i in range(na):
        for j in range(i + 1):
            b = (B[i, j] - (eo[i] + eo[j])*X[i, j]
                 - np.einsum("ab,ab,klab->kl", C[i, j], dn[i, j], C, optimize=True))
            v = V[i, j]
            singlet += (0.5 if i == j else 1.0)*((v[i, j] + v[j, i]) + 0.25*(b[i, j] + b[j, i]))
            if i != j:
                triplet += 3*(0.5*(v[i, j] - v[j, i]) + 0.0625*(b[i, j] - b[j, i]))
    t = -g*dn
    os_part = float((t*g).sum())
    ss_part = float((t*(g - g.transpose(0, 1, 3, 2))).sum())
    singles = cabs_singles(m)
    return SimpleNamespace(
        scf=float(m.mf.e_tot), mp2_same_spin=ss_part, mp2_opposite_spin=os_part,
        singlet=singlet, triplet=triplet, f12=singlet + triplet, cabs_singles=singles,
        n_cabs=m.nr - m.n,
        total=float(m.mf.e_tot) + ss_part + os_part + singlet + triplet + singles)


def ri_ccsd_f12(mol, cabs_basis, zeta, frozen=0, aux_basis=None, triples=True):
    """CCSD(T) with the perturbative correction (2)_F12-bar.

    Eqs. (F12 energy) to (C) of Kumar, Neese and Valeev, J. Chem. Phys. 153,
    094105 (2020), arXiv:2008.03237, without its pair-natural-orbital
    truncation: E = 2 V~ + B~, where V~ is V plus (V + C) contracted with the
    converged doubles and V with the converged singles, and B~ has no coupling
    to the conventional doubles. (T) is the ordinary one.
    """
    from pyscf.cc import ccsd, dfccsd
    m = intermediates(mol, cabs_basis, zeta, frozen, aux_basis)
    if aux_basis is None:
        mycc = ccsd.CCSD(m.mf, frozen=frozen or None)
    else:
        mycc = dfccsd.RCCSD(m.mf, frozen=frozen or None)
        mycc.with_df = mycc.with_df.__class__(mol, auxbasis=aux_basis)
    mycc.conv_tol, mycc.conv_tol_normt, mycc.max_cycle = 1e-12, 1e-9, 200
    eris = mycc.ao2mo()
    mycc.kernel(eris=eris)
    e_t = float(mycc.ccsd_t(eris=eris)) if triples else 0.0
    t1, t2 = mycc.t1, mycc.t2

    V, X, B, C = f12_tensors(m)
    eo = m.e[m.frozen:m.no]
    na, act = len(eo), slice(m.frozen, m.no)
    co, cv = m.mf.mo_coeff[:, act], m.mf.mo_coeff[:, m.no:]

    # What the amplitudes turn |ij> into, over the atomic orbitals.
    dressed = cv @ t1.T
    tau = (np.einsum("ijab,ma,nb->ijmn", t2, cv, cv, optimize=True)
           + np.einsum("mi,nj->ijmn", co, dressed) + np.einsum("mi,nj->ijmn", dressed, co))
    g = m.on_pairs(1, 0.0, tau)
    fg = -m.on_pairs(1, zeta, tau)/zeta
    o, p, x = slice(0, m.no), slice(0, m.n), slice(m.n, m.nr)
    held = con(g[:, :, x, o], m.F[:, :, x, o])
    held = con(g[:, :, p, p], m.F[:, :, p, p]) + held + swap(held)
    V = V + fg[:, :, act, act] - held + np.einsum("ijab,klab->ijkl", t2, C, optimize=True)

    singlet = triplet = 0.0
    for i in range(na):
        for j in range(i + 1):
            b, v = B[i, j] - (eo[i] + eo[j])*X[i, j], V[i, j]
            singlet += (0.5 if i == j else 1.0)*((v[i, j] + v[j, i]) + 0.25*(b[i, j] + b[j, i]))
            if i != j:
                triplet += 3*(0.5*(v[i, j] - v[j, i]) + 0.0625*(b[i, j] - b[j, i]))
    singles = cabs_singles(m)
    return SimpleNamespace(
        scf=float(m.mf.e_tot), ccsd=float(mycc.e_corr), cc_triples=e_t, singlet=singlet,
        triplet=triplet, f12=singlet + triplet, cabs_singles=singles, t1=t1, t2=t2,
        total=float(m.mf.e_tot + mycc.e_corr) + e_t + singlet + triplet + singles)


if __name__ == "__main__":
    from gen_cpu_validation import bse_to_pyscf

    table = lambda name: {s: bse_to_pyscf(name, s) for s in "OH"}
    molecule = gto.M(atom=[("O", (0, 0, 0.1173)), ("H", (0, 0.7572, -0.4692)), ("H", (0, -0.7572, -0.4692))],
                     basis=table("cc-pvdz-f12"), verbose=0)
    for aux_name in (None, "aug-cc-pvdz-rifit", "aug-cc-pvtz-rifit"):
        for n_frozen in (1, 0):
            r = ri_mp2_f12(molecule, table("cc-pvdz-f12-optri"), 1.0, n_frozen,
                           table(aux_name) if aux_name else None)
            print(f"{aux_name or 'exact':18s} frozen {n_frozen}: {r}", flush=True)
    r = ri_ccsd_f12(molecule, table("cc-pvdz-f12-optri"), 1.0, 1, table("aug-cc-pvtz-rifit"))
    print(f"CCSD(T) {r.singlet=} {r.triplet=} {r.cc_triples=} {r.cabs_singles=}", flush=True)
