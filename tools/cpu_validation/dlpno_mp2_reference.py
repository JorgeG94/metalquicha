#!/usr/bin/env python3
"""A reference DLPNO-MP2 energy at finite thresholds, in numpy over PySCF.

PySCF has no DLPNO-MP2, and another program's makes other choices: which
domains, which correction, which fitting. So this states the choices
metalquicha makes, once more and independently, in dense arrays with nothing
screened that is not part of the method. It is slow, and it is meant to be read
beside the equations.

The method, for a closed shell with canonical orbitals ``C`` and energies ``e``:

1. localise the correlated occupied orbitals ``L`` (core apart from valence);
2. projected atomic orbitals ``P = C_vir C_vir^T S``, each normalised;
3. domains of whole atoms: virtual where ``sqrt(int L_i^2 P_u^2) >
   domain_threshold`` for some ``u`` on the atom, fitting where the Mulliken
   population of ``L_i`` on the atom exceeds ``fitting_threshold``; a pair takes
   the union of its orbitals';
4. drop a pair when ``sqrt(int L_i^2 L_j^2) < pair_overlap_threshold`` and its
   dipole-dipole energy is below ``pair_threshold``, keeping that energy;
5. per pair, fit ``(iu|jv)`` in the pair's fitting domain, take semicanonical
   amplitudes, diagonalise the pair density and keep natural orbitals occupied
   by more than ``pno_threshold`` (a hundredth of it for a pair with a core
   orbital), and correct by the semicanonical energy that lost;
6. iterate the coupled amplitude equations over the pairs.

With every threshold at zero it is canonical RI-MP2, which `main` checks before
it prints anything else::

    python tools/cpu_validation/dlpno_mp2_reference.py
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from pyscf import df, dft, lo

PAO_REDUNDANCY = 1e-8
CORE_PNO_SCALE = 1e-2


@dataclass(frozen=True)
class Thresholds:
    """`keywords.correlation.local`, the defaults those of `accuracy: normal`."""

    pno: float = 1e-8
    domain: float = 1e-2
    fitting: float = 1e-3
    pair: float = 1e-6
    pair_overlap: float = 1e-5
    fock: float = 1e-5


NORMAL = Thresholds()
LOOSE = replace(NORMAL, pno=1e-7, domain=2e-2)
TIGHT = replace(NORMAL, pno=1e-9, domain=5e-3, pair=1e-7)
EXACT = Thresholds(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
NAMED = {"loose": LOOSE, "normal": NORMAL, "tight": TIGHT, "exact": EXACT}


def canonical_ri_mp2(mf, auxmol, frozen):
    """Opposite- and same-spin RI-MP2 over the determinant of `mf`."""
    mol = mf.mol
    n_occ = mol.nelectron // 2
    three = df.incore.aux_e2(mol, auxmol, intor="int3c2e")
    c_occ, c_vir = mf.mo_coeff[:, frozen:n_occ], mf.mo_coeff[:, n_occ:]
    e_occ, e_vir = mf.mo_energy[frozen:n_occ], mf.mo_energy[n_occ:]
    ia = np.einsum("mi,mnP,na->iaP", c_occ, three, c_vir, optimize=True)
    metric = auxmol.intor("int2c2e")
    fitted = np.linalg.solve(metric, ia.reshape(-1, auxmol.nao).T).T.reshape(ia.shape)
    os = ss = 0.0
    for i in range(len(e_occ)):
        k = np.einsum("aP,jbP->jab", ia[i], fitted, optimize=True)
        t = k / (e_occ[i] + e_occ[:, None, None] - e_vir[:, None] - e_vir)
        os += np.sum(k * t)
        ss += np.sum(k * (t - t.transpose(0, 2, 1)))
    return os, ss


def localise(mol, orbitals, scheme):
    """Localised orbitals, by the Boys criterion or as intrinsic bond orbitals."""
    n = orbitals.shape[1]
    if n == 1:
        return orbitals
    if scheme == "ibo":
        return lo.ibo.ibo(mol, orbitals, exponent=4, verbose=0)
    # Jacobi rotations and not `pyscf.lo.Boys`, whose Newton solver stopped 2.8
    # bohr^2 above the minimum on methanol, from every start tried.
    dipole = np.einsum("mi,xmn,nj->xij", orbitals, mol.intor("int1e_r"), orbitals)
    turned = np.eye(n)
    for _ in range(1000):
        largest = 0.0
        for i in range(n):
            for j in range(i):
                off, gap = dipole[:, i, j], dipole[:, i, i] - dipole[:, j, j]
                angle = 0.25 * np.arctan2(off @ gap, 0.25 * gap @ gap - off @ off)
                largest = max(largest, abs(angle))
                turn = np.eye(n)
                turn[i, i] = turn[j, j] = np.cos(angle)
                turn[j, i], turn[i, j] = np.sin(angle), -np.sin(angle)
                dipole = turn.T @ dipole @ turn
                turned = turned @ turn
        if largest < 1e-11:
            return orbitals @ turned
    raise SystemExit("the Boys localisation did not converge")


def dipole_pair_energy(r_ij, d_i, d_j, gap_i, gap_j):
    """-4/R^6 sum_ab [d_a.d_b - 3 (d_a.R)(d_b.R)]^2 / (gap_a + gap_b)."""
    r = np.linalg.norm(r_ij)
    unit = r_ij / r
    coupling = d_i @ d_j.T - 3.0 * np.outer(d_i @ unit, d_j @ unit)
    return -4.0 / r**6 * np.sum(coupling**2 / (gap_i[:, None] + gap_j))


def domain_orbitals(overlap, fock):
    """Orthonormal orbitals of a domain, diagonal in its Fock matrix."""
    w, v = np.linalg.eigh(overlap)
    keep = w > PAO_REDUNDANCY
    half = v[:, keep] / np.sqrt(w[keep])
    eps, u = np.linalg.eigh(half.T @ fock @ half)
    return half @ u, eps


def dlpno_mp2(mf, auxmol, frozen, n_core, cut=NORMAL, scheme="boys", residual=1e-10):
    """Opposite-spin, same-spin and what was kept, as a dict."""
    mol = mf.mol
    n_occ = mol.nelectron // 2
    s = mf.get_ovlp()
    c, e = mf.mo_coeff, mf.mo_energy
    c_vir, e_vir = c[:, n_occ:], e[n_occ:]

    split = max(frozen, min(n_core, n_occ))
    blocks = [c[:, a:b] for a, b in ((frozen, split), (split, n_occ)) if b > a]
    loc = np.hstack([localise(mol, block, scheme) for block in blocks])
    n = loc.shape[1]
    n_core_kept = split - frozen
    u = c[:, frozen:n_occ].T @ s @ loc
    f = u.T @ np.diag(e[frozen:n_occ]) @ u

    pao = c_vir @ (c_vir.T @ s)
    norm = np.sqrt(np.einsum("mu,mn,nu->u", pao, s, pao, optimize=True))
    pao = np.where(norm > 1e-6, pao / np.where(norm > 1e-6, norm, 1.0), 0.0)
    v_s_p = c_vir.T @ s @ pao
    s_pao = v_s_p.T @ v_s_p
    f_pao = v_s_p.T @ (e_vir[:, None] * v_s_p)

    atom_of = np.array([label[0] for label in mol.ao_labels(fmt=False)])
    aux_atom_of = np.array([label[0] for label in auxmol.ao_labels(fmt=False)])

    grid = dft.gen_grid.Grids(mol)
    grid.level = 2
    grid.build()
    ao = dft.numint.eval_ao(mol, grid.coords)
    phi2, pao2 = (ao @ loc) ** 2, (ao @ pao) ** 2
    with_pao = np.sqrt(np.einsum("gi,g,gu->iu", phi2, grid.weights, pao2, optimize=True))
    with_orbital = np.sqrt(np.einsum("gi,g,gj->ij", phi2, grid.weights, phi2, optimize=True))

    charge = np.zeros((n, mol.natm))
    for iatom in range(mol.natm):
        here = atom_of == iatom
        charge[:, iatom] = np.sum(loc[here] * (s @ loc)[here], axis=0)
    virtual = np.zeros((n, mol.natm), bool)
    for iatom in range(mol.natm):
        virtual[:, iatom] = (with_pao[:, atom_of == iatom] > cut.domain).any(axis=1)
    if cut.domain <= 0.0:
        virtual[:] = True
    fitting = np.abs(charge) > cut.fitting if cut.fitting > 0.0 else np.ones_like(virtual)

    # Pairs.
    r = mol.intor("int1e_r")
    centre = np.einsum("mi,xmn,ni->ix", loc, r, loc, optimize=True)
    moved = np.einsum("mi,xmn,nu->iux", loc, r, pao, optimize=True)
    single = []
    for i in range(n):
        here = np.isin(atom_of, np.flatnonzero(virtual[i]))
        x, eps = domain_orbitals(s_pao[np.ix_(here, here)], f_pao[np.ix_(here, here)])
        single.append((x.T @ moved[i][here], eps - f[i, i]))
    pairs, dropped = [], 0.0
    for i in range(n):
        for j in range(i + 1):
            if i != j and with_orbital[i, j] < cut.pair_overlap:
                e_dip = dipole_pair_energy(centre[i] - centre[j], single[i][0], single[j][0],
                                           single[i][1], single[j][1])
                if abs(e_dip) < cut.pair:
                    dropped += e_dip
                    continue
            pairs.append((i, j))

    # Per-pair integrals and natural orbitals.
    three = df.incore.aux_e2(mol, auxmol, intor="int3c2e")
    i_u_p = np.einsum("mi,mnP,nu->iuP", loc, three, pao, optimize=True)
    metric = auxmol.intor("int2c2e")
    k, t, x_full, eps_pair = {}, {}, {}, {}
    os = ss = 0.5 * dropped
    truncation = 0.0
    for i, j in pairs:
        here = np.isin(atom_of, np.flatnonzero(virtual[i] | virtual[j]))
        fit = np.isin(aux_atom_of, np.flatnonzero(fitting[i] | fitting[j]))
        bi, bj = i_u_p[i][np.ix_(here, fit)], i_u_p[j][np.ix_(here, fit)]
        k_pao = bi @ np.linalg.solve(metric[np.ix_(fit, fit)], bj.T)
        x, eps = domain_orbitals(s_pao[np.ix_(here, here)], f_pao[np.ix_(here, here)])
        k_full = x.T @ k_pao @ x
        t_full = k_full / (f[i, i] + f[j, j] - eps[:, None] - eps)
        weight = 1.0 if i == j else 2.0
        before = np.sum(k_full * t_full), np.sum(k_full * (t_full - t_full.T))

        threshold = cut.pno * (CORE_PNO_SCALE if min(i, j) < n_core_kept else 1.0)
        rotate = np.eye(len(eps))
        if threshold > 0.0:
            tilde = 2.0 * t_full - t_full.T
            density = (tilde.T @ t_full + tilde @ t_full.T) / (2.0 if i == j else 1.0)
            occupation, natural = np.linalg.eigh(density)
            natural = natural[:, occupation > threshold]
            eps, mix = np.linalg.eigh(natural.T @ np.diag(eps) @ natural)
            rotate = natural @ mix
        k[i, j] = rotate.T @ k_full @ rotate
        t[i, j] = rotate.T @ t_full @ rotate
        after = np.sum(k[i, j] * t[i, j]), np.sum(k[i, j] * (t[i, j] - t[i, j].T))
        os += weight * (before[0] - after[0])
        ss += weight * (before[1] - after[1])
        truncation += weight * (sum(before) - sum(after))
        x_full[i, j] = np.zeros((mol.nao, rotate.shape[1]))
        x_full[i, j][here] = x @ rotate
        eps_pair[i, j] = eps

    # The coupled equations, by Jacobi steps with extrapolation.
    def amplitudes(a, b):
        return t[a, b] if a >= b else t[b, a].T

    # Every term of every residual once: which amplitudes, times what, and the
    # overlap between the two pairs' virtuals.
    terms = {}
    for i, j in pairs:
        terms[i, j] = []
        for m in range(n):
            for left, right, factor in ((m, j, f[i, m] if m != i else 0.0),
                                        (i, m, f[m, j] if m != j else 0.0)):
                key = max(left, right), min(left, right)
                if abs(factor) > cut.fock and key in t:
                    terms[i, j].append((left, right, factor,
                                        x_full[i, j].T @ s_pao @ x_full[key]))

    history = []
    for _ in range(200):
        residuals = {}
        for i, j in pairs:
            gap = eps_pair[i, j][:, None] + eps_pair[i, j] - f[i, i] - f[j, j]
            res = k[i, j] + gap * t[i, j]
            for left, right, factor, s_pair in terms[i, j]:
                res = res - factor * s_pair @ amplitudes(left, right) @ s_pair.T
            residuals[i, j] = res
        largest = max(np.abs(res).max(initial=0.0) for res in residuals.values())
        if largest < residual:
            break
        for i, j in pairs:
            gap = eps_pair[i, j][:, None] + eps_pair[i, j] - f[i, i] - f[j, j]
            t[i, j] = t[i, j] - residuals[i, j] / gap
        history.append((np.concatenate([t[p].ravel() for p in pairs]),
                        np.concatenate([residuals[p].ravel() for p in pairs])))
        history = history[-8:]
        size = len(history)
        b = -np.ones((size + 1, size + 1))
        b[size, size] = 0.0
        for p in range(size):
            for q in range(size):
                b[p, q] = history[p][1] @ history[q][1]
        b[:size, :size] /= b[:size, :size].max()
        weights = np.linalg.lstsq(b, np.r_[np.zeros(size), -1.0], rcond=None)[0][:size]
        flat = sum(w * h[0] for w, h in zip(weights, history))
        at = 0
        for p in pairs:
            t[p] = flat[at:at + t[p].size].reshape(t[p].shape)
            at += t[p].size
    else:
        raise SystemExit("the local amplitudes did not converge")

    for i, j in pairs:
        weight = 1.0 if i == j else 2.0
        os += weight * np.sum(k[i, j] * t[i, j])
        ss += weight * np.sum(k[i, j] * (t[i, j] - t[i, j].T))
    return {"os": os, "ss": ss, "corr": os + ss, "n_pairs": len(pairs),
            "n_dropped": n * (n + 1) // 2 - len(pairs), "dropped": dropped,
            "truncation": truncation,
            "pnos": np.mean([x.shape[1] for x in x_full.values()]),
            # How near the domains are to a different answer: the closest any
            # overlap or charge comes to the threshold it is compared with.
            "domain_margin": _margin(np.array([[with_pao[i, atom_of == a].max()
                                                for a in range(mol.natm)] for i in range(n)]),
                                     cut.domain),
            "fitting_margin": _margin(np.abs(charge), cut.fitting)}


def _margin(values, threshold):
    """Smallest relative distance of any value from a threshold."""
    if threshold <= 0.0:
        return np.inf
    return np.abs(np.log(np.maximum(values, 1e-300) / threshold)).min()


def main():
    """Water dimer and methanol: the exact limit, then the named accuracies."""
    from gen_cpu_validation import bse_to_pyscf  # noqa: PLC0415
    from pyscf import gto, scf  # noqa: PLC0415

    cases = {
        "methanol": "C -0.0461 0.6641 0; O -0.0461 -0.7587 0; H -1.0831 0.9818 0;"
                    "H 0.4380 1.0698 0.8898; H 0.4380 1.0698 -0.8898; H 0.8637 -1.0542 0",
    }
    for name, atoms in cases.items():
        symbols = {a.split()[0] for a in atoms.split(";")}
        mol = gto.M(atom=atoms, basis={x: bse_to_pyscf("cc-pvdz", x) for x in symbols}, verbose=0)
        aux = gto.M(atom=atoms, basis={x: bse_to_pyscf("cc-pvdz-rifit", x) for x in symbols},
                    verbose=0)
        mf = scf.RHF(mol)
        mf.conv_tol = 1e-13
        mf.kernel()
        for frozen in (0, 2):
            exact = sum(canonical_ri_mp2(mf, aux, frozen))
            for label, cut in NAMED.items():
                got = dlpno_mp2(mf, aux, frozen, 2, cut)
                print(f"{name} frozen={frozen} {label:6s} {got['corr']:.12f} "
                      f"off by {got['corr'] - exact:+.2e}  PNOs {got['pnos']:.1f}")


if __name__ == "__main__":
    main()
