#!/usr/bin/env python3
"""Reference numbers for spin-orbit coupling between TDA states, made with PySCF.

    python3 soc_tda_reference.py <xyz> <basis> <hf|functional> <n_states> <somf|one_electron|koseki> [--x2c] [--brute]

    python3 soc_tda_reference.py ../../validation/inputs/sample_inputs/h2s.xyz sto-3g hf 3 somf --brute

What the decks under validation/inputs/cpu/mqc/soc/ and
test/test_mqc_czt_spin_orbit.f90 are pinned to. PySCF has no spin-orbit state
interaction of its own; this file builds one out of PySCF's pieces:

* the reference, RHF or RKS (optionally `.sfx2c1e()`), and its TDA singlets
  and triplets from `tdscf.TDA`, over this repository's basis JSON;
* the operator from PySCF's integrals, `int1e_pnucxp`, `int1e_prinvxp` and
  `int2e_p1vxp1`, contracted for the mean field the way
  `pyscf.prop.zfs.uhf.make_soc2e` does, `J - 3/2 (K + K')`, and scaled so
  that `H_SO = sum_k i h_k s_k` with `h = (alpha^2/2) (...)`;
* the matrix of that operator between the ground state, the singlets and the
  three components of each triplet, written out two ways.

`compact` is the closed formula the program uses: the one-body matrix element
between singly excited determinants, summed over each state's spin channels.
`brute` (--brute) writes every state out over Slater determinants as bit
strings, applies the operator with fermionic signs and projects; it is
polynomial but slow, and is there to check the formula, which it matches to
1e-18 on H2S in STO-3G -- phases included.

The prefactor is checked by the one-electron operator on a hydrogen-like ion:
the 2p fine-structure splitting of Li2+ comes out 29.58350 cm^-1 in an
even-tempered p basis, against alpha^2 Z^4/32 = 29.58353 exactly.

Couplings are reported as `sqrt(sum_M |<S|H_SO|T,M>|^2)` and levels as the
eigenvalues of the spin-free energies plus the coupling, both independent of
the phase each code gives its states.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gen_cpu_validation as g  # noqa: E402

FINE_STRUCTURE = 7.2973525693e-3
HARTREE_TO_CM1 = 219474.6313632
SOMF_EXCHANGE = 1.5
KOSEKI_MAX_Z = 18


def koseki_charge(z):
    """Koseki's all-electron effective charge, J. Phys. Chem. 96, 10768 (1992)."""
    if z <= 2:
        return float(z)
    if z <= 10:
        return z * (0.3 + 0.05 * z)
    if z <= KOSEKI_MAX_Z:
        return z * (1.05 - 0.0125 * z)
    raise ValueError(f"no Koseki charge for Z = {z}")


def so_operator(mol, dm, kind):
    """(3, n, n) real antisymmetric `h` with `H_SO = sum_k i h_k s_k`, Hartree."""
    if kind == "one_electron":
        h = mol.intor("int1e_pnucxp", 3)
    elif kind == "koseki":
        h = 0
        for ia in range(mol.natm):
            with mol.with_rinv_origin(mol.atom_coord(ia)):
                h = h - koseki_charge(mol.atom_charge(ia)) * mol.intor("int1e_prinvxp", 3)
    elif kind == "somf":
        nao = mol.nao
        h = mol.intor("int1e_pnucxp", 3)
        g2 = mol.intor("int2e_p1vxp1", 3).reshape(3, nao, nao, nao, nao)
        vj = np.einsum("yijkl,lk->yij", g2, dm)
        vk = np.einsum("yijkl,jk->yil", g2, dm) + np.einsum("yijkl,li->ykj", g2, dm)
        h = h + vj - SOMF_EXCHANGE * vk
    else:
        raise ValueError(kind)
    return 0.5 * FINE_STRUCTURE**2 * np.asarray(h)


SPIN = np.array([[[0, .5], [.5, 0]], [[0, -.5j], [.5j, 0]], [[.5, 0], [0, -.5]]])
R2 = 1 / np.sqrt(2)
CHANNELS = {"S": [(0, 0, R2), (1, 1, R2)], "T0": [(0, 0, R2), (1, 1, -R2)],
            "T+": [(1, 0, 1.0)], "T-": [(0, 1, 1.0)]}


def basis_states(singlets, triplets):
    """[(kind, X)] in the program's order: ground, singlets, T+ T0 T- per triplet."""
    out = [("G", None)]
    out += [("S", x / np.linalg.norm(x)) for x in singlets]
    for y in triplets:
        y = y / np.linalg.norm(y)
        out += [("T+", y), ("T0", y), ("T-", y)]
    return out


def compact(a_mo, nocc, states):
    """The coupling matrix by the closed formula."""
    aoo, avv, aov = a_mo[:, :nocc, :nocc], a_mo[:, nocc:, nocc:], a_mo[:, :nocc, nocc:]
    n = len(states)
    h = np.zeros((n, n), complex)
    for q, (tq, v) in enumerate(states):
        if tq == "G":
            continue
        gv = [np.sum(v * aov[k]) for k in range(3)]
        h[0, q] = sum(c * sum(SPIN[k][so, sv] * 1j * gv[k] for k in range(3))
                      for so, sv, c in CHANNELS[tq])
        h[q, 0] = np.conj(h[0, q])
        for p, (tp, u) in enumerate(states):
            if tp == "G":
                continue
            tv = [np.sum(u * (v @ avv[k].T)) for k in range(3)]
            to = [np.sum(u * (aoo[k].T @ v)) for k in range(3)]
            val = 0
            for so, sv, c in CHANNELS[tp]:
                for so2, sv2, c2 in CHANNELS[tq]:
                    if so == so2:
                        val += c * c2 * sum(SPIN[k][sv, sv2] * 1j * tv[k] for k in range(3))
                    if sv == sv2:
                        val -= c * c2 * sum(SPIN[k][so2, so] * 1j * to[k] for k in range(3))
            h[p, q] = val
    return h


def brute(a_mo, nocc, states):
    """The coupling matrix over Slater determinants, by second quantisation."""
    nmo = a_mo.shape[1]
    op = sum(np.kron(SPIN[k], 1j * a_mo[k]) for k in range(3))   # spin-major spin orbitals

    def so(p, s):
        return s * nmo + p

    def apply(det, p, q):
        if not (det >> q) & 1:
            return None
        sign = (-1) ** bin(det & ((1 << q) - 1)).count("1")
        det ^= 1 << q
        if (det >> p) & 1:
            return None
        sign *= (-1) ** bin(det & ((1 << p) - 1)).count("1")
        return sign, det | (1 << p)

    occ = [so(i, s) for s in (0, 1) for i in range(nocc)]
    ref = sum(1 << o for o in occ)
    dets = [ref] + [apply(ref, v, o)[1] for o in occ for v in range(2 * nmo) if v not in occ]
    index = {d: n for n, d in enumerate(dets)}
    od = np.zeros((len(dets), len(dets)), complex)
    nz = np.argwhere(op != 0)
    for col, d in enumerate(dets):
        for p, q in nz:
            r = apply(d, p, q)
            if r is not None and r[1] in index:
                od[index[r[1]], col] += r[0] * op[p, q]
    vecs = []
    for kind, x in states:
        v = np.zeros(len(dets))
        if kind == "G":
            v[0] = 1
        else:
            for so_, sv, c in CHANNELS[kind]:
                for i in range(nocc):
                    for a in range(x.shape[1]):
                        s, d = apply(ref, so(nocc + a, sv), so(i, so_))
                        v[index[d]] += s * c * x[i, a]
        vecs.append(v)
    vmat = np.array(vecs).T
    return vmat.T @ od @ vmat


def couplings(h, ns, nt):
    """|<S0|T_n>| (nt) and |<S_m|T_n>| (ns, nt), summed over M."""
    ground = np.array([np.linalg.norm(h[0, 1 + ns + 3 * t:1 + ns + 3 * t + 3]) for t in range(nt)])
    st = np.array([[np.linalg.norm(h[1 + m, 1 + ns + 3 * t:1 + ns + 3 * t + 3]) for t in range(nt)]
                   for m in range(ns)])
    return ground, st


def run(mf, n_states, kind, xc="", brute_check=False):
    """Everything a deck pins, from a converged closed-shell reference.

    Returns a dict: the spin-free roots merged by energy with their spins and
    length-gauge oscillator strengths, the couplings, the levels relative to the spin-free ground state and their
    singlet weights.
    """
    from pyscf import tdscf
    mol = mf.mol
    nocc = mol.nelectron // 2
    nvir = mf.mo_coeff.shape[1] - nocc
    roots = []
    for singlet in (True, False):
        # Dense rather than Davidson: PySCF's solver flags roots of these
        # molecules unconverged at conv_tol 1e-10 while their energies have
        # stopped moving, and a reference should not depend on either. The
        # matrix is PySCF's own operator applied to every unit vector.
        td = tdscf.TDA(mf)
        td.singlet = singlet
        vind, _ = td.gen_vind(mf)
        a = np.asarray(vind(np.eye(nocc * nvir)))
        a = 0.5 * (a + a.T)
        e, v = np.linalg.eigh(a)
        e, v = e[:n_states], v[:, :n_states]
        td.e = e
        # PySCF's closed-shell convention, |X|^2 = 1/2.
        td.xy = [(v[:, k].reshape(nocc, nvir) * np.sqrt(0.5), 0) for k in range(n_states)]
        # A triplet's strength is spin-forbidden and written as an exact zero.
        strength = td.oscillator_strength(gauge="length") if singlet else np.zeros(n_states)
        roots += [(float(e[k]), "singlet" if singlet else "triplet", td.xy[k][0],
                   float(strength[k])) for k in range(n_states)]
    roots.sort(key=lambda r: r[0])
    singlets = [r for r in roots if r[1] == "singlet"]
    triplets = [r for r in roots if r[1] == "triplet"]
    hso = so_operator(mol, mf.make_rdm1(), kind)
    c = mf.mo_coeff
    a_mo = np.einsum("pi,xpq,qj->xij", c, hso, c)
    states = basis_states([r[2] for r in singlets], [r[2] for r in triplets])
    h = compact(a_mo, nocc, states)
    if brute_check:
        hb = brute(a_mo, nocc, states)
        print(f"compact vs brute: {np.abs(h - hb).max():.3e}", file=sys.stderr)
    ns, nt = len(singlets), len(triplets)
    energies = [0.0] + [r[0] for r in singlets] + [r[0] for t in triplets for r in (t, t, t)]
    full = h + np.diag(energies)
    w, v = np.linalg.eigh(full)
    weight = average_degenerate(w, np.sum(np.abs(v[:1 + ns, :])**2, axis=0))
    ground, st = couplings(h, ns, nt)
    return {
        "energy": float(mf.e_tot),
        "excitations": [r[0] for r in roots],
        "spins": [r[1] for r in roots],
        "strengths": [r[3] for r in roots],
        "ground_triplet_cm1": (ground * HARTREE_TO_CM1).tolist(),
        "singlet_triplet_cm1": (st * HARTREE_TO_CM1).tolist(),
        "levels_hartree": w.tolist(),
        "singlet_weights": weight.tolist(),
        "nao": mol.nao,
    }


#: Hartree; `DEGENERATE_LEVELS` in `mqc_czt_soc_tda.f90`. Levels closer than
#: this share one averaged singlet weight: within a degenerate set the
#: eigenvectors, and so each level's weight, are not unique.
DEGENERATE_LEVELS = 1.0e-10


def average_degenerate(w, weight):
    """Each weight replaced by its mean over the levels degenerate with it.

    The same grouping as the Fortran: a set runs from its first level to the
    last within `DEGENERATE_LEVELS` of that first one, `w` ascending.
    """
    weight = np.array(weight, dtype=float)
    first = 0
    while first < len(w):
        last = first
        while last + 1 < len(w) and w[last + 1] - w[first] <= DEGENERATE_LEVELS:
            last += 1
        weight[first:last + 1] = weight[first:last + 1].mean()
        first = last + 1
    return weight


def main(argv):
    from pyscf import dft, gto, scf
    from pyscf.lib import param
    args = [a for a in argv if not a.startswith("--")]
    xyz, basis, theory, n_states, kind = args[0], args[1], args[2], int(args[3]), args[4]
    lines = open(xyz).read().split("\n")
    n = int(lines[0])
    atoms = [(ln.split()[0], tuple(float(x) for x in ln.split()[1:4])) for ln in lines[2:2 + n]]
    b = {s: g.bse_to_pyscf(basis, s) for s in {a[0] for a in atoms}}
    mol = gto.M(atom=atoms, basis=b, unit="Angstrom", verbose=0)
    if theory == "hf":
        mf = scf.RHF(mol)
    else:
        mf = dft.RKS(mol)
        mf.xc = theory
    if "--x2c" in argv:
        mf = mf.sfx2c1e()
    saved = param.LIGHT_SPEED
    param.LIGHT_SPEED = 1 / FINE_STRUCTURE
    try:
        mf.conv_tol = 1e-13
        mf.kernel()
        out = run(mf, n_states, kind, brute_check="--brute" in argv)
    finally:
        param.LIGHT_SPEED = saved
    import json
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main(sys.argv[1:])
