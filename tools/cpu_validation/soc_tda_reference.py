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

Phosphorescence: the dipole operator, spin-free, is written in the same basis
by the same two routes (`compact` and `brute` take any one-electron operator
as a list of spin-matrix, orbital-matrix pairs), rotated into the levels, and
taken between the lowest level and every other. `<0|mu|0>` is left out of
both, which shifts the matrix by a multiple of the identity and leaves every
transition moment between two different levels unchanged. With the
spin-orbit operator set to zero every singlet level's oscillator strength is
PySCF's own `oscillator_strength(gauge="length")`; `--brute` checks that too.
The radiative rate of a level is the Einstein coefficient in vacuum,
`A = (4/3) alpha^3 dE^3 |mu|^2` in atomic units, and the lifetime of the
lowest triplet in the high-temperature limit `3g / sum_M A_M`, where g is its
spatial degeneracy (two for a 3-Pi, whose partners spin-orbit mixes).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gen_cpu_validation as g  # noqa: E402

FINE_STRUCTURE = 7.2973525693e-3
HARTREE_TO_CM1 = 219474.6313632
AU_TIME_S = 2.4188843265857e-17
DEGENERATE_LEVELS = 1e-10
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
UNIT = np.eye(2)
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


def so_terms(a_mo):
    """The spin-orbit operator as (spin matrix, orbital matrix) pairs."""
    return [(SPIN[k], 1j * a_mo[k]) for k in range(3)]


def compact(terms, nocc, states):
    """The operator's matrix by the closed formula.

    `terms` is the operator as `sum_k S_k (x) M_k` over spin and orbitals;
    `<0|O|0>` is left out (zero for the spin-orbit operator, a constant shift
    for a spin-free one).
    """
    n = len(states)
    h = np.zeros((n, n), complex)
    for q, (tq, v) in enumerate(states):
        if tq == "G":
            continue
        h[0, q] = sum(c * sum(sk[so, sv] * np.sum(v * mk[:nocc, nocc:]) for sk, mk in terms)
                      for so, sv, c in CHANNELS[tq])
        h[q, 0] = np.conj(h[0, q])
        for p, (tp, u) in enumerate(states):
            if tp == "G":
                continue
            val = 0
            for sk, mk in terms:
                tv = np.sum(u * (v @ mk[nocc:, nocc:].T))
                to = np.sum(u * (mk[:nocc, :nocc].T @ v))
                for so, sv, c in CHANNELS[tp]:
                    for so2, sv2, c2 in CHANNELS[tq]:
                        if so == so2:
                            val += c * c2 * sk[sv, sv2] * tv
                        if sv == sv2:
                            val -= c * c2 * sk[so2, so] * to
            h[p, q] = val
    return h


def brute(terms, nocc, states):
    """The operator's matrix over Slater determinants, by second quantisation.

    `<0|O|0>` is subtracted from the diagonal, as `compact` leaves it out.
    """
    nmo = terms[0][1].shape[0]
    op = sum(np.kron(sk, mk) for sk, mk in terms)   # spin-major spin orbitals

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
    return vmat.T @ od @ vmat - od[0, 0] * np.eye(len(states))


def couplings(h, ns, nt):
    """|<S0|T_n>| (nt) and |<S_m|T_n>| (ns, nt), summed over M."""
    ground = np.array([np.linalg.norm(h[0, 1 + ns + 3 * t:1 + ns + 3 * t + 3]) for t in range(nt)])
    st = np.array([[np.linalg.norm(h[1 + m, 1 + ns + 3 * t:1 + ns + 3 * t + 3]) for t in range(nt)]
                   for m in range(ns)])
    return ground, st


#: The closed-formula matrix elements against the determinant expansion,
#: Hartree or atomic units of dipole. Measured 2e-15: they are the same sums
#: taken in a different order.
BRUTE_TOLERANCE = 1.0e-12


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
    # The electronic dipole -r; its sign does not reach |mu|^2.
    d_mo = -np.einsum("pi,xpq,qj->xij", c, mol.intor("int1e_r", 3), c)
    states = basis_states([r[2] for r in singlets], [r[2] for r in triplets])
    h = compact(so_terms(a_mo), nocc, states)
    dip = [compact([(UNIT, d_mo[k])], nocc, states).real for k in range(3)]
    brute_mismatch = None
    if brute_check:
        hb = brute(so_terms(a_mo), nocc, states)
        print(f"compact vs brute, H_SO: {np.abs(h - hb).max():.3e}", file=sys.stderr)
        db = max(np.abs(dip[k] - brute([(UNIT, d_mo[k])], nocc, states)).max() for k in range(3))
        print(f"compact vs brute, dipole: {db:.3e}", file=sys.stderr)
        brute_mismatch = float(max(np.abs(h - hb).max(), db))
        assert brute_mismatch < BRUTE_TOLERANCE, \
            f"the closed formula disagrees with the determinants by {brute_mismatch:.3e}"
    ns, nt = len(singlets), len(triplets)
    energies = [0.0] + [r[0] for r in singlets] + [r[0] for t in triplets for r in (t, t, t)]

    # Switched off, the levels are the spin-free states and their strengths
    # must be PySCF's own: this pins the dipole's normalisation and phase-free
    # assembly to an independent code path.
    t_energies = [r[0] for r in triplets]
    off = levels_and_strengths(np.diag(energies).astype(complex), dip, ns, t_energies)
    pyscf_f = sorted(r[3] for r in singlets)
    ours_f = sorted(f for f, wt in zip(off["strengths"], off["singlet_weights"]) if wt > 0.5)
    mismatch = np.abs(np.array(ours_f[-len(pyscf_f):]) - np.array(pyscf_f)).max()
    print(f"spin-free strengths vs PySCF: {mismatch:.3e}", file=sys.stderr)

    on = levels_and_strengths(h + np.diag(energies), dip, ns, t_energies)
    ground, st = couplings(h, ns, nt)
    return {
        "energy": float(mf.e_tot),
        "excitations": [r[0] for r in roots],
        "spins": [r[1] for r in roots],
        "strengths": [r[3] for r in roots],
        "ground_triplet_cm1": (ground * HARTREE_TO_CM1).tolist(),
        "singlet_triplet_cm1": (st * HARTREE_TO_CM1).tolist(),
        "levels_hartree": on["levels"],
        "singlet_weights": on["singlet_weights"],
        "level_strengths": on["strengths"],
        "phosphorescence": on["phosphorescence"],
        "spin_free_strength_mismatch": float(mismatch),
        "brute_mismatch": brute_mismatch,
        "nao": mol.nao,
    }


def average_degenerate(w, x):
    """Each value replaced by its mean over the levels degenerate with it."""
    x = np.array(x, float)
    first = 0
    while first < len(w):
        last = first
        while last + 1 < len(w) and w[last + 1] - w[first] <= DEGENERATE_LEVELS:
            last += 1
        x[first:last + 1] = x[first:last + 1].mean()
        first = last + 1
    return x


#: Hartree; `DEGENERATE_ROOTS` in `mqc_czt_soc_tda.f90`. Triplet roots this
#: close to the lowest are one spatially degenerate manifold with it.
DEGENERATE_ROOTS = 1.0e-8


def levels_and_strengths(full, dip, ns, triplet_energies):
    """Levels, singlet weights, oscillator strengths from the lowest level,
    and the lowest triplet's 3g sublevels with their radiative rates.

    g is the lowest triplet's spatial degeneracy: every triplet root within
    `DEGENERATE_ROOTS` of the lowest counts, since spin-orbit mixes partners.
    """
    w, v = np.linalg.eigh(full)
    weight = average_degenerate(w, np.sum(np.abs(v[:1 + ns, :])**2, axis=0))
    mu = np.array([v[:, 0].conj() @ dip[k] @ v for k in range(3)])
    mu2 = average_degenerate(w, np.sum(np.abs(mu)**2, axis=0))
    de = w - w[0]
    f = 2.0 / 3.0 * de * mu2
    f[0] = 0.0
    rate = 4.0 / 3.0 * FINE_STRUCTURE**3 * de**3 * mu2 / AU_TIME_S
    # The lowest triplet is the first in the basis: triplets are in spectrum
    # order, so its degenerate partners follow it.
    g = sum(1 for e in triplet_energies if e - triplet_energies[0] <= DEGENERATE_ROOTS)
    t1 = average_degenerate(w, np.sum(np.abs(v[1 + ns:1 + ns + 3 * g, :])**2, axis=0))
    pick = sorted(np.argsort(-t1, kind="stable")[:3 * g])
    total = float(sum(rate[k] for k in pick))
    return {
        "levels": w.tolist(),
        "singlet_weights": weight.tolist(),
        "strengths": f.tolist(),
        "phosphorescence": {
            "levels": [int(k) + 1 for k in pick],
            "triplet_weights": [float(t1[k]) for k in pick],
            "strengths": [float(f[k]) for k in pick],
            "rates_s1": [float(rate[k]) for k in pick],
            "average_lifetime_s": 3.0 * g / total if total > 0 else None,
        },
    }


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
