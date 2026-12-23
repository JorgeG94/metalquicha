#!/usr/bin/env python3
"""Second routes: every class of element recomputed a different way.

    python3 crosscheck.py --primitives /path/to/aambs.json [--only rhf,rohf,...] [--json out.json]

The generator's own route is ``aambs_atom.sa_mcscf``: PySCF's CASSCF orbital
optimiser restricted to spherical rotations, with a dense CI that selects
whole L-S multiplets.  Each class is repeated here with something that shares
as little of that as it can:

  rhf    closed-shell atoms       PySCF ``scf.RHF`` (no radial blocks, no symmetry)
                                  against the radial closed-shell solver
  rohf   2S and 4S atoms          PySCF ``scf.ROHF`` against the one-configuration
                                  CASSCF of the generator
  pavg   p-block ground terms     PySCF ``mcscf.CASSCF(...).state_average_`` over the
                                  three high-spin determinants: PySCF's own CI,
                                  no L-S selection, no restriction of the rotations
  tmix   transition metals        PySCF ``state_average_mix_`` of two spin-pure CI
                                  solvers (lowest 2L+1 roots of each multiplicity)
                                  against one determinant space sorted by L and S
  ms     transition metals        the same average with each term taken in its own
                                  M_S = S space: spin-free densities do not depend on M_S
  step2  frozen-core new shells   the eigenvalue problem of
                                  ``aambs_atom.frozen_shell_eigen`` (no CASSCF)
                                  against the frozen-orbital CASSCF

Reported per element: the two energies and, per shell, 1 - (projection of the
generator's shell onto the other route's shell or space).
"""
import argparse
import json
import os
import sys

import numpy as np
from pyscf import scf, mcscf, fci

import aambs_format as fm
from aambs_atom import (Atom, run_element, sa_mcscf, frozen_shell_eigen, parse_shell, parse_term,
                        _assemble)
from generate_aambs import primitive_set

HERE = os.path.dirname(os.path.abspath(__file__))


def shell_in_space(atom, c, l, Cspace):
    """1 - (norm^2 of the shell's 2l+1 functions inside span(Cspace)) / (2l+1)."""
    X = atom.expand(c, l)
    w, U = np.linalg.eigh(Cspace.T @ atom.S @ Cspace)
    Co = Cspace @ U / np.sqrt(w)
    P = Co.T @ atom.S @ X
    return float(1 - (P * P).sum() / (2 * l + 1))


def canonical_groups(mo_energy, cols, sizes):
    """Split a set of canonical MOs into consecutive degenerate groups of the given sizes."""
    order = np.argsort(mo_energy[cols], kind="stable")
    out, p = [], 0
    for d in sizes:
        out.append(np.array(cols)[order[p:p + d]])
        p += d
    return out


def by_energy_shells(atom, shells, labels, mo, mo_energy, cols):
    """Match canonical MOs (grouped by l character and energy) to the shells."""
    out = {}
    for l in sorted({parse_shell(s)[1] for s in labels}):
        labs = sorted([s for s in labels if parse_shell(s)[1] == l], key=lambda s: parse_shell(s)[0])
        mask = np.zeros(atom.nao, bool)
        mask[atom.idx[l].ravel()] = True
        cl = [i for i in cols if (mo[mask, i] @ atom.S[np.ix_(mask, mask)] @ mo[mask, i]) > 0.5]
        groups = canonical_groups(mo_energy, cl, [2 * l + 1] * len(labs))
        for s, g in zip(labs, groups):
            out[s] = shell_in_space(atom, shells[s], l, mo[:, g])
    return out


def setup(Z, recipe, prim, kind):
    rec = recipe["elements"][str(Z)]
    exps, _, _ = primitive_set(prim, Z, rec)
    return rec, exps


def do_rhf(Z, recipe, prim):
    rec, exps = setup(Z, recipe, prim, "nr")
    atom, shells, steps = run_element(Z, exps, "nr", rec)
    mf = scf.RHF(atom.mol)
    mf._eri = atom.eri
    mf.conv_tol, mf.conv_tol_grad = 1e-11, 1e-7
    mf.kernel()
    occ = np.flatnonzero(mf.mo_occ > 0)
    d = by_energy_shells(atom, shells, list(shells), mf.mo_coeff, mf.mo_energy, occ)
    return dict(e_generator=steps[0]["e_sa"], e_other=float(mf.e_tot), other_converged=bool(mf.converged), shells=d)


def do_rohf(Z, recipe, prim):
    rec, exps = setup(Z, recipe, prim, "nr")
    rec = json.loads(json.dumps(rec))
    rec["steps"][0]["canon"] = "mcscf"        # PySCF's ROHF closed block is (Fa + Fb)/2
    atom, shells, steps = run_element(Z, exps, "nr", rec)
    st = rec["steps"][0]
    mol = atom.mol.copy()
    mol.spin = st["nelecas"][0] - st["nelecas"][1]
    mol.build()
    mf = scf.ROHF(mol)
    mf._eri = atom.eri
    mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = 1e-11, 1e-7, 300
    # start from the generator's own spherical guess so that the open shell is the right one
    C0, _ = atom.sph_scf(rec["guess_occupations"])
    mo0, _ = _assemble(atom, C0, st["core"], st["active"])
    nc = sum(2 * parse_shell(s)[1] + 1 for s in st["core"])
    na = sum(2 * parse_shell(s)[1] + 1 for s in st["active"])
    occ0 = np.zeros(atom.nao)
    occ0[:nc], occ0[nc:nc + na] = 2, 1
    mf.kernel(mf.make_rdm1(mo0, occ0))
    closed = np.flatnonzero(mf.mo_occ == 2)
    opened = np.flatnonzero(mf.mo_occ == 1)
    d = by_energy_shells(atom, shells, st["core"], mf.mo_coeff, mf.mo_energy, closed)
    for s in st["active"]:
        d[s] = shell_in_space(atom, shells[s], parse_shell(s)[1], mf.mo_coeff[:, opened])
    return dict(e_generator=steps[0]["e_sa"], e_other=float(mf.e_tot), other_converged=bool(mf.converged), shells=d)


def _spaces_check(atom, shells, st, mc):
    nc = mc.ncore
    na = mc.ncas
    mo = mc.mo_coeff
    d = {}
    for s in st["core"]:
        d[s] = None
    # canonical core shells of PySCF (it diagonalises h + J - K/2 of the averaged density there)
    d.update(by_energy_shells(atom, shells, st["core"], mo, mc.mo_energy, list(range(nc))))
    for s in st["active"]:
        d[s] = shell_in_space(atom, shells[s], parse_shell(s)[1], mo[:, nc:nc + na])
    return d


def do_pavg(Z, recipe, prim):
    rec, exps = setup(Z, recipe, prim, "nr")
    rec = json.loads(json.dumps(rec))
    rec["steps"][0]["canon"] = "mcscf"
    atom, shells, steps = run_element(Z, exps, "nr", rec)
    st = rec["steps"][0]
    C0, _ = atom.sph_scf(rec["guess_occupations"])
    mo0, _ = _assemble(atom, C0, st["core"], st["active"])
    mol = atom.mol.copy()
    mol.spin = st["nelecas"][0] - st["nelecas"][1]
    mol.build()
    mf = scf.ROHF(mol)
    mf._eri = atom.eri
    mc = mcscf.CASSCF(mf, 3, tuple(st["nelecas"]), ncore=sum(2 * parse_shell(s)[1] + 1 for s in st["core"]))
    mc.conv_tol, mc.conv_tol_grad, mc.max_cycle_macro = 1e-12, 1e-6, 100
    nroots = 3 if st["terms"][0][0][-1] == "P" else 1
    if nroots > 1:
        mc = mc.state_average_([1.0 / nroots] * nroots)
    mc.kernel(mo0)
    return dict(e_generator=steps[0]["e_sa"], e_other=float(mc.e_tot), other_converged=bool(mc.converged),
                shells=_spaces_check(atom, shells, st, mc))


def do_tmix(Z, recipe, prim):
    rec, exps = setup(Z, recipe, prim, "nr")
    atom, shells, steps = run_element(Z, exps, "nr", rec)
    st = rec["steps"][0]
    C0, _ = atom.sph_scf(rec["guess_occupations"])
    mo0, _ = _assemble(atom, C0, st["core"], st["active"])
    nel = sum(st["nelecas"])
    solvers, weights = [], []
    for term, k, w in st["terms"]:
        if k != 0:
            raise ValueError("tmix takes the lowest root of each multiplicity only")
        mult, L = parse_term(term)
        s = fci.direct_spin1.FCI(atom.mol)
        s.spin = mult - 1
        s.nroots = 2 * L + 1
        s.conv_tol = 1e-13
        solvers.append(fci.addons.fix_spin_(s, ss=0.25 * (mult - 1) * (mult + 1), shift=0.5))
        weights += [w / len(st["terms"]) / (2 * L + 1)] * (2 * L + 1)
    mf = scf.ROHF(atom.mol)                    # a fresh object: PySCF's own J/K and core Hamiltonian
    mf._eri = atom.eri
    mc = mcscf.CASSCF(mf, 6, nel, ncore=sum(2 * parse_shell(s)[1] + 1 for s in st["core"]))
    mc.conv_tol, mc.conv_tol_grad, mc.max_cycle_macro = 1e-12, 1e-6, 100
    mc = mcscf.state_average_mix_(mc, solvers, weights)
    mc.kernel(mo0)
    return dict(e_generator=steps[0]["e_sa"], e_other=float(mc.e_tot), other_converged=bool(mc.converged),
                shells=_spaces_check(atom, shells, st, mc))


def do_ms(Z, recipe, prim):
    rec, exps = setup(Z, recipe, prim, "nr")
    atom, shells, steps = run_element(Z, exps, "nr", rec)
    st = rec["steps"][0]
    C0, _ = atom.sph_scf(rec["guess_occupations"])
    nel = sum(st["nelecas"])
    spaces = []
    for term, k, w in st["terms"]:
        mult, L = parse_term(term)
        spaces.append(dict(nelecas=((nel + mult - 1) // 2, (nel - mult + 1) // 2),
                           targets=[(mult, L, k, 1.0)], limits={}, weight=w))
    r = sa_mcscf(atom, C0, st["core"], st["active"], spaces=spaces, canon=st.get("canon", "mcscf"))
    d = {}
    for s in shells:
        n, l = parse_shell(s)
        o = shells[s] @ atom.S_l[l] @ r["C"][l][:, n - l - 1]
        d[s] = float(1 - o * o)
    return dict(e_generator=steps[0]["e_sa"], e_other=r["e_sa"], other_converged=r["converged"], shells=d)


def do_step2(Z, recipe, prim):
    rec, exps = setup(Z, recipe, prim, "sfx2c1e")
    atom, shells, steps = run_element(Z, exps, "sfx2c1e", rec)
    s2 = rec["steps"][1]
    new = [s for s in s2["active"] if s not in s2["frozen"]]
    spaces = [dict(nelecas=tuple(s2["nelecas"]), targets="all", limits=s2["limits"], weight=1.0)]
    out, npass, e_sa, _ = frozen_shell_eigen(atom, steps[0]["C"], s2["core"], s2["active"], new, spaces)
    d = {}
    for s in new:
        n, l = parse_shell(s)
        o = out[s][0] @ atom.S_l[l] @ shells[s]
        d[s] = float(1 - o * o)
    return dict(e_generator=steps[1]["e_sa"], e_other=e_sa, other_converged=True, shells=d, passes=npass)


ROUTES = {
    "rhf": (do_rhf, "nr", [2, 4, 10, 12, 18, 20, 30, 36]),
    "rohf": (do_rohf, "nr", [1, 3, 7, 11, 15, 19]),
    "pavg": (do_pavg, "nr", [5, 6, 8, 9, 13, 14, 16, 17, 31, 32, 34, 35]),
    "tmix": (do_tmix, "nr", [21, 22]),
    "ms": (do_ms, "nr", [21, 24, 28]),
    "step2": (do_step2, "sfx2c1e", [3, 4, 11, 12, 19, 20, 21, 25, 30]),
}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--primitives", required=True)
    ap.add_argument("--only", default=",".join(ROUTES))
    ap.add_argument("--elements", default=None, help="restrict every route to these Z")
    ap.add_argument("--json", default=None)
    a = ap.parse_args()
    prim = fm.load(a.primitives)
    results = fm.load(a.json) if a.json and os.path.exists(a.json) else {}
    for name in a.only.split(","):
        fn, kind, zs = ROUTES[name]
        recipe = fm.load(os.path.join(HERE, "recipes", kind + ".json"))
        if a.elements:
            from compare_aambs import parse_range
            zs = [z for z in zs if z in parse_range(a.elements)]
        for Z in zs:
            try:
                r = fn(Z, recipe, prim)
            except Exception as e:
                print("%-5s Z=%-3d FAILED %s: %s" % (name, Z, type(e).__name__, e), flush=True)
                continue
            worst = max(abs(v) for v in r["shells"].values())
            print("%-5s Z=%-3d %-2s E(generator) = %.10f  E(other) - E(generator) = %+.1e  conv=%s  worst shell defect %.1e"
                  % (name, Z, recipe["elements"][str(Z)]["symbol"], r["e_generator"],
                     r["e_other"] - r["e_generator"], r["other_converged"], worst), flush=True)
            results.setdefault(name, {})[str(Z)] = r
            if a.json:
                with open(a.json, "w") as f:
                    json.dump(results, f, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
