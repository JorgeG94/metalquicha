#!/usr/bin/env python3
"""Self-check of a finished AAMBS file.

    python3 check_aambs.py SET.json [--provenance SET.provenance.json] [--tol 1e-8]

What is checked, per element:

  format        one exponent set per angular momentum, no repeated exponent,
                the n of the shells of one l run l+1, l+2, ... without a gap;
  normalisation every contracted shell has unit norm;
  orthogonality shells of the same l are orthogonal (free-atom orbitals of one
                atom are; the QUAO construction assumes it);
  sign          the lobe of largest |r R(r)| is positive (a note, a failure
                only with --strict-sign: the sign of a shell changes nothing);
  core          n_core_orbitals falls on a shell boundary, is the chemical core
                of that element (semicore counted as core), and
                n_core + n_valence is the number of spherical functions;
  provenance    (when given) every step converged, the orbital gradient, the
                departure from spherical symmetry, the L and S of the averaged
                roots and the frozen shells of step two are within tolerance.

Exit status 0 when everything passes, 1 otherwise.  Pure numpy.
"""
import argparse
import sys

import numpy as np

import aambs_format as fm

CHEMICAL_CORE = [(2, 0), (10, 1), (18, 5), (30, 9), (36, 14), (48, 18), (54, 23)]


def chemical_core(Z):
    for zmax, n in CHEMICAL_CORE:
        if Z <= zmax:
            return n
    raise ValueError("no chemical core defined beyond Xe")


def check_element(Z, data, tol):
    """-> (failures, notes, worst values).  A note is a broken convention
    that changes no result (the overall sign of a shell)."""
    bad, notes, worst = [], [], dict(norm=0.0, overlap=0.0)
    try:
        el = fm.element(data, Z)
    except ValueError as e:
        return [str(e)], notes, worst
    for l, e in el["exps"].items():
        if len(set(e.tolist())) != len(e):
            bad.append("l=%d: %d repeated exponents" % (l, len(e) - len(set(e.tolist()))))
    by_l, nfun, prefix = {}, 0, [0]
    for lab in el["order"]:
        n, l = fm.parse_shell(lab)
        by_l.setdefault(l, []).append(lab)
        nfun += 2 * l + 1
        prefix.append(nfun)
    for l, labs in by_l.items():
        ns = sorted(fm.parse_shell(s)[0] for s in labs)
        if ns != list(range(l + 1, l + 1 + len(ns))):
            bad.append("l=%d: principal quantum numbers %s are not %d, %d, ..." % (l, ns, l + 1, l + 2))
        S = fm.radial_overlap(el["exps"][l], el["exps"][l], l)
        C = np.array([el["shells"][s] for s in labs]).T
        G = C.T @ S @ C
        for i, s in enumerate(labs):
            worst["norm"] = max(worst["norm"], abs(G[i, i] - 1))
            if abs(G[i, i] - 1) > tol:
                bad.append("%s: norm^2 - 1 = %.2e" % (s, G[i, i] - 1))
            if fm.radial_sign(el["exps"][l], el["shells"][s], l) < 0:
                notes.append("%s: largest lobe is negative" % s)
            for j in range(i):
                o = G[i, j] / np.sqrt(G[i, i] * G[j, j])
                worst["overlap"] = max(worst["overlap"], abs(o))
                if abs(o) > tol:
                    bad.append("%s-%s: overlap %.3e" % (labs[j], s, o))
    if el["n_core"] + el["n_valence"] != nfun:
        bad.append("n_core + n_valence = %d, the shells hold %d functions" % (el["n_core"] + el["n_valence"], nfun))
    if el["n_core"] not in prefix:
        bad.append("n_core_orbitals = %d is not on a shell boundary" % el["n_core"])
    if Z <= 54 and el["n_core"] != chemical_core(Z):
        bad.append("n_core_orbitals = %d, the chemical core of Z=%d is %d" % (el["n_core"], Z, chemical_core(Z)))
    return bad, notes, worst


def check_provenance(Z, prov, grad_tol, sph_tol):
    bad = []
    p = prov["elements"].get(str(Z))
    if p is None:
        return ["no provenance entry"]
    for st in p["steps"]:
        tag = "step %d: " % st["step"]
        if not st["converged"]:
            bad.append(tag + "not converged")
        if st["gradient_norm"] > grad_tol:
            bad.append(tag + "orbital gradient %.1e" % st["gradient_norm"])
        for k, v in st["sphericity"].items():
            if v > sph_tol:
                bad.append(tag + "sphericity defect (%s) %.1e" % (k, v))
        if abs(st["resymmetrisation_shift"]) > 1e-9:
            bad.append(tag + "energy moves by %.1e on re-symmetrisation" % st["resymmetrisation_shift"])
        if st.get("frozen_overlap_defect", 0.0) > sph_tol:
            bad.append(tag + "a frozen shell moved, defect %.1e" % st["frozen_overlap_defect"])
        for t in st["terms"]:
            if t.get("ls_deviation", 0.0) > 1e-6:
                bad.append(tag + "term %s is not a clean L-S multiplet (%.1e)" % (t["term"], t["ls_deviation"]))
    return bad


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file")
    ap.add_argument("--provenance")
    ap.add_argument("--tol", type=float, default=1e-8, help="norm and orthogonality tolerance")
    ap.add_argument("--grad-tol", type=float, default=1e-5)
    ap.add_argument("--sph-tol", type=float, default=1e-8)
    ap.add_argument("--strict-sign", action="store_true", help="a negative largest lobe is a failure")
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args(argv)
    data = fm.load(a.file)
    prov = fm.load(a.provenance) if a.provenance else None
    nbad, wn, wo, nshell = 0, 0.0, 0.0, 0
    for Z in sorted(int(z) for z in data["elements"]):
        bad, notes, worst = check_element(Z, data, a.tol)
        if a.strict_sign:
            bad += notes
        elif notes:
            print("Z=%-3d note  %s" % (Z, "; ".join(notes)))
        if prov is not None:
            bad += check_provenance(Z, prov, a.grad_tol, a.sph_tol)
        nshell += len(data["elements"][str(Z)]["electron_shells"])
        wn, wo = max(wn, worst["norm"]), max(wo, worst["overlap"])
        if bad:
            nbad += 1
            print("Z=%-3d FAIL  %s" % (Z, "; ".join(bad)))
        elif not a.quiet:
            print("Z=%-3d ok    |norm-1| <= %.1e  |overlap| <= %.1e" % (Z, worst["norm"], worst["overlap"]))
    print("%d elements, %d shells: %d failing; worst |norm^2-1| %.2e, worst same-l overlap %.2e"
          % (len(data["elements"]), nshell, nbad, wn, wo))
    return 1 if nbad else 0


if __name__ == "__main__":
    sys.exit(main())
