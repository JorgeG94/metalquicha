#!/usr/bin/env python3
"""Verify the L-S classification of CI roots on cases with a known answer.

    python3 verify_terms.py --primitives /path/to/aambs.json

For one open shell l^N with common orbitals the term energies are fixed by
Slater-Condon theory up to one (p shell) or two (d shell) radial parameters:

    p^2, p^4:  3P, 1D, 1S      (E(1S) - E(1D)) / (E(1D) - E(3P)) = 3/2
    p^3:       4S, 2D, 2P      (E(2P) - E(2D)) / (E(2D) - E(4S)) = 2/3
    d^2:       3F, 1D, 3P, 1G, 1S with Racah B, C:
               3P-3F = 15B, 1G-3F = 12B+2C, 1D-3F = 5B+2C, 1S-3F = 22B+7C
    d^3:       the multiplet count 4F 4P 2H 2G 2F 2D(x2) 2P, 120 determinants

Each atom is optimised for the average over *all* terms of the shell, the
roots are classified by ``aambs_atom.TermFCI`` (L^2 from the one-electron
r x nabla integrals, S^2), and the relations above are evaluated.  The
multiplet sizes, the integer L and S and the ratios test the classification;
nothing here is fitted.
"""
import argparse
import json

import numpy as np

import aambs_format as fm
from aambs_atom import Atom, sa_mcscf

CASES = [
    # symbol, Z, core, active, nelecas (M_S = 0 or 1/2: every term is present), check
    ("C", 6, ["1s", "2s"], ["2p"], (1, 1), "p2"),
    ("N", 7, ["1s", "2s"], ["2p"], (2, 1), "p3"),
    ("O", 8, ["1s", "2s"], ["2p"], (2, 2), "p2"),
    ("Si", 14, ["1s", "2s", "2p", "3s"], ["3p"], (1, 1), "p2"),
    ("Ti", 22, ["1s", "2s", "2p", "3s", "3p", "4s"], ["3d"], (1, 1), "d2"),
    ("V", 23, ["1s", "2s", "2p", "3s", "3p", "4s"], ["3d"], (2, 1), "d3"),
]
EXPECT = {"p2": {"3P": 1, "1D": 1, "1S": 1}, "p3": {"4S": 1, "2D": 1, "2P": 1},
          "d2": {"3F": 1, "3P": 1, "1G": 1, "1D": 1, "1S": 1},
          "d3": {"4F": 1, "4P": 1, "2H": 1, "2G": 1, "2F": 1, "2D": 2, "2P": 1}}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--primitives", required=True)
    ap.add_argument("--json", default=None)
    a = ap.parse_args()
    prim = fm.load(a.primitives)
    out = []
    for sym, Z, core, active, nelec, kind in CASES:
        el = fm.element(prim, Z)
        atom = Atom(Z, el["exps"], "nr", ms2=Z % 2)
        occ = {s: 2 * (2 * "spd".index(s[-1]) + 1) for s in core}
        occ[active[0]] = sum(nelec)
        C0, _ = atom.sph_scf(occ)
        r = sa_mcscf(atom, C0, core, active, nelec, "all")
        E = {}
        count = {}
        for t in r["terms"]:
            count[t["term"]] = count.get(t["term"], 0) + 1
            E.setdefault(t["term"], []).append(t["energy"])
        ok = count == EXPECT[kind]
        line = "%-2s %s%d: terms %s  %s" % (sym, active[0], sum(nelec),
                                           " ".join("%s x%d" % kv for kv in sorted(count.items())),
                                           "(as expected)" if ok else "(WRONG, expected %s)" % EXPECT[kind])
        rec = dict(symbol=sym, shell=active[0], electrons=sum(nelec), terms=E, counts_ok=ok,
                   max_ls_deviation=max(t["ls_deviation"] for t in r["terms"]), converged=r["converged"])
        if kind == "p2":
            ratio = (E["1S"][0] - E["1D"][0]) / (E["1D"][0] - E["3P"][0])
            line += "; (1S-1D)/(1D-3P) = %.12f (3/2)" % ratio
            rec["relation_error"] = abs(ratio - 1.5)
            line += "; 1D-3P = %.4f eV, 1S-3P = %.4f eV" % ((E["1D"][0] - E["3P"][0]) * 27.211386,
                                                             (E["1S"][0] - E["3P"][0]) * 27.211386)
        elif kind == "p3":
            ratio = (E["2P"][0] - E["2D"][0]) / (E["2D"][0] - E["4S"][0])
            line += "; (2P-2D)/(2D-4S) = %.12f (2/3)" % ratio
            rec["relation_error"] = abs(ratio - 2.0 / 3.0)
        elif kind == "d2":
            e0 = E["3F"][0]
            B = (E["3P"][0] - e0) / 15.0
            Cc = (E["1G"][0] - e0 - 12 * B) / 2.0
            d1 = E["1D"][0] - e0 - (5 * B + 2 * Cc)
            d2 = E["1S"][0] - e0 - (22 * B + 7 * Cc)
            line += "; B = %.6f, C = %.6f Eh; 1D and 1S off the Racah formula by %.1e, %.1e Eh" % (B, Cc, d1, d2)
            rec["relation_error"] = max(abs(d1), abs(d2))
        else:
            rec["relation_error"] = 0.0
        line += "; largest |L,S - integer| %.1e" % rec["max_ls_deviation"]
        print(line, flush=True)
        out.append(rec)
    if a.json:
        with open(a.json, "w") as f:
            json.dump(out, f, indent=1)
    return 0 if all(r["counts_ok"] and r["relation_error"] < 1e-8 for r in out) else 1


if __name__ == "__main__":
    raise SystemExit(main())
