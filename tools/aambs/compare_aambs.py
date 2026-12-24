#!/usr/bin/env python3
"""Compare two AAMBS files shell by shell.

    python3 compare_aambs.py A.json B.json [--elements 1-54] [--json out.json]

For every shell present in both files: 1 - |<A|B>|^2 (each normalised).  For
every angular momentum: the largest sin^2 of the principal angles between the
spans of the shells both files carry.  The two numbers together separate a
different *rotation* of the same atomic orbitals (shell defects large, span
defect zero: a canonicalisation choice or a redundant rotation) from a
different orbital *space* (span defect non-zero: a different state average,
Hamiltonian or convergence).

The primitive sets need not be the same: overlaps between different exponent
sets are closed-form.  Pure numpy.
"""
import argparse
import json
import sys

import numpy as np

import aambs_format as fm


def parse_range(text):
    out = []
    for part in text.split(","):
        if "-" in part:
            a, b = part.split("-")
            out += list(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return out


def _orth(C, S):
    w, U = np.linalg.eigh(C.T @ S @ C)
    return C @ U / np.sqrt(w)


def compare_element(A, B):
    """A, B: results of aambs_format.element.  -> dict(shells=, spans=)"""
    out = dict(shells={}, spans={})
    for l in sorted(set(A["exps"]) & set(B["exps"])):
        Saa = fm.radial_overlap(A["exps"][l], A["exps"][l], l)
        Sbb = fm.radial_overlap(B["exps"][l], B["exps"][l], l)
        Sab = fm.radial_overlap(A["exps"][l], B["exps"][l], l)
        labs = [s for s in A["order"] if fm.parse_shell(s)[1] == l and s in B["shells"]]
        for s in labs:
            a, b = A["shells"][s], B["shells"][s]
            o = (a @ Sab @ b) / np.sqrt((a @ Saa @ a) * (b @ Sbb @ b))
            out["shells"][s] = dict(defect=float(1 - o * o), sign=int(np.sign(o)))
        if labs:
            Ca = _orth(np.array([A["shells"][s] for s in labs]).T, Saa)
            Cb = _orth(np.array([B["shells"][s] for s in labs]).T, Sbb)
            sv = np.linalg.svd(Ca.T @ Sab @ Cb, compute_uv=False)
            out["spans"][fm.LCHAR[l]] = dict(shells=labs, max_sin2=float(1 - sv.min() ** 2))
    return out


def repair_repeated_exponents(A, B):
    """If one file repeats an exponent within an l (the Ga-Kr s defect of the
    transcribed table) its overlaps are meaningless.  When the other file has a
    proper exponent set of the same length, the coefficients are read over
    that one, which is what they were made for.  Returns (A, B, note)."""
    note = ""
    for X, Y, name in ((A, B, "first"), (B, A, "second")):
        for l, ex in X["exps"].items():
            if len(set(ex.tolist())) != len(ex):
                if l in Y["exps"] and len(Y["exps"][l]) == len(ex) and len(set(Y["exps"][l].tolist())) == len(ex):
                    X["exps"][l] = Y["exps"][l]
                    note = "repeated %s exponents in the %s file: its coefficients read over the other file's" % (
                        fm.LCHAR[l], name)
                else:
                    raise ValueError("repeated %s exponents in the %s file" % (fm.LCHAR[l], name))
    return A, B, note


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("a")
    ap.add_argument("b")
    ap.add_argument("--elements", default=None)
    ap.add_argument("--json", default=None, help="also write the full comparison here")
    ap.add_argument("--flag", type=float, default=1e-8, help="mark defects above this")
    a = ap.parse_args(argv)
    da, db = fm.load(a.a), fm.load(a.b)
    zs = sorted(set(int(z) for z in da["elements"]) & set(int(z) for z in db["elements"]))
    if a.elements:
        zs = [z for z in zs if z in parse_range(a.elements)]
    full, worst = {}, 0.0
    for Z in zs:
        try:
            A, B, note = repair_repeated_exponents(fm.element(da, Z), fm.element(db, Z))
            r = compare_element(A, B)
        except ValueError as e:
            print("Z=%-3d cannot compare: %s" % (Z, e))
            continue
        if note:
            r["note"] = note
        full[str(Z)] = r
        ws = max([v["defect"] for v in r["shells"].values()] + [0.0])
        wp = max([v["max_sin2"] for v in r["spans"].values()] + [0.0])
        worst = max(worst, ws)
        mark = "" if ws < a.flag else ("  <-- rotation inside the same span" if wp < a.flag else "  <-- different space")
        if note:
            mark += "  [" + note + "]"
        print("Z=%-3d shells: %s | spans: %s%s" % (
            Z, " ".join("%s %.1e" % (s, max(v["defect"], 0.0)) for s, v in r["shells"].items()),
            " ".join("%s %.1e" % (l, max(v["max_sin2"], 0.0)) for l, v in r["spans"].items()), mark))
    print("worst shell defect over %d elements: %.2e" % (len(full), worst))
    if a.json:
        with open(a.json, "w") as f:
            json.dump(full, f, indent=1)
            f.write("\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
