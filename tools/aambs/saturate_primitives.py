#!/usr/bin/env python3
"""Decide which primitives a relativistic full-valence recipe adds to the
tabulated exponents, and write them into the recipe file.

    python3 saturate_primitives.py --recipe recipes/sfx2c1e.json \\
        --primitives /path/to/aambs.json --elements 3-54

The rule is the one of Schoendorff et al., J. Phys. Chem. A 121, 3588 (2017),
section 2.2, applied one function at a time:

  tight    for every angular momentum the ground state occupies, the next
           tighter exponent is added while it lowers the atomic energy by
           1 microhartree or more;
  shells   for every shell that is empty in the ground state (step two of the
           recipe), the next more diffuse exponent is added while it lowers the
           energy of the promoted terms by 1 microhartree or more.  A shell of
           an angular momentum the table has no primitives for (2p of Li and
           Be, 3d of K and Ca) starts from the six most diffuse exponents of
           the s set and is grown at the tight end first.

Where the next exponent comes from: the paper extends the well-tempered
*formula*.  Here the s exponents are the master sequence (in a well-tempered
set the p and d exponents are a subset of it); a p or d candidate is the next
member of the master sequence, and beyond its ends the sequence is continued
by the well-tempered recursion fitted to it (K-Xe) or by its constant ratio
(the even-tempered H-Ar sets, where p continues its own sequence).

The energy changes are the two estimates of ``aambs_probe.py``.  The result
is data: ``added_exponents`` and the measured gains (``saturation``) of each
element in the recipe file.  ``generate_aambs.py`` only reads them.
"""
import argparse
import json
import os
import subprocess
import sys

import numpy as np
from scipy.optimize import least_squares

import aambs_format as fm
from compare_aambs import parse_range

TOL = 1.0e-6          # the paper's 1 microhartree
MAX_ADD = 10          # per angular momentum and end
MAX_EXPONENT = 1.0e11  # beyond this the X2C core Hamiltonian is no longer resolved to TOL


def master_sequence(s_exps, well_tempered):
    """-> function k -> exponent, k = 0 .. N-1 the sorted (descending) s
    exponents, k < 0 tighter and k >= N more diffuse continuations."""
    x = np.sort(np.asarray(s_exps, float))            # ascending: x[0] most diffuse
    N = len(x)
    if well_tempered:
        k = np.arange(2, N + 1)
        rho = np.log(x[1:] / x[:-1])

        def resid(p):
            return np.log(p[0]) + np.log1p(p[1] * (k / N) ** p[2]) - rho
        fit = least_squares(resid, [min(np.exp(rho)), 1.0, 5.0], bounds=([1.0, 0.0, 0.1], [20.0, 50.0, 60.0]))
        beta, gamma, delta = fit.x
        err = float(abs(fit.fun).max())

        def ratio(j):                                  # x_j / x_{j-1}, j counted from 1 at the diffuse end
            return beta * (1.0 + gamma * (max(j, 0) / N) ** delta)
    else:
        beta, gamma, delta, err = float(x[1] / x[0]), 0.0, 1.0, float(abs(np.diff(np.log(x)) - np.log(x[1] / x[0])).max())

        def ratio(j):
            return beta

    def member(i):
        """i = 1 .. N are the tabulated exponents from the diffuse end."""
        if 1 <= i <= N:
            return float(x[i - 1])
        if i > N:
            v = x[-1]
            for j in range(N + 1, i + 1):
                v *= ratio(j)
            return float(v)
        v = x[0]
        for j in range(1, i, -1):                      # x_{j-1} = x_j / ratio(j)
            v /= ratio(j)
        return float(v)
    return member, dict(N=N, beta=float(beta), gamma=float(gamma), delta=float(delta), max_log_residual=err)


def index_in_master(member, N, value):
    for i in range(1, N + 1):
        if abs(member(i) - value) <= 1e-6 * value:
            return i
    return None


def worker(a):
    from aambs_atom import Atom, parse_shell
    from aambs_probe import tight_gain, shell_optimum
    recipe = fm.load(a.recipe)
    prim = fm.load(a.primitives)
    Z = a.worker
    rec = recipe["elements"][str(Z)]
    el = fm.element(prim, Z)
    exps = {l: e.copy() for l, e in el["exps"].items()}
    for lch, ov in (rec.get("exponent_overrides") or {}).items():
        for i, x in ov.items():
            exps[fm.LCHAR.index(lch)][int(i)] = x
    wt = Z >= 19
    member, seq = master_sequence(exps[0], wt)
    N = seq["N"]

    def next_exponent(l, current, end):
        """The candidate beyond the tight or diffuse end of the current l set."""
        cur = np.sort(np.asarray(current, float))
        edge = cur[-1] if end == "tight" else cur[0]
        i = index_in_master(member, N, edge) if (wt or l == 0 or l not in el["exps"]) else None
        if i is None and (wt or l == 0 or l not in el["exps"]):
            # already on the continued master sequence: find its index by walking
            j = N + 1 if end == "tight" else 0
            for _ in range(60):
                if abs(member(j) - edge) <= 1e-6 * edge:
                    i = j
                    break
                j += 1 if end == "tight" else -1
        if i is not None:
            return member(i + 1) if end == "tight" else member(i - 1)
        r = cur[1] / cur[0] if end == "diffuse" else cur[-1] / cur[-2]   # own even-tempered sequence
        return float(edge * r) if end == "tight" else float(edge / r)

    occ = rec["guess_occupations"]
    base = Atom(Z, exps, "sfx2c1e", ms2=Z % 2)
    C, e0 = base.sph_scf(occ, tol=1e-12)
    added = {l: [] for l in (0, 1, 2)}
    record = dict(criterion_hartree=TOL, master_sequence=seq, tight={}, shells={})

    # --- tight functions ---------------------------------------------------------
    prev = 0.0
    for l in sorted({parse_shell(s)[1] for s in occ}):
        gains = []
        for _ in range(MAX_ADD):
            cand = next_exponent(l, list(exps[l]) + added[l], "tight")
            if cand > MAX_EXPONENT:
                gains.append(dict(exponent=cand, gain=None, kept=False, why="above the exponent cap"))
                break
            trial = {k: list(v) for k, v in added.items()}
            trial[l].append(cand)
            est = tight_gain(base, C, occ, trial)
            g = est - prev
            keep = g <= -TOL
            gains.append(dict(exponent=cand, gain=float("%.3e" % g), kept=bool(keep)))
            if not keep:
                break
            added[l].append(cand)
            prev = est
        record["tight"][fm.LCHAR[l]] = gains

    # --- shells that step two optimises ----------------------------------------------
    if len(rec["steps"]) > 1:
        st = rec["steps"][1]
        new = [s for s in st["active"] if s not in st["frozen"]]
        for s in new:
            n, l = parse_shell(s)
            info = dict(seed=[], tight=[], diffuse=[])
            own = list(exps[l]) if l in exps else []
            extra_l = list(added[l])

            def value(extra_list):
                return shell_optimum(base, C, st["core"], st["active"], s, st["nelecas"],
                                     st["limits"], {l: extra_list})[0]
            ends = ["diffuse"]
            if not own:
                seed = [member(i) for i in range(1, 7)]
                extra_l += seed
                info["seed"] = seed
                ends = ["tight", "diffuse"]
            cur = value(extra_l)
            for end in ends:
                for _ in range(MAX_ADD):
                    cand = next_exponent(l, own + extra_l, end)
                    v = value(extra_l + [cand])
                    g = v - cur
                    keep = g <= -TOL
                    info[end].append(dict(exponent=cand, gain=float("%.3e" % g), kept=bool(keep)))
                    if not keep:
                        break
                    extra_l.append(cand)
                    cur = v
            added[l] = extra_l
            record["shells"][s] = info
    out = dict(Z=Z, added_exponents={fm.LCHAR[l]: [float("%.10E" % x) for x in sorted(v)]
                                     for l, v in added.items() if v}, saturation=record)
    os.makedirs(a.workdir, exist_ok=True)
    with open(os.path.join(a.workdir, "sat_%d.json" % Z), "w") as f:
        json.dump(out, f, indent=1)
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--recipe", required=True)
    ap.add_argument("--primitives", required=True)
    ap.add_argument("--elements", default="3-54")
    ap.add_argument("--workdir", default=None)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--min-free-gb", type=float, default=4.0,
                    help="wait for this much available memory before starting an element")
    ap.add_argument("--worker", type=int, help=argparse.SUPPRESS)
    a = ap.parse_args(argv)
    a.workdir = a.workdir or os.path.splitext(a.recipe)[0] + ".saturation"
    if a.worker is not None:
        return worker(a)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    recipe = fm.load(a.recipe)
    for z in parse_range(a.elements):
        if str(z) not in recipe["elements"]:
            continue
        path = os.path.join(a.workdir, "sat_%d.json" % z)
        if a.force or not os.path.exists(path):
            fm.wait_for_memory(a.min_free_gb)
            r = subprocess.run([sys.executable, os.path.abspath(__file__), "--worker", str(z), "--recipe", a.recipe,
                                "--primitives", a.primitives, "--workdir", a.workdir], env=env,
                               cwd=os.path.dirname(os.path.abspath(__file__)))
            if r.returncode != 0 or not os.path.exists(path):
                print("Z=%d: saturation failed; the recipe keeps the tabulated primitives" % z, flush=True)
                continue
        res = fm.load(path)
        recipe = fm.load(a.recipe)                     # re-read: several ranges may run side by side
        e = recipe["elements"][str(z)]
        e["added_exponents"], e["saturation"] = res["added_exponents"], res["saturation"]
        tmp = a.recipe + ".tmp%d" % os.getpid()
        with open(tmp, "w") as f:
            json.dump(recipe, f, indent=1)
            f.write("\n")
        os.replace(tmp, a.recipe)
        print("Z=%-3d %-2s added %s" % (z, e["symbol"], {l: len(v) for l, v in res["added_exponents"].items()}), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
