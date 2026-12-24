#!/usr/bin/env python3
"""Generate an accurate atomic minimal basis set (AAMBS) with PySCF.

    python3 tools/aambs/generate_aambs.py --recipe tools/aambs/recipes/sfx2c1e.json \\
        --out basis_sets/aambs/aambs-x2c.json --workdir /scratch/aambs-x2c.work

writes

    aambs-x2c.json              the set, in the format of basis_sets/aambs/aambs.json
                                (BSE schema, ``n`` per shell, ``n_core_orbitals``,
                                ``n_valence_orbitals``, top-level ``relativistic``)
    aambs-x2c.provenance.json   per element: method, terms, weights, energies,
                                convergence, sphericity, primitive set, PySCF version
    aambs-x2c.work/Z.json       one file per element; a rerun reuses them
                                (``--force`` recomputes)

and then runs ``check_aambs.py`` over the result.  ``--compare FILE`` adds a
shell-by-shell comparison with another set.

Every element runs in its own process with OMP_NUM_THREADS=1, so the output
does not depend on the thread count and memory is returned between elements.
An element whose calculation fails or does not converge is left out of the
set and named, with the reason, in the provenance file.

The method is that of the AAMBS papers; this script only drives it:
  Lu, Wang, Schmidt, Bytautas, Ho, Ruedenberg, J. Chem. Phys. 120, 2629 (2004)
  Schmidt, Hull, Windus, J. Phys. Chem. A 119, 10408 (2015)
  Schoendorff, West, Schmidt, Ruedenberg, Wilson, Gordon,
      J. Phys. Chem. A 121, 3588 (2017)
"""
import argparse
import json
import os
import subprocess
import sys

import numpy as np

import aambs_format as fm
import check_aambs
import compare_aambs
import free_atom

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = os.path.normpath(os.path.join(HERE, "..", "..", "basis_sets", "aambs", "aambs.json"))


def primitive_set(prim, Z, rec):
    """Exponents of element Z: the source table, the recipe's overrides, the
    recipe's added exponents.  Returns ({l: array}, {l: [str]}, bookkeeping)."""
    el = fm.element(prim, Z)
    exps = {l: e.copy() for l, e in el["exps"].items()}
    strings = {l: list(s) for l, s in el["exp_strings"].items()}
    note = dict(source_counts={fm.LCHAR[l]: len(e) for l, e in exps.items()}, overridden={}, added={})
    for lch, ov in (rec.get("exponent_overrides") or {}).items():
        l = fm.LCHAR.index(lch)
        for i, x in sorted(ov.items(), key=lambda kv: int(kv[0])):
            exps[l][int(i)] = x
            strings[l][int(i)] = fm.fmt(x)
        note["overridden"][lch] = sorted(int(i) for i in ov)
    for lch, add in (rec.get("added_exponents") or {}).items():
        l = fm.LCHAR.index(lch)
        add = [float(x) for x in add]
        if not add:
            continue
        ref = exps[l] if l in exps else exps[0]
        descending = len(ref) < 2 or ref[0] > ref[-1]
        allx = list(zip(exps.get(l, np.zeros(0)).tolist(), strings.get(l, []))) + [(x, fm.fmt(x)) for x in add]
        if len({x for x, _ in allx}) != len(allx):
            raise ValueError("Z=%d: an added %s exponent repeats one already there" % (Z, lch))
        allx.sort(key=lambda t: -t[0] if descending else t[0])
        exps[l] = np.array([x for x, _ in allx])
        strings[l] = [s for _, s in allx]
        note["added"][lch] = [fm.fmt(x) for x in sorted(add)]
    return exps, strings, note


def clean(x):
    """numpy scalars and arrays -> plain JSON types, floats rounded so that the
    provenance file is stable against last-bit noise."""
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, np.integer)):
        return int(x)
    if isinstance(x, (float, np.floating)):
        x = float(x)
        return float("%.10f" % x) if abs(x) >= 1e-3 else float("%.1e" % x)
    return x


def worker(a):
    """Run one element and write work/Z.json."""
    import pyscf
    from aambs_atom import run_element
    recipe = fm.load(a.recipe)
    prim = fm.load(a.primitives)
    Z = a.worker
    rec = recipe["elements"][str(Z)]
    out = dict(Z=Z, symbol=rec["symbol"], status="failed", reason="")
    try:
        if recipe.get("primitive_saturation") == "required" and "saturation" not in rec:
            raise ValueError("the recipe asks for saturated primitives and this element has "
                             "none recorded: run saturate_primitives.py first")
        exps, strings, note = primitive_set(prim, Z, rec)
        note["saturation"] = rec.get("saturation", {})
        ham = {"none": "nr", "sfx2c1e": "sfx2c1e"}[recipe["relativistic"]]
        atom, shells, steps = run_element(Z, exps, ham, rec)
        problems, notes = [], []
        for st, rs in zip(steps, rec["steps"]):
            if not st["converged"]:
                problems.append("step %d did not converge (|g| = %.1e)" % (st["step"], st["gradient_norm"]))
            # The paper names each averaged term by one configuration.  The CI
            # mixes the configurations of its space, so the label is nominal;
            # where the root found is not dominated by the named configuration
            # that is said, not hidden, and the root is kept: it is the lowest
            # of its symmetry, which is what the recipe asks for.
            exp_occ = rs.get("expected_occupation") or {}
            for sh, want in exp_occ.items():
                i = st["active"].index(sh)
                for t, w in zip(st["terms"], want):
                    if abs(t["shell_occupations"][i] - w) > 0.3:
                        notes.append("step %d: term %s holds %.2f electrons in %s; the paper's label for it has %d"
                                     % (st["step"], t["term"], t["shell_occupations"][i], sh, w))
        prov_steps = []
        for st, rs in zip(steps, rec["steps"]):
            p = {k: v for k, v in st.items() if k not in ("C", "all_terms")}
            p["method"] = rs.get("method", "")
            p["lowest_terms_in_ci_space"] = st["all_terms"][:12]
            prov_steps.append(p)
        out.update(
            status="ok" if not problems else "rejected", reason="; ".join(problems),
            exponents={fm.LCHAR[l]: strings[l] for l in sorted(strings)},
            shells={s: [fm.fmt(c) for c in shells[s]] for s in rec["shell_order"]},
            shell_order=rec["shell_order"], n_core_shells=rec["n_core_shells"],
            provenance=clean(dict(
                symbol=rec["symbol"], hamiltonian=recipe["relativistic"], notes=notes,
                hcore_asphericity_removed=atom.hcore_asphericity,
                primitives=dict(note, final_counts={fm.LCHAR[l]: len(e) for l, e in exps.items()}),
                total_energy=steps[0]["e_sa"], steps=prov_steps,
                pyscf_version=pyscf.__version__, numpy_version=np.__version__)))
    except Exception as e:                                  # recorded, not hidden
        out["reason"] = "%s: %s" % (type(e).__name__, e)
    os.makedirs(a.workdir, exist_ok=True)
    tmp = os.path.join(a.workdir, "%d.json.tmp" % Z)
    with open(tmp, "w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")
    os.replace(tmp, os.path.join(a.workdir, "%d.json" % Z))
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--recipe", required=True)
    ap.add_argument("--primitives", default=TABLE,
                    help="AAMBS-format file the exponents are read from "
                         "(default: basis_sets/aambs/aambs.json)")
    ap.add_argument("--elements", default="1-54", help="e.g. 3-54 or 6,8,21-30")
    ap.add_argument("--out", help="the set to write")
    ap.add_argument("--workdir", help="per-element results (default: OUT minus .json plus .work)")
    ap.add_argument("--force", action="store_true", help="recompute elements already in the work directory")
    ap.add_argument("--jobs", type=int, default=1, help="elements run at once (memory: up to ~5 GB each for Rb-Xe)")
    ap.add_argument("--min-free-gb", type=float, default=4.0,
                    help="wait for this much available memory before starting an element")
    ap.add_argument("--compare", help="another AAMBS file to compare the result with")
    ap.add_argument("--worker", type=int, help=argparse.SUPPRESS)
    a = ap.parse_args(argv)
    if a.worker is not None:
        return worker(a)
    if not a.out:
        ap.error("--out is required")
    stem = a.out[:-5] if a.out.endswith(".json") else a.out
    workdir = a.workdir or stem + ".work"
    recipe = fm.load(a.recipe)
    zs = [z for z in compare_aambs.parse_range(a.elements) if str(z) in recipe["elements"]]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    todo = [z for z in zs if a.force or not os.path.exists(os.path.join(workdir, "%d.json" % z))]
    running = []

    def reap(block):
        for z, p in list(running):
            if block:
                p.wait()
            if p.poll() is not None:
                running.remove((z, p))
                r = fm.load(os.path.join(workdir, "%d.json" % z)) if os.path.exists(
                    os.path.join(workdir, "%d.json" % z)) else dict(status="failed", reason="worker died")
                e = r.get("provenance", {}).get("total_energy")
                print("Z=%-3d %-8s %s %s" % (z, r["status"], "E = %.10f" % e if e is not None else "", r.get("reason", "")),
                      flush=True)
    for z in todo:
        while len(running) >= max(1, a.jobs):
            reap(len(running) >= max(1, a.jobs))
        fm.wait_for_memory(a.min_free_gb)
        # Absolute, because the worker runs in this script's directory, where a
        # path given relative to the caller's would not be found.
        cmd = [sys.executable, os.path.abspath(__file__), "--worker", str(z),
               "--recipe", os.path.abspath(a.recipe),
               "--primitives", os.path.abspath(a.primitives),
               "--workdir", os.path.abspath(workdir)]
        running.append((z, subprocess.Popen(cmd, env=env, cwd=HERE)))
    while running:
        reap(True)

    # assemble ------------------------------------------------------------------
    elements, prov, left_out = {}, {}, {}
    for z in zs:
        path = os.path.join(workdir, "%d.json" % z)
        r = fm.load(path) if os.path.exists(path) else dict(status="failed", reason="worker left no result")
        if r["status"] != "ok":
            left_out[str(z)] = dict(symbol=recipe["elements"][str(z)]["symbol"], reason=r.get("reason", ""))
            continue
        shells = {s: np.array(c, float) for s, c in r["shells"].items()}
        strings = {fm.LCHAR.index(l): e for l, e in r["exponents"].items()}
        elements[z] = fm.element_block(strings, shells, r["shell_order"], r["n_core_shells"])
        # The free atom these shells are the orbitals of, for the program to read.
        elements[z]["free_atom"] = clean(free_atom.free_atom_block(
            {l: np.array(e, float) for l, e in strings.items()}, shells,
            r["provenance"]["steps"][0], recipe["relativistic"]))
        prov[str(z)] = r["provenance"]
        prov[str(z)]["recipe"] = recipe["elements"][str(z)]
    fm.write(a.out, recipe["name"], recipe["description"], recipe["relativistic"], elements)
    with open(stem + ".provenance.json", "w") as f:
        json.dump(dict(set=recipe["name"], relativistic=recipe["relativistic"],
                       description=recipe["description"], term_weighting=recipe.get("term_weighting", ""),
                       recipe_file=os.path.basename(a.recipe), primitive_source=os.path.basename(a.primitives),
                       elements=prov, left_out=left_out), f, indent=1)
        f.write("\n")
    print("wrote %s (%d elements) and %s.provenance.json" % (a.out, len(elements), stem))
    for z, why in left_out.items():
        print("left out: Z=%s %s -- %s" % (z, why["symbol"], why["reason"]))
    status = check_aambs.main([a.out, "--provenance", stem + ".provenance.json", "--quiet"])
    if a.compare:
        compare_aambs.main([a.compare, a.out, "--json", stem + ".comparison.json"])
    return status or (2 if left_out else 0)


if __name__ == "__main__":
    sys.exit(main())
