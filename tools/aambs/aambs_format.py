"""The AAMBS file format: Basis Set Exchange schema plus ``n`` on every shell
and ``n_core_orbitals`` / ``n_valence_orbitals`` on every element.

No PySCF here: everything in this module is closed-form over normalised
Gaussian primitives, so the checker and the comparison can run anywhere.
"""
import json

import numpy as np

LCHAR = "spdfgh"


def parse_shell(label):
    return int(label[:-1]), LCHAR.index(label[-1])


def shell_label(n, l):
    return "%d%s" % (n, LCHAR[l])


def load(path):
    with open(path) as f:
        return json.load(f)


def element(data, Z):
    """-> dict(exps={l: array}, exp_strings={l: [str]}, shells={label: array},
    order=[labels], n_core=, n_valence=).  Raises if two shells of one l carry
    different exponents (the format is a general contraction)."""
    el = data["elements"][str(Z)]
    exps, strings, shells, order = {}, {}, {}, []
    for s in el["electron_shells"]:
        if len(s["angular_momentum"]) != 1 or len(s["coefficients"]) != 1:
            raise ValueError("Z=%s: one angular momentum and one contraction per shell" % Z)
        l = s["angular_momentum"][0]
        e = np.array(s["exponents"], float)
        if l in exps and not np.array_equal(exps[l], e):
            raise ValueError("Z=%s: shells of l=%d do not share one exponent set" % (Z, l))
        exps[l], strings[l] = e, list(s["exponents"])
        lab = shell_label(s["n"], l)
        if lab in shells:
            raise ValueError("Z=%s: shell %s appears twice" % (Z, lab))
        shells[lab] = np.array(s["coefficients"][0], float)
        order.append(lab)
    return dict(exps=exps, exp_strings=strings, shells=shells, order=order,
                n_core=el["n_core_orbitals"], n_valence=el["n_valence_orbitals"])


def radial_overlap(a, b, l):
    """<g_a|g_b> between normalised spherical Gaussian primitives of angular
    momentum l with exponents a (rows) and b (columns)."""
    a, b = np.asarray(a, float)[:, None], np.asarray(b, float)[None, :]
    return (2.0 * np.sqrt(a * b) / (a + b)) ** (l + 1.5)


def radial_sign(exps, coef, l):
    """Sign of the lobe of largest |r R(r)|: +1 for every shell of a file that
    follows the convention (outermost lobe positive)."""
    exps = np.asarray(exps, float)
    r = np.exp(np.linspace(np.log(1e-4), np.log(60.0), 4000))
    norm = (2 * exps / np.pi) ** 0.75 * (4 * exps) ** (l / 2.0)
    P = (np.asarray(coef) * norm) @ (r[None, :] ** (l + 1) * np.exp(-np.outer(exps, r * r)))
    return 1.0 if P[np.argmax(abs(P))] > 0 else -1.0


def fmt(x):
    return "%.10E" % x


def element_block(exp_strings, shells, order, n_core_shells):
    """One element in file form.  exp_strings: {l: [str]}, shells: {label: array}."""
    blocks, n_core, n_all = [], 0, 0
    for i, lab in enumerate(order):
        n, l = parse_shell(lab)
        blocks.append({
            "function_type": "gto", "region": "", "n": n, "angular_momentum": [l],
            "exponents": list(exp_strings[l]),
            "coefficients": [[fmt(c) for c in shells[lab]]],
        })
        n_all += 2 * l + 1
        if i < n_core_shells:
            n_core += 2 * l + 1
    return {"electron_shells": blocks, "n_core_orbitals": n_core, "n_valence_orbitals": n_all - n_core}


def write(path, name, description, relativistic, elements):
    """elements: {Z (int): element block}.  Keys are written in a fixed order
    so that two runs of the generator give byte-identical files."""
    out = {
        "molssi_bse_schema": {"schema_type": "element", "schema_version": "0.1"},
        "name": name,
        "description": description,
        "relativistic": relativistic,
        "function_types": ["gto"],
        "elements": {str(z): elements[z] for z in sorted(elements)},
    }
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
        f.write("\n")


def wait_for_memory(min_free_gb, poll=10, max_wait=3600, log=print):
    """Block until the machine reports at least min_free_gb of available
    memory (MemAvailable).  The heavy atoms need 2-3 GB each and a shared
    machine kills whoever crosses its limit; a job that waits is cheaper than
    one that is killed.  Returns the available GB; gives up after max_wait."""
    import time
    waited = 0
    while True:
        avail = 0.0
        try:
            with open("/proc/meminfo") as f:
                for line in f:
                    if line.startswith("MemAvailable"):
                        avail = float(line.split()[1]) / 1e6
        except OSError:
            return float("inf")
        if avail >= min_free_gb or waited >= max_wait:
            if waited >= max_wait:
                log("still only %.1f GB available after %d s; going on" % (avail, waited))
            return avail
        time.sleep(poll)
        waited += poll
