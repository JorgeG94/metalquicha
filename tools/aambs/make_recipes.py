#!/usr/bin/env python3
"""Write the recipe files the AAMBS generator runs.

A recipe is data: for every element the shells, the electrons, the L-S terms
that are averaged, their weights, the occupation restrictions of the CI and
the operator that separates the doubly occupied shells.  Nothing about an
element is decided in ``generate_aambs.py`` or ``aambs_atom.py``.

    python3 make_recipes.py            # writes recipes/nr.json and recipes/sfx2c1e.json

Two sets are described.

``nr``       the calculation that reproduces the non-relativistic table GAMESS
             carries (Schmidt, Hull, Windus, J. Phys. Chem. A 119, 10408
             (2015)); which state average that is was established shell by
             shell against the table, see basis_sets/aambs/PROVENANCE.md.
``sfx2c1e``  the full-valence set of Schoendorff, West, Schmidt, Ruedenberg,
             Wilson, Gordon, J. Phys. Chem. A 121, 3588 (2017), Tables 1-3,
             with the spin-free one-electron X2C Hamiltonian standing in for
             the paper's IOTC.

``sfx2c1e.json`` is written without primitive augmentation;
``saturate_primitives.py`` adds the ``added_exponents`` of each element.
"""
import json
import os

SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co "
           "Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te "
           "I Xe").split()
LCHAR = "spdf"
NOBLE = {0: [], 2: ["1s"], 10: ["1s", "2s", "2p"], 18: ["1s", "2s", "2p", "3s", "3p"],
         36: ["1s", "2s", "2p", "3s", "3p", "3d", "4s", "4p"],
         54: ["1s", "2s", "2p", "3s", "3p", "3d", "4s", "4p", "4d", "5s", "5p"]}
ROW_OF_CORE = {0: 1, 2: 2, 10: 3, 18: 4, 36: 5}

# ground term of p^k and the (n_alpha, n_beta) of its M_S = S determinant space
P_GROUND = {1: ("2P", (1, 0)), 2: ("3P", (2, 0)), 3: ("4S", (3, 0)),
            4: ("3P", (3, 1)), 5: ("2P", (3, 2))}

# --- non-relativistic transition metals --------------------------------------
# Terms whose equally weighted average, in the complete (ns, (n-1)d) active
# space, reproduces the tabulated shells.  [term, k] = the k-th lowest root of
# that symmetry.  Found by comparison with the table; the agreement each
# gives, and Ru, which none reproduces, are in basis_sets/aambs/PROVENANCE.md.
NR_TM = {
    21: [["2D", 0], ["4F", 0]],
    22: [["3F", 0], ["5F", 0]],
    23: [["4F", 0], ["6D", 0]],
    24: [["7S", 0], ["5D", 0]],
    25: [["6S", 0], ["6D", 0]],
    26: [["5D", 0], ["5F", 0]],
    27: [["4F", 0], ["4F", 1]],
    28: [["3F", 0], ["3D", 0]],
    29: [["2S", 0], ["2D", 0]],
    39: [["2D", 0], ["4F", 0]],
    40: [["3F", 0], ["5F", 0]],
    41: [["6D", 0], ["4F", 0]],
    42: [["7S", 0]],
    43: [["6S", 0], ["6D", 0]],
    44: [["5F", 0]],
    45: [["4F", 0], ["2D", 0]],
    46: [["1S", 0], ["3D", 0]],
    47: [["2S", 0], ["2D", 0]],
}
NR_TM_OVERRIDES = {}          # filled from nr_tm_overrides.json when present

# --- Schoendorff et al. 2017, Table 1: step one of the transition metals ------
# [term, k, electrons in ns for that term (the configuration the paper names)]
X2C_TM_STEP1 = {
    21: [["2D", 0, 2], ["4F", 0, 1]],
    22: [["3F", 0, 2], ["5F", 0, 1]],
    23: [["4F", 0, 2], ["6D", 0, 1]],
    24: [["7S", 0, 1], ["5S", 0, 1], ["5D", 0, 2]],
    25: [["6S", 0, 2], ["6D", 0, 1]],
    26: [["5D", 0, 2], ["5F", 0, 1]],
    27: [["4F", 0, 2], ["4F", 1, 1]],
    28: [["3F", 0, 2], ["3D", 0, 1], ["3P", 0, 2]],
    29: [["2S", 0, 1]],
    39: [["2D", 0, 2], ["4F", 0, 1], ["4P", 0, 1]],
    40: [["3F", 0, 2], ["3P", 0, 2], ["5F", 0, 1]],
    41: [["6D", 0, 1], ["4F", 0, 2]],
    42: [["7S", 0, 1], ["5D", 0, 2]],
    43: [["6S", 0, 2], ["6D", 0, 1]],
    44: [["5F", 0, 1], ["5D", 0, 2], ["5P", 0, 1]],
    45: [["4F", 0, 1], ["2D", 0, 0]],
    46: [["1S", 0, 0], ["3D", 0, 1], ["3F", 0, 2], ["3P", 0, 2]],
    47: [["2S", 0, 1]],
}
# --- Table 2: the configuration (d, s, p occupations) of step two -------------
X2C_TM_STEP2 = {
    21: (1, 1, 1), 22: (2, 1, 1), 23: (3, 1, 1), 24: (5, 0, 1), 25: (5, 1, 1),
    26: (6, 1, 1), 27: (7, 1, 1), 28: (8, 1, 1), 29: (10, 0, 1), 30: (10, 1, 1),
    39: (0, 2, 1), 40: (2, 1, 1), 41: (4, 0, 1), 42: (5, 0, 1), 43: (5, 1, 1),
    44: (7, 0, 1), 45: (8, 0, 1), 46: (9, 0, 1), 47: (10, 0, 1), 48: (10, 1, 1),
}
GROUND_D = {21: 1, 22: 2, 23: 3, 24: 5, 25: 5, 26: 6, 27: 7, 28: 8, 29: 10, 30: 10,
            39: 1, 40: 2, 41: 4, 42: 5, 43: 5, 44: 7, 45: 8, 46: 10, 47: 10, 48: 10}


def full(shells):
    return {s: 2 * (2 * LCHAR.index(s[-1]) + 1) for s in shells}


def high_spin(n_d, n_s, n_p):
    """(n_alpha, n_beta) of the maximum-M_S determinants of d^x s^y p^z."""
    unpaired = min(n_d, 10 - n_d) + min(n_s, 2 - n_s) + min(n_p, 6 - n_p)
    n = n_d + n_s + n_p
    return [(n + unpaired) // 2, (n - unpaired) // 2]


def classify(Z):
    if Z in NOBLE and Z:
        return "noble", Z, ROW_OF_CORE.get(max(z for z in ROW_OF_CORE if z < Z), 1), 0
    core_z = max(z for z in ROW_OF_CORE if z < Z)
    row, k = ROW_OF_CORE[core_z], Z - core_z
    if k <= 2:
        return ("alkali" if k == 1 else "alkaline"), core_z, row, k
    if row >= 4 and k <= 12:
        return "tm", core_z, row, k
    return "pblock", core_z, row, k - 2 - (10 if row >= 4 else 0)


def element_recipe(Z, kind):
    cls, core_z, row, k = classify(Z)
    x2c = kind == "sfx2c1e"
    ns, np_, nd = "%ds" % row, "%dp" % row, "%dd" % (row - 1)
    rec = dict(symbol=SYMBOLS[Z])

    if cls == "noble":
        shells = list(NOBLE[Z])
        rec.update(guess_occupations=full(shells), steps=[dict(method="RHF", core=shells)],
                   shell_order=shells)
        nval = 1 if Z == 2 else 2
        rec["n_core_shells"] = len(shells) - nval
        return rec

    core = list(NOBLE[core_z])
    if cls in ("alkali", "alkaline"):
        if cls == "alkali":
            g = full(core)
            g[ns] = 1
            # Roothaan's single-matrix closed block is what the H-Ar part of the
            # table was made with; K and Rb (and everything this generator adds)
            # use the closed-shell Fock operator of the averaged density.
            canon = "roothaan" if (not x2c and Z <= 18) else "mcscf"
            step1 = dict(method="ROHF", core=core, active=[ns], nelecas=[1, 0],
                         terms=[["2S", 0, 1.0]], canon=canon)
        else:
            g = full(core + [ns])
            step1 = dict(method="RHF", core=core + [ns])
        rec.update(guess_occupations=g, steps=[step1], shell_order=core + [ns],
                   n_core_shells=len(core))
        if x2c and Z > 2:
            # Table 3: one ns electron promoted; np for Li-Mg, np and (n-1)d from K on
            n_s_left = k - 1
            active = [ns] + ([nd] if row >= 4 else []) + [np_]
            limits = {ns: [n_s_left, n_s_left], np_: [0, 1]}
            if row >= 4:
                limits[nd] = [0, 1]
            rec["steps"].append(dict(
                method="SA-MCSCF, frozen", core=core, active=active, frozen=core + [ns],
                nelecas=[k, 0], limits=limits, terms="all", promote_from=ns))
            rec["shell_order"] = core + active
        return rec

    if cls == "pblock":
        core = core + ([nd] if row >= 4 else []) + [ns]
        g = full(core)
        g[np_] = k
        term, ne = P_GROUND[k]
        canon = "roothaan" if (not x2c and k == 3 and row <= 3) else "mcscf"
        rec.update(guess_occupations=g, shell_order=core + [np_], n_core_shells=len(core) - 1,
                   steps=[dict(method="term-averaged open-shell SCF", core=core, active=[np_],
                               nelecas=list(ne), terms=[[term, 0, 1.0]], canon=canon)])
        return rec

    # transition metals: k valence electrons in ns, (n-1)d
    # The table lists 4s before 3d for Sc-Zn and 4d before 5s for Y-Cd; the
    # full-valence set keeps each row's order and appends np.
    order = core + ([ns, nd] if row == 4 else [nd, ns])
    if x2c:
        order = order + [np_]
    rec.update(shell_order=order, n_core_shells=len(core))
    g = full(core)
    g[nd] = GROUND_D[Z]
    g[ns] = k - GROUND_D[Z]
    rec["guess_occupations"] = g
    closed = k == 12
    if closed:
        step1 = dict(method="RHF", core=core + [ns, nd])
    elif not x2c:
        terms = NR_TM_OVERRIDES.get(str(Z), NR_TM[Z])
        ms2 = min(int(t[0][:-1]) for t in terms) - 1
        step1 = dict(method="SA-MCSCF, complete active space", core=core, active=[ns, nd],
                     nelecas=[(k + ms2) // 2, (k - ms2) // 2],
                     terms=[[t[0], t[1], 1.0] for t in terms], canon="mcscf")
    elif Z in (29, 47):
        # 2S d10 s1 alone (Table 1): the d shell is full in the only term, so it
        # is a doubly occupied shell like any other and is canonicalised with them
        step1 = dict(method="ROHF", core=core + [nd], active=[ns], nelecas=[1, 0],
                     terms=[["2S", 0, 1.0]], canon="mcscf")
    else:
        terms = X2C_TM_STEP1[Z]
        ms2 = min(int(t[0][:-1]) for t in terms) - 1
        socc = [t[2] for t in terms]
        step1 = dict(method="SA-MCSCF, ORMAS", core=core, active=[ns, nd],
                     nelecas=[(k + ms2) // 2, (k - ms2) // 2],
                     limits={ns: [min(socc), max(socc)]},
                     terms=[[t[0], t[1], 1.0] for t in terms],
                     expected_occupation={ns: socc}, canon="mcscf")
    rec["steps"] = [step1]
    if x2c:
        n_d, n_s, n_p = X2C_TM_STEP2[Z]
        rec["steps"].append(dict(
            method="SA-MCSCF, ORMAS, frozen", core=core, active=[ns, nd, np_],
            frozen=core + [ns, nd], nelecas=high_spin(n_d, n_s, n_p),
            limits={ns: [n_s, n_s], nd: [n_d, n_d], np_: [n_p, n_p]}, terms="all",
            promote_from=ns if g[ns] >= 1 else nd))
    return rec


HEAD = {
    "nr": dict(
        name="AAMBS-NR-regenerated", relativistic="none",
        description=("Accurate atomic minimal basis set, non-relativistic, regenerated with PySCF "
                     "over the primitive exponents of the GAMESS table: the state averages that "
                     "reproduce that table. AAMBS: Schmidt, Hull, Windus, J. Phys. Chem. A 119, "
                     "10408 (2015); Lu, Wang, Schmidt, Bytautas, Ho, Ruedenberg, J. Chem. Phys. "
                     "120, 2629 (2004). Primitives: Schmidt, Ruedenberg, J. Chem. Phys. 71, 3951 "
                     "(1979) for H-Ar; Huzinaga, Klobukowski, Chem. Phys. Lett. 212, 260 (1993) "
                     "from K on.")),
    "sfx2c1e": dict(
        name="AAMBS-X2C-full-valence", relativistic="sfx2c1e",
        description=("Accurate atomic minimal basis set, scalar relativistic, full valence "
                     "(np on the transition metals, np and (n-1)d on the s block), generated "
                     "with PySCF following Schoendorff, West, Schmidt, Ruedenberg, Wilson, "
                     "Gordon, J. Phys. Chem. A 121, 3588 (2017), with the spin-free one-electron "
                     "X2C Hamiltonian in place of that paper's IOTC and a point nucleus. "
                     "Primitives: the exponents of the non-relativistic GAMESS table, augmented "
                     "as recorded per element.")),
}

# Ga-Kr: the three tightest s exponents of aambs.json are overwritten by copies
# of the three most diffuse.  The values they should have, from the Basis Set
# Exchange WTBS entry (Huzinaga & Klobukowski 1993), index -> exponent.
S_EXPONENT_OVERRIDES = {
    31: [73580197.0, 14657018.0, 3366679.4],
    32: [83575245.0, 16849738.0, 3896374.3],
    33: [92628131.0, 18914773.0, 4410892.9],
    34: [97160301.0, 20098751.0, 4734337.5],
    35: [0.10420402e09, 21720406.0, 5142183.4],
    36: [0.11119931e09, 23409280.0, 5579605.1],
}


def build(kind):
    here = os.path.dirname(os.path.abspath(__file__))
    ov = os.path.join(here, "recipes", "nr_tm_overrides.json")
    if os.path.exists(ov):
        NR_TM_OVERRIDES.update(json.load(open(ov)))
    out = dict(HEAD[kind])
    out["primitive_source"] = "aambs.json"
    # the relativistic set is only meaningful with the primitives saturated:
    # the generator refuses an element that saturate_primitives.py has not seen
    out["primitive_saturation"] = "required" if kind == "sfx2c1e" else "none"
    out["term_weighting"] = ("each L-S term carries the weight given; inside a term every M_L "
                             "component carries the same weight")
    out["elements"] = {}
    for Z in range(1, 55):
        rec = element_recipe(Z, kind)
        if Z in S_EXPONENT_OVERRIDES:
            rec["exponent_overrides"] = {"s": {str(i): x for i, x in enumerate(S_EXPONENT_OVERRIDES[Z])}}
        out["elements"][str(Z)] = rec
    return out


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, "recipes"), exist_ok=True)
    for kind in ("nr", "sfx2c1e"):
        path = os.path.join(here, "recipes", kind + ".json")
        rec = build(kind)
        satdir = os.path.join(here, "recipes", kind + ".saturation")
        for z, e in rec["elements"].items():           # results of saturate_primitives.py, if any
            sat = os.path.join(satdir, "sat_%s.json" % z)
            if os.path.exists(sat):
                r = json.load(open(sat))
                e["added_exponents"], e["saturation"] = r["added_exponents"], r["saturation"]
        with open(path, "w") as f:
            json.dump(rec, f, indent=1)
            f.write("\n")
        print("wrote", path)
