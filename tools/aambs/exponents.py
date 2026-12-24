#!/usr/bin/env python3
"""Even-tempered and well-tempered Gaussian exponent sequences.

The accurate atomic minimal basis sets are expanded over two families of
primitives, and extending a set -- tighter functions for a relativistic core,
more diffuse ones for a shell that is empty in the ground state, higher angular
momenta for correlation -- means continuing the family rather than inventing
exponents:

* even-tempered, H-Ar (M. W. Schmidt and K. Ruedenberg, J. Chem. Phys. 71,
  3951 (1979)):

      zeta_k = alpha * beta**(k - 1),            k = 1 .. N

* well-tempered, K onwards (S. Huzinaga and B. Miguel, Chem. Phys. Lett. 175,
  289 (1990); S. Huzinaga and M. Klobukowski, Chem. Phys. Lett. 212, 260
  (1993)), in the form of eqs 1-2 of G. Schoendorff et al., J. Phys. Chem. A
  121, 3588 (2017):

      zeta_N       = alpha
      zeta_{N-k+1} = zeta_{N-k+2} * beta * (1 + gamma * (k / N)**delta),
                                                 k = 2 .. N

  so zeta_N is the most diffuse exponent and the ratio between neighbours
  grows towards the tight end.

Sequences are returned most diffuse first, which is the order the H-Ar shells
of ``basis_sets/aambs/aambs.json`` list them in; the K-Xe shells of that file
are tight first.

    python3 tools/aambs/exponents.py            # fit both families to the table

prints, for every element and angular momentum of the transcribed table, which
family its exponents follow and how closely.
"""
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares

LCHAR = "spdfgh"


def even_tempered(alpha, beta, n):
    """n exponents alpha * beta**k, k = 0 .. n-1, most diffuse first."""
    return alpha * beta ** np.arange(n, dtype=float)


def well_tempered(alpha, beta, gamma, delta, n):
    """n well-tempered exponents, most diffuse (alpha) first."""
    zeta = np.empty(n)
    zeta[0] = alpha
    for k in range(2, n + 1):
        zeta[k - 1] = zeta[k - 2] * beta * (1.0 + gamma * (k / float(n)) ** delta)
    return zeta


def extend_even_tempered(exponents, n_tight=0, n_diffuse=0):
    """Continue an even-tempered list at either end with its own ratio.

    exponents in either order; returned most diffuse first."""
    x = np.sort(np.asarray(exponents, float))
    beta = np.exp(np.mean(np.diff(np.log(x))))
    diffuse = x[0] / beta ** np.arange(n_diffuse, 0, -1)
    tight = x[-1] * beta ** np.arange(1, n_tight + 1)
    return np.concatenate([diffuse, x, tight])


def extend_well_tempered(alpha, beta, gamma, delta, n, n_tight=0, n_diffuse=0):
    """The well-tempered sequence of length n continued beyond its ends.

    The recursion is run with the fitted N held fixed: k beyond N continues the
    growth of the ratio at the tight end, and at the diffuse end the ratio is
    that of k = 1, beta * (1 + gamma / N**delta), which the formula itself
    never uses. Most diffuse first.
    """
    core = well_tempered(alpha, beta, gamma, delta, n)
    tight = []
    last = core[-1]
    for k in range(n + 1, n + n_tight + 1):
        last = last * beta * (1.0 + gamma * (k / float(n)) ** delta)
        tight.append(last)
    first_ratio = beta * (1.0 + gamma * (1.0 / n) ** delta)
    diffuse = core[0] / first_ratio ** np.arange(n_diffuse, 0, -1)
    return np.concatenate([diffuse, core, tight])


def fit_even_tempered(exponents):
    """-> (alpha, beta, largest relative deviation) for a list in either order."""
    x = np.sort(np.asarray(exponents, float))
    k = np.arange(len(x), dtype=float)
    slope, intercept = np.polyfit(k, np.log(x), 1)
    alpha, beta = float(np.exp(intercept)), float(np.exp(slope))
    return alpha, beta, float(np.max(np.abs(even_tempered(alpha, beta, len(x)) / x - 1.0)))


def fit_well_tempered(exponents):
    """-> (alpha, beta, gamma, delta, largest relative deviation).

    A least-squares fit in log space of the four parameters to a list in either
    order. alpha is free rather than pinned to the most diffuse exponent, so
    that a list rounded to nine figures is fitted as a whole.
    """
    x = np.sort(np.asarray(exponents, float))
    n = len(x)

    def residual(p):
        trial = well_tempered(np.exp(p[0]), np.exp(p[1]), p[2], p[3], n)
        if not np.all(trial > 0.0):          # a ratio driven negative: far from any fit
            return np.full(n, 1.0e3)
        return np.log(trial) - np.log(x)

    ratio = np.diff(np.log(x))
    start = [np.log(x[0]), ratio[0], max(np.exp(ratio[-1] - ratio[0]) - 1.0, 1e-3), 4.0]
    fit = least_squares(residual, start, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=5000)
    alpha, beta, gamma, delta = np.exp(fit.x[0]), np.exp(fit.x[1]), fit.x[2], fit.x[3]
    worst = float(np.max(np.abs(well_tempered(alpha, beta, gamma, delta, n) / x - 1.0)))
    return float(alpha), float(beta), float(gamma), float(delta), worst


def main(argv=None):
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, "..", "..", "basis_sets", "aambs", "aambs.json")
    if argv:
        path = argv[0]
    with open(path) as handle:
        elements = json.load(handle)["elements"]
    print("  Z  l   N   even-tempered: beta, worst      well-tempered: beta, gamma, delta, worst"
          "   notes")
    for z in sorted(elements, key=int):
        sets = {}
        for shell in elements[z]["electron_shells"]:
            sets.setdefault(shell["angular_momentum"][0], np.array(shell["exponents"], float))
        for l in sorted(sets):
            x = np.sort(sets[l])
            notes = []
            repeated = int(np.sum(np.abs(np.diff(np.log(x))) < 1e-12))
            if repeated:
                # A repeated exponent is an exact linear dependence. Fit the
                # distinct ones, and say so.
                notes.append("%d exponent(s) repeated" % repeated)
                x = x[np.concatenate([[True], np.abs(np.diff(np.log(x))) >= 1e-12])]
            if l > 0:
                # In a well-tempered set the p and d exponents are members of
                # the s sequence, so they follow its parameters and not a
                # sequence of their own length.
                s_set = np.sort(sets[0])
                inside = sum(np.min(np.abs(s_set / v - 1.0)) < 1e-8 for v in x)
                if inside == len(x):
                    notes.append("subset of the s set")
            _, beta_e, worst_e = fit_even_tempered(x)
            if len(x) >= 6:
                _, beta_w, gamma, delta, worst_w = fit_well_tempered(x)
                tail = "%9.6f %9.5f %8.4f %8.1e" % (beta_w, gamma, delta, worst_w)
            else:
                tail = "%36s" % "(too few to fit four parameters)"
            print("%3s  %s %3d   %10.6f %8.1e      %s   %s" % (
                z, LCHAR[l], len(sets[l]), beta_e, worst_e, tail, "; ".join(notes)))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
