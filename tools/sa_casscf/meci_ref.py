#!/usr/bin/env python3
"""An independent minimum-energy conical intersection, from PySCF alone.

Nothing here comes from metalquicha or DL-FIND: the energies, both state
gradients and the interstate coupling are PySCF's (``pyscf.grad.sacasscf`` and
``pyscf.nac.sacasscf``, through ``pyscf_ref.py`` and this repository's own basis
JSON), and the optimizer is the composed-step one written out below. It serves
two purposes:

``--optimize``
    search from the given geometry and write what it finds;
default
    evaluate the MECI conditions at the given geometry, which is how a geometry
    metalquicha converged is checked by another program.

**The conditions.** At a MECI the two energies are equal, and the mean gradient
has no component outside the branching plane spanned by the gradient difference
``g = (g_J - g_I)/2`` and the interstate coupling ``h``. Both are printed: the
gap, and the largest component of the projected mean gradient.

**The coupling is taken without its CSF term** (PySCF's ``use_etfs=True``). That
term is proportional to the gap, so it vanishes at the intersection, and it is
the only part that is not translationally invariant.

**The step.** Along the gradient difference, a Newton step on the gap. In the
space orthogonal to the branching plane, a quasi-Newton step on the projected
mean gradient, with a BFGS Hessian of the Lagrangian ``E_mean + lambda * gap``.
Orbitals and CI vectors are carried from step to step.

Run it, e.g.::

    python tools/sa_casscf/meci_ref.py tools/sa_casscf/c2h4_twisted.xyz \\
        --basis 6-31g* --optimize --out meci.xyz
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from pyscf_ref import (  # noqa: E402
    ANGSTROM_PER_BOHR, BOHR_PER_ANGSTROM, build_mol, read_xyz, resolve_cart,
    run_sacasscf, sa_gradients, state_energies)


def interstate_coupling(mc, pair):
    """``h_IJ`` in Hartree/Bohr, without the CSF term and never divided by the gap."""
    from pyscf.nac.sacasscf import NonAdiabaticCouplings

    nac = NonAdiabaticCouplings(mc)
    nac.conv_rtol, nac.conv_atol, nac.max_cycle = 1e-11, 1e-13, 200
    return np.asarray(nac.kernel(state=(pair[1], pair[0]), use_etfs=True, mult_ediff=True))


class Surface:
    """Both states' energies, gradients and coupling, following one solution."""

    def __init__(self, symbols, args):
        self.symbols = symbols
        self.args = args
        self.pair = (args.states[0] - 1, args.states[1] - 1)
        self.previous = None

    def __call__(self, coords):
        args = self.args
        atoms = [[s, *xyz] for s, xyz in zip(self.symbols, coords)]
        mol = build_mol(atoms, args.basis, resolve_cart(args.basis, atoms, None))
        guess = {}
        if self.previous is not None:
            guess = {"project_from": self.previous[:2], "ci_guess": self.previous[2]}
        weights = [1.0 / args.nroots] * args.nroots
        _, mc = run_sacasscf(mol, args.ncas, args.nelecas, args.nroots, weights,
                             conv_tol=1e-12, conv_tol_grad=1e-6, **guess)
        self.previous = (mol, mc.mo_coeff, mc.ci)
        energies = state_energies(mc, args.nroots)
        grads = sa_gradients(mc, args.nroots)
        i, j = self.pair
        return (np.array([energies[i], energies[j]]), grads[i].ravel(), grads[j].ravel(),
                interstate_coupling(mc, self.pair).ravel())


def branching_projector(g_i, g_j, h):
    """The projector onto the complement of the branching plane, and unit ``g``."""
    x = (g_j - g_i) / np.linalg.norm(g_j - g_i)
    y = h - x * (x @ h)
    norm = np.linalg.norm(y)
    projector = np.eye(x.size) - np.outer(x, x)
    if norm > 1e-10:
        projector -= np.outer(y, y) / norm**2
    return projector, x


def optimize(surface, coords, max_steps, max_step, tol_gap, tol_grad):
    """The composed-step search; returns the last geometry and its evaluation."""
    shape = coords.shape
    x = coords.ravel().copy()
    hessian = 0.5 * np.eye(x.size)
    old = None
    for step in range(1, max_steps + 1):
        energies, g_i, g_j, h = surface(x.reshape(shape))
        gap = energies[1] - energies[0]
        projector, unit = branching_projector(g_i, g_j, h)
        mean, diff = 0.5 * (g_i + g_j), g_j - g_i
        projected = projector @ mean
        print(f"{step:4d}  mean {energies.mean():18.10f}  gap {gap:12.3e}  "
              f"|P g|max {np.abs(projected).max():10.3e}", flush=True)
        if gap < tol_gap and np.abs(projected).max() < tol_grad:
            break
        if old is not None:
            # The same multipliers at both points, so the difference is the
            # Lagrangian's curvature and not the multipliers' change.
            basis = np.column_stack([diff, h])
            multipliers = np.linalg.lstsq(basis, mean, rcond=None)[0]
            y = (mean - basis @ multipliers) - (
                old["mean"] - np.column_stack([old["diff"], old["h"] * np.sign(old["h"] @ h)])
                @ multipliers)
            s = x - old["x"]
            hs = hessian @ s
            shs = s @ hs
            if s @ y < 0.2 * shs:
                theta = 0.8 * shs / (shs - s @ y)
                y = theta * y + (1.0 - theta) * hs
            hessian += np.outer(y, y) / (s @ y) - np.outer(hs, hs) / shs
        old = {"x": x.copy(), "mean": mean, "diff": diff, "h": h}

        to_seam = -unit * gap / np.linalg.norm(diff)
        reduced = projector @ hessian @ projector + 1.0e3 * (np.eye(x.size) - projector)
        along = -projector @ np.linalg.solve(
            reduced, projector @ (mean + hessian @ to_seam))
        move = to_seam + along
        longest = np.abs(move).max()
        if longest > max_step:
            move *= max_step / longest
        x = x + move
    return x.reshape(shape), (energies, g_i, g_j, h)


def distances(coords):
    """Sorted interatomic distances, Angstrom: the geometry, free of its frame."""
    n = len(coords)
    return sorted(np.linalg.norm(coords[i] - coords[j]) * ANGSTROM_PER_BOHR
                  for i in range(n) for j in range(i + 1, n))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("xyz")
    parser.add_argument("--basis", default="6-31g*")
    parser.add_argument("--nroots", type=int, default=2)
    parser.add_argument("--states", type=int, nargs=2, default=[1, 2], help="1-based")
    parser.add_argument("--ncas", type=int, default=2)
    parser.add_argument("--nelecas", type=int, default=2)
    parser.add_argument("--optimize", action="store_true")
    parser.add_argument("--max-steps", type=int, default=80)
    parser.add_argument("--max-step", type=float, default=0.15, help="Bohr, per component")
    parser.add_argument("--gap-tolerance", type=float, default=1e-7, help="Hartree")
    parser.add_argument("--gradient-tolerance", type=float, default=2e-5, help="Hartree/Bohr")
    parser.add_argument("--out", default=None, help="write the final geometry here")
    args = parser.parse_args()

    atoms = read_xyz(args.xyz)
    symbols = [a[0] for a in atoms]
    coords = np.array([a[1:] for a in atoms]) * BOHR_PER_ANGSTROM
    surface = Surface(symbols, args)
    if args.optimize:
        coords, (energies, g_i, g_j, h) = optimize(
            surface, coords, args.max_steps, args.max_step, args.gap_tolerance,
            args.gradient_tolerance)
    else:
        energies, g_i, g_j, h = surface(coords)

    projector, _ = branching_projector(g_i, g_j, h)
    projected = projector @ (0.5 * (g_i + g_j))
    print(f"E_I {energies[0]:.10f}  E_J {energies[1]:.10f}  mean {energies.mean():.10f}")
    print(f"gap {energies[1] - energies[0]:.3e} Hartree")
    print(f"|g_J - g_I| {np.linalg.norm(g_j - g_i):.6f}  |h| {np.linalg.norm(h):.6f}")
    print(f"|mean gradient|max {np.abs(0.5 * (g_i + g_j)).max():.3e}, outside the "
          f"branching plane {np.abs(projected).max():.3e} Hartree/Bohr")
    print("distances (Angstrom):", " ".join(f"{d:.6f}" for d in distances(coords)))
    if args.out:
        lines = [str(len(symbols)), f"MECI mean energy {energies.mean():.10f} Hartree"]
        lines += [f"{s} {x:16.10f} {y:16.10f} {z:16.10f}"
                  for s, (x, y, z) in zip(symbols, coords * ANGSTROM_PER_BOHR)]
        Path(args.out).write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
