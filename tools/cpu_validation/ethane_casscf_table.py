#!/usr/bin/env python3
"""Ethane's energy of formation beside the paper's Table 4.

Del Angel Cruz, Gordon and Ruedenberg, J. Am. Chem. Soc. 147, 42262 (2025):
ethane at the geometry of Table 3 in 6-311++G(3df,3pd), a full valence
CASSCF(14,14) of 11,778,624 determinants. This runs
`ieda_formation_reference.formation` on that molecule with the orbitals
optimised and prints its seven rows beside the paper's, in millihartree.

Two settings of the reference are changed, because at this size it does not
finish as it stands (the first CI of its orbital polish alone ran past ninety
minutes on four cores):

* **One CI root, not three held to a residual of 1e-8.** Ethane is a closed
  shell with the Hartree-Fock determinant dominant; the root's `<S^2>` is
  checked here, that nothing lies below it is not. The residual it is left
  with, near 1e-7, is printed.
* **PySCF's CASSCF is stopped after six macro iterations.** It has the energy
  by the fourth and stalls at an orbital gradient of 6e-7; the reference's own
  Newton polish takes that to 1e-9 in two or three steps.

About 35 minutes on four cores and 4.2 GB.

    OMP_NUM_THREADS=4 python3 tools/cpu_validation/ethane_casscf_table.py
"""

import sys
import time
from pathlib import Path

import numpy as np
from pyscf import fci
from pyscf.fci import cistring

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ieda_formation_reference as ref  # noqa: E402

BASIS = "6-311++g(3df,3pd)"

#: Table 4 of the paper, millihartree: E, T and V of each row. The paper gives
#: the two sharing rows as one.
PAPER = {
    "configurational promotion": (621.8, -358.4, 980.3),
    "orbital modification": (837.4, 2417.0, -1579.6),
    "antisymmetry exclusion": (3801.5, 9465.0, -5663.6),
    "no-sharing Coulomb": (-887.6, 0.0, -887.6),
    "sharing": (914.0, 985.0, -71.1),
    "interference": (-6292.0, -11500.2, 5208.2),
    "energy of formation": (-1005.0, 1008.4, -2013.4),
}

#: The paper's free carbon atom, an MCSCF one, in hartree.
PAPER_CARBON = -37.703000

last = {}


def one_root(h1, eri, norb, nelec, ecore):
    """The reference's `ground_state` for a closed shell: one symmetric root,
    started from the vector of the call before."""
    started = time.time()
    na = cistring.num_strings(norb, nelec[0])
    solver = fci.direct_spin0.FCI()
    solver.conv_tol = 1e-13
    solver.max_cycle = 300
    solver.max_space = 12
    _, ci = solver.kernel(h1, eri, norb, nelec, ci0=last.get("ci"))
    ci = np.asarray(ci).reshape(na, na)
    plain = fci.direct_spin1.FCI()
    h2 = plain.absorb_h1e(h1, eri, norb, nelec, 0.5)
    sigma = plain.contract_2e(h2, ci, norb, nelec)
    value = np.vdot(ci, sigma)
    residual = np.linalg.norm(sigma - value * ci)
    square = fci.spin_op.spin_square(ci, norb, nelec)[0]
    print(f"  CI {value + ecore:.12f}  residual {residual:.1e}  <S^2> {square:.1e}  "
          f"{time.time() - started:.0f} s", flush=True)
    if abs(square) > 1e-8:
        raise SystemExit("the CI root is not a singlet")
    last["ci"] = ci
    return value + ecore, ci


def main():
    ref.ground_state = one_root
    ref.CASSCF_MACRO_CYCLES = 6
    started = time.time()
    r = ref.formation(ref.ETHANE, BASIS, unit="Angstrom", casscf=True)
    print(f"  wall {time.time() - started:.0f} s")

    ours = {name: 1000.0 * np.asarray(row) for name, row in r["rows"].items()}
    ours["sharing"] = ours.pop("sharing, intra-atomic") + ours.pop("sharing, Coulomb")
    ours["energy of formation"] = 1000.0 * np.asarray(r["total"])
    print()
    print("  millihartree                          E         T         V"
          "   |  paper   E         T         V")
    for name, paper in PAPER.items():
        e, t, v = ours[name]
        print(f"  {name:28s} {e:9.1f} {t:9.1f} {v:9.1f}   |"
              f"   {paper[0]:9.1f} {paper[1]:9.1f} {paper[2]:9.1f}")
    carbons = sum(1 for s in r["symbols"] if s == "C")
    hydrogens = [e for s, e in zip(r["symbols"], r["free_energy"]) if s == "H"]
    with_paper_atoms = r["e_psi"] - carbons * PAPER_CARBON - sum(hydrogens)
    print(f"  E(Psi) less the paper's free atoms   {1000.0 * with_paper_atoms:9.1f}")


if __name__ == "__main__":
    main()
