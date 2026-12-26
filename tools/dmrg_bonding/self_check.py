#!/usr/bin/env python3
"""The table from a matrix product state against the table from PySCF's exact CI.

Two molecules whose full valence CI is small, each solved both ways by the same
analysis, with every row and every atom's steps compared:

* water in STO-3G with its core and valence space optimised;
* triplet CH2 in STO-3G on Hartree-Fock orbitals, from bond dimension 10, which
  loses quantum numbers the larger one has to find again, and whose projection
  on neutral atoms goes wrong if the spin of the open shell is misread.

    python3 tools/dmrg_bonding/self_check.py

Under a minute on two threads. Skips, with exit code 0, where `block2` is not
installed.
"""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "cpu_validation")]

#: Largest difference allowed in any row or step, millihartree. What is left is
#: the orbital gradient the optimisation stops at.
TOLERANCE = 0.005

#: name, atoms in Angstrom, multiplicity, orbitals, bond dimensions
CASES = (
    ("water", [("O", (0.0, 0.0, 0.0)), ("H", (0.0, 0.7572, 0.5865)),
               ("H", (0.0, -0.7572, 0.5865))], 1, "relaxed", (20, 40)),
    ("triplet CH2", [("C", (0.0, 0.0, 0.102)), ("H", (0.0, 0.99, -0.306)),
                     ("H", (0.0, -0.99, -0.306))], 3, "hartree-fock", (10, 40)),
)


def main():
    import chain

    try:
        chain.import_block2()
    except SystemExit as missing:
        print(f"SKIPPED: {missing}")
        return 0
    import dmrg_bonding as tool

    failed = 0
    for name, atoms, multiplicity, orbitals, dimensions in CASES:
        exact = tool.ref.formation(atoms, "sto-3g", verbose=False, unit="Angstrom",
                                   casscf=orbitals == "relaxed", free_atoms="mcscf_cartesian",
                                   spin=multiplicity - 1)
        for runs, *_ in tool.analyse(atoms, "sto-3g", dimensions, multiplicity=multiplicity,
                                     orbitals=orbitals, threads=2, memory=0.5,
                                     log=lambda text: None):
            pass
        rows, steps = tool.rows_of(exact), tool.atom_steps(exact)
        off = max(np.abs(np.array(runs[-1]["rows"][k]) - rows[k]).max() for k in rows)
        apart = max(np.abs(np.array(mine[k]) - theirs[k]).max()
                    for mine, theirs in zip(runs[-1]["atoms"], steps) for k in theirs)
        good = max(off, apart) < TOLERANCE
        failed += not good
        energy = 1e3 * (runs[-1]["energy"] - exact["e_psi"])
        print(f"  {name:12s} {orbitals:13s} E(Psi) off by {energy:+.6f}"
              f"   rows by {off:.5f}   atoms' steps by {apart:.5f} millihartree   "
              f"{'ok' if good else f'FAILED, more than {TOLERANCE}'}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
