"""PySCF references for bond orders assembled by a many-body expansion.

At the order that reaches the whole system -- MBE(N) over N monomers -- the
expansion's weights cancel every smaller term and leave the whole system's
own matrix, so the reference is an ordinary unfragmented calculation. That is
what makes these cases checkable against something outside this program: a
term mapped onto the wrong atoms, weighted wrongly, or a capped term whose cap
leaked into the system, leaves a difference that does not cancel.

Two systems, both RHF/STO-3G on this repository's basis JSON:

* a water trimer, the first three waters of ``sample_inputs/prism.xyz``, as
  three monomers. No bond is cut. The whole 9 x 9 Mayer matrix is printed.
* n-decane, ``sample_inputs/decane.xyz``, as five C2 units cut at four C-C
  bonds. Every term below the whole molecule carries hydrogen caps. The
  valences are printed, one per atom, since the matrix is 32 x 32; a cap
  leaking into the system or a cut bond lost moves the valence of the
  carbon at either end.

Usage::

    python tools/cpu_validation/mbe_bond_orders_reference.py
"""

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from mayer_bond_orders_reference import build, mayer  # noqa: E402

SAMPLES = HERE.parents[1] / "validation" / "inputs" / "sample_inputs"


def read_xyz(path, n_atoms=None):
    lines = path.read_text().splitlines()
    count = int(lines[0])
    atoms = []
    for line in lines[2 : 2 + count]:
        sym, x, y, z = line.split()[:4]
        atoms.append((sym, (float(x), float(y), float(z))))
    return atoms if n_atoms is None else atoms[:n_atoms]


def rhf_mayer(atoms):
    from pyscf import scf

    mol = build(atoms, "sto-3g")
    mf = scf.RHF(mol)
    mf.conv_tol = 1.0e-12
    mf.kernel()
    return mf.e_tot, mayer(mol, [mf.make_rdm1()])


if __name__ == "__main__":
    np.set_printoptions(precision=10, suppress=True, linewidth=200)

    energy, b = rhf_mayer(read_xyz(SAMPLES / "prism.xyz", 9))
    print(f"water trimer RHF/STO-3G energy {energy:.12f}")
    print("Mayer matrix:")
    print([[round(float(v), 10) for v in row] for row in b])

    energy, b = rhf_mayer(read_xyz(SAMPLES / "decane.xyz"))
    print(f"\nn-decane RHF/STO-3G energy {energy:.12f}")
    print("Mayer valences:")
    print([round(float(v), 10) for v in b.sum(axis=1)])
    print(f"C5-C8 (a cut bond) {b[4, 7]:.10f}")
