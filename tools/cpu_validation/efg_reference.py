#!/usr/bin/env python3
"""Reference electric field gradients at the nuclei, for test_mqc_czt_efg.

The gradient of the electric field at each nucleus of water in 6-31G, from
``pyscf.prop.efg`` (the ``pyscf-properties`` package) fed this repository's
basis set, at Hartree-Fock and at B3LYP: the nine elements of each tensor in
atomic units, then its principal values and asymmetry.

    python3 tools/cpu_validation/efg_reference.py

After the water of the unit test it prints the same at Hartree-Fock for the
water of ``validation/inputs/cpu/mqc/efg/cpu_water_6-31g_efg.json``.

The quadrupole coupling constants are not printed. They are the largest
principal value times a nuclear quadrupole moment, and PySCF's table of
moments has every one of them positive, which oxygen-17, lithium-7,
sulfur-33 and chlorine-35 are not.
"""
import os
import sys

import numpy

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gen_cpu_validation import CARTESIAN, bse_to_pyscf, molecule_form  # noqa: E402

from pyscf import dft, gto, scf  # noqa: E402
from pyscf.prop.efg import rhf as efg_rhf  # noqa: E402

BASIS = "6-31g"
# The geometry of test_mqc_czt_efg.f90, angstrom.
ATOMS = [("O", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 0.9584)), ("H", (0.9268, 0.0, -0.2400))]


def deck_atoms():
    """The geometry the validation deck reads."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..",
                        "validation", "inputs", "sample_inputs", "w1.xyz")
    with open(path) as handle:
        lines = handle.read().split("\n")[2:]
    return [(line.split()[0], tuple(float(x) for x in line.split()[1:4]))
            for line in lines if line.strip()]


def molecule(atoms):
    mol = gto.Mole()
    mol.atom = atoms
    mol.unit = "Angstrom"
    symbols = {atom[0] for atom in atoms}
    mol.basis = {symbol: bse_to_pyscf(BASIS, symbol) for symbol in symbols}
    mol.cart = molecule_form(BASIS, symbols) == CARTESIAN
    mol.verbose = 0
    mol.build()
    return mol


def report(label, mean_field, atoms=ATOMS):
    mean_field.conv_tol = 1.0e-13
    mean_field.kernel()
    tensors = efg_rhf.kernel(mean_field)
    print(f"{label}, E = {mean_field.e_tot:.12f}, atomic units")
    for (symbol, _), tensor in zip(atoms, tensors):
        print(f"  {symbol}")
        for row in tensor:
            print("    " + "  ".join(f"{value:18.12f}" for value in row))
        # Ordered |Vzz| >= |Vyy| >= |Vxx|, the asymmetry (Vxx - Vyy)/Vzz.
        values = sorted(numpy.linalg.eigvalsh(tensor), key=abs)
        print(f"    principal {values[0]:.12f} {values[1]:.12f} {values[2]:.12f}"
              f"  asymmetry {(values[0] - values[1]) / values[2]:.12f}")


def main():
    mol = molecule(ATOMS)
    report("Hartree-Fock", scf.RHF(mol))
    ks = dft.RKS(mol)
    ks.xc = "b3lyp"
    ks.grids.level = 5
    report("B3LYP", ks)
    atoms = deck_atoms()
    report("The deck's water, Hartree-Fock", scf.RHF(molecule(atoms)), atoms)


if __name__ == "__main__":
    main()
