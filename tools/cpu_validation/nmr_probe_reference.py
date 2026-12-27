#!/usr/bin/env python3
"""Reference shielding tensors at points in space, for test_mqc_czt_nmr.

The shielding a nucleus would feel at a point where there is none, which is
what a nucleus-independent chemical shift is the negative of. The reference
is ``pyscf.prop.nmr`` (the ``pyscf-properties`` package) on water in 6-31G
with this repository's basis set. PySCF computes a tensor for each centre in
``shielding_nuc`` and asks the molecule only for that centre's position, so
the molecule here answers with a point's position for an index past its last
atom: the formulas are PySCF's own, evaluated where there is no nucleus. A
ghost atom would do the same, but PySCF refuses one with no basis functions.

    python3 tools/cpu_validation/nmr_probe_reference.py

After the water of the unit test it prints the same for the benzene of
``validation/inputs/cpu/mqc/nmr/cpu_benzene_6-31g_nics.json``: the centre of
the ring, a point one angstrom above it, and a point on the first carbon.

Hartree-Fock only. The Kohn-Sham shieldings of that package do not run under
the current PySCF, so with a functional the test holds a point on a nucleus
to that nucleus's own tensor instead.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gen_cpu_validation import CARTESIAN, bse_to_pyscf, molecule_form  # noqa: E402

import numpy  # noqa: E402
from pyscf import gto, scf  # noqa: E402
from pyscf.data.nist import BOHR  # noqa: E402
from pyscf.prop import nmr  # noqa: E402

BASIS = "6-31g"
# The geometry of test_mqc_czt_nmr.f90, angstrom.
ATOMS = [("O", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 0.9584)), ("H", (0.9268, 0.0, -0.2400))]
# The points of the test, angstrom: one off every symmetry element, one far
# enough out that the tensor is small.
PROBES = [(0.3, 0.8, 0.2), (-1.5, 2.0, 1.0)]
# The points of the benzene deck: ring centre, 1 angstrom above, first carbon.
RING_PROBES = [(0.0, 0.0, 0.0), (0.0, 0.0, 1.0), (1.397, 0.0, 0.0)]


class ProbedMole(gto.Mole):
    """A molecule whose centres past the last atom are the probe points."""

    probes = ()

    def atom_coord(self, atm_id, unit="Bohr"):
        if atm_id < self.natm:
            return super().atom_coord(atm_id, unit)
        return numpy.array(self.probes[atm_id - self.natm]) / BOHR


def tensors_at(atoms, probes):
    """The energy and PySCF's tensor at each atom and then each probe, ppm."""
    mol = ProbedMole()
    mol.atom = atoms
    mol.unit = "Angstrom"
    symbols = {atom[0] for atom in atoms}
    mol.basis = {symbol: bse_to_pyscf(BASIS, symbol) for symbol in symbols}
    mol.cart = molecule_form(BASIS, symbols) == CARTESIAN
    mol.verbose = 0
    mol.build()
    mol.probes = probes

    hf = scf.RHF(mol)
    hf.conv_tol = 1.0e-13
    hf.kernel()
    shielding = nmr.RHF(hf)
    shielding.conv_tol = 1.0e-11
    shielding.shielding_nuc = list(range(len(atoms) + len(probes)))
    return hf.e_tot, shielding.kernel()


def print_tensor(tensor):
    for row in tensor:
        print("    " + "  ".join(f"{value:18.10f}" for value in row))


def benzene():
    """The geometry the validation deck reads."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..",
                        "validation", "inputs", "sample_inputs", "benzene.xyz")
    with open(path) as handle:
        lines = handle.read().split("\n")[2:]
    return [(line.split()[0], tuple(float(x) for x in line.split()[1:4]))
            for line in lines if line.strip()]


def main():
    energy, tensors = tensors_at(ATOMS, PROBES)
    print(f"Water, Hartree-Fock, E = {energy:.12f}, ppm, rows the field's direction")
    for index, point in enumerate(PROBES):
        print(f"  probe at {point}")
        print_tensor(tensors[len(ATOMS) + index])
    print("  oxygen, for the orientation of the rows")
    print_tensor(tensors[0])

    atoms = benzene()
    energy, tensors = tensors_at(atoms, RING_PROBES)
    print(f"Benzene, Hartree-Fock, E = {energy:.12f}")
    for index, point in enumerate(RING_PROBES):
        tensor = tensors[len(atoms) + index]
        print(f"  probe at {point}: NICS {-tensor.trace() / 3.0:.6f}, "
              f"NICS(zz) {-tensor[2, 2]:.6f}")
        print_tensor(tensor)


if __name__ == "__main__":
    main()
