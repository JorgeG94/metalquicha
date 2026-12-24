#!/usr/bin/env python3
"""Reference spin-spin couplings, term by term, for test_mqc_czt_spin_coupling.

Each of Ramsey's four terms of the reduced coupling of water in 6-31G, from
``pyscf.prop.ssc`` (the ``pyscf-properties`` package) fed this repository's
basis set: Fermi contact, spin dipole, paramagnetic spin-orbit and diamagnetic
spin-orbit, at Hartree-Fock and at B3LYP. A term here is a third of the trace
of that term's tensor, in atomic units, which no isotope enters.

    python3 tools/cpu_validation/spin_spin_reference.py
    python3 tools/cpu_validation/spin_spin_reference.py pcj-1

The basis is 6-31G unless one is named, by its file under ``basis_sets/``.

PySCF takes the spin-dipole term together with the contact one (``make_fcsd``),
so it is printed as the difference of that and ``make_fc``. The response
solves are converged to 1e-11, tighter than the package's default, so that the
small terms are good to the digits printed.
"""
import os
import sys

import numpy

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gen_cpu_validation import CARTESIAN, bse_to_pyscf, molecule_form  # noqa: E402

from pyscf import dft, gto, scf  # noqa: E402
from pyscf.prop.ssc import rhf as ssc_rhf  # noqa: E402
from pyscf.prop.ssc import rks as ssc_rks  # noqa: E402

BASIS = "6-31g"
# The geometry of test_mqc_czt_spin_coupling.f90, angstrom.
ATOMS = [("O", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 0.9584)), ("H", (0.9268, 0.0, -0.2400))]


def molecule(basis=BASIS):
    mol = gto.Mole()
    mol.atom = ATOMS
    mol.unit = "Angstrom"
    symbols = {atom[0] for atom in ATOMS}
    mol.basis = {symbol: bse_to_pyscf(basis, symbol) for symbol in symbols}
    mol.cart = molecule_form(basis, symbols) == CARTESIAN
    mol.verbose = 0
    mol.build()
    return mol


def terms(mean_field, driver):
    """The four terms for the pairs O-H(1), O-H(2), H-H."""
    coupling = driver(mean_field)
    coupling.conv_tol = 1.0e-11
    coupling.max_cycle_cphf = 80
    pairs = coupling.nuc_pair
    assert pairs == [(1, 0), (2, 0), (2, 1)]
    mol = mean_field.mol

    def isotropic(tensors):
        return numpy.einsum("kii->k", tensors) / 3.0

    contact = isotropic(coupling.make_fc(pairs))
    both = isotropic(coupling.make_fcsd(pairs))
    mo1 = coupling.solve_mo1()[0]
    orbital = isotropic(coupling.make_pso(mol, mo1, mean_field.mo_coeff, mean_field.mo_occ))
    density = isotropic(coupling.make_dso(mol, mean_field.make_rdm1()))
    return {
        "fermi_contact": contact,
        "spin_dipole": both - contact,
        "paramagnetic_spin_orbit": orbital,
        "diamagnetic_spin_orbit": density,
    }


def main():
    mol = molecule(sys.argv[1] if len(sys.argv) > 1 else BASIS)
    hf = scf.RHF(mol)
    hf.conv_tol = 1.0e-13
    hf.kernel()
    ks = dft.RKS(mol)
    ks.xc = "b3lyp"
    ks.grids.level = 3
    ks.conv_tol = 1.0e-13
    ks.kernel()
    for label, mean_field, driver in (
        ("Hartree-Fock", hf, ssc_rhf.SpinSpinCoupling),
        ("B3LYP", ks, ssc_rks.SpinSpinCoupling),
    ):
        print("%s, E = %.12f" % (label, mean_field.e_tot))
        for name, values in terms(mean_field, driver).items():
            print("  %-24s %s" % (name, "  ".join("%.12e" % value for value in values)))


if __name__ == "__main__":
    main()
