#!/usr/bin/env python3
"""Reference for the kinetic and potential parts of the sf-X2C-1e core Hamiltonian.

`mqc_czt_x2c` splits the X2C core Hamiltonian into the part that comes from the
nuclear potential and the rest, so that the quasi-atomic kinetic bond orders of
a scalar-relativistic calculation are made of the kinetic energy the orbitals
actually have. With (L, S) the large and small components of the electronic
solutions of the modified Dirac equation, normalised in its metric,

    diag(e) = [L^T V L + S^T W S / 4c^2] + [L^T T S + S^T T L - S^T T S]

and each bracket goes through the same renormalisation R as the whole.

This script writes the split out with PySCF's integrals for a hydrogen-like
ion, where X2C-1e is exact and both parts have closed forms:

    E = c^2 (g - 1),   <V> = -Z^2 / g,   <T> = E - <V>,   g = sqrt(1 - (Z/c)^2)

The numbers it prints for Zn 29+ in the basis 2.0 * 2.5^k, k = 0..24, are the
ones `test_mqc_czt_x2c.f90:test_kinetic_part` holds the Fortran to.

    python3 tools/aambs/x2c_kinetic_reference.py
"""
import numpy as np
import scipy.linalg as sla
from pyscf import gto, lib, scf

C = lib.param.LIGHT_SPEED


def split(z, symbol, exponents):
    """E, <T>, <V> of the lowest X2C state, and <T> with the plain operator."""
    mol = gto.M(atom="%s 0 0 0" % symbol,
                basis={symbol: [[0, [a, 1.0]] for a in exponents]},
                charge=z - 1, spin=1, verbose=0)
    s = mol.intor("int1e_ovlp")
    t = mol.intor("int1e_kin")
    v = mol.intor("int1e_nuc")
    w = mol.intor("int1e_pnucp")
    n = s.shape[0]
    dirac = np.zeros((2 * n, 2 * n))
    metric = np.zeros((2 * n, 2 * n))
    dirac[:n, :n] = v
    dirac[:n, n:] = t
    dirac[n:, :n] = t
    dirac[n:, n:] = w * 0.25 / C**2 - t
    metric[:n, :n] = s
    metric[n:, n:] = t * 0.5 / C**2
    e, a = sla.eigh(dirac, metric)
    electronic = e > -C**2
    large, small, e_pos = a[:n, electronic], a[n:, electronic], e[electronic]
    gval, gvec = np.linalg.eigh(large.T @ s @ large)
    renorm = (gvec / np.sqrt(gval)) @ gvec.T @ large.T @ s
    h = renorm.T @ np.diag(e_pos) @ renorm
    k_modes = large.T @ t @ small + small.T @ t @ large - small.T @ t @ small
    h_kin = renorm.T @ k_modes @ renorm
    # the same matrix PySCF's own X2C gives
    assert abs(h - scf.RHF(mol).sfx2c1e().get_hcore()).max() < 1e-6
    _, vectors = sla.eigh(h, s)
    psi = vectors[:, 0]
    energy = psi @ h @ psi
    kinetic = psi @ h_kin @ psi
    return energy, kinetic, energy - kinetic, psi @ t @ psi


def main():
    z = 30
    energy, kinetic, potential, plain = split(z, "Zn", [2.0 * 2.5**k for k in range(25)])
    g = np.sqrt(1.0 - (z / C) ** 2)
    print("PySCF %s, c = %.11f" % (__import__("pyscf").__version__, C))
    print("              this basis        Dirac closed form")
    print("E        %16.10f  %16.10f" % (energy, C * C * (g - 1.0)))
    print("<T>      %16.10f  %16.10f" % (kinetic, C * C * (g - 1.0) + z * z / g))
    print("<V>      %16.10f  %16.10f" % (potential, -z * z / g))
    print("<T> with the non-relativistic operator %16.10f" % plain)


if __name__ == "__main__":
    main()
