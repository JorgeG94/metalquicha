#!/usr/bin/env python3
"""The lowest unrestricted Hartree-Fock solution of a free atom, with PySCF.

    python3 free_atom_reference.py def2-svp 21 22 23 24 25 26 27 28 29 30
    python3 free_atom_reference.py cc-pvdz 4 27

The reference for `lowest_unrestricted_atom` in `mqc_czt_free_atom`, which is
the free atom `properties.bonding_analysis.adaptation_split` measures every
atom against. Its energy goes into the energy of formation as it comes, so it
has to be the lowest solution and not whichever one a guess led to.

An atom has several self-consistent solutions. Two d electrons of one spin in
real orbitals have one for every pair of orbitals, and only some pairs are the
ground term: cobalt in def2-SVP converges from every ordinary guess on a
solution 84 millihartree above its lowest, and that solution is stable --
PySCF's stability analysis does not leave it. So the search here does what the
Fortran does, with PySCF's SCF and nothing shared but the idea:

1. several starting guesses;
2. for a closed shell, the highest occupied orbital mixed with a virtual one
   with opposite signs for the two spins, where a spin-broken solution starts;
3. the best so far with one or two of a spin's occupied valence orbitals
   exchanged for virtual ones of the valence shell, or one mixed half and half
   with one, repeated from each lower solution until none goes lower.

Each solution the search settles on is also followed through PySCF's stability
analysis, which the Fortran has none of for an unrestricted determinant.

The basis is this repository's JSON, through `bse_to_pyscf`, and the
multiplicity is the ground term's, which is Hund's rule on the Madelung
filling except for chromium, niobium, molybdenum and palladium.
"""

import itertools
import json
import sys
from pathlib import Path

import numpy as np
from pyscf import gto, scf
from pyscf.data import elements

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gen_cpu_validation import BASIS_DIR, bse_to_pyscf  # noqa: E402

#: Multiplicity of each atom's ground term, hydrogen to xenon.
GROUND_MULTIPLICITY = {
    1: 2, 2: 1, 3: 2, 4: 1, 5: 2, 6: 3, 7: 4, 8: 3, 9: 2, 10: 1,
    11: 2, 12: 1, 13: 2, 14: 3, 15: 4, 16: 3, 17: 2, 18: 1,
    19: 2, 20: 1, 21: 2, 22: 3, 23: 4, 24: 7, 25: 6, 26: 5, 27: 4, 28: 3,
    29: 2, 30: 1, 31: 2, 32: 3, 33: 4, 34: 3, 35: 2, 36: 1,
    37: 2, 38: 1, 39: 2, 40: 3, 41: 6, 42: 7, 43: 6, 44: 5, 45: 4, 46: 1,
    47: 2, 48: 1, 49: 2, 50: 3, 51: 4, 52: 3, 53: 2, 54: 1,
}

#: Starting guesses, each a different route to a first density.
GUESSES = ("minao", "1e", "huckel", "atom")

#: Hartree. Two solutions closer than this are one.
SAME_STATE = 1.0e-9

#: Virtual orbitals a closed shell's highest occupied one is mixed with.
MIXING_PARTNERS = 3


def valence_shells(z):
    """Core orbital count and valence shells' angular momenta, transcribed minimal basis."""
    with open(BASIS_DIR / "aambs" / "aambs.json") as handle:
        entry = json.load(handle)["elements"][str(z)]
    n_core, seen, valence_l = entry["n_core_orbitals"], 0, []
    for shell in entry["electron_shells"]:
        (l,) = shell["angular_momentum"]
        if seen >= n_core:
            valence_l.append(l)
        seen += 2 * l + 1
    return n_core, valence_l


def atom_mole(symbol, basis, cartesian=False):
    z = gto.charge(symbol)
    mol = gto.Mole()
    mol.atom = [(symbol, (0.0, 0.0, 0.0))]
    mol.unit = "Bohr"
    mol.basis = {symbol: bse_to_pyscf(basis, symbol)}
    mol.cart = cartesian
    mol.spin = GROUND_MULTIPLICITY[z] - 1
    mol.verbose = 0
    mol.build()
    return mol


def follow_stability(mf):
    """Follow PySCF's internal stability analysis until it has nowhere to go.

    In a small basis the rotations left may be none, or all have a gradient
    that vanishes by symmetry; the solver then has no starting vector and
    raises, which is taken as nothing to follow.
    """
    for _ in range(8):
        try:
            internal, _ = mf.stability()
        except Exception:  # noqa: BLE001 - PySCF raises several unrelated types here
            return
        if np.allclose(internal[0], mf.mo_coeff[0]) and np.allclose(internal[1], mf.mo_coeff[1]):
            return
        mf.kernel(mf.make_rdm1(internal, mf.mo_occ))


def converge(mol, density=None, guess="minao"):
    """One UHF from a guess or a pair of spin densities; None if it does not converge.

    DIIS first. Iron, cobalt and nickel do not settle under it from every
    start: one that stalls is taken up again with a level shift, which damps
    the swapping of near-degenerate d orbitals, and then finished without it.
    """
    def solver(shift=0.0, cycles=150):
        mf = scf.UHF(mol)
        # The energy to 1e-11. The orbital gradient no tighter than 1e-5:
        # manganese, iron and nickel stall between 1e-8 and 1e-6 with the
        # energy long settled, and an SCF that is not called converged is
        # thrown away. The energy's error goes as the gradient squared.
        mf.conv_tol = 1e-11
        mf.conv_tol_grad = 1e-5
        mf.max_cycle = cycles
        mf.level_shift = shift
        return mf

    try:
        mf = solver()
        if density is None:
            mf.init_guess = guess
            mf.kernel()
        else:
            mf.kernel(density)
        if not mf.converged:
            shifted = solver(shift=0.5, cycles=300)
            shifted.kernel(mf.make_rdm1())
            mf = solver()
            mf.kernel(shifted.make_rdm1())
    except Exception:  # noqa: BLE001 - a guess that cannot be built is one start fewer
        return None
    return mf if mf.converged else None


def valence_partners(mol, coeff, n_occupied, n_core, valence_l):
    """The virtual orbitals of one spin that belong to its valence shell.

    By what they are, not by where they come: for each valence angular
    momentum, the lowest virtual orbitals of that character, as many as the
    shell has places left. In cc-pVDZ vanadium's lowest virtual orbitals are
    its 4p, below the two empty 3d.
    """
    overlap = mol.intor("int1e_ovlp")
    ao_l = np.array([mol.bas_angular(ib) for ib in range(mol.nbas)
                     for _ in range(mol.bas_nctr(ib) * (2 * mol.bas_angular(ib) + 1))])
    weight = coeff * (overlap @ coeff)
    orbital_l = np.array([np.argmax([weight[ao_l == l, p].sum() for l in range(ao_l.max() + 1)])
                          for p in range(coeff.shape[1])])
    chosen = []
    for l in sorted(set(valence_l)):
        places = valence_l.count(l) * (2 * l + 1) - int(np.sum(orbital_l[n_core:n_occupied] == l))
        virtual = [p for p in range(n_occupied, coeff.shape[1]) if orbital_l[p] == l]
        chosen += virtual[:max(places, 0)]
    return sorted(chosen)


def rearranged_starts(mf, n_core, valence_l, with_mixing):
    """Spin densities to restart from: the occupied orbitals rearranged.

    Exchanges of one or two occupied valence orbitals for virtual ones of the
    valence shell, and each occupied valence orbital mixed half and half with
    one of them -- an exchange is a rotation by a right angle, and a solution
    that breaks the atom's symmetry by less lies between.
    """
    mol = mf.mol
    density = [mf.mo_coeff[s][:, :mol.nelec[s]] @ mf.mo_coeff[s][:, :mol.nelec[s]].T
               for s in (0, 1)]
    starts = []

    def with_spin(spin, new):
        return np.array([new, density[1]] if spin == 0 else [density[0], new])

    for spin in (0, 1):
        coeff, n = mf.mo_coeff[spin], mol.nelec[spin]
        partners = valence_partners(mol, coeff, n, n_core, valence_l)
        for k in (1, 2):
            for removed in itertools.combinations(range(n_core, n), k):
                for added in itertools.combinations(partners, k):
                    occupied = [i for i in range(n) if i not in removed] + list(added)
                    starts.append(with_spin(spin, coeff[:, occupied] @ coeff[:, occupied].T))
        for kept in range(n_core, n):
            for added in partners:
                blended = coeff[:, :n].copy()
                blended[:, kept] = np.sqrt(0.5) * (coeff[:, kept] + coeff[:, added])
                starts.append(with_spin(spin, blended @ blended.T))
    if with_mixing and mol.nelec[0] == mol.nelec[1] and mol.nelec[0] > 0:
        n = mol.nelec[0]
        for partner in range(n, min(n + MIXING_PARTNERS, mf.mo_coeff[0].shape[1])):
            pair = []
            for spin, sign in ((0, 1.0), (1, -1.0)):
                coeff = mf.mo_coeff[spin][:, :n].copy()
                coeff[:, n - 1] = np.sqrt(0.5) * (mf.mo_coeff[spin][:, n - 1]
                                                  + sign * mf.mo_coeff[spin][:, partner])
                pair.append(coeff @ coeff.T)
            starts.append(np.array(pair))
    return starts


def lowest_uhf(symbol, basis, cartesian=False):
    """The lowest UHF solution found for one atom, as a converged PySCF object.

    Its `searched` attribute is the number of SCFs it took.
    """
    mol = atom_mole(symbol, basis, cartesian)
    n_core, valence_l = valence_shells(gto.charge(symbol))
    best, count = None, 0
    for guess in GUESSES:
        mf = converge(mol, guess=guess)
        count += 1
        if mf is not None and (best is None or mf.e_tot < best.e_tot - SAME_STATE):
            best = mf
    if best is None:
        raise SystemExit(f"the free {symbol} atom did not converge from any guess")
    follow_stability(best)
    for round_number in range(8):
        lower = None
        for density in rearranged_starts(best, n_core, valence_l, round_number == 0):
            mf = converge(mol, density=density)
            count += 1
            floor = lower.e_tot if lower is not None else best.e_tot
            if mf is not None and mf.e_tot < floor - SAME_STATE:
                lower = mf
        if lower is None:
            break
        # The stability analysis is followed on each solution the search
        # settles on, not on every candidate: it costs as much as the SCF.
        follow_stability(lower)
        best = lower
    best.searched = count
    return best


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    basis = sys.argv[1]
    for z in (int(arg) for arg in sys.argv[2:]):
        symbol = elements.ELEMENTS[z]
        try:
            mf = lowest_uhf(symbol, basis)
        except SystemExit as failure:
            print(f"{z:3d} {symbol:2s} {basis:10s} {failure}", flush=True)
            continue
        print(f"{z:3d} {symbol:2s} {basis:10s} multiplicity {GROUND_MULTIPLICITY[z]} "
              f"E = {mf.e_tot:.10f}  <S^2> = {mf.spin_square()[0]:.4f}  "
              f"({mf.searched} SCFs)", flush=True)


if __name__ == "__main__":
    main()
