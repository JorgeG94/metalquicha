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

The free atoms are the ground-term MCSCF in Cartesian d and f functions
(`mcscf_free_atom` in the reference), which reproduce the paper's Table 2, unless `--free-atoms=` names
another: `uhf`, or `mcscf` for the spherical one.

**The paper's division of the first two rows is not the one its text gives.**
Section 5.2.3 puts the density matrices of the no-sharing wave function on the
free atom's orbitals "symmetry adapted to the hybridization of the QUAOs",
which is what the reference and metalquicha do. Inferred from the numbers and not
from the text: Table 5 is what comes out with the free carbon's 2s and 2p left as they are, the 2s standing for one of the
three C-H hybrids: `unhybridised` below, printed after the table. The sum of
the two rows does not depend on it.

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

#: Table 5, carbon, millihartree: E, T, V, V(n-e) and V(e-e) of the first two
#: steps.
PAPER_PROMOTION = (310.9, -179.2, 490.1, 546.7, -56.6)
PAPER_ORBITAL = (153.4, 713.6, -560.2, -1010.9, 450.7)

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


def unhybridised(r):
    """Carbon's promotion with the free atom's own 2s and 2p, not hybrids of them.

    The density matrices of Psi0 over the oriented quasi-atomic orbitals, one
    along each bond, put on the free atom's 2s and three 2p: the 2s in the
    place of a C-H hybrid. How the three 2p are turned among themselves does
    not show. The 2s in the place of the C-C hybrid instead, or a C-H hybrid
    pointed along the bond and not orthogonalised to the others, moves the
    entries by half a millihartree.
    """
    atom = r["free_atoms"]["C"]
    mine = np.where(r["atom_v"] == 0)[0]
    # The four hybrids: what this carbon's density shares with each of its
    # neighbours, the three hydrogens it shares most with and the other
    # carbon, orthogonalised symmetrically. The C-H ones first.
    def shared_with(a):
        block = r["g1"][np.ix_(mine, np.where(r["atom_v"] == a)[0])]
        u, sigma, _ = np.linalg.svd(block)
        return sigma[0], u[:, 0]

    hydrogens = sorted((shared_with(a) for a, s in enumerate(r["symbols"]) if s == "H"),
                       key=lambda found: -found[0])[:3]
    carbon = [shared_with(a) for a, s in enumerate(r["symbols"]) if s == "C" and a > 0]
    along = np.column_stack([v for _, v in hydrogens + carbon])
    hybrids = ref.polar(along)
    valence = atom["orbitals"][:, atom["n_core"]:]
    # 2s and 2p apart: the one valence kinetic energy that is not threefold.
    kinetic, vectors = np.linalg.eigh(valence.T @ atom["mol"].intor("int1e_kin") @ valence)
    single = int(np.argmax(np.abs(kinetic - np.median(kinetic))))
    order = [single] + [k for k in range(4) if k != single]
    orbitals = np.hstack([atom["orbitals"][:, :atom["n_core"]],
                          valence @ vectors[:, order] @ hybrids.T])
    kin, nuc, eri = ref.orbital_integrals(atom["mol"], orbitals)
    return ref.intra_atomic(kin, nuc[0], eri, atom["n_core"], 6.0,
                            r["g1_0"][np.ix_(mine, mine)],
                            r["g2_0"][np.ix_(mine, mine, mine, mine)]) - atom["parts"]


def split_table(r):
    """Carbon's first two steps, as the text defines them and as Table 5 has them."""
    def line(label, parts):
        t, n, e = 1000.0 * parts.sum(axis=1)
        print(f"  {label:44s}" + "".join(f"{x:9.1f}" for x in (t + n + e, t, n + e, n, e)))

    promotion, both = r["conf"][0], r["conf"][0] + r["orb"][0]
    other = unhybridised(r)
    print()
    print("  one carbon, millihartree" + " " * 26 + "E        T        V   V(n-e)   V(e-e)")
    line("promotion, on the atom's hybrids (the text)", promotion)
    line("promotion, on its 2s and 2p", other)
    print(f"  {'promotion, Table 5':44s}" + "".join(f"{x:9.1f}" for x in PAPER_PROMOTION))
    line("orbital modification, from the hybrids", r["orb"][0])
    line("orbital modification, from 2s and 2p", both - other)
    print(f"  {'orbital modification, Table 5':44s}" + "".join(f"{x:9.1f}" for x in PAPER_ORBITAL))


def main():
    kinds = [a.split("=")[1] for a in sys.argv[1:] if a.startswith("--free-atoms=")]
    kind = kinds[0] if kinds else "mcscf_cartesian"
    ref.ground_state = one_root
    ref.CASSCF_MACRO_CYCLES = 6
    started = time.time()
    r = ref.formation(ref.ETHANE, BASIS, unit="Angstrom", casscf=True,
                      free_atoms=kind)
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
    if kind != "uhf":
        split_table(r)


if __name__ == "__main__":
    main()
