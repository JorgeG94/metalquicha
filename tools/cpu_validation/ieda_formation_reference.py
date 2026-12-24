#!/usr/bin/env python3
"""The resolution of the energy of formation, written out independently.

Del Angel Cruz, Gordon and Ruedenberg, J. Am. Chem. Soc. 147, 42262 (2025),
Sections 3.2 and 5: the molecule-adapted atomic orbitals (MAAO, the paper's
QUAO*), the three intra-atomic steps from a free atom to a quasi-atom

    E_A(Psi0) - E_A^f = E_A(conf-adapt) + E_A(orb-adapt) + E_A(excl)

and the seven-row table of the paper's Table 1 with its E, T and V columns.
This is the reference `test/test_mqc_ieda_formation.f90` is pinned to: it
shares no code with `mqc_czt_ieda_formation`, only the paper.

What is rebuilt here, in numpy over PySCF integrals:

* the valence-virtual orbitals and the quasi-atomic orbitals (West, Schmidt,
  Gordon, Ruedenberg, J. Chem. Phys. 139, 234107 (2013); the interatomic
  refinement of J. Phys. Chem. A 119, 10360 (2015)). **Not oriented**: every
  number below is a sum over one atom's orbitals or over a pair of atoms', and
  those are invariant under a rotation inside an atom, so the orientation
  cannot change any of them. That the Fortran side orients and this does not
  is part of what the comparison tests.
* the full valence CI over those orbitals, its projection on the determinants
  that leave every atom neutral (Psi0), and both sets of density matrices;
* the resolution of each energy into intra-atomic, Coulombic and interference
  parts, eqs 4.15 to 4.31, by masks over the atom labels rather than by the
  loops the Fortran uses;
* the free atoms: unrestricted Hartree-Fock at the ground term's multiplicity in the
  atom's own functions, and the minimal set of orbitals read off its
  spherically averaged density.

**The basis comes out of this repository's own `basis_sets/`**, and so does
the accurate atomic minimal basis. Coordinates are in Bohr, as the Fortran
tests give them.

    python3 tools/cpu_validation/ieda_formation_reference.py           # all cases
    python3 tools/cpu_validation/ieda_formation_reference.py water_sto3g
    python3 tools/cpu_validation/ieda_formation_reference.py --casscf water_631g
    python3 tools/cpu_validation/ieda_formation_reference.py --lone-pair-holes=1 water_631g

`--lone-pair-holes` is the occupation-restricted wave function of
`mcscf.ormas.lone_pair_holes` with `restrict_localization`: the localized
one-centre lone pairs apart from the bonds, and quasi-atomic orbitals that mix
no lone-pair orbital with a bonding one.
"""

import json
import sys
from pathlib import Path

import numpy as np
from pyscf import ao2mo, fci, gto, lo, mcscf, scf
from scipy.sparse.linalg import LinearOperator, cg, eigsh, minres
from pyscf.fci import cistring

sys.path.insert(0, str(Path(__file__).resolve().parent))
from free_atom_reference import lowest_uhf  # noqa: E402
from gen_cpu_validation import (  # noqa: E402
    BASIS_DIR,
    CARTESIAN,
    bse_to_pyscf,
    molecule_form,
)

#: The three parts every energy is carried in, and the three shells of Table 6.
KINETIC, NUCLEAR, REPULSION = 0, 1, 2
VALENCE, CORE_VALENCE, CORE = 0, 1, 2



def tetrahedral(r):
    """Four points at distance `r` from the origin, tetrahedrally."""
    s = r / np.sqrt(3.0)
    return [(s, s, s), (s, -s, -s), (-s, s, -s), (-s, -s, s)]


def diatomic(first, second, distance):
    """Two atoms on the z axis."""
    return [(first, (0.0, 0.0, 0.0)), (second, (0.0, 0.0, distance))]


#: Staggered ethane at the geometry of the paper's Table 3 (rCC 1.549, rCH
#: 1.105 Angstrom, HCH 107.68 degrees), as `validation/inputs/sample_inputs/
#: ethane.xyz` has it. Angstrom, unlike the other cases.
ETHANE = [
    ("C", (0.00000000, 0.00000000, 0.00000000)),
    ("C", (0.00000000, 0.00000000, 1.54900000)),
    ("H", (0.00000000, 1.03016209, -0.39973874)),
    ("H", (-0.89214654, -0.51508105, -0.39973874)),
    ("H", (0.89214654, -0.51508105, -0.39973874)),
    ("H", (0.89214654, 0.51508105, 1.94873874)),
    ("H", (-0.89214654, 0.51508105, 1.94873874)),
    ("H", (0.00000000, -1.03016209, 1.94873874)),
]


#: name: (atoms, basis), with a third entry naming the unit where it is not
#: Bohr. The Bohr geometries are the ones the Fortran test builds, to the
#: digit.
CASES = {
    "h2_sto3g": ([("H", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 1.4))], "sto-3g"),
    "h2_631g": ([("H", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 1.4))], "6-31g"),
    "h2_far_sto3g": ([("H", (0.0, 0.0, 0.0)), ("H", (0.0, 0.0, 40.0))], "sto-3g"),
    "water_sto3g": ([("O", (0.0, 0.0, 0.0)),
                     ("H", (0.0, 1.43, 1.11)),
                     ("H", (0.0, -1.43, 1.11))], "sto-3g"),
    "water_631g": ([("O", (0.0, 0.0, 0.0)),
                    ("H", (0.0, 1.43, 1.11)),
                    ("H", (0.0, -1.43, 1.11))], "6-31g"),
    # Its lone pairs turn about the N-F bond almost freely: sweeps of pairwise
    # rotations have not settled them after thousands. Angstrom.
    "nh2f_631g": ([("N", (0.0, 0.0, 0.0)), ("F", (0.0, 0.0, 1.43)),
                   ("H", (0.80, -0.45, -0.35)),
                   ("H", (-0.80, -0.45, -0.35))], "6-31g", "Angstrom"),
    "methane_sto3g": ([("C", (0.0, 0.0, 0.0))]
                      + [("H", p) for p in tetrahedral(2.05)], "sto-3g"),
    # The fluorine 2s lies below the potassium 3p: a core counted from the
    # bottom of the orbital energies takes the wrong orbital.
    "kf_def2svp": ([("K", (0.0, 0.0, 0.0)), ("F", (0.0, 0.0, 4.1))], "def2-svp"),
    # Molecules whose lowest singlet is not where a CI started from the lowest
    # determinant ends. Angstrom.
    "c2_def2svp": (diatomic("C", "C", 1.243), "def2-svp", "Angstrom"),
    "c2_long_def2svp": (diatomic("C", "C", 1.5), "def2-svp", "Angstrom"),
    "bn_def2svp": (diatomic("B", "N", 1.28), "def2-svp", "Angstrom"),
    "o2_def2svp": (diatomic("O", "O", 1.2075), "def2-svp", "Angstrom"),
    "sch_def2svp": (diatomic("Sc", "H", 1.78), "def2-svp", "Angstrom"),
    "nio_def2svp": (diatomic("Ni", "O", 1.63), "def2-svp", "Angstrom"),
    "zno_def2svp": (diatomic("Zn", "O", 1.72), "def2-svp", "Angstrom"),
    "cro_def2svp": (diatomic("Cr", "O", 1.62), "def2-svp", "Angstrom"),
    "feo_def2svp": (diatomic("Fe", "O", 1.62), "def2-svp", "Angstrom"),
    "nih2_def2svp": ([("Ni", (0.0, 0.0, 0.0)), ("H", (0.0, 1.1, 0.9)),
                      ("H", (0.0, -1.1, 0.9))], "def2-svp", "Angstrom"),
    # A full valence CAS(14,14), 11,778,624 determinants: minutes to tens of
    # minutes each, and not run unless named.
    "ethane_sto3g": (ETHANE, "sto-3g", "Angstrom"),
    "ethane_631g": (ETHANE, "6-31g", "Angstrom"),
}


# ---------------------------------------------------------------------------
# molecules and bases
# ---------------------------------------------------------------------------

def aambs_tables():
    with open(BASIS_DIR / "aambs" / "aambs.json") as fh:
        return json.load(fh)["elements"]


def aambs_shells(symbol, tables):
    """PySCF shells of one element's minimal basis, and its core/valence counts."""
    entry = tables[str(gto.charge(symbol))]
    shells, angular = [], []
    for sh in entry["electron_shells"]:
        (l,) = sh["angular_momentum"]
        (col,) = sh["coefficients"]
        shells.append([l] + [[float(e), float(c)] for e, c in zip(sh["exponents"], col)])
        angular.append(l)
    return shells, angular, entry["n_core_orbitals"], entry["n_valence_orbitals"]


def build(atoms, basis, spin=0, unit="Bohr"):
    mol = gto.Mole()
    mol.atom = [(s, tuple(xyz)) for s, xyz in atoms]
    mol.unit = unit
    symbols = {s for s, _ in atoms}
    mol.basis = {s: bse_to_pyscf(basis, s) for s in symbols}
    mol.cart = molecule_form(basis, symbols) == CARTESIAN
    mol.spin = spin
    mol.verbose = 0
    mol.build()
    return mol


def build_minimal(atoms, tables, unit="Bohr"):
    """The accurate atomic minimal basis on the molecule's nuclei."""
    mol = gto.Mole()
    mol.atom = [(s, tuple(xyz)) for s, xyz in atoms]
    mol.unit = unit
    mol.basis = {s: aambs_shells(s, tables)[0] for s in {s for s, _ in atoms}}
    mol.cart = False
    mol.verbose = 0
    mol.build()
    return mol


def minimal_file_order(mbs, atoms, tables):
    """The minimal basis functions of `mbs`, listed in the set file's order.

    PySCF lays an atom's shells out by angular momentum, all s before any p.
    The set file lists the chemical core first -- potassium's 3p before its
    4s -- and the core and valence ranges below count on that. For hydrogen
    to neon the two orders are the same one; from sodium on they are not.
    Shells are matched by what they are, not by position: the same angular
    momentum and exponents, and contraction coefficients in the same
    proportion -- the shells of one angular momentum share their primitives,
    and PySCF hands the coefficients back scaled by the shell's norm.
    """
    def same_shell(ib, l, exponents, coefficients):
        if mbs.bas_angular(ib) != l or len(mbs.bas_exp(ib)) != len(exponents):
            return False
        # PySCF sorts a shell's primitives by exponent; the file need not.
        theirs, here = np.argsort(mbs.bas_exp(ib)), np.argsort(exponents)
        if not np.allclose(mbs.bas_exp(ib)[theirs], exponents[here], rtol=1e-12, atol=0.0):
            return False
        stored = mbs.bas_ctr_coeff(ib)[theirs, 0]
        ours = coefficients[here]
        scale = (stored @ ours) / (ours @ ours)
        return np.allclose(stored, scale * ours, rtol=1e-8, atol=1e-10 * abs(stored).max())

    order = []
    for ia, (symbol, _) in enumerate(atoms):
        shells, _, _, _ = aambs_shells(symbol, tables)
        mine = [ib for ib in range(mbs.nbas) if mbs.bas_atom(ib) == ia]
        for shell in shells:
            l = shell[0]
            exponents = np.array([p[0] for p in shell[1:]])
            coefficients = np.array([p[1] for p in shell[1:]])
            match = [ib for ib in mine if same_shell(ib, l, exponents, coefficients)]
            if len(match) != 1:
                raise SystemExit(f"a minimal shell of {symbol} was not found once in "
                                 "the basis PySCF built from it")
            mine.remove(match[0])
            start = mbs.ao_loc[match[0]]
            order += list(range(start, start + 2 * l + 1))
    if sorted(order) != list(range(mbs.nao)):
        raise SystemExit("the minimal basis was not put in the set file's order")
    return np.array(order)


def inv_sqrt(m):
    w, v = np.linalg.eigh(m)
    return (v / np.sqrt(w)) @ v.T


# ---------------------------------------------------------------------------
# quasi-atomic orbitals
# ---------------------------------------------------------------------------

def atom_claims(space, mixed, ranges):
    """Each atom's best-matching orbitals of `space`: the paper's QUAO' set.

    The left singular vectors of < space | atom's minimal basis >, one set per
    atom, orthonormal within an atom and not between atoms.
    """
    proj = space.T @ mixed
    claims, atom_of = [], []
    for a, (off, cnt) in enumerate(ranges):
        if cnt == 0:
            continue
        u, _, _ = np.linalg.svd(proj[:, off:off + cnt], full_matrices=False)
        claims.append(u[:, :cnt])
        atom_of += [a] * cnt
    return np.hstack(claims), np.array(atom_of), proj


def refine(coeff, proj, atom_of, ranges, sweeps=5000, tol=1e-12):
    """Rotate between atoms until each orbital sits as much as it can on its own.

    Maximises sum_a |P_A(a) a|^2 over rotations of pairs on different atoms,
    the appendix of J. Phys. Chem. A 119, 10360 (2015).
    """
    coeff = coeff.copy()
    n = coeff.shape[1]

    def gram(o, i, j, a):
        off, cnt = ranges[a]
        u, v = o[i, off:off + cnt], o[j, off:off + cnt]
        return np.array([u @ u, v @ v, u @ v])

    for _ in range(sweeps):
        moved = False
        o = coeff.T @ proj
        for i in range(n):
            for j in range(i + 1, n):
                if atom_of[i] == atom_of[j]:
                    continue
                m = gram(o, i, j, atom_of[i]) - gram(o, i, j, atom_of[j])
                half = 0.5 * (m[0] - m[1])
                if np.hypot(half, m[2]) < 1e-10:
                    continue
                theta = 0.5 * np.arctan2(m[2], half)
                if abs(theta) < tol:
                    continue
                c, s = np.cos(theta), np.sin(theta)
                ci, cj = coeff[:, i].copy(), coeff[:, j].copy()
                coeff[:, i], coeff[:, j] = c * ci + s * cj, -s * ci + c * cj
                oi, oj = o[i].copy(), o[j].copy()
                o[i], o[j] = c * oi + s * oj, -s * oi + c * oj
                moved = True
        if not moved:
            return coeff
    raise SystemExit("the interatomic refinement did not settle")


def quasi_atomic(space, mixed, ranges):
    """Quasi-atomic orbitals spanning `space`, and their per-atom precursors."""
    claims, atom_of, proj = atom_claims(space, mixed, ranges)
    orthogonal = claims @ inv_sqrt(claims.T @ claims)
    orthogonal = refine(orthogonal, proj, atom_of, ranges)
    return space @ orthogonal, atom_of, orthogonal


def quasi_atomic_apart(space, mixed, ranges, sizes):
    """Quasi-atomic orbitals that mix no two blocks of `space`.

    Every atom offers each block the orbitals of it that look most like its
    own, and a block keeps the strongest offers until it is full. Returns also
    each atom's precursors, the offers kept, for `adapted_atomic`.
    """
    n = space.shape[1]
    rotation, claims = np.zeros((n, n)), np.zeros((n, n))
    atom_of, at = [], 0
    for size in sizes:
        proj = space[:, at:at + size].T @ mixed
        offers = []
        for a, (off, cnt) in enumerate(ranges):
            if cnt == 0:
                continue
            u, s, _ = np.linalg.svd(proj[:, off:off + cnt], full_matrices=False)
            offers += [(-s[i], a, u[:, i]) for i in range(len(s)) if s[i] > 1e-5]
        offers.sort(key=lambda o: o[0])
        kept = sorted(offers[:size], key=lambda o: o[1])
        mine = np.array([o[1] for o in kept])
        block = np.column_stack([o[2] for o in kept])
        claims[at:at + size, at:at + size] = block
        rotation[at:at + size, at:at + size] = refine(
            block @ inv_sqrt(block.T @ block), proj, mine, ranges)
        atom_of += list(mine)
        at += size
    return space @ rotation, np.array(atom_of), rotation, claims


def lone_pairs_first(mol, space, n_occ, mixed, ranges):
    """The occupied orbitals of `space` localized, one-centre ones in front.

    Returns the reordered space and the number of lone pairs: the localized
    orbitals with nine tenths of themselves on the quasi-atomic orbitals of
    one atom.
    """
    localizer = lo.Boys(mol, space[:, :n_occ])
    localizer.conv_tol = 1e-13
    localizer.conv_tol_grad = 1e-9
    # From canonical orbitals the gradient vanishes by symmetry at saddles --
    # water's keeps one lone pair of the two -- so follow the Hessian out of
    # them until there is nothing to follow.
    localized = localizer.kernel()
    for _ in range(20):
        localized, stable = localizer.stability(return_status=True)
        if stable:
            break
        localized = localizer.kernel(localized)
    else:
        raise SystemExit("the lone pairs did not localize to a maximum")
    space = np.hstack([localized, space[:, n_occ:]])
    _, atom_of, rotation = quasi_atomic(space, mixed, ranges)
    share = np.array([[np.sum(rotation[i, atom_of == a] ** 2) for a in range(len(ranges))]
                      for i in range(n_occ)]).max(axis=1)
    pairs = [i for i in range(n_occ) if share[i] >= 0.9]
    rest = [i for i in range(space.shape[1]) if i not in pairs]
    return space[:, pairs + rest], len(pairs)


def with_closed_pairs(n_pairs, g1, g2):
    """Density matrices with `n_pairs` doubly occupied orbitals put in front."""
    n = n_pairs + g1.shape[0]
    d1 = np.zeros((n, n))
    d1[range(n_pairs), range(n_pairs)] = 2.0
    d1[n_pairs:, n_pairs:] = g1
    d2 = np.einsum("pq,rs->pqrs", d1, d1) - 0.5 * np.einsum("ps,rq->pqrs", d1, d1)
    d2[n_pairs:, n_pairs:, n_pairs:, n_pairs:] = g2
    return d1, d2


def restricted_state(h1, eri, norb, nelec, ecore, allowed):
    """The lowest state over the determinants `allowed` marks, as a rectangle."""
    h2 = fci.direct_spin1.absorb_h1e(h1, eri, norb, nelec, 0.5)
    where = np.nonzero(allowed)
    size = len(where[0])

    def apply(x):
        full = np.zeros(allowed.shape)
        full[where] = np.ravel(x)
        return fci.direct_spin1.contract_2e(h2, full, norb, nelec)[where]

    start = np.zeros(size)
    diagonal = fci.direct_spin1.make_hdiag(h1, eri, norb, nelec).reshape(allowed.shape)
    start[np.argmin(diagonal[where])] = 1.0
    w, v = eigsh(LinearOperator((size, size), matvec=apply), k=1, which="SA",
                 v0=start + 1e-3, tol=1e-14, ncv=min(size - 1, 40), maxiter=5000)
    ci = np.zeros(allowed.shape)
    ci[where] = v[:, 0]
    spin = fci.spin_op.spin_square(ci, norb, nelec)[0]
    if abs(spin) > 1e-6:
        raise SystemExit(f"the restricted state is not a singlet, <S^2> = {spin:.3f}")
    return w[0] + ecore, ci


def adapted_atomic(space, mixed, ranges, quao, atom_of, overlap, claims=None):
    """The MAAO set: each atom's QUAOs put back into that atom's own span.

    The span is that of the atom's QUAO' set, which is the projection of its
    free-atom minimal orbitals on `space`; written here as that projection
    rather than through the singular vectors. Within the atom the projected
    orbitals are orthogonalised symmetrically; between atoms nothing is done.
    Where the space was cut in blocks the span is that of `claims`, the
    atom's precursors block by block.
    """
    proj = space.T @ mixed
    out = np.zeros_like(quao)
    for a, (off, cnt) in enumerate(ranges):
        if cnt == 0:
            continue
        mine = np.where(atom_of == a)[0]
        span = space @ (proj[:, off:off + cnt] if claims is None else claims[:, mine])
        metric = np.linalg.inv(span.T @ overlap @ span)
        inside = span @ (metric @ (span.T @ overlap @ quao[:, mine]))
        out[:, mine] = inside @ inv_sqrt(inside.T @ overlap @ inside)
    return out


# ---------------------------------------------------------------------------
# integrals over a set of orbitals, and the energy resolved over it
# ---------------------------------------------------------------------------

def orbital_integrals(mol, orbitals):
    """Kinetic, per-nucleus attraction and two-electron integrals over orbitals."""
    n = orbitals.shape[1]
    kin = orbitals.T @ mol.intor("int1e_kin") @ orbitals
    nuc = np.zeros((mol.natm, n, n))
    for a in range(mol.natm):
        with mol.with_rinv_at_nucleus(a):
            nuc[a] = -mol.atom_charge(a) * (orbitals.T @ mol.intor("int1e_rinv") @ orbitals)
    eri = ao2mo.restore(1, ao2mo.kernel(mol, orbitals, compact=False), n)
    return kin, nuc, eri


def intra_atomic(kin, own, eri, n_core, charge, g1, g2):
    """Eqs 4.15 to 4.21 for one atom: (T, V_ne, V_ee) x (valence, core-valence, core).

    `kin`, `own` (attraction to the atom's own nucleus) and `eri` are over the
    atom's orbitals, core first; `g1` and `g2` are the valence density matrices
    restricted to this atom.
    """
    c = slice(0, n_core)
    v = slice(n_core, kin.shape[0])
    z_core = 2.0 * n_core
    parts = np.zeros((3, 3))
    parts[KINETIC, CORE] = 2.0 * np.trace(kin[c, c])
    parts[KINETIC, VALENCE] = np.sum(g1 * kin[v, v])
    parts[NUCLEAR, CORE] = 2.0 * np.trace(own[c, c])
    attraction = np.sum(g1 * own[v, v])
    parts[NUCLEAR, CORE_VALENCE] = attraction * z_core / charge
    parts[NUCLEAR, VALENCE] = attraction * (charge - z_core) / charge
    parts[REPULSION, CORE] = (2.0 * np.einsum("iijj->", eri[c, c, c, c])
                              - np.einsum("ijji->", eri[c, c, c, c]))
    parts[REPULSION, CORE_VALENCE] = (2.0 * np.einsum("pq,pqii->", g1, eri[v, v, c, c])
                                      - np.einsum("pq,piiq->", g1, eri[v, c, c, v]))
    parts[REPULSION, VALENCE] = 0.5 * np.einsum("pqrs,pqrs->", g2, eri[v, v, v, v])
    return parts


def resolve(mol, kin, nuc, eri, atom_of, n_core, core_counts, g1, g2):
    """One wave function's energy as intra-atomic + Coulombic + interference.

    Returns the intra-atomic parts per atom, and the molecule's totals of
    `coulomb` (V_ne, V_ee, V_nn), of the two-centre exchange-type valence
    terms `exchange` -- [AB|BA], which the paper files under interference for
    Psi and under Coulomb for Psi0 -- and of what is left, `interference`
    (T, V_ne, V_ee).
    """
    natm = mol.natm
    n = kin.shape[0]
    nv = n - n_core
    core = np.arange(n) < n_core
    on = np.array([[atom_of[p] == a for p in range(n)] for a in range(natm)])
    charges = mol.atom_charges().astype(float)

    intra = np.zeros((natm, 3, 3))
    for a in range(natm):
        mine = np.where(on[a])[0]
        vmine = mine[mine >= n_core] - n_core
        intra[a] = intra_atomic(kin[np.ix_(mine, mine)], nuc[a][np.ix_(mine, mine)],
                                eri[np.ix_(mine, mine, mine, mine)],
                                core_counts[a], charges[a],
                                g1[np.ix_(vmine, vmine)],
                                g2[np.ix_(vmine, vmine, vmine, vmine)])

    # The whole one-particle density: two on the core diagonal, g1 in the valence.
    dens = np.zeros((n, n))
    dens[core, core] = 2.0
    dens[n_core:, n_core:] = g1
    same = on.T.astype(float) @ on.astype(float)          # p and q on one atom
    apart = 1.0 - same

    coulomb = np.zeros(3)
    interference = np.zeros(3)
    interference[KINETIC] = np.sum(dens * kin * apart)
    for c in range(natm):
        own = np.outer(on[c], on[c]).astype(float)
        coulomb[0] += np.sum(dens * nuc[c] * same * (1.0 - own))
        interference[NUCLEAR] += np.sum(dens * nuc[c] * apart)

    v = slice(n_core, n)
    c = slice(0, n_core)
    av = atom_of[n_core:]
    ac = atom_of[:n_core]
    # core with core, eq 4.23: Coulomb and exchange both go with the pair
    jcc = np.einsum("iijj->ij", eri[c, c, c, c])
    kcc = np.einsum("ijji->ij", eri[c, c, c, c])
    off = (ac[:, None] != ac[None, :]).astype(float)
    coulomb[1] += np.sum((2.0 * jcc - kcc) * off)
    # core with valence, eqs 4.24 and 4.28: labelled by the density element
    # g1(v,v') and by the atom of the core orbital
    mean_field = np.zeros((n_core, nv, nv))
    for i in range(n_core):
        mean_field[i] = 2.0 * eri[v, v, i, i] - eri[v, i, i, v]
    vsame = (av[:, None] == av[None, :]).astype(float)
    for i in range(n_core):
        elsewhere = np.outer(av != ac[i], av != ac[i]).astype(float)
        coulomb[1] += np.sum(g1 * mean_field[i] * vsame * elsewhere)
        interference[REPULSION] += np.sum(g1 * mean_field[i] * (1.0 - vsame))
    # valence with valence, by the four atoms of the integral
    exchange = 0.0
    a4, b4, c4, d4 = np.ix_(av, av, av, av)
    term = 0.5 * g2 * eri[v, v, v, v]
    one_one = (a4 == b4) & (c4 == d4)
    coulomb[1] += np.sum(term[one_one & (a4 != c4)])
    swapped = (a4 != b4) & (((a4 == d4) & (b4 == c4)) | ((a4 == c4) & (b4 == d4)))
    exchange = np.sum(term[swapped])
    interference[REPULSION] += np.sum(term[~one_one & ~swapped])

    for a in range(natm):
        for b in range(a):
            coulomb[2] += charges[a] * charges[b] / np.linalg.norm(
                mol.atom_coord(a) - mol.atom_coord(b))
    return intra, coulomb, exchange, interference


# ---------------------------------------------------------------------------
# free atoms
# ---------------------------------------------------------------------------

def free_atom(symbol, basis, tables, cartesian):
    """The free atom the molecule's atoms are measured against.

    Unrestricted Hartree-Fock at the multiplicity of the ground term, in the
    functions the atom brings to the molecule. Returns its energy resolved like an atom in
    the molecule, and a minimal set of orbitals, core first: the leading
    natural orbitals of the spherically averaged density, the two s shells of
    a first-row atom told apart by the averaged Fock operator.
    """
    z = gto.charge(symbol)
    # The lowest solution a search finds, not whichever one a guess led to:
    # `free_atom_reference.lowest_uhf`, at the multiplicity of the ground term.
    mf = lowest_uhf(symbol, basis, cartesian)
    mol = mf.mol

    shells, angular, n_core, n_valence = aambs_shells(symbol, tables)
    del shells
    da, db = mf.make_rdm1()
    total = da + db
    kin = mol.intor("int1e_kin")
    nuc = mol.intor("int1e_nuc")
    ovlp = mol.intor("int1e_ovlp")

    # --- the energy, shell by shell, from the spin orbitals -----------------
    ca, cb = mf.mo_coeff
    na, nb = mol.nelec
    core_a = ca[:, :n_core] @ ca[:, :n_core].T
    core_b = cb[:, :n_core] @ cb[:, :n_core].T
    val_a = ca[:, n_core:na] @ ca[:, n_core:na].T
    val_b = cb[:, n_core:nb] @ cb[:, n_core:nb].T
    jc, kca = scf.hf.get_jk(mol, core_a + core_b)[0], scf.hf.get_jk(mol, core_a)[1]
    kcb = scf.hf.get_jk(mol, core_b)[1]
    jv, kva = scf.hf.get_jk(mol, val_a + val_b)[0], scf.hf.get_jk(mol, val_a)[1]
    kvb = scf.hf.get_jk(mol, val_b)[1]
    parts = np.zeros((3, 3))
    z_core = 2.0 * n_core
    parts[KINETIC, CORE] = np.sum((core_a + core_b) * kin)
    parts[KINETIC, VALENCE] = np.sum((val_a + val_b) * kin)
    parts[NUCLEAR, CORE] = np.sum((core_a + core_b) * nuc)
    attraction = np.sum((val_a + val_b) * nuc)
    parts[NUCLEAR, CORE_VALENCE] = attraction * z_core / z
    parts[NUCLEAR, VALENCE] = attraction * (z - z_core) / z
    parts[REPULSION, CORE] = 0.5 * (np.sum((core_a + core_b) * jc)
                                    - np.sum(core_a * kca) - np.sum(core_b * kcb))
    parts[REPULSION, CORE_VALENCE] = (np.sum((val_a + val_b) * jc)
                                      - np.sum(val_a * kca) - np.sum(val_b * kcb))
    parts[REPULSION, VALENCE] = 0.5 * (np.sum((val_a + val_b) * jv)
                                       - np.sum(val_a * kva) - np.sum(val_b * kvb))
    if abs(parts.sum() - mf.e_tot) > 1e-9:
        raise SystemExit(f"the free {symbol} atom's parts do not sum to its energy")

    # --- its minimal orbitals ------------------------------------------------
    labels = mol.ao_labels(fmt=False)
    shell_of, ang_of, comp_of = [], [], []
    last, counter, seen = None, -1, {}
    for ib in range(mol.nbas):
        l = mol.bas_angular(ib)
        for ictr in range(mol.bas_nctr(ib)):
            counter += 1
            for m in range(2 * l + 1):
                shell_of.append(counter)
                ang_of.append(l)
                comp_of.append(m)
    del labels, last, seen
    shell_of, ang_of, comp_of = map(np.array, (shell_of, ang_of, comp_of))
    if cartesian and max(ang_of) >= 2:
        raise SystemExit("spherical averaging needs spherical d and f shells")

    averaged = np.zeros_like(total)
    for l in set(ang_of):
        radial = sorted(set(shell_of[ang_of == l]))
        for s1 in radial:
            for s2 in radial:
                i1 = np.where(shell_of == s1)[0]
                i2 = np.where(shell_of == s2)[0]
                mean = np.mean([total[a, b] for a, b in zip(i1, i2)])
                for a, b in zip(i1, i2):
                    averaged[a, b] = mean
    fock = mf.get_hcore() + scf.hf.get_jk(mol, averaged)[0] \
        - 0.5 * scf.hf.get_jk(mol, averaged)[1]

    orbitals = []
    wanted = {}
    for l in angular:
        wanted[l] = wanted.get(l, 0) + 1
    radial_orbitals = {}
    for l, count in wanted.items():
        radial = sorted(set(shell_of[ang_of == l]))
        first = np.array([np.where(shell_of == s)[0][0] for s in radial])
        s_r = ovlp[np.ix_(first, first)]
        d_r = averaged[np.ix_(first, first)]
        f_r = fock[np.ix_(first, first)]
        half = np.linalg.cholesky(s_r)
        occ, vec = np.linalg.eigh(half.T @ d_r @ half)
        keep = np.argsort(occ)[::-1][:count]
        if occ[keep].min() < 1e-3:
            raise SystemExit(f"the free {symbol} atom leaves an l={l} minimal shell empty")
        natural = np.linalg.solve(half.T, vec[:, keep])
        eps, rot = np.linalg.eigh(natural.T @ f_r @ natural)
        radial_orbitals[l] = (radial, natural @ rot)
    used = {l: 0 for l in wanted}
    for l in angular:                      # the minimal basis lists core shells first
        radial, coeff = radial_orbitals[l]
        k = used[l]
        used[l] += 1
        for m in range(2 * l + 1):
            column = np.zeros(mol.nao)
            for s, value in zip(radial, coeff[:, k]):
                column[np.where((shell_of == s) & (comp_of == m))[0][0]] = value
            orbitals.append(column)
    orbitals = np.array(orbitals).T
    if not np.allclose(orbitals.T @ ovlp @ orbitals, np.eye(orbitals.shape[1]), atol=1e-10):
        raise SystemExit(f"the free {symbol} atom's minimal orbitals are not orthonormal")
    return {"mol": mol, "energy": mf.e_tot, "parts": parts, "orbitals": orbitals,
            "n_core": n_core, "n_valence": n_valence}


#: Macro iterations PySCF's CASSCF is given before the Newton polish in
#: `formation` takes over. `ethane_casscf_table.py` lowers it: at 11.8 million
#: determinants the optimiser reaches the energy in four and then makes no
#: further progress on the gradient.
CASSCF_MACRO_CYCLES = 100

#: Determinants up to which the CI matrix is built and diagonalised outright.
DENSE_CI = 5000

#: Roots an iterated CI is solved for. The lowest singlet of the space is
#: looked for among them: a solver asked for one root, or started from a few
#: determinants of one symmetry, stops on the lowest root of that symmetry.
CI_ROOTS = 8

#: The same past a million determinants, where eight roots do not fit.
CI_ROOTS_LARGE = 3

#: Largest residual `|H c - E c|` a CI vector may leave. The density matrices
#: are first order in it and every number here is built from them.
CI_RESIDUAL = 1.0e-8


def singlet_dense(h1, eri, norb, nelec, na):
    """The lowest singlet from the whole CI matrix, or None where the lowest
    even-spin states are degenerate and come out mixed.

    Over the vectors symmetric under the exchange of the two spins' strings,
    which hold every singlet and no triplet.
    """
    addr, hmat = fci.direct_spin1.pspace(h1, eri, norb, nelec, np=na * na)
    if len(addr) != na * na:
        raise SystemExit("the CI matrix came back incomplete")
    place = np.empty(na * na, dtype=int)
    place[addr] = np.arange(na * na)
    ia, ib = np.triu_indices(na)
    here, there = place[ia * na + ib], place[ib * na + ia]
    scale = np.where(ia == ib, 0.5, np.sqrt(0.5))
    half = (hmat[:, here] + hmat[:, there]) * scale
    values, vectors = np.linalg.eigh((half[here] + half[there]) * scale[:, None])
    for k, value in enumerate(values):
        ci = np.zeros((na, na))
        ci[ia, ib] += scale * vectors[:, k]
        ci[ib, ia] += scale * vectors[:, k]
        square = fci.spin_op.spin_square(ci, norb, nelec)[0]
        if abs(square) < 1e-6:
            return value, ci
        if abs(square - 6.0) > 1e-6 and abs(square - 20.0) > 1e-6:
            return None
    return None


def ground_state(h1, eri, norb, nelec, ecore):
    """The lowest singlet of an active-space Hamiltonian, energy and vector.

    The lowest singlet, whatever its spatial symmetry and whatever lies below
    it with another spin.

    **The vector is held to a residual, not the energy to a change.** PySCF's
    Davidson stops on the energy, where the vector is still `sqrt(tol)` out --
    3e-7 at the tightest energy tolerance it will meet -- and a density matrix
    that far out moves the rows below by as much. A small space is
    diagonalised outright; a large one is iterated and its residual measured.
    """
    na = cistring.num_strings(norb, nelec[0])
    if nelec[0] != nelec[1]:
        raise SystemExit("a singlet has as many alpha as beta electrons")
    if na * na <= DENSE_CI:
        found = singlet_dense(h1, eri, norb, nelec, na)
        if found is not None:
            return found[0] + ecore, found[1]
    # `direct_spin0` keeps the vectors symmetric, which leaves the even spins.
    # The penalty lifts those above zero, and is slow to converge under, so it
    # is used only where quintets fill every root.
    large = na * na > 1000000
    plain = fci.direct_spin1.FCI()
    h2 = plain.absorb_h1e(h1, eri, norb, nelec, 0.5)
    for shift in (None, 0.5):
        if shift is None:
            solver = fci.direct_spin0.FCI()
        else:
            solver = fci.addons.fix_spin_(fci.direct_spin1.FCI(), shift=shift, ss=0.0)
        solver.conv_tol = 1e-13
        solver.max_cycle = 1000
        solver.max_space = 14 if large else 40
        solver.pspace_size = 1000
        solver.nroots = min(CI_ROOTS_LARGE if large else CI_ROOTS, na)
        try:
            _, vectors = solver.kernel(h1, eri, norb, nelec)
        except ValueError:
            # `direct_spin0` found one of its roots off the symmetric space.
            continue
        if solver.nroots == 1:
            vectors = [vectors]
        singlets = []
        for vector in vectors:
            vector = np.asarray(vector).reshape(na, na)
            if abs(fci.spin_op.spin_square(vector, norb, nelec)[0]) < 1e-5:
                value = np.vdot(vector, plain.contract_2e(h2, vector, norb, nelec))
                singlets.append((value, vector))
        if singlets:
            break
    else:
        raise SystemExit("no singlet among the roots the CI was solved for")
    ci = min(singlets, key=lambda found: found[0])[1]

    # PySCF drops a correction it takes for linearly dependent, which leaves a
    # residual near 1e-7 in the larger spaces whatever it is asked for. What
    # is left is taken out by inverse iteration, `(H - E) d = r` off the
    # vector itself, over symmetric vectors.
    diagonal = plain.make_hdiag(h1, eri, norb, nelec)
    for _ in range(10):
        sigma = plain.contract_2e(h2, ci, norb, nelec)
        value = np.vdot(ci, sigma)
        residual = sigma - value * ci
        left = np.linalg.norm(residual)
        if left < CI_RESIDUAL:
            return value + ecore, ci

        def project(x):
            x = x.reshape(na, na)
            x = 0.5 * (x + x.T)
            return x - np.vdot(ci, x) * ci

        def shifted(x):
            x = project(x)
            return project(plain.contract_2e(h2, x, norb, nelec) - value * x).ravel()

        size = (na * na, na * na)
        scale = 1.0 / np.maximum(np.abs(diagonal.ravel() - value), 0.1)
        step, _ = minres(LinearOperator(size, matvec=shifted, dtype=float),
                         project(residual).ravel(), rtol=1e-3, maxiter=2000,
                         M=LinearOperator(size, matvec=lambda x: scale * x.ravel(), dtype=float))
        ci = ci - project(step)
        ci /= np.linalg.norm(ci)
    raise SystemExit(f"the CI vector kept a residual of {left:.1e}")


def polar(m):
    """The orthogonal factor of a square matrix."""
    u, _, vt = np.linalg.svd(m)
    return u @ vt


# ---------------------------------------------------------------------------
# one molecule, start to finish
# ---------------------------------------------------------------------------

def formation(atoms, basis, verbose=True, unit="Bohr", casscf=False, lone_pair_holes=None):
    """Everything the Fortran reports for one molecule, as a dictionary.

    `atoms` is a list of (symbol, (x, y, z)) in `unit`. The validation
    generator calls this with the decks' own geometries, in Angstrom.

    The wave function is the full valence CI over the Hartree-Fock valence
    orbitals and the valence-virtual ones, which is what the analysis solves
    on a Hartree-Fock deck. With `casscf` those orbitals are optimised first
    -- a full valence CASSCF, the paper's wave function and what a `casscf`
    deck with `mcscf.full_valence` hands the analysis -- and the quasi-atomic
    orbitals are built in its active space, the core ones in its inactive.

    With `lone_pair_holes` the wave function is occupation restricted: the
    one-centre lone pairs may lose at most that many electrons between them,
    and the quasi-atomic orbitals mix none of them with a bonding orbital.
    With no holes nothing of the size of the complete space is formed.
    """
    tables = aambs_tables()
    mol = build(atoms, basis, unit=unit)
    mbs = build_minimal(atoms, tables, unit=unit)
    natm = mol.natm
    symbols = [s for s, _ in atoms]

    core_counts, val_counts, ranges_core, ranges_val = [], [], [], []
    offset = 0
    for s in symbols:
        _, _, nc, nv = aambs_shells(s, tables)
        core_counts.append(nc)
        val_counts.append(nv)
        ranges_core.append((offset, nc))
        ranges_val.append((offset + nc, nv))
        offset += nc + nv
    n_core, n_val = sum(core_counts), sum(val_counts)
    neutral = [int(mol.atom_charge(a)) - 2 * core_counts[a] for a in range(natm)]

    # The lowest of what several guesses reach: NiO from `minao` alone settles
    # on a saddle 15 millihartree above its ground determinant, whose valence
    # space is another one.
    mf = None
    for guess in ("minao", "atom", "huckel"):
        trial = scf.RHF(mol)
        trial.conv_tol = 1e-13
        trial.conv_tol_grad = 1e-9
        trial.max_cycle = 200
        trial.init_guess = guess
        trial.kernel()
        if trial.converged and (mf is None or trial.e_tot < mf.e_tot - 1e-9):
            mf = trial
    if mf is None:
        raise SystemExit("the molecular SCF did not converge")
    mo = mf.mo_coeff
    n_occ = mol.nelectron // 2
    overlap = mol.intor("int1e_ovlp")
    in_file_order = minimal_file_order(mbs, atoms, tables)
    mixed = gto.intor_cross("int1e_ovlp", mol, mbs)[:, in_file_order]
    mbs_overlap = mbs.intor("int1e_ovlp")[np.ix_(in_file_order, in_file_order)]

    # The valence-virtual orbitals: the virtual combinations that look most
    # like the symmetrically orthogonalised minimal basis.
    n_vvo = mbs.nao - n_occ
    proj = mo.T @ mixed @ inv_sqrt(mbs_overlap)
    sigma = proj[n_occ:]
    w, vec = np.linalg.eigh(-(sigma @ sigma.T))
    del w
    # Which occupied orbitals are the chemical core: the ones with the most
    # weight in the atoms' core minimal-basis shells, and not the lowest in
    # energy. In KF the fluorine 2s lies below the potassium 3p.
    core_columns = [k for start, count in ranges_core for k in range(start, start + count)]
    weight = np.sum(proj[:n_occ, core_columns] ** 2, axis=1)
    is_core = np.zeros(n_occ, dtype=bool)
    is_core[np.argsort(weight)[::-1][:n_core]] = True
    if n_core and n_core < n_occ and (weight[is_core].min() < 0.75 or weight[~is_core].max() > 0.25):
        raise SystemExit("the occupied orbitals do not divide into core and valence")
    core_space = mo[:, :n_occ][:, is_core]
    space = np.hstack([mo[:, :n_occ][:, ~is_core], mo[:, n_occ:] @ vec[:, :n_vvo]])
    n_pairs = 0
    if lone_pair_holes is not None:
        space, n_pairs = lone_pairs_first(mol, space, n_occ - n_core, mixed, ranges_val)
    # Lone pairs with no hole allowed are a closed shell: inactive to an
    # orbital optimisation and part of the mean field of the CI, and put back
    # into the density matrices after it.
    closed = n_pairs if lone_pair_holes == 0 else 0
    if casscf and lone_pair_holes:
        raise SystemExit("orbitals are optimised here for no lone-pair hole only")
    if casscf:
        # The start below lists the core first, whatever its place in energy.
        mo = np.hstack([core_space, mo[:, :n_occ][:, ~is_core], mo[:, n_occ:]])
    if casscf:
        n_closed = n_core + closed
        n_act = space.shape[1] - closed
        n_act_el = mol.nelectron - 2 * n_closed
        mc = mcscf.CASSCF(mf, n_act, (n_act_el // 2, n_act_el // 2))
        mc.conv_tol = 1e-11
        mc.conv_tol_grad = 1e-7
        mc.max_cycle_macro = CASSCF_MACRO_CYCLES
        mc.fcisolver.conv_tol = 1e-13
        start = np.hstack([core_space, space, mo[:, n_occ:] @ vec[:, n_vvo:]])
        mc.kernel(start)
        # PySCF's solvers stall with the orbital gradient near 1e-7, and that
        # is not enough here: every row below is first order in the orbitals,
        # and the inactive-active rotation that trades 1s for 2s character is
        # soft in the energy and steep in the core and valence kinetic
        # energies. So the orbitals are polished: Newton steps on the orbital
        # Hessian at fixed CI, with the CI solved by `ground_state` before
        # each gradient. With the vector PySCF's own `casci` returns -- a
        # residual of 7e-7 on water -- the gradient reads 1e-11 at a point
        # whose true gradient, by finite differences of the energy, is 6e-7.
        mo_now = mc.mo_coeff
        h_ao = mf.get_hcore()
        for _ in range(60):
            inactive, active = mo_now[:, :n_closed], mo_now[:, n_closed:n_closed + n_act]
            dm_core = 2.0 * inactive @ inactive.T
            vj, vk = scf.hf.get_jk(mol, dm_core)
            e_inactive = mol.energy_nuc() + 0.5 * np.sum(dm_core * (2.0 * h_ao + vj - 0.5 * vk))
            _, ci_now = ground_state(
                active.T @ (h_ao + vj - 0.5 * vk) @ active,
                ao2mo.restore(1, ao2mo.kernel(mol, active, compact=False), n_act),
                n_act, mc.nelecas, e_inactive)
            dm1, dm2 = fci.direct_spin1.make_rdm12(ci_now, n_act, mc.nelecas)
            g_orb, _, h_op, _ = mcscf.mc1step.gen_g_hop(
                mc, mo_now, 1, dm1, dm2, mc.ao2mo(mo_now))
            gradient = np.linalg.norm(g_orb)
            if gradient < 1e-9:
                break
            step, _ = cg(LinearOperator((g_orb.size, g_orb.size), matvec=h_op),
                         -g_orb, rtol=1e-3, maxiter=200)
            mo_now = mo_now @ mc.update_rotate_matrix(step)
        else:
            raise SystemExit(f"the full valence CASSCF stopped at an orbital "
                             f"gradient of {gradient:.1e}")
        if closed:
            # Core and closed lone pairs are one closed shell to the energy.
            # Told apart as in a closed-shell reference, by orbital energy.
            shut = mo_now[:, :n_closed]
            total = 2.0 * shut @ shut.T + active @ dm1 @ active.T
            vj, vk = scf.hf.get_jk(mol, total)
            _, turn = np.linalg.eigh(shut.T @ (h_ao + vj - 0.5 * vk) @ shut)
            mo_now = np.hstack([shut @ turn, mo_now[:, n_closed:]])
        mc.mo_coeff = mo_now
        if verbose:
            print(f"  full valence CASSCF, orbital gradient {gradient:.1e}")
        core_space = mc.mo_coeff[:, :n_core]
        space = mc.mo_coeff[:, n_core:n_closed + n_act]

    if lone_pair_holes is None:
        quao_v, atom_v, to_space = quasi_atomic(space, mixed, ranges_val)
        maao_v = adapted_atomic(space, mixed, ranges_val, quao_v, atom_v, overlap)
    else:
        quao_v, atom_v, to_space, claims = quasi_atomic_apart(
            space, mixed, ranges_val, [n_pairs, n_val - n_pairs])
        maao_v = adapted_atomic(space, mixed, ranges_val, quao_v, atom_v, overlap, claims)
    if n_core > 0:
        quao_c, atom_c, _ = quasi_atomic(core_space, mixed, ranges_core)
        maao_c = adapted_atomic(core_space, mixed, ranges_core, quao_c, atom_c, overlap)
    else:
        quao_c = np.zeros((mol.nao, 0))
        maao_c = quao_c
        atom_c = np.zeros(0, dtype=int)
    quao = np.hstack([quao_c, quao_v])
    maao = np.hstack([maao_c, maao_v])
    atom_of = np.concatenate([atom_c, atom_v])

    # The full valence CI, solved where the reference determinant dominates
    # and carried into the quasi-atomic orbitals.
    whole_space, whole_atoms = space, atom_v
    space, atom_v = space[:, closed:], atom_v[closed:]
    to_space = to_space[closed:, closed:]
    n_val -= closed
    neutral = [neutral[a] - 2 * int(np.sum(whole_atoms[:closed] == a)) for a in range(natm)]
    n_el = mol.nelectron - 2 * n_core - 2 * closed
    nelec = (n_el // 2, n_el // 2)
    core_dm = 2.0 * core_space @ core_space.T
    core_dm += 2.0 * whole_space[:, :closed] @ whole_space[:, :closed].T
    vj, vk = scf.hf.get_jk(mol, core_dm)
    h_core = mf.get_hcore()
    e_core = mol.energy_nuc() + 0.5 * np.sum(core_dm * (2.0 * h_core + vj - 0.5 * vk))
    h_eff = space.T @ (h_core + vj - 0.5 * vk) @ space
    eri_space = ao2mo.restore(1, ao2mo.kernel(mol, space, compact=False), n_val)
    if lone_pair_holes:
        in_pairs = [bin(int(s) & ((1 << n_pairs) - 1)).count("1")
                    for s in cistring.make_strings(range(n_val), nelec[0])]
        held = np.add.outer(in_pairs, in_pairs)
        e_psi, ci_mo = restricted_state(h_eff, eri_space, n_val, nelec, e_core,
                                        held >= 2 * n_pairs - lone_pair_holes)
    else:
        e_psi, ci_mo = ground_state(h_eff, eri_space, n_val, nelec, e_core)
    ci = fci.addons.transform_ci(ci_mo, nelec, to_space)

    kin, nuc, eri = orbital_integrals(mol, quao)
    g1, g2 = fci.direct_spin1.make_rdm12(ci, n_val, nelec)

    # Psi0: strike out every determinant in which some atom is not neutral.
    strings_a = cistring.make_strings(range(n_val), nelec[0])
    strings_b = cistring.make_strings(range(n_val), nelec[1])

    def tally(strings):
        counts = np.zeros((len(strings), natm), dtype=int)
        for i, s in enumerate(strings):
            for p in range(n_val):
                if (int(s) >> p) & 1:
                    counts[i, atom_v[p]] += 1
        return counts

    ca, cb = tally(strings_a), tally(strings_b)
    keep = np.all(ca[:, None, :] + cb[None, :, :] == np.array(neutral)[None, None, :], axis=2)
    ci0 = np.where(keep, ci, 0.0)
    recovered = np.sum(ci0 ** 2)
    ci0 /= np.sqrt(recovered)
    g1_0, g2_0 = fci.direct_spin1.make_rdm12(ci0, n_val, nelec)
    g1, g2 = with_closed_pairs(closed, g1, g2)
    g1_0, g2_0 = with_closed_pairs(closed, g1_0, g2_0)

    intra, coul, exch, intf = resolve(mol, kin, nuc, eri, atom_of, n_core,
                                      core_counts, g1, g2)
    intra_0, coul_0, exch_0, intf_0 = resolve(mol, kin, nuc, eri, atom_of, n_core,
                                              core_counts, g1_0, g2_0)
    e_check = intra.sum() + coul.sum() + exch + intf.sum()
    e_zero = intra_0.sum() + coul_0.sum() + exch_0 + intf_0.sum()
    if abs(e_check - e_psi) > 1e-9:
        raise SystemExit(f"the resolution of E(Psi) is off by {e_check - e_psi:.3e}")
    if np.abs(intf_0).max() > 1e-10:
        raise SystemExit(f"Psi0 has interference left: {intf_0}")

    # The same intra-atomic expression over the MAAOs, with Psi0's densities.
    kin_m, nuc_m, eri_m = orbital_integrals(mol, maao)
    intra_m = np.zeros_like(intra_0)
    promoted = np.zeros_like(intra_0)
    free = np.zeros_like(intra_0)
    free_energy = np.zeros(natm)
    solved = {}
    cartesian = bool(mol.cart)
    for a in range(natm):
        mine = np.where(atom_of == a)[0]
        vmine = mine[mine >= n_core] - n_core
        p0 = g1_0[np.ix_(vmine, vmine)]
        pp0 = g2_0[np.ix_(vmine, vmine, vmine, vmine)]
        charge = float(mol.atom_charge(a))
        intra_m[a] = intra_atomic(kin_m[np.ix_(mine, mine)], nuc_m[a][np.ix_(mine, mine)],
                                  eri_m[np.ix_(mine, mine, mine, mine)],
                                  core_counts[a], charge, p0, pp0)

        if symbols[a] not in solved:
            solved[symbols[a]] = free_atom(symbols[a], basis, tables, cartesian)
        atom = solved[symbols[a]]
        free[a] = atom["parts"]
        free_energy[a] = atom["energy"]

        # The free atom's orbitals given the hybridisation of this atom's
        # MAAOs: rotated by the orthogonal factor of their overlap with them,
        # core and valence separately. The atom's functions are a contiguous
        # block of the molecule's.
        lo, hi = mol.aoslice_by_atom()[a][2:]
        cross = atom["orbitals"].T @ overlap[lo:hi, :] @ maao[:, mine]
        nc = core_counts[a]
        rotation = np.zeros_like(cross)
        if nc > 0:
            rotation[:nc, :nc] = polar(cross[:nc, :nc])
        rotation[nc:, nc:] = polar(cross[nc:, nc:])
        hybrids = atom["orbitals"] @ rotation
        kin_f, nuc_f, eri_f = orbital_integrals(atom["mol"], hybrids)
        promoted[a] = intra_atomic(kin_f, nuc_f[0], eri_f, nc, charge, p0, pp0)

    conf = promoted - free
    orb = intra_m - promoted
    excl = intra_0 - intra_m

    def etv(parts):
        parts = np.asarray(parts)
        t = parts[..., KINETIC, :].sum()
        v = parts[..., NUCLEAR, :].sum() + parts[..., REPULSION, :].sum()
        return np.array([t + v, t, v])

    rows = {
        "configurational promotion": etv(conf),
        "orbital modification": etv(orb),
        "antisymmetry exclusion": etv(excl),
        "no-sharing Coulomb": np.array([coul_0.sum() + exch_0, 0.0, coul_0.sum() + exch_0]),
        "sharing, intra-atomic": etv(intra - intra_0),
        "sharing, Coulomb": np.array([coul.sum() - coul_0.sum() - exch_0, 0.0,
                                      coul.sum() - coul_0.sum() - exch_0]),
        "interference": np.array([intf.sum() + exch, intf[KINETIC],
                                  intf[NUCLEAR] + intf[REPULSION] + exch]),
    }
    total = sum(rows.values())
    e_formation = e_psi - free_energy.sum()
    if abs(total[0] - e_formation) > 1e-9:
        raise SystemExit(f"the seven rows miss the energy of formation by "
                         f"{total[0] - e_formation:.3e}")

    result = {
        "e_psi": e_psi, "e_zero": e_zero, "recovered": recovered, "e_scf": mf.e_tot,
        "free_energy": free_energy, "rows": rows, "total": total,
        "conf": conf, "orb": orb, "excl": excl,
        "intra": intra, "intra_0": intra_0, "intra_m": intra_m,
        "promoted": promoted, "free": free,
        "coulomb": coul, "coulomb_0": coul_0, "exchange": exch, "exchange_0": exch_0,
        "interference": intf, "symbols": symbols,
        "overlap_maao_quao": np.diag(maao.T @ overlap @ quao),
    }
    if verbose:
        report(result)
    return result


def report(r):
    np.set_printoptions(precision=12, suppress=False, linewidth=200)
    print(f"  E(Psi)            {r['e_psi']:.12f}")
    print(f"  E(Psi0)           {r['e_zero']:.12f}   squared norm kept {r['recovered']:.10f}")
    print(f"  free atoms        {' '.join(f'{e:.12f}' for e in r['free_energy'])}")
    print("  row                               E                 T                 V   (hartree)")
    for name, value in r["rows"].items():
        print(f"  {name:28s} {value[0]:17.12f} {value[1]:17.12f} {value[2]:17.12f}")
    t = r["total"]
    print(f"  {'energy of formation':28s} {t[0]:17.12f} {t[1]:17.12f} {t[2]:17.12f}")
    print("  per atom: E, T, V_ne, V_ee of each step (hartree)")
    for a, s in enumerate(r["symbols"]):
        for name in ("conf", "orb", "excl"):
            p = r[name][a]
            print(f"    {s}{a + 1:<3d} {name:5s} {p.sum():17.12f} {p[KINETIC].sum():17.12f} "
                  f"{p[NUCLEAR].sum():17.12f} {p[REPULSION].sum():17.12f}")
    print("  per atom and shell (valence, core-valence, core): E of each step")
    for a, s in enumerate(r["symbols"]):
        for name in ("conf", "orb", "excl"):
            p = r[name][a].sum(axis=0)
            print(f"    {s}{a + 1:<3d} {name:5s} {p[VALENCE]:17.12f} {p[CORE_VALENCE]:17.12f} "
                  f"{p[CORE]:17.12f}")
    print(f"  <MAAO|QUAO> diagonal  min {r['overlap_maao_quao'].min():.6f}")


def main():
    args = sys.argv[1:]
    casscf = "--casscf" in args
    holes = [int(a.split("=")[1]) for a in args if a.startswith("--lone-pair-holes=")]
    holes = holes[0] if holes else None
    names = [a for a in args if not a.startswith("--")] \
        or [n for n in CASES if not n.startswith("ethane")]
    for name in names:
        atoms, basis, *unit = CASES[name]
        print(f"== {name}: {basis}{', full valence CASSCF' if casscf else ''}")
        formation(atoms, basis, unit=unit[0] if unit else "Bohr", casscf=casscf,
                  lone_pair_holes=holes)
        print()


if __name__ == "__main__":
    main()
