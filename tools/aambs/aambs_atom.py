#!/usr/bin/env python3
"""Term-averaged, spherically symmetric atomic MCSCF on top of PySCF.

This is the engine behind the AAMBS generator (accurate atomic minimal basis
sets, Ruedenberg / Schmidt / Gordon and co-workers).  It does one thing: for a
single atom in an uncontracted primitive basis it optimises a set of shells
(n, l) for the equally weighted average over all M_L components of a list of
Russell-Saunders terms, and returns one radial contraction per shell.

Method, and the attribution that goes with it
---------------------------------------------
* AAMBS, non-relativistic: M. W. Schmidt, E. A. Hull, T. L. Windus,
  J. Phys. Chem. A 119, 10408 (2015); W. C. Lu, C. Z. Wang, M. W. Schmidt,
  L. Bytautas, K. M. Ho, K. Ruedenberg, J. Chem. Phys. 120, 2629 (2004).
* AAMBS, relativistic full valence, and the two-step recipe implemented in
  ``run_recipe``: G. Schoendorff, A. C. West, M. W. Schmidt, K. Ruedenberg,
  A. K. Wilson, M. S. Gordon, J. Phys. Chem. A 121, 3588 (2017).
* Occupation-restricted CI (ORMAS): J. Ivanic, J. Chem. Phys. 119, 9364 (2003).
* Integrals, X2C and the orbital optimiser are PySCF's.

How sphericity is kept
----------------------
The orbitals handed to PySCF are built as (radial vector) x (one real
spherical harmonic).  PySCF is run *without* point-group symmetry: its SO(3)
support in the CASSCF module assumes an orbital order this code does not use.
Instead the three things that keep an atom spherical are done here:
(1) the optimiser's variables are radial rotations: one number per pair of
    shells of the same l, applied to every m alike, so the radial part of
    p_x cannot drift from that of p_y;
(2) the CI averages over whole M_L multiplets, which makes the averaged
    density, and so every Fock-like quantity the optimiser sees, a scalar;
(3) the core Hamiltonian is replaced by its scalar part.
The result is then measured rather than assumed (``sphericity`` in the
result): the radial functions are read off the m-averaged projectors, the
defect of those projectors is reported, and the energy is recomputed with
the re-symmetrised orbitals.
"""
import gc

import numpy as np
import scipy.linalg as sla
from pyscf import gto, scf, mcscf, lib
from pyscf.fci import cistring, direct_spin1, direct_nosym, spin_op

LCHAR = "spdfgh"
TERM_L = "SPDFGHIKLMNOQ"
SYMBOLS = ("X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co "
           "Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te "
           "I Xe").split()


def parse_shell(label):
    """'3d' -> (3, 2)"""
    return int(label[:-1]), LCHAR.index(label[-1])


def shell_label(n, l):
    return "%d%s" % (n, LCHAR[l])


def parse_term(label):
    """'4F' -> (multiplicity 4, L 3)"""
    return int(label[:-1]), TERM_L.index(label[-1])


def radial_sign(exps, coef, l):
    """+1 or -1: the sign of the lobe of largest |P(r)| = |r R(r)|, which for an
    atomic orbital is the outermost one.  coef are over normalised primitives.
    Every shell is reported with this lobe positive, as the GAMESS tables are."""
    exps = np.asarray(exps, float)
    r = np.exp(np.linspace(np.log(1e-4), np.log(60.0), 4000))
    norm = (2 * exps / np.pi) ** 0.75 * (4 * exps) ** (l / 2.0)   # up to an l-dependent constant
    P = (np.asarray(coef) * norm) @ (r[None, :] ** (l + 1) * np.exp(-np.outer(exps, r * r)))
    return 1.0 if P[np.argmax(abs(P))] > 0 else -1.0


# ----------------------------------------------------------------------------
# the atom in an uncontracted primitive basis
# ----------------------------------------------------------------------------
class Atom:
    """One atom, uncontracted spherical primitives, integrals held in core.

    exps : {l: 1-d array of exponents}, in the order the contraction
           coefficients will be reported in.
    hamiltonian : 'nr' or 'sfx2c1e'.
    """

    def __init__(self, Z, exps, hamiltonian="nr", ms2=0, verbose=0):
        self.Z = Z
        self.symbol = SYMBOLS[Z]
        self.exps = {int(l): np.asarray(e, float) for l, e in exps.items()}
        self.hamiltonian = hamiltonian
        basis = [[l, [float(x), 1.0]] for l in sorted(self.exps) for x in self.exps[l]]
        self.mol = gto.M(atom="%s 0 0 0" % self.symbol, basis={self.symbol: basis},
                         spin=ms2, symmetry=False, cart=False, verbose=verbose)
        mol = self.mol
        self.nao = mol.nao
        self.idx = {}
        ao_loc = mol.ao_loc_nr()
        for l in self.exps:
            sh = [i for i in range(mol.nbas) if mol.bas_angular(i) == l]
            self.idx[l] = np.array([np.arange(ao_loc[i], ao_loc[i + 1]) for i in sh])
        mf = scf.ROHF(mol) if ms2 else scf.RHF(mol)
        if hamiltonian == "sfx2c1e":
            mf = mf.sfx2c1e()
        elif hamiltonian != "nr":
            raise ValueError("unknown hamiltonian " + hamiltonian)
        self.mf = mf
        self.S = mf.get_ovlp()
        h = mf.get_hcore()
        # The X2C core Hamiltonian comes out of dense linear algebra on the
        # whole AO matrix and is a scalar operator only to ~1e-11; it is made
        # exactly one here, and what was removed is kept for the record.
        self.h = self.sph_part(h)
        self.hcore_asphericity = float(abs(h - self.h).max())
        mf.get_hcore = lambda *args, **kwargs: self.h
        self.eri = mol.intor("int2e", aosym="s8")
        mf._eri = self.eri
        self.S_l = {l: self.rblock(self.S, l) for l in self.exps}
        # <mu| r x nabla |nu>, real antisymmetric; L = -i (r x nabla)
        self.rxn = mol.intor("int1e_cg_irxp", comp=3)
        self._radial_jk_tables()
        mf.get_jk = self._get_jk

    def _radial_jk_tables(self):
        """Coulomb and exchange for *scalar* densities, as matrices over the
        radial index pairs.  For D = sum_l (D_l x 1_m), J and K are scalar too,

            J_l[i,j] = sum_l' sum_kl  [1/(2l+1) sum_mm' (im jm | km' lm')] D_l'[k,l]
            K_l[i,j] = sum_l' sum_kl  [1/(2l+1) sum_mm' (im km' | jm lm')] D_l'[k,l]

        so one matrix-vector product replaces a pass over all two-electron
        integrals.  Almost every density the optimiser builds is scalar; the
        tables are checked against PySCF's own J/K on a random one here."""
        mol = self.mol
        sl = {}
        for l in self.exps:
            sh = [i for i in range(mol.nbas) if mol.bas_angular(i) == l]
            assert sh == list(range(sh[0], sh[-1] + 1))
            sl[l] = (sh[0], sh[-1] + 1)
        self._jred, self._kred = {}, {}
        for l in self.exps:
            for l2 in self.exps:
                n1, n2, d1, d2 = len(self.exps[l]), len(self.exps[l2]), 2 * l + 1, 2 * l2 + 1
                blk = mol.intor("int2e", shls_slice=sl[l] + sl[l] + sl[l2] + sl[l2])
                blk = blk.reshape(n1, d1, n1, d1, n2, d2, n2, d2)
                self._jred[l, l2] = np.einsum("imjmknln->ijkl", blk).reshape(n1 * n1, n2 * n2) / d1
                blk = mol.intor("int2e", shls_slice=sl[l] + sl[l2] + sl[l] + sl[l2])
                blk = blk.reshape(n1, d1, n2, d2, n1, d1, n2, d2)
                self._kred[l, l2] = np.einsum("imknjmln->ijkl", blk).reshape(n1 * n1, n2 * n2) / d1
                del blk
        rng = np.random.default_rng(7)
        Dl = {}
        for l in self.exps:
            a = rng.standard_normal(self.S_l[l].shape)
            Dl[l] = a + a.T
        D = self.dens(Dl)
        vj0, vk0 = scf.hf.dot_eri_dm(self.eri, D, hermi=1)
        vj1, vk1 = self._jk_radial(D)
        self.radial_jk_error = float(max(abs(vj0 - vj1).max() / abs(vj0).max(), abs(vk0 - vk1).max() / abs(vk0).max()))
        if self.radial_jk_error > 1e-10:
            raise RuntimeError("radial J/K tables disagree with PySCF's J/K: %.1e" % self.radial_jk_error)
        self.full_jk_calls = 0

    def _jk_radial(self, D):
        Dl = {l: self.rblock(D, l).ravel() for l in self.exps}
        Jl, Kl = {}, {}
        for l in self.exps:
            n = len(self.exps[l])
            Jl[l] = sum(self._jred[l, l2] @ Dl[l2] for l2 in self.exps).reshape(n, n)
            Kl[l] = sum(self._kred[l, l2] @ Dl[l2] for l2 in self.exps).reshape(n, n)
        return self.dens(Jl), self.dens(Kl)

    def _get_jk(self, mol=None, dm=None, hermi=1, with_j=True, with_k=True, omega=None):
        """Drop-in for ``mf.get_jk``: the radial tables when the density is a
        scalar operator, PySCF's in-core J/K otherwise (and counted)."""
        dm = np.asarray(dm)
        dms = dm.reshape(-1, self.nao, self.nao)
        vj, vk = np.empty_like(dms), np.empty_like(dms)
        for i, D in enumerate(dms):
            scale = abs(D).max()
            if scale == 0.0 or self.asphericity(D) <= 1e-10 * scale:
                vj[i], vk[i] = self._jk_radial(D)
            else:
                self.full_jk_calls += 1
                vj[i], vk[i] = scf.hf.dot_eri_dm(self.eri, D, hermi=0)
        return vj.reshape(dm.shape), vk.reshape(dm.shape)

    # radial <-> AO bookkeeping ------------------------------------------------
    def rblock(self, M, l):
        """m-average of the l block of an AO matrix: (nprim_l, nprim_l)."""
        ix = self.idx[l]
        return sum(M[np.ix_(ix[:, m], ix[:, m])] for m in range(2 * l + 1)) / (2 * l + 1)

    def sph_part(self, M):
        """The scalar (rotation-invariant) part of an AO matrix."""
        R = np.zeros_like(M)
        for l in self.exps:
            ix = self.idx[l]
            B = self.rblock(M, l)
            for m in range(2 * l + 1):
                R[np.ix_(ix[:, m], ix[:, m])] = B
        return R

    def asphericity(self, M):
        """max |M - scalar part of M| over the whole AO matrix."""
        return float(abs(M - self.sph_part(M)).max())

    def expand(self, c, l):
        """radial vector -> the 2l+1 AO columns of that shell."""
        C = np.zeros((self.nao, 2 * l + 1))
        for m in range(2 * l + 1):
            C[self.idx[l][:, m], m] = c
        return C

    def dens(self, Dl):
        """{l: radial density per m} -> AO density."""
        D = np.zeros((self.nao, self.nao))
        for l, B in Dl.items():
            ix = self.idx[l]
            for m in range(2 * l + 1):
                D[np.ix_(ix[:, m], ix[:, m])] = B
        return D

    def jk(self, D):
        return self._get_jk(dm=D)

    # spherically averaged closed-shell-functional SCF: the starting guess ------
    def sph_scf(self, occ, tol=1e-10, max_cycle=200, err_tol=1e-7):
        """Fractional-occupation SCF, F = h + J(D) - K(D)/2, every shell
        occupied equally in m.  occ: {'1s': 2, '2p': 2.0, ...}.
        Returns {l: radial orbitals, columns ordered by n} and the energy.
        A guess only; nothing reported comes from this functional.
        """
        nocc = {}
        for lab, x in occ.items():
            n, l = parse_shell(lab)
            nocc.setdefault(l, {})[n - l - 1] = x / (2.0 * (2 * l + 1))  # per spin-orbital pair
        C = {}
        for l in self.exps:
            e, C[l] = sla.eigh(self.rblock(self.h, l), self.S_l[l])
        diis = lib.diis.DIIS()
        diis.space = 10
        e_old, best, stalled = 0.0, np.inf, 0
        for it in range(max_cycle):
            Dl = {}
            for l in self.exps:
                B = np.zeros_like(self.S_l[l])
                for k, f in nocc.get(l, {}).items():
                    B += 2.0 * f * np.outer(C[l][:, k], C[l][:, k])
                Dl[l] = B
            D = self.dens(Dl)
            vj, vk = self.jk(D)
            F = self.h + vj - 0.5 * vk
            e_tot = 0.5 * np.einsum("ij,ji", D, self.h + F)
            Fl = {l: self.rblock(F, l) for l in self.exps}
            err = np.concatenate([(Fl[l] @ Dl[l] @ self.S_l[l] - self.S_l[l] @ Dl[l] @ Fl[l]).ravel()
                                  for l in sorted(self.exps)])
            fvec = np.concatenate([Fl[l].ravel() for l in sorted(self.exps)])
            if it > 2:
                fvec = diis.update(fvec, err)
            p = 0
            for l in sorted(self.exps):
                k = self.S_l[l].shape[0]
                e, C[l] = sla.eigh(fvec[p:p + k * k].reshape(k, k), self.S_l[l])
                p += k * k
            emax = abs(err).max()
            best = min(best, emax)
            stalled = stalled + 1 if emax > best else 0
            if abs(e_tot - e_old) < tol and (emax < err_tol or stalled > 8):
                break
            e_old = e_tot
        return C, float(e_tot)


# ----------------------------------------------------------------------------
# CI: dense, occupation restricted, roots classified by L and S
# ----------------------------------------------------------------------------
class TermFCI(direct_spin1.FCISolver):
    """Dense CI in an occupation-restricted determinant space that returns the
    equally weighted average over whole (L, S) multiplets.

    groups   : [(first, last+1)] active-orbital ranges, one per shell
    limits   : [(min, max)] electrons allowed in each group (ORMAS)
    targets  : [(mult, L, k, weight)]: the k-th lowest term of that symmetry;
               or the string 'all' for every term in the space, equal weight
               per term.
    The roots are classified by diagonalising H + a L^2 + b S^2 in the
    determinant space; L^2 is built from the one-electron r x nabla integrals
    between the current active orbitals, so a non-integer L is a direct
    measurement of broken spherical symmetry and raises.
    """
    A_L2 = 0.0137203
    B_S2 = 0.0291311

    def __init__(self, mol, norb, nelec, groups, limits, targets):
        super().__init__(mol)
        self.norb, self.nelec = norb, tuple(nelec)
        self.groups, self.limits, self.targets = groups, limits, targets
        self.nroots = 1
        sa = cistring.make_strings(range(norb), nelec[0])
        sb = cistring.make_strings(range(norb), nelec[1])
        self.shape = (len(sa), len(sb))
        ok = np.ones(self.shape, bool)
        self.group_occ = []
        for (p, q), (lo, hi) in zip(groups, limits):
            mask = sum(1 << i for i in range(p, q))
            oa = np.array([bin(int(s) & mask).count("1") for s in sa])
            ob = np.array([bin(int(s) & mask).count("1") for s in sb])
            n = oa[:, None] + ob[None, :]
            ok &= (n >= lo) & (n <= hi)
            self.group_occ.append(n)
        self.addr = np.flatnonzero(ok.ravel())
        self.ndet = len(self.addr)
        self.lmat = None
        self._L2 = self._S2 = None
        self.report = None
        self.weights = None

    def set_lmat(self, A):
        """A: (3, norb, norb) <p| r x nabla |q> between the active orbitals."""
        if self.lmat is not None and abs(A - self.lmat).max() < 1e-11:
            return
        self.lmat = A.copy()
        n = self.ndet
        L2 = np.zeros((n, n))
        S2 = np.zeros((n, n))
        Ak = [np.zeros((n, n)) for _ in range(3)]
        leak = 0.0
        for j, a in enumerate(self.addr):
            v = np.zeros(self.shape)
            v.flat[a] = 1.0
            for k in range(3):
                w = direct_nosym.contract_1e(A[k], v, self.norb, self.nelec).ravel()
                Ak[k][:, j] = w[self.addr]
                w[self.addr] = 0.0
                leak = max(leak, abs(w).max()) if w.size else leak
            S2[:, j] = spin_op.contract_ss(v, self.norb, self.nelec).ravel()[self.addr]
        for k in range(3):
            L2 -= Ak[k] @ Ak[k]
        self._L2, self._S2 = 0.5 * (L2 + L2.T), 0.5 * (S2 + S2.T)
        self.l_leak = leak

    def _vec(self, x):
        v = np.zeros(self.shape)
        v.flat[self.addr] = x
        return v

    def kernel(self, h1e, eri, norb, nelec, ci0=None, ecore=0, **kwargs):
        n = self.ndet
        h2eff = direct_spin1.absorb_h1e(h1e, eri, norb, self.nelec, 0.5)
        H = np.zeros((n, n))
        for j, a in enumerate(self.addr):
            v = np.zeros(self.shape)
            v.flat[a] = 1.0
            H[:, j] = direct_spin1.contract_2e(h2eff, v, norb, self.nelec).ravel()[self.addr]
        H = 0.5 * (H + H.T)
        w, V = np.linalg.eigh(H + self.A_L2 * self._L2 + self.B_S2 * self._S2)
        E = np.einsum("ij,ij->j", V, H @ V)
        l2 = np.einsum("ij,ij->j", V, self._L2 @ V)
        s2 = np.einsum("ij,ij->j", V, self._S2 @ V)
        # multiplets: consecutive eigenvalues of the shifted operator that coincide
        mult_groups = []
        start = 0
        for i in range(1, n + 1):
            if i == n or abs(w[i] - w[i - 1]) > 1e-7:
                mult_groups.append(np.arange(start, i))
                start = i
        terms = []
        for g in mult_groups:
            Lf = 0.5 * (-1.0 + np.sqrt(max(0.0, 1.0 + 4.0 * l2[g].mean())))
            Sf = 0.5 * (-1.0 + np.sqrt(max(0.0, 1.0 + 4.0 * s2[g].mean())))
            L, mult = int(round(Lf)), int(round(2 * Sf + 1))
            dev = max(abs(Lf - L), abs(2 * Sf + 1 - mult), np.ptp(l2[g]), np.ptp(E[g]))
            if dev > 1e-5 or len(g) != 2 * L + 1:
                raise RuntimeError(
                    "root cluster is not one L-S multiplet: <L>=%.8f 2S+1=%.8f size=%d "
                    "spread(E)=%.2e -- spherical symmetry is broken or two terms are "
                    "accidentally degenerate" % (Lf, 2 * Sf + 1, len(g), np.ptp(E[g])))
            docc = self._vec(V[:, g[0]]) ** 2
            occ = [float((docc * n_g).sum()) for n_g in self.group_occ]
            terms.append(dict(mult=mult, L=L, E=float(E[g].mean()), members=g, occ=occ, dev=float(dev)))
        terms.sort(key=lambda t: t["E"])
        seen = {}
        for t in terms:
            key = (t["mult"], t["L"])
            t["k"] = seen.get(key, 0)
            seen[key] = t["k"] + 1
        if self.targets == "all":
            chosen = [(t, 1.0) for t in terms]
        else:
            chosen = []
            for mult, L, k, wt in self.targets:
                hit = [t for t in terms if (t["mult"], t["L"], t["k"]) == (mult, L, k)]
                if not hit:
                    have = ", ".join("%d%s(%d)" % (t["mult"], TERM_L[t["L"]], t["k"]) for t in terms)
                    raise RuntimeError("term %d%s #%d is not in the CI space; it holds: %s"
                                       % (mult, TERM_L[L], k, have))
                chosen.append((hit[0], wt))
        wsum = sum(wt for _, wt in chosen)
        civecs, weights, e_avg = [], [], 0.0
        for t, wt in chosen:
            for i in t["members"]:
                civecs.append(self._vec(V[:, i]))
                weights.append(wt / wsum / len(t["members"]))
            e_avg += wt / wsum * t["E"]
        self.weights = np.array(weights)
        self.report = dict(
            terms=[dict(term="%d%s" % (t["mult"], TERM_L[t["L"]]), k=t["k"], energy=t["E"] + ecore,
                        weight=wt / wsum, shell_occupations=t["occ"], ls_deviation=t["dev"])
                   for t, wt in chosen],
            all_terms=[dict(term="%d%s" % (t["mult"], TERM_L[t["L"]]), k=t["k"], energy=t["E"] + ecore,
                            shell_occupations=t["occ"]) for t in terms],
            ndet=int(n), l_leak=float(self.l_leak))
        return e_avg + ecore, civecs

    approx_kernel = kernel

    def make_rdm1(self, ci, norb, nelec, *args, **kwargs):
        return sum(w * direct_spin1.make_rdm1(c, norb, self.nelec) for w, c in zip(self.weights, ci))

    def make_rdm1s(self, ci, norb, nelec, *args, **kwargs):
        a = b = 0
        for w, c in zip(self.weights, ci):
            da, db = direct_spin1.make_rdm1s(c, norb, self.nelec)
            a, b = a + w * da, b + w * db
        return a, b

    def make_rdm12(self, ci, norb, nelec, *args, **kwargs):
        d1 = d2 = 0
        for w, c in zip(self.weights, ci):
            a, b = direct_spin1.make_rdm12(c, norb, self.nelec)
            d1, d2 = d1 + w * a, d2 + w * b
        return d1, d2

    def spin_square(self, ci, norb, nelec):
        ss = sum(w * spin_op.spin_square0(c, norb, self.nelec)[0] for w, c in zip(self.weights, ci))
        return ss, np.sqrt(4 * ss + 1)


class MultiSpaceFCI:
    """Weighted average over several TermFCI spaces of the same active
    orbitals: lets terms be taken from different occupation-restricted spaces
    (e.g. a pure d1s2 2D together with a pure d2s1 4F) or different M_S."""

    def __init__(self, solvers, weights):
        self.solvers = solvers
        w = np.asarray(weights, float)
        self.space_weights = w / w.sum()
        self.nroots = 1
        self.report = None

    def set_lmat(self, A):
        for s in self.solvers:
            s.set_lmat(A)

    def kernel(self, h1e, eri, norb, nelec, ci0=None, ecore=0, **kwargs):
        e, ci, terms, allt = 0.0, [], [], []
        for s, w in zip(self.solvers, self.space_weights):
            ei, ci_i = s.kernel(h1e, eri, norb, s.nelec, ecore=ecore)
            e += w * ei
            ci.append(ci_i)
            for t in s.report["terms"]:
                t = dict(t)
                t["weight"] *= w
                t["space"] = len(ci) - 1
                terms.append(t)
            allt += [dict(t, space=len(ci) - 1) for t in s.report["all_terms"]]
        self.report = dict(terms=terms, all_terms=allt, ndet=sum(s.ndet for s in self.solvers),
                           l_leak=max(s.l_leak for s in self.solvers))
        return e, ci

    approx_kernel = kernel

    def _avg(self, name, ci, norb):
        out = None
        for s, w, c in zip(self.solvers, self.space_weights, ci):
            r = getattr(s, name)(c, norb, s.nelec)
            r = r if isinstance(r, tuple) else (r,)
            out = [w * x for x in r] if out is None else [o + w * x for o, x in zip(out, r)]
        return out

    def make_rdm1(self, ci, norb, nelec, *args, **kwargs):
        return self._avg("make_rdm1", ci, norb)[0]

    def make_rdm1s(self, ci, norb, nelec, *args, **kwargs):
        return tuple(self._avg("make_rdm1s", ci, norb))

    def make_rdm12(self, ci, norb, nelec, *args, **kwargs):
        return tuple(self._avg("make_rdm12", ci, norb))

    def spin_square(self, ci, norb, nelec):
        ss = sum(w * s.spin_square(c, norb, s.nelec)[0]
                 for s, w, c in zip(self.solvers, self.space_weights, ci))
        return ss, np.sqrt(4 * ss + 1)


# ----------------------------------------------------------------------------
# one state-averaged optimisation
# ----------------------------------------------------------------------------
def _assemble(atom, C, core, active):
    """radial orbitals {l: columns by n} -> PySCF MO matrix [core|active|virtual]
    and the shell each column belongs to."""
    cols, tags = [], []
    for lab in core + active:
        n, l = parse_shell(lab)
        cols.append(atom.expand(C[l][:, n - l - 1], l))
        tags += [lab] * (2 * l + 1)
    used = set(core + active)
    for l in sorted(atom.exps):
        for k in range(C[l].shape[1]):
            lab = shell_label(k + l + 1, l)
            if lab not in used:
                cols.append(atom.expand(C[l][:, k], l))
                tags += [lab] * (2 * l + 1)
    return np.hstack(cols), tags


def _radial_subspace(atom, Cset, l, nshell):
    """Orthonormal radial basis of the m-averaged span of a set of AO columns.
    Returns (vectors, defect): defect is how far the m-averaged projector is
    from an exact projector of rank nshell, i.e. how unequal the m components are."""
    S = atom.S_l[l]
    P = atom.rblock(Cset @ Cset.T, l)                 # radial projector (metric S)
    w, U = sla.eigh(S @ P @ S, S)
    w, U = w[::-1], U[:, ::-1]
    defect = max(abs(w[:nshell] - 1).max() if nshell else 0.0,
                 abs(w[nshell:]).max() if nshell < len(w) else 0.0)
    return U[:, :nshell], float(defect)


class _ActiveERIs:
    """The integrals PySCF's one-step CASSCF asks of ``mc.ao2mo``, made for an
    atom with many doubly occupied shells and a small active space.

    PySCF's own in-core transform half-transforms over every occupied orbital
    to get (pp|cc) and (pc|pc), which only feed the diagonal Hessian used as a
    preconditioner.  Here the exact (pq|ab) and (pa|qb) over the *active*
    orbitals come from a half-transform over those alone, and the two
    preconditioner arrays from one Coulomb and one exchange matrix per doubly
    occupied shell (the m-average of the exact numbers).  The converged
    orbitals do not depend on the preconditioner.
    """

    def __init__(self, atom, mc, mo, core, tags):
        from pyscf import ao2mo
        from pyscf.ao2mo import _ao2mo
        ncore, ncas = mc.ncore, mc.ncas
        nocc, nmo = ncore + ncas, mo.shape[1]
        Cc = mo[:, :ncore]
        vj, vk = atom.jk(Cc @ Cc.T)
        self.vhf_c = mo.T @ (2 * vj - vk) @ mo
        eri1 = ao2mo.incore.half_e1(atom.eri, (mo, mo[:, ncore:nocc]), compact=False)
        eri1 = eri1.reshape(nmo, ncas, -1)
        aapp = np.empty((ncas, ncas, nmo, nmo))
        for i in range(ncas):
            _ao2mo.nr_e2(eri1[ncore + i], mo, (0, nmo, 0, nmo), aosym="s4", mosym="s1", out=aapp[i])
        self.ppaa = lib.transpose(aapp.reshape(ncas * ncas, -1)).reshape(nmo, nmo, ncas, ncas)
        del aapp
        self.papa = np.empty((nmo, ncas, nmo, ncas))
        for i in range(nmo):
            _ao2mo.nr_e2(eri1[i], mo, (0, nmo, ncore, nocc), aosym="s4", mosym="s1", out=self.papa[i])
        del eri1
        self.j_pc = np.zeros((nmo, ncore))
        self.k_pc = np.zeros((nmo, ncore))
        dms, cols = [], []
        for s in core:
            ix = [i for i, t in enumerate(tags[:ncore]) if t == s]
            dms.append(mo[:, ix] @ mo[:, ix].T / len(ix))
            cols.append(ix)
        if dms:
            vjs, vks = atom.jk(np.array(dms))
            for ix, a, b in zip(cols, vjs, vks):
                self.j_pc[:, ix] = np.einsum("pi,pq,qi->i", mo, a, mo)[:, None]
                self.k_pc[:, ix] = np.einsum("pi,pq,qi->i", mo, b, mo)[:, None]


def sa_mcscf(atom, C0, core, active, nelecas=None, targets=None, limits=None, frozen=(),
             canon="mcscf", conv_tol=1e-12, conv_tol_grad=1e-6, max_cycle=100, verbose=0,
             spaces=None, polish_tol=1e-10, max_polish=8):
    """Optimise the shells for the term average.

    C0      : {l: radial orbitals, columns by n} starting point (orthonormal)
    core    : doubly occupied shells, e.g. ['1s', '2s', '2p']
    active  : open shells, in the order the CI sees them
    nelecas : (n_alpha, n_beta) in the active shells
    targets : see TermFCI
    limits  : {shell: (min, max)} electrons per active shell; absent = free
    spaces  : instead of (nelecas, targets, limits): a list of
              dict(nelecas=, targets=, limits=, weight=) averaged together.
              Term weights are relative inside a space, space weights between.
    frozen  : shells that keep their radial function (step two of the recipe)
    canon   : operator that separates the doubly occupied shells of one l,
              'mcscf'    F = h + J(D) - K(D)/2 with the averaged density,
              'roothaan' F = -Fa/2 + 3Fb/2 (Roothaan's single-matrix closed block).
    """
    mol = atom.mol
    if spaces is None:
        spaces = [dict(nelecas=nelecas, targets=targets, limits=limits or {}, weight=1.0)]
    nelecas = tuple(spaces[0]["nelecas"])
    mo0, tags = _assemble(atom, C0, core, active)
    ncore = sum(2 * parse_shell(s)[1] + 1 for s in core)
    ncas = sum(2 * parse_shell(s)[1] + 1 for s in active)
    nocc = ncore + ncas
    if not active:
        raise ValueError("no active shell: use closed_shell()")
    solvers = []
    for sp in spaces:
        if sum(sp["nelecas"]) != sum(nelecas):
            raise ValueError("every space must hold the same number of active electrons")
        groups, lims, p = [], [], 0
        for s in active:
            d = 2 * parse_shell(s)[1] + 1
            groups.append((p, p + d))
            lims.append(tuple((sp.get("limits") or {}).get(s, (0, 2 * d))))
            p += d
        solvers.append(TermFCI(mol, ncas, tuple(sp["nelecas"]), groups, lims, sp["targets"]))
    mc = mcscf.CASSCF(atom.mf, ncas, nelecas, ncore=ncore)
    mc.verbose = verbose
    solver = MultiSpaceFCI(solvers, [sp.get("weight", 1.0) for sp in spaces])
    mc.fcisolver = solver
    mc.conv_tol, mc.conv_tol_grad = conv_tol, conv_tol_grad
    mc.max_cycle_macro = max_cycle
    mc.canonicalization = False
    mc.natorb = False
    if frozen:
        mc.frozen = [i for i, t in enumerate(tags) if t in set(frozen)]
    mc.ao2mo = lambda mo_coeff=None: _ActiveERIs(atom, mc, mc.mo_coeff if mo_coeff is None else mo_coeff,
                                                 core, tags)
    plain_casci = mc.casci

    def casci(mo_coeff, ci0=None, eris=None, verbose=None, envs=None):
        Ca = mo_coeff[:, ncore:nocc]
        solver.set_lmat(np.array([Ca.T @ x @ Ca for x in atom.rxn]))
        return plain_casci(mo_coeff, ci0, eris, verbose, envs)
    mc.casci = casci

    # Rotations are allowed only between orbitals of the same (l, m), and every
    # step is projected onto (radial rotation) x (identity in m): nothing in
    # PySCF couples the radial part of one m component to another.
    pos = {}
    for i, t in enumerate(tags):
        pos.setdefault(t, []).append(i)
    shells_of_l = {}
    for t, ix in pos.items():
        shells_of_l.setdefault(parse_shell(t)[1], []).append(np.array(ix))
    lm, first = [], np.zeros(len(tags), bool)
    for t, ix in pos.items():
        first[ix[0]] = True
        for m, i in enumerate(ix):
            lm.append((i, parse_shell(t)[1] * 100 + m))
    lm = np.array([x[1] for x in sorted(lm)])
    same_lm = lm[:, None] == lm[None, :]
    plain_mask = mc.uniq_var_indices
    nmo_ = len(tags)
    deg = np.array([2 * parse_shell(t)[1] + 1 for t in tags])

    # The optimiser's variables are the *radial* rotations: one number per pair
    # of shells of the same l, applied to every m alike.  pack/unpack carry the
    # factor sqrt(2l+1) that makes this an orthonormal change of variables, so
    # the Hessian PySCF sees stays symmetric.
    def uniq_var_indices(nmo, ncore_, ncas_, frozen_):
        return plain_mask(nmo, ncore_, ncas_, frozen_) & same_lm & first[:, None] & first[None, :]
    mc.uniq_var_indices = uniq_var_indices
    rep = np.argwhere(uniq_var_indices(nmo_, ncore, ncas, mc.frozen))
    rep_i, rep_j = rep[:, 0], rep[:, 1]
    rep_d = deg[rep_i]
    rep_w = np.sqrt(rep_d.astype(float))

    def pack_uniq_var(mat):
        out = np.zeros(len(rep_i))
        for m in range(rep_d.max()):
            sel = rep_d > m
            out[sel] += mat[rep_i[sel] + m, rep_j[sel] + m]
        return out / rep_w

    def unpack_uniq_var(v):
        mat = np.zeros((nmo_, nmo_))
        x = np.asarray(v) / rep_w
        for m in range(rep_d.max()):
            sel = rep_d > m
            mat[rep_i[sel] + m, rep_j[sel] + m] = x[sel]
        return mat - mat.T
    mc.pack_uniq_var, mc.unpack_uniq_var = pack_uniq_var, unpack_uniq_var
    plain_unpack = unpack_uniq_var
    drift = [0.0]

    def update_rotate_matrix(dx, u0=1):
        dr = plain_unpack(dx)
        ds = np.zeros_like(dr)
        for l, blocks in shells_of_l.items():
            for a in blocks:
                for b in blocks:
                    ds[a, b] = np.mean(dr[a, b])      # same m on both sides, elementwise
        drift[0] = max(drift[0], abs(dr - ds).max())
        return np.dot(u0, sla.expm(ds))
    mc.update_rotate_matrix = update_rotate_matrix
    mc.kernel(mo0)
    mo = np.asarray(mc.mo_coeff)
    ci = mc.ci

    # Newton polish.  PySCF stops where the energy no longer changes, which for
    # an atom in a basis with very tight primitives leaves the orbital gradient
    # near 1e-7 and the contraction coefficients good to about six digits.  The
    # radial rotations are few (hundreds), so the orbital Hessian is built
    # column by column from PySCF's own Hessian-vector product and the Newton
    # equations are solved exactly; the CI is redone between steps.  Stops when
    # the gradient is below polish_tol or has stopped falling.
    history = []
    for it in range(max_polish + 1):
        eris = mc.ao2mo(mo)
        e_sa, _, ci = mc.casci(mo, ci, eris)
        d1, d2 = solver.make_rdm12(ci, ncas, nelecas)
        g, _, h_op, _ = mc.gen_g_hop(mo, 1, d1, d2, eris)
        history.append(float(np.linalg.norm(g)))
        if not history[-1] > 0.0:
            break
        if len(history) > 1 and history[-1] > history[-2]:
            mo, ci, e_sa = mo_prev, ci_prev, e_prev          # the last step did not help: take it back
            history.append(history[-2])
            break
        if history[-1] < polish_tol or it == max_polish:
            break
        if len(history) > 2 and history[-1] > 0.5 * history[-2]:
            break
        n = g.size
        H = np.empty((n, n))
        unit = np.zeros(n)
        for k in range(n):
            unit[k] = 1.0
            H[:, k] = h_op(unit)
            unit[k] = 0.0
        w, U = np.linalg.eigh(0.5 * (H + H.T))
        x = -U @ ((U.T @ g) / np.maximum(abs(w), 1e-6))
        if np.linalg.norm(x) > 0.05:
            x *= 0.05 / np.linalg.norm(x)
        mo_prev, ci_prev, e_prev = mo, ci, e_sa
        mo = mc.rotate_mo(mo, mc.update_rotate_matrix(x))
    mc.mo_coeff, mc.ci = mo, ci
    e_sa = float(e_sa)
    report = solver.report
    gnorm = history[-1]
    d1, d2 = solver.make_rdm12(ci, ncas, nelecas)

    # --- read the radial functions off the m-averaged projectors -------------
    S = atom.S
    Cc, Ca = mo[:, :ncore], mo[:, ncore:nocc]
    da, db = solver.make_rdm1s(mc.ci, ncas, nelecas)
    Dc = 2 * Cc @ Cc.T
    Da, Db = Ca @ da @ Ca.T, Ca @ db @ Ca.T
    D = Dc + Da + Db
    vj, vk = atom.jk(D)
    if canon == "mcscf":
        F = atom.h + vj - 0.5 * vk
    elif canon == "roothaan":
        ka, kb = atom.jk(0.5 * Dc + Da)[1], atom.jk(0.5 * Dc + Db)[1]
        F = atom.h + vj + 0.5 * ka - 1.5 * kb
    else:
        raise ValueError("canon must be 'mcscf' or 'roothaan'")
    sph = dict(density=atom.asphericity(D), fock=atom.asphericity(F), projector=0.0)
    Cnew, eps, occs = {}, {}, {}
    for l in sorted(atom.exps):
        ix = atom.idx[l]
        Sl = atom.S_l[l]
        core_l = [s for s in core if parse_shell(s)[1] == l]
        act_l = [s for s in active if parse_shell(s)[1] == l]
        if len(act_l) > 1:
            raise ValueError("more than one active shell of the same l is not supported")
        Fl = atom.rblock(F, l)
        mask = np.zeros(atom.nao, bool)
        mask[ix.ravel()] = True

        def lpart(X):
            return X * mask[:, None]
        Uc, d1_ = _radial_subspace(atom, lpart(Cc), l, len(core_l))
        Ua, d2_ = _radial_subspace(atom, lpart(Ca), l, len(act_l))
        sph["projector"] = max(sph["projector"], d1_, d2_)
        frozen_l = [s for s in core_l + act_l if s in frozen]
        if frozen_l:
            # frozen shells are returned exactly as they came in; what is checked
            # is that the optimiser's spaces still coincide with them
            if not all(s in frozen for s in core_l):
                raise ValueError("freeze all doubly occupied shells of an l or none")
            U0 = np.array([C0[l][:, parse_shell(s)[0] - l - 1] for s in core_l]).T.reshape(Sl.shape[0], len(core_l))
            if len(core_l):
                sv = np.linalg.svd(U0.T @ Sl @ Uc, compute_uv=False)
                sph["projector"] = max(sph["projector"], float(1 - sv.min()))
            Uc = U0
            ec = np.array([c @ Fl @ c for c in Uc.T])
            if act_l and act_l[0] in frozen:
                a0 = C0[l][:, parse_shell(act_l[0])[0] - l - 1][:, None]
                sph["projector"] = max(sph["projector"], float(1 - abs(a0[:, 0] @ Sl @ Ua[:, 0])))
                Ua = a0
        else:
            # canonical doubly occupied shells
            ec, W = np.linalg.eigh(Uc.T @ Fl @ Uc) if len(core_l) else (np.zeros(0), np.zeros((0, 0)))
            Uc = Uc @ W
        # virtuals: complement, canonical in the same operator
        occ = np.hstack([Uc, Ua])
        Q = np.eye(Sl.shape[0]) - occ @ occ.T @ Sl
        w, X = sla.eigh(Q.T @ Sl @ Q, Sl)
        Xv = Q @ X[:, w > 0.5]
        Xv = Xv @ sla.inv(sla.sqrtm(Xv.T @ Sl @ Xv).real)
        ev, W = np.linalg.eigh(Xv.T @ Fl @ Xv)
        Xv = Xv @ W
        # order columns by n: core shells, then the active one, then virtuals,
        # except that an active shell can sit below a core shell in n (never
        # happens with one shell per l above the core, asserted here)
        ns = [parse_shell(s)[0] for s in core_l + act_l]
        assert ns == sorted(ns) and ns == list(range(l + 1, l + 1 + len(ns))), (l, ns)
        Cl = np.hstack([Uc, Ua, Xv])
        for k in range(Cl.shape[1]):
            Cl[:, k] *= radial_sign(atom.exps[l], Cl[:, k], l)
        Cnew[l] = Cl
        ea = [float(Ua[:, 0] @ Fl @ Ua[:, 0])] if act_l else []
        for s, e in zip(core_l + act_l, list(ec) + ea):
            eps[s] = float(e)
        for s in core_l:
            occs[s] = 2.0 * (2 * l + 1)
    for s, t in zip(active, zip(*[x["shell_occupations"] for x in report["terms"]])):
        occs[s] = float(sum(x["weight"] * o for x, o in zip(report["terms"], t)))
        l = parse_shell(s)[1]
        if (abs(occs[s] - 2 * (2 * l + 1)) < 1e-9 and s not in frozen
                and any(parse_shell(c)[1] == l for c in core)):
            # exactly the defect of the tabulated Zn 4s and Xe 5p: a shell that is
            # full in every averaged state can rotate freely into the doubly
            # occupied shells of its l, and nothing fixes which mixture comes out
            raise ValueError("%s is full in every averaged state: list it under 'core', or its "
                             "separation from the doubly occupied shells is arbitrary" % s)

    # --- the energy with the re-symmetrised orbitals --------------------------
    mo_sym, _ = _assemble(atom, Cnew, core, active)
    solver.set_lmat(np.array([mo_sym[:, ncore:nocc].T @ x @ mo_sym[:, ncore:nocc] for x in atom.rxn]))
    e_sym = float(plain_casci(mo_sym)[0])
    report_sym = solver.report
    # the closures above reference mc and mc references them: break the cycle
    # so the integral transforms it holds are released now, not at some later
    # garbage collection
    converged = bool(gnorm < conv_tol_grad)
    mc.casci = mc.update_rotate_matrix = mc.uniq_var_indices = mc.ao2mo = None
    mc.pack_uniq_var = mc.unpack_uniq_var = None
    full_jk = atom.full_jk_calls
    del mc, plain_casci, plain_mask, plain_unpack, h_op, eris
    gc.collect()
    return dict(C=Cnew, core=list(core), active=list(active), e_sa=e_sym, e_sa_pyscf=e_sa,
                resymmetrisation_shift=e_sym - e_sa, converged=converged,
                gradient_norm=gnorm, gradient_history=history, sphericity=sph, step_drift=drift[0],
                nonspherical_jk_calls=full_jk, terms=report_sym["terms"],
                all_terms=report_sym["all_terms"], ndet=report_sym["ndet"],
                orbital_energies=eps, occupations=occs, canon=canon,
                spaces=[dict(nelecas=list(sp["nelecas"]), weight=float(w),
                             limits={k: list(v) for k, v in (sp.get("limits") or {}).items()})
                        for sp, w in zip(spaces, solver.space_weights)],
                frozen=list(frozen))


def closed_shell(atom, core, tol=1e-13, max_cycle=300):
    """Closed-shell Hartree-Fock for a 1S atom, solved in the radial blocks.
    Returns the same dictionary as ``sa_mcscf``."""
    occ = {s: 2.0 * (2 * parse_shell(s)[1] + 1) for s in core}
    C, e = atom.sph_scf(occ, tol=tol, max_cycle=max_cycle, err_tol=1e-12)
    Dl, nshell = {}, {}
    for l in atom.exps:
        nshell[l] = len([s for s in core if parse_shell(s)[1] == l])
        Dl[l] = 2.0 * C[l][:, :nshell[l]] @ C[l][:, :nshell[l]].T
    D = atom.dens(Dl)
    vj, vk = atom.jk(D)
    F = atom.h + vj - 0.5 * vk
    e = 0.5 * float(np.einsum("ij,ji", D, atom.h + F))
    Cnew, eps, gmax = {}, {}, 0.0
    for l in sorted(atom.exps):
        Fl, Sl = atom.rblock(F, l), atom.S_l[l]
        k = nshell[l]
        Fmo = C[l].T @ Fl @ C[l]
        if k and k < Fmo.shape[0]:
            gmax = max(gmax, abs(Fmo[k:, :k]).max())
        eo, W = np.linalg.eigh(Fmo[:k, :k])
        ev, X = np.linalg.eigh(Fmo[k:, k:])
        Cl = np.hstack([C[l][:, :k] @ W, C[l][:, k:] @ X])
        for j in range(Cl.shape[1]):
            Cl[:, j] *= radial_sign(atom.exps[l], Cl[:, j], l)
        Cnew[l] = Cl
        for j in range(k):
            eps[shell_label(j + l + 1, l)] = float(eo[j])
    return dict(C=Cnew, core=list(core), active=[], e_sa=e, e_sa_pyscf=e, resymmetrisation_shift=0.0,
                converged=bool(gmax < 1e-7), gradient_norm=float(gmax),
                sphericity=dict(density=0.0, fock=atom.asphericity(F), projector=0.0), step_drift=0.0,
                terms=[dict(term="1S", k=0, energy=e, weight=1.0, shell_occupations=[], ls_deviation=0.0)],
                all_terms=[], ndet=1, orbital_energies=eps, occupations=occ, canon="mcscf",
                spaces=[], frozen=[])


def _guess_new_shells(atom, C, occ, new_shells, hole):
    """Starting radial functions for shells that are empty in the previous
    step: the lowest virtuals of the previous step's orbitals in the Fock
    operator of the density with one electron taken out of ``hole`` -- an
    improved-virtual-orbital guess, so the new shell starts bound and compact."""
    Dl = {}
    for l in atom.exps:
        Dl[l] = np.zeros_like(atom.S_l[l])
    for s, x in occ.items():
        n, l = parse_shell(s)
        x = x - 1.0 if s == hole else x
        c = C[l][:, n - l - 1]
        Dl[l] += x / (2 * l + 1) * np.outer(c, c)
    D = atom.dens(Dl)
    vj, vk = atom.jk(D)
    F = atom.h + vj - 0.5 * vk
    C = {l: c.copy() for l, c in C.items()}
    for l in sorted({parse_shell(s)[1] for s in new_shells}):
        nocc = len([s for s in occ if parse_shell(s)[1] == l])
        V = C[l][:, nocc:]
        e, W = np.linalg.eigh(V.T @ atom.rblock(F, l) @ V)
        C[l][:, nocc:] = V @ W
    return C


def run_element(Z, exps, hamiltonian, recipe, verbose=0, log=None):
    """Run the steps of one element's recipe.  Returns
    (atom, {shell: radial coefficients over normalised primitives}, [step results])."""
    atom = Atom(Z, exps, hamiltonian, ms2=Z % 2, verbose=verbose)
    C, _ = atom.sph_scf(recipe["guess_occupations"])
    shells, steps, occ = {}, [], dict(recipe["guess_occupations"])
    for i, st in enumerate(recipe["steps"]):
        core, active = list(st["core"]), list(st.get("active", []))
        frozen = list(st.get("frozen", []))
        new = [s for s in core + active if s not in shells]
        if i > 0:
            C = _guess_new_shells(atom, C, occ, new, st["promote_from"])
        if not active:
            res = closed_shell(atom, core)
        else:
            spaces = []
            for sp in st.get("spaces") or [st]:
                terms = sp["terms"]
                if terms != "all":
                    terms = [parse_term(t) + (int(k), float(w)) for t, k, w in terms]
                spaces.append(dict(nelecas=tuple(sp["nelecas"]), targets=terms,
                                   limits=sp.get("limits"), weight=sp.get("weight", 1.0)))
            res = sa_mcscf(atom, C, core, active, spaces=spaces, frozen=frozen,
                           canon=st.get("canon", "mcscf"), verbose=verbose)
        C = res["C"]
        for s in new:
            n, l = parse_shell(s)
            shells[s] = C[l][:, n - l - 1].copy()
        for s in frozen:                               # a frozen shell must come back unchanged
            n, l = parse_shell(s)
            o = abs(shells[s] @ atom.S_l[l] @ C[l][:, n - l - 1])
            res.setdefault("frozen_overlap_defect", 0.0)
            res["frozen_overlap_defect"] = max(res["frozen_overlap_defect"], abs(1 - o))
        occ = res["occupations"]
        res["step"] = i + 1
        steps.append(res)
        if log:
            log("  step %d: E=%.10f conv=%s |g|=%.1e sph=%.1e terms=%s" % (
                i + 1, res["e_sa"], res["converged"], res["gradient_norm"],
                max(res["sphericity"].values()),
                " ".join("%s:%.8f" % (t["term"], t["energy"]) for t in res["terms"])))
    return atom, shells, steps


def compare_with_table(atom, shells, table):
    """table: {shell: coefficients}.  Returns per-shell 1-|<tab|ours>|^2 and,
    per l, the largest sin^2 of the principal angles between the tabulated and
    the computed span (all shells of that l present in both)."""
    out = dict(shells={}, spans={})
    for lab, c in table.items():
        if lab not in shells:
            continue
        l = parse_shell(lab)[1]
        S = atom.S_l[l]
        o = (c @ S @ shells[lab]) / np.sqrt((c @ S @ c) * (shells[lab] @ S @ shells[lab]))
        out["shells"][lab] = dict(defect=float(1 - o * o), sign=int(np.sign(o)),
                                  table_norm_defect=float(c @ S @ c - 1))
    for l in sorted(atom.exps):
        labs = [s for s in table if parse_shell(s)[1] == l and s in shells]
        if not labs:
            continue
        S = atom.S_l[l]
        A = np.array([table[s] for s in labs]).T
        B = np.array([shells[s] for s in labs]).T
        half = sla.sqrtm(S).real

        def orth(X):
            q, _ = np.linalg.qr(half @ X)
            return q
        sv = np.linalg.svd(orth(A).T @ orth(B), compute_uv=False)
        G = A.T @ S @ A
        d = np.sqrt(np.diag(G))
        G = G / np.outer(d, d)
        out["spans"][LCHAR[l]] = dict(shells=labs, max_sin2=float(1 - sv.min() ** 2),
                                      table_max_offdiag_overlap=float(abs(G - np.eye(len(labs))).max()))
    return out


# ----------------------------------------------------------------------------
# step two by a second route: an eigenvalue problem
# ----------------------------------------------------------------------------
def frozen_shell_eigen(atom, C, core, active, new_shells, spaces, max_iter=20, tol=1e-12):
    """The shells that step two optimises, without an orbital optimiser.

    When everything else is frozen and a new shell holds at most one electron
    in every determinant, the averaged energy is a *quadratic form* in that
    shell's radial function,

        E(c) = E0 + c^T A c,
        A = sum_mm' [ g_mm' f + sum_ab G_{m m' a b} J[ab] + 1/2 sum_ab X_{m a m' b} K[ab] ]_{mm'},

    with f the Fock operator of the frozen core, (g, G) the averaged one- and
    two-particle density matrices and a, b the other active orbitals.  The
    optimal shell is the lowest eigenvector of A in the space orthogonal to the
    frozen shells of the same l.  The density matrices depend on the radial
    functions only if the CI coefficients do, so the solve is repeated until
    they stop changing (one pass when every L-S symmetry of the space is
    averaged with one weight).

    Uses the CI of ``TermFCI`` and PySCF's J/K only: no CASSCF.  Returns
    {shell: (radial vector, eigenvalue)} and the number of passes.
    """
    from pyscf import ao2mo
    C = {l: c.copy() for l, c in C.items()}
    ncore = sum(2 * parse_shell(s)[1] + 1 for s in core)
    ncas = sum(2 * parse_shell(s)[1] + 1 for s in active)
    off, p = {}, 0
    for s in active:
        d = 2 * parse_shell(s)[1] + 1
        off[s] = (p, p + d)
        p += d
    solvers = []
    for sp in spaces:
        groups = [off[s] for s in active]
        lims = [tuple((sp.get("limits") or {}).get(s, (0, 2 * (off[s][1] - off[s][0])))) for s in active]
        solvers.append(TermFCI(atom.mol, ncas, tuple(sp["nelecas"]), groups, lims, sp["targets"]))
    solver = MultiSpaceFCI(solvers, [sp.get("weight", 1.0) for sp in spaces])
    out, last = {}, None
    for it in range(max_iter):
        mo, tags = _assemble(atom, C, core, active)
        Cc, Ca = mo[:, :ncore], mo[:, ncore:ncore + ncas]
        Dc = 2 * Cc @ Cc.T
        vj, vk = atom.jk(Dc)
        f = atom.h + vj - 0.5 * vk
        e_core = 0.5 * np.einsum("ij,ji", Dc, atom.h + f)
        h1 = Ca.T @ f @ Ca
        h2 = ao2mo.kernel(atom.eri, Ca)
        solver.set_lmat(np.array([Ca.T @ x @ Ca for x in atom.rxn]))
        e_sa, ci = solver.kernel(h1, h2, ncas, None, ecore=e_core)
        g1, g2 = solver.make_rdm12(ci, ncas, None)
        vec = np.concatenate([C[parse_shell(s)[1]][:, parse_shell(s)[0] - parse_shell(s)[1] - 1] for s in new_shells])
        if last is not None and abs(abs(vec) - abs(last)).max() < tol:
            break
        last = vec
        for s in new_shells:
            n, l = parse_shell(s)
            p0, p1 = off[s]
            others = [i for i in range(ncas) if not p0 <= i < p1]
            if abs(g2[p0:p1, p0:p1, p0:p1, p0:p1]).max() > 1e-12:
                raise ValueError("%s holds two electrons in some determinant: not a quadratic form" % s)
            dms = []
            for m in range(p1 - p0):
                for m2 in range(p1 - p0):
                    a, b = p0 + m, p0 + m2
                    GJ = g2[a, b][np.ix_(others, others)]
                    # the four exchange-type placements of the two shell indices
                    GX = (g2[a, :, b, :] + g2[a, :, :, b] + g2[:, a, b, :] + g2[:, a, :, b])[np.ix_(others, others)]
                    Co = Ca[:, others]
                    dms.append(Co @ GJ @ Co.T)
                    dms.append(Co @ GX @ Co.T)
            vjs, vks = scf.hf.dot_eri_dm(atom.eri, np.array(dms), hermi=0)
            ix = atom.idx[l]
            A = np.zeros_like(atom.S_l[l])
            k = 0
            for m in range(p1 - p0):
                for m2 in range(p1 - p0):
                    blk = np.ix_(ix[:, m], ix[:, m2])
                    A += g1[p0 + m, p0 + m2] * f[blk] + vjs[k][blk] + 0.5 * vks[k + 1][blk]
                    k += 2
            A = 0.5 * (A + A.T)
            Sl = atom.S_l[l]
            nfro = n - l - 1                                 # shells of this l below the new one
            U = C[l][:, :nfro]
            Q = np.eye(Sl.shape[0]) - U @ U.T @ Sl
            w, X = sla.eigh(Q.T @ Sl @ Q, Sl)
            V = Q @ X[:, w > 0.5]
            V = V @ sla.inv(sla.sqrtm(V.T @ Sl @ V).real)
            ev, W = np.linalg.eigh(V.T @ A @ V)
            Vn = V @ W
            for j in range(Vn.shape[1]):
                Vn[:, j] *= radial_sign(atom.exps[l], Vn[:, j], l)
            C[l] = np.hstack([U, Vn])
            out[s] = (C[l][:, nfro].copy(), float(ev[0]))
    return out, it + 1, float(e_sa), C


def embed(C_old, exps_old, exps_new, S_new):
    """Radial orbitals of a primitive set inside a larger one: the occupied-like
    leading columns keep their coefficients (zero on the added functions), the
    rest is an orthonormal completion.  Returns {l: square matrix}; an l absent
    from the old set gets a Loewdin-orthonormal basis."""
    out = {}
    for l, en in exps_new.items():
        Sl = S_new[l]
        if l not in exps_old:
            w, U = np.linalg.eigh(Sl)
            out[l] = U @ np.diag(w ** -0.5) @ U.T
            continue
        pos = [int(np.argmin(abs(en - x))) for x in exps_old[l]]
        assert all(abs(en[p] - x) <= 1e-12 * x for p, x in zip(pos, exps_old[l]))
        E = np.zeros((len(en), len(exps_old[l])))
        for j, p in enumerate(pos):
            E[p, j] = 1.0
        U = E @ C_old[l]
        Q = np.eye(len(en)) - U @ U.T @ Sl
        w, X = sla.eigh(Q.T @ Sl @ Q, Sl)
        V = Q @ X[:, w > 0.5]
        V = V @ sla.inv(sla.sqrtm(V.T @ Sl @ V).real)
        out[l] = np.hstack([U, V])
    return out
