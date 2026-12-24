"""Cheap, controlled estimates of what one more primitive is worth.

Schoendorff et al. (J. Phys. Chem. A 121, 3588 (2017), section 2.2) extend
the well-tempered sets with tight functions until the atomic energy moves by
less than 1 microhartree, and with diffuse p and d functions until the
energies of the promoted states do.  Repeating a full atomic calculation for
every candidate exponent of every element is hours of integral evaluation, so
the two questions are answered here from quantities that need only the
integrals that involve the *added* functions:

``tight``    the change of the ground-state energy, to second order in the
             change of the density: the X2C core Hamiltonian is rebuilt in the
             enlarged basis (it changes for every function, not only the new
             one), the Coulomb and exchange potentials of the converged
             density are extended to the new functions, and the energy change
             is  E[D; h_ext] - E[D; h] + sum_i n_i (eps_i' - eps_i).

``shell``    for a shell that step two of the recipe optimises with everything
             else frozen, the averaged energy is a quadratic form in the
             shell's radial function (see ``aambs_atom.frozen_shell_eigen``),
             so its optimum in the enlarged basis is one eigenvalue problem
             and the energy change is exact for the frozen core.

Both were checked against full calculations: the tight gain for argon is
-5.940e-4 hartree against -5.941e-4 from two SCFs and for krypton -2.223e-4
against -2.223e-4; the step-two gain for the lithium 2p is -2.8617e-6 against
-2.8616e-6 from two CASSCFs, with the optimal 2p identical to 1e-15.
"""
import numpy as np
import scipy.linalg as sla
from pyscf import gto, scf

from aambs_atom import TermFCI, parse_shell, TERM_L


class Extended:
    """The atom of ``base`` (an aambs_atom.Atom) with extra primitives appended.

    extra : {l: [exponents]}.  Only integrals with at least one new function
    are computed; the potentials of densities that live in the old basis are
    assembled from those and the base atom's own.
    """

    def __init__(self, base, extra):
        self.base = base
        self.extra = {int(l): [float(x) for x in e] for l, e in extra.items() if len(e)}
        old = [[l, [float(x), 1.0]] for l in sorted(base.exps) for x in base.exps[l]]
        new = [[l, [x, 1.0]] for l in sorted(self.extra) for x in self.extra[l]]
        # PySCF sorts the shells of an atom by angular momentum, so the new
        # functions go on a ghost centre at the nucleus: that keeps the old
        # basis as the leading block and the new shells contiguous.
        if new:
            ghost = "ghost-" + base.symbol
            self.mol = gto.M(atom=[[base.symbol, (0, 0, 0)], [ghost, (0, 0, 0)]],
                             basis={base.symbol: old, ghost: new},
                             spin=base.mol.spin, symmetry=False, cart=False, verbose=0)
        else:
            self.mol = gto.M(atom="%s 0 0 0" % base.symbol, basis={base.symbol: old},
                             spin=base.mol.spin, symmetry=False, cart=False, verbose=0)
        mol = self.mol
        self.n_old, self.nao = base.nao, mol.nao
        self.nbas_old = base.mol.nbas
        ao_loc = mol.ao_loc_nr()
        self.exps, self.idx = {}, {}
        for l in sorted(set(base.exps) | set(self.extra)):
            sh = [i for i in range(mol.nbas) if mol.bas_angular(i) == l]
            self.idx[l] = np.array([np.arange(ao_loc[i], ao_loc[i + 1]) for i in sh])
            self.exps[l] = np.array([mol.bas_exp(i)[0] for i in sh])
        mf = scf.RHF(mol)
        if base.hamiltonian == "sfx2c1e":
            mf = mf.sfx2c1e()
        self.S = mol.intor("int1e_ovlp")
        self.h = self.sph_part(mf.get_hcore())
        self.S_l = {l: self.rblock(self.S, l) for l in self.exps}
        self.rxn = mol.intor("int1e_cg_irxp", comp=3)

    rblock = lambda self, M, l: sum(M[np.ix_(self.idx[l][:, m], self.idx[l][:, m])]
                                    for m in range(2 * l + 1)) / (2 * l + 1)

    def sph_part(self, M):
        R = np.zeros_like(M)
        for l in self.exps:
            B = self.rblock(M, l)
            for m in range(2 * l + 1):
                R[np.ix_(self.idx[l][:, m], self.idx[l][:, m])] = B
        return R

    def jk(self, dms):
        """J and K, in the enlarged basis, of densities given in the old basis
        (they vanish on the new functions).  dms: (k, n_old, n_old), any symmetry."""
        dms = np.asarray(dms)
        single = dms.ndim == 2
        dms = dms.reshape(-1, self.n_old, self.n_old)
        # the old-basis block does not depend on what was added: computed once
        # per set of densities and kept on the base atom
        cache = self.base.__dict__.setdefault("_probe_jk_cache", {})
        key = hash(dms.tobytes())
        if key not in cache:
            if len(cache) > 4:
                cache.clear()
            cache[key] = scf.hf.dot_eri_dm(self.base.eri, dms, hermi=0)
        vj0, vk0 = cache[key]
        no, n = self.n_old, self.nao
        vj = np.zeros((len(dms), n, n))
        vk = np.zeros((len(dms), n, n))
        vj[:, :no, :no], vk[:, :no, :no] = vj0, vk0
        # Integrals with a new function are made one new shell at a time and
        # contracted at once: kept whole they are several GB for a heavy atom.
        mol, nbo = self.mol, self.nbas_old
        k = len(dms)
        flat = dms.reshape(k, no * no).T
        ao_loc = mol.ao_loc_nr()
        for sh in range(nbo, mol.nbas):
            a0, a1 = ao_loc[sh], ao_loc[sh + 1]
            na = a1 - a0
            # vj[a, b] = sum (a b | l s) D_ls
            i_j = mol.intor("int2e", shls_slice=(sh, sh + 1, 0, mol.nbas, 0, nbo, 0, nbo))
            row = (i_j.reshape(na * n, no * no) @ flat).T.reshape(k, na, n)
            vj[:, a0:a1, :] = row
            vj[:, :no, a0:a1] = row[:, :, :no].transpose(0, 2, 1)
            del i_j
            # vk[a, b] = sum (a l | b s) D_ls;  vk[b, a] = sum (b l | a s) D_ls = sum (a s | b l) D_ls
            i_k = mol.intor("int2e", shls_slice=(sh, sh + 1, 0, nbo, 0, mol.nbas, 0, nbo))    # (a l | b s)
            m = np.ascontiguousarray(i_k.transpose(0, 2, 1, 3)).reshape(na * n, no * no)
            vk[:, a0:a1, :] = (m @ flat).T.reshape(k, na, n)
            m = np.ascontiguousarray(i_k[:, :, :no, :].transpose(2, 0, 3, 1)).reshape(no * na, no * no)
            vk[:, :no, a0:a1] = (m @ flat).T.reshape(k, no, na)
            del i_k, m
        return (vj[0], vk[0]) if single else (vj, vk)

    def lift(self, M):
        """An old-basis matrix padded with zeros."""
        out = np.zeros((self.nao, self.nao))
        out[:self.n_old, :self.n_old] = M
        return out

    def lift_radial(self, c, l):
        """An old-basis radial vector in the enlarged radial basis of l."""
        out = np.zeros(len(self.exps[l]))
        if l in self.base.exps:
            out[:len(c)] = c
        return out


def tight_gain(base, C, occ, extra):
    """Second-order estimate of E(enlarged) - E(base) for the spherically
    averaged SCF solution (C, occ) of ``base.sph_scf``.  Negative = lower."""
    ext = Extended(base, extra)
    Dl = {}
    for s, x in occ.items():
        n, l = parse_shell(s)
        c = C[l][:, n - l - 1]
        Dl[l] = Dl.get(l, 0) + x / (2 * l + 1) * np.outer(c, c)
    D = base.dens(Dl)
    vj, vk = ext.jk(D)
    G = vj - 0.5 * vk
    De = ext.lift(D)
    F = ext.h + G
    e_fixed = np.einsum("ij,ji", De, ext.h) + 0.5 * np.einsum("ij,ji", De, G)
    vj0, vk0 = base.jk(D)
    e_base = np.einsum("ij,ji", D, base.h) + 0.5 * np.einsum("ij,ji", D, vj0 - 0.5 * vk0)
    relax = 0.0
    for l in ext.exps:
        shells = sorted(parse_shell(s)[0] for s in occ if parse_shell(s)[1] == l)
        if not shells:
            continue
        Fl = ext.rblock(F, l)
        ev = sla.eigh(Fl, ext.S_l[l], eigvals_only=True)
        for k, n in enumerate(shells):
            c = ext.lift_radial(C[l][:, n - l - 1], l)
            relax += occ["%d%s" % (n, "spdf"[l])] * (ev[k] - c @ Fl @ c)
    return float(e_fixed - e_base + relax)


def symmetry_averaged_rdms(mol, norb, nelec, groups, limits, lmat):
    """One- and two-particle density matrices of the equal-weight-per-term
    average over a whole occupation-restricted determinant space.  When every
    L-S symmetry is averaged with one weight these are fixed by symmetry, so
    no Hamiltonian is needed: the space is split by L^2 and S^2 alone.
    Returns (g1, g2, [(term label, number of terms)])."""
    from pyscf.fci import direct_spin1
    fc = TermFCI(mol, norb, nelec, groups, limits, "all")
    fc.set_lmat(lmat)
    w, V = np.linalg.eigh(fc.A_L2 * fc._L2 + fc.B_S2 * fc._S2)
    l2 = np.einsum("ij,ij->j", V, fc._L2 @ V)
    s2 = np.einsum("ij,ij->j", V, fc._S2 @ V)
    blocks, start = [], 0
    for i in range(1, fc.ndet + 1):
        if i == fc.ndet or abs(w[i] - w[i - 1]) > 1e-8:
            g = np.arange(start, i)
            L = int(round(0.5 * (-1 + np.sqrt(1 + 4 * l2[g].mean()))))
            mult = int(round(np.sqrt(1 + 4 * s2[g].mean())))
            assert len(g) % (2 * L + 1) == 0
            blocks.append((g, L, mult, len(g) // (2 * L + 1)))
            start = i
    nterm = sum(b[3] for b in blocks)
    g1 = g2 = 0
    for g, L, mult, k in blocks:
        for i in g:
            a, b = direct_spin1.make_rdm12(fc._vec(V[:, i]), norb, fc.nelec)
            wt = 1.0 / (nterm * (2 * L + 1))
            g1, g2 = g1 + wt * a, g2 + wt * b
    return g1, g2, [("%d%s" % (m, TERM_L[L]), k) for _, L, m, k in blocks]


def shell_optimum(base, C, core, active, shell, nelec, limits, extra):
    """Lowest value of the quadratic form of ``shell`` (see module docstring)
    in the basis enlarged by ``extra``, with the core and the other active
    shells frozen at the base-basis radial functions C.

    Returns (eigenvalue per electron-weighted term, radial vector, exponents,
    occupation of the shell in the average).  Differences of the first number
    between two ``extra`` sets are differences of the energy of the terms that
    occupy the shell.
    """
    ext = Extended(base, extra)
    n, l = parse_shell(shell)
    # an active shell whose angular momentum has no primitives yet (the other
    # new shell of an s-block atom) is left out: it is empty in every
    # determinant that occupies this one, and the terms that remain keep equal
    # weights, so the value returned (per electron in the shell) is unchanged
    for s in active:
        if s != shell and parse_shell(s)[1] not in ext.exps:
            if limits.get(s, (0, 0))[0] != 0:
                raise ValueError("%s must be occupied but has no primitives" % s)
    active = [s for s in active if s == shell or parse_shell(s)[1] in ext.exps]
    off, p, cols = {}, 0, []
    model = {}
    for s in active:
        ns, ls = parse_shell(s)
        d = 2 * ls + 1
        off[s] = (p, p + d)
        p += d
        if s == shell:
            c = np.zeros(len(ext.exps[ls]))
            c[np.argsort(ext.exps[ls])[len(c) // 2]] = 1.0       # any normalised radial function
        else:
            c = ext.lift_radial(C[ls][:, ns - ls - 1], ls)
        model[s] = c
        blk = np.zeros((ext.nao, d))
        for m in range(d):
            blk[ext.idx[ls][:, m], m] = c
        cols.append(blk)
    Cm = np.hstack(cols)
    ncas = p
    groups = [off[s] for s in active]
    lims = [tuple(limits.get(s, (0, 2 * (off[s][1] - off[s][0])))) for s in active]
    g1, g2, terms = symmetry_averaged_rdms(ext.mol, ncas, tuple(nelec), groups, lims,
                                          np.array([Cm.T @ x @ Cm for x in ext.rxn]))
    p0, p1 = off[shell]
    occ_shell = float(np.trace(g1[p0:p1, p0:p1]))
    if abs(g2[p0:p1, p0:p1, p0:p1, p0:p1]).max() > 1e-12:
        raise ValueError("%s is doubly occupied somewhere: not a quadratic form" % shell)
    others = [i for i in range(ncas) if not p0 <= i < p1]
    # frozen orbitals live in the old basis
    Cc = np.hstack([base.expand(C[parse_shell(s)[1]][:, parse_shell(s)[0] - parse_shell(s)[1] - 1],
                                parse_shell(s)[1]) for s in core]) if core else np.zeros((base.nao, 0))
    Co = Cm[:base.nao, others]
    dms = [2 * Cc @ Cc.T]
    for m in range(p1 - p0):
        for m2 in range(p1 - p0):
            a, b = p0 + m, p0 + m2
            GJ = g2[a, b][np.ix_(others, others)]
            GX = (g2[a, :, b, :] + g2[a, :, :, b] + g2[:, a, b, :] + g2[:, a, :, b])[np.ix_(others, others)]
            dms += [Co @ GJ @ Co.T, Co @ GX @ Co.T]
    vj, vk = ext.jk(np.array(dms))
    f = ext.h + vj[0] - 0.5 * vk[0]
    ix = ext.idx[l]
    A = np.zeros_like(ext.S_l[l])
    k = 1
    for m in range(p1 - p0):
        for m2 in range(p1 - p0):
            blk = np.ix_(ix[:, m], ix[:, m2])
            A += g1[p0 + m, p0 + m2] * f[blk] + vj[k][blk] + 0.5 * vk[k + 1][blk]
            k += 2
    A = 0.5 * (A + A.T)
    Sl = ext.S_l[l]
    nfro = n - l - 1
    U = np.array([ext.lift_radial(C[l][:, j], l) for j in range(nfro)]).T.reshape(Sl.shape[0], nfro)
    Q = np.eye(Sl.shape[0]) - U @ U.T @ Sl
    w, X = sla.eigh(Q.T @ Sl @ Q, Sl)
    V = Q @ X[:, w > 0.5]
    V = V @ sla.inv(sla.sqrtm(V.T @ Sl @ V).real)
    ev, W = np.linalg.eigh(V.T @ A @ V)
    return float(ev[0] / occ_shell), V @ W[:, 0], ext.exps[l].copy(), occ_shell, terms
