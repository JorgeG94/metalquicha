"""Correlated atomic natural orbitals over the AAMBS primitives (prototype of "cAAMBS").

Everything here is for a single free atom, Z = 1..18, nonrelativistic.

Pipeline
--------
1. reference shells: the tabulated AAMBS radial functions (aambs.json), or a
   term-averaged SCF recomputed here (`scf_reference`) when the s/p primitive
   set differs from the tabulated one.
2. augmented primitive set: tabulated primitives plus even-tempered correlating
   functions (`correlating_exponents`).
3. orbital basis: exactly spherical orbitals radial(l,k) x Y_lm; the occupied
   shells are the reference shells, the rest of each l-block is the
   orthogonal complement, ordered by an m-averaged Fock operator.
4. correlated one-particle density by a named route (`run_route`), from one
   M_L/M_S component of the ground term (a single real determinant for UCC/UCI/
   UMP2; the lowest high-spin root for FCI).
5. spherical average: D_l[i,j] = 1/(2l+1) sum_m D[(i,m),(j,m)], which is the
   SO(3) average and therefore the equal-weight average over the M_L components
   of the term. Diagonalise per l (`natural_shells`).
"""
import numpy as np
import scipy.linalg as sla
from pyscf import scf, mcscf, cc, ci, mp, fci, ao2mo
from aambs_io import (aambs_shells, build_atom, ao_index, radial_overlap,
                      even_tempered_ratio)


# ---------------------------------------------------------------- configuration
def config(Z):
    """Ground configuration of the neutral atom, Z<=18.
    ns_closed: closed s shells; s_open: 0/1; np_closed: closed (core) p shells;
    n_p: electrons in the valence p shell (0..6); spin: 2S;
    ncore_shells: {l: number of chemical-core shells}."""
    if Z <= 2:
        return dict(ns_closed=Z // 2, s_open=Z % 2, np_closed=0, n_p=0, has_p=False, spin=Z % 2,
                    ncore_shells={0: 0})
    if Z <= 4:
        return dict(ns_closed=1 + (Z - 2) // 2, s_open=(Z - 2) % 2, np_closed=0, n_p=0, has_p=False,
                    spin=(Z - 2) % 2, ncore_shells={0: 1})
    if Z <= 10:
        npel = Z - 4
        return dict(ns_closed=2, s_open=0, np_closed=0, n_p=npel, has_p=True,
                    spin=npel if npel <= 3 else 6 - npel, ncore_shells={0: 1, 1: 0})
    if Z <= 12:
        return dict(ns_closed=2 + (Z - 10) // 2, s_open=(Z - 10) % 2, np_closed=1, n_p=0, has_p=True,
                    spin=(Z - 10) % 2, ncore_shells={0: 2, 1: 1})
    npel = Z - 12
    return dict(ns_closed=3, s_open=0, np_closed=1, n_p=npel, has_p=True,
                spin=npel if npel <= 3 else 6 - npel, ncore_shells={0: 2, 1: 1})


def p_open_occ(n_p):
    """alpha/beta occupation of the (px,py,pz) components of the valence p shell in the
    reference determinant (a pure ground-term component in real orbitals)."""
    a = {0: [0, 0, 0], 1: [0, 0, 1], 2: [1, 1, 0], 3: [1, 1, 1], 4: [1, 1, 1], 5: [1, 1, 1], 6: [1, 1, 1]}[n_p]
    b = {0: [0, 0, 0], 1: [0, 0, 0], 2: [0, 0, 0], 3: [0, 0, 0], 4: [0, 0, 1], 5: [1, 1, 0], 6: [1, 1, 1]}[n_p]
    return a, b


# ---------------------------------------------------------------- primitives
def sequence(ex):
    """(alpha0, beta) of an even-tempered list; alpha_k = alpha0*beta**k, k=0 the most diffuse tabulated."""
    beta, spread = even_tempered_ratio(ex)
    return float(ex[0]), beta


def r2_of_shell(coef, ex, l):
    """<r^2> of a contracted radial shell over normalised primitives of angular momentum l."""
    a = ex[:, None]
    b = ex[None, :]
    S = (2 * np.sqrt(a * b) / (a + b)) ** (l + 1.5)
    R2 = S * (2 * l + 3) / (2 * (a + b))
    return float(coef @ R2 @ coef / (coef @ S @ coef))


def correlating_exponents(seq, r2_target, lc, nlo, nhi):
    """Members of the geometric sequence (alpha0, beta) around the member nearest (in log) to
    alpha_c = (2 lc + 3)/(4 <r^2>), the exponent of a single Gaussian of angular momentum lc with the
    target <r^2>; nlo more diffuse and nhi tighter members are added.
    Returns exponents (diffuse->tight) and k_c."""
    a0, beta = seq
    ac = (2 * lc + 3) / (4 * r2_target)
    kc = int(np.round(np.log(ac / a0) / np.log(beta)))
    ks = np.arange(kc - nlo, kc + nhi + 1)
    return a0 * beta ** ks.astype(float), kc


# ---------------------------------------------------------------- SCF reference
def _radial_from_mo(c, idx, Sl):
    best = None
    for l in idx:
        M = np.array([c[ix] for ix in idx[l]])
        w = float(np.einsum('im,ij,jm->', M, Sl[l], M))
        if best is None or w > best[1]:
            best = (l, w, M)
    l, w, M = best
    u, s, vt = np.linalg.svd(M, full_matrices=False)
    return l, w, u[:, 0] * s[0]


def scf_reference(Z, prims, verbose=0):
    """Term-averaged SCF in the s(,p) primitives `prims` ({0: ex, 1: ex}).
    ROHF, then (for p^1,p^2,p^4,p^5) CASSCF(n_p, 3) at high spin, state-averaged with
    equal weights over the three M_L components of the ground term.
    Returns ({l: [radial coeff vectors, canonical order]}, energy)."""
    cf = config(Z)
    pr = {l: prims[l] for l in prims if l == 0 or (l == 1 and cf['has_p'])}
    mol = build_atom(Z, pr, spin=cf['spin'])
    mf = scf.ROHF(mol)
    mf.conv_tol = 1e-13
    mf.conv_tol_grad = 1e-9
    mf.max_cycle = 200
    mf.kernel()
    assert mf.converged
    idx, nao = ao_index(pr)
    Sl = radial_overlap(mol, pr)
    C, e = mf.mo_coeff, mf.e_tot
    nocc = int((mf.mo_occ > 0).sum())
    if cf['n_p'] in (1, 2, 4, 5):
        mc = mcscf.CASSCF(mf, 3, cf['n_p']).state_average_([1. / 3] * 3)
        mc.conv_tol = 1e-12
        mc.conv_tol_grad = 1e-7
        mc.max_cycle_macro = 300
        mc.kernel()
        if not mc.converged:
            mc.conv_tol = 1e-10
            mc.conv_tol_grad = 1e-6
            mc.kernel(mc.mo_coeff, mc.ci)
        assert mc.converged
        assert np.ptp(mc.e_states) < 1e-8, mc.e_states
        C, e = mc.mo_coeff, mc.e_tot
        nocc = mc.ncore + 3
    shells = {}
    for k in range(nocc):
        l, w, r = _radial_from_mo(C[:, k], idx, Sl)
        assert abs(w - 1) < 1e-6, (k, l, w)
        lst = shells.setdefault(l, [])
        if not any(abs(abs(r @ Sl[l] @ q) - 1) < 1e-6 for q in lst):
            lst.append(r)
    for l in shells:
        for q in shells[l]:
            if q[np.argmax(abs(q))] < 0:
                q *= -1
    return shells, float(e)


def table_reference(Z):
    sh, nc, nv = aambs_shells(Z)
    prims = {l: sh[l][0] for l in sh}
    shells = {l: [co.copy() for (n, co) in sorted(sh[l][1], key=lambda t: t[0])] for l in sh}
    return prims, shells


# ---------------------------------------------------------------- orbital basis
class AtomBasis:
    """Spherical orbital basis in an augmented primitive set.

    prims  : {l: exponents}
    shells : {l: [radial coefficient vectors over prims[l]]}, the reference (occupied) shells in
             canonical order (1s,2s,.. ; 2p,3p,..).
    """

    def __init__(self, Z, prims, shells, keep=None, max_orb=None, config_of=None, drop_eps=None):
        """keep: optional {l: matrix of radial columns}; the correlating space of that l is restricted to
        span(keep[l]) projected off the reference shells (an l absent from keep is dropped entirely).
        max_orb: drop whole virtual shells of highest m-averaged Fock energy until the number of
        orbitals outside the chemical core is <= max_orb. Dropped orbitals are frozen virtuals."""
        self.keep = keep
        self.max_orb = max_orb
        # drop_eps: {l: threshold}; virtual shells of that l with m-averaged Fock energy above it are frozen
        self.drop_eps = drop_eps
        self.Z = Z
        # config_of: take the electron configuration of element config_of (an isoelectronic ion of Z)
        self.nel = config_of if config_of is not None else Z
        self.cf = config(self.nel)
        self.prims = {l: np.asarray(prims[l], float) for l in sorted(prims)}
        self.mol = build_atom(Z, self.prims, spin=self.cf['spin'], charge=Z - self.nel)
        self.idx, self.nao = ao_index(self.prims)
        self.Sl = radial_overlap(self.mol, self.prims)
        self.S = self.mol.intor('int1e_ovlp')
        self.shells = {l: [np.asarray(v, float) for v in shells.get(l, [])] for l in self.prims}
        # symmetric re-orthonormalisation of the reference shells (the table is good to ~1e-9)
        self.ref_orth_defect = 0.0
        for l in self.shells:
            if self.shells[l]:
                R = np.array(self.shells[l]).T
                G = R.T @ self.Sl[l] @ R
                self.ref_orth_defect = max(self.ref_orth_defect, float(abs(G - np.eye(len(G))).max()))
                R = R @ sla.inv(sla.sqrtm(G).real)
                self.shells[l] = [R[:, k] for k in range(R.shape[1])]
        self._build()

    def _det_occ(self):
        cf = self.cf
        occ = {}
        for k in range(len(self.shells[0])):
            occ[(0, k, 0)] = (1, 1 if k < cf['ns_closed'] else 0)
        if cf['has_p'] and 1 in self.shells:
            for k in range(len(self.shells[1])):
                if k < cf['np_closed']:
                    a, b = [1, 1, 1], [1, 1, 1]
                else:
                    a, b = p_open_occ(cf['n_p'])
                for m in range(3):
                    occ[(1, k, m)] = (a[m], b[m])
        return occ

    def _build(self):
        mol, nao = self.mol, self.nao
        occ = self._det_occ()
        cols_a, cols_b = [], []
        for (l, k, m), (oa, ob) in occ.items():
            v = np.zeros(nao)
            for i, ix in enumerate(self.idx[l]):
                v[ix[m]] = self.shells[l][k][i]
            if oa:
                cols_a.append(v)
            if ob:
                cols_b.append(v)
        Da = sum(np.outer(v, v) for v in cols_a)
        Db = sum(np.outer(v, v) for v in cols_b) if cols_b else np.zeros((nao, nao))
        self.dm_ref = (Da, Db)
        h = mol.intor('int1e_kin') + mol.intor('int1e_nuc')
        self.hcore = h
        vj, vk = scf.hf.get_jk(mol, np.array([Da, Db]))
        Fa = h + vj[0] + vj[1] - vk[0]
        Fb = h + vj[0] + vj[1] - vk[1]
        self.e_ref = float(np.einsum('ij,ji->', h, Da + Db) + 0.5 * np.einsum('ij,ji->', vj[0] + vj[1], Da + Db)
                           - 0.5 * np.einsum('ij,ji->', vk[0], Da) - 0.5 * np.einsum('ij,ji->', vk[1], Db))
        Fav = 0.5 * (Fa + Fb)
        self.R, self.eps, self.nkept = {}, {}, {}
        for l in self.prims:
            n = len(self.prims[l])
            Fl = np.zeros((n, n))
            for m in range(2 * l + 1):
                ii = [ix[m] for ix in self.idx[l]]
                Fl += Fav[np.ix_(ii, ii)]
            Fl /= (2 * l + 1)
            Sl = self.Sl[l]
            occs = np.array(self.shells[l]).T if self.shells[l] else np.zeros((n, 0))
            X = sla.inv(sla.sqrtm(Sl).real)
            P = np.eye(n) - X.T @ Sl @ occs @ occs.T @ Sl @ X
            w, U = np.linalg.eigh(P)
            Q = X @ U[:, w > 0.5]
            assert Q.shape[1] == n - occs.shape[1]
            nkeep = Q.shape[1]
            if self.keep is not None:
                K = np.asarray(self.keep[l]) if l in self.keep else np.zeros((n, 0))
                Kp = Q.T @ Sl @ K            # components in the complement
                nk = max(0, K.shape[1] - occs.shape[1]) if K.shape[1] else 0
                u, sv, vt = np.linalg.svd(Kp, full_matrices=True) if K.shape[1] else (np.eye(Q.shape[1]), [], None)
                Q = Q @ u                     # first nk columns span the kept correlating space
                nkeep = nk
            ev = np.zeros(Q.shape[1])
            for sl_ in (slice(0, nkeep), slice(nkeep, Q.shape[1])):
                if sl_.stop > sl_.start:
                    e_, V = np.linalg.eigh(Q[:, sl_].T @ Fl @ Q[:, sl_])
                    Q[:, sl_] = Q[:, sl_] @ V
                    ev[sl_] = e_
            self.R[l] = np.hstack([occs, Q])
            eo = np.array([occs[:, k] @ Fl @ occs[:, k] for k in range(occs.shape[1])])
            self.eps[l] = np.concatenate([eo, ev])
            self.nkept[l] = occs.shape[1] + nkeep
            assert np.allclose(self.R[l].T @ Sl @ self.R[l], np.eye(n), atol=1e-7)
        labels = [(l, k, m) for l in self.prims for k in range(len(self.prims[l])) for m in range(2 * l + 1)]
        ncs = self.cf['ncore_shells']

        def key(lab):
            l, k, m = lab
            is_core = k < ncs.get(l, 0)
            is_occ_shell = k < len(self.shells[l])
            return (0 if is_core else (1 if is_occ_shell else 2), self.eps[l][k] if not is_occ_shell else 0.0,
                    l, k, m)
        if self.drop_eps is not None:
            for l, thr in self.drop_eps.items():
                while self.nkept[l] > len(self.shells[l]) and self.eps[l][self.nkept[l] - 1] > thr:
                    self.nkept[l] -= 1
        if self.max_orb is not None:
            vsh = sorted([(self.eps[l][k], l, k) for l in self.prims
                          for k in range(len(self.shells[l]), self.nkept[l])], reverse=True)
            ncore_orb = sum((2 * l + 1) * ncs.get(l, 0) for l in self.prims)
            nact = sum((2 * l + 1) * self.nkept[l] for l in self.prims) - ncore_orb
            self.dropped_by_energy = []
            while nact > self.max_orb:
                e_, l, k = vsh.pop(0)
                # shells of one l are dropped from the top, so nkept stays a prefix
                assert k == self.nkept[l] - 1
                self.nkept[l] -= 1
                nact -= 2 * l + 1
                self.dropped_by_energy.append((l, float(e_)))
        labels.sort(key=lambda lab: (1 if lab[1] >= self.nkept[lab[0]] else 0,) + key(lab))
        self.labels = labels
        self.ndrop = sum(1 for lab in labels if lab[1] >= self.nkept[lab[0]])
        C = np.zeros((nao, nao))
        for j, (l, k, m) in enumerate(labels):
            for i, ix in enumerate(self.idx[l]):
                C[ix[m], j] = self.R[l][i, k]
        self.C = C
        self.ncore = sum(1 for (l, k, m) in labels if k < ncs.get(l, 0))
        self.occ_a = np.array([occ.get(lab, (0, 0))[0] for lab in labels])
        self.occ_b = np.array([occ.get(lab, (0, 0))[1] for lab in labels])
        self.nelec = (int(self.occ_a.sum()), int(self.occ_b.sum()))
        assert sum(self.nelec) == self.nel
        self.Fa, self.Fb = Fa, Fb

    def fake_uhf(self):
        """UHF object carrying the reference determinant built from the spherical reference shells."""
        mf = scf.UHF(self.mol)
        oa = np.argsort(-self.occ_a, kind='stable')
        ob = np.argsort(-self.occ_b, kind='stable')
        Ca, Cb = self.C[:, oa], self.C[:, ob]
        mf.mo_coeff = np.array([Ca, Cb])
        mf.mo_occ = np.array([self.occ_a[oa], self.occ_b[ob]], dtype=float)
        mf.mo_energy = np.array([np.diag(Ca.T @ self.Fa @ Ca), np.diag(Cb.T @ self.Fb @ Cb)])
        mf.e_tot = self.e_ref + 0.0
        mf.converged = True
        self._perm = (oa, ob)
        return mf

    def frozen_list(self, frozen_core=True):
        """positions (alpha list, beta list) of the frozen orbitals in the orderings of fake_uhf:
        the chemical core if frozen_core, and always the dropped virtuals."""
        oa, ob = self._perm
        nmo = len(self.labels)
        fr = (list(range(self.ncore)) if frozen_core else []) + list(range(nmo - self.ndrop, nmo))
        if not fr:
            return None
        ca = sorted(int(np.where(oa == j)[0][0]) for j in fr)
        cb = sorted(int(np.where(ob == j)[0][0]) for j in fr)
        return [ca, cb]

    def mo_to_ao_dm(self, mf, dm_mo):
        Ca, Cb = mf.mo_coeff
        return Ca @ dm_mo[0] @ Ca.T + Cb @ dm_mo[1] @ Cb.T

    def spherical_average(self, D):
        """AO spin-summed density -> ({l: D_l per m component}, relative norm of the discarded part)."""
        out = {}
        Davg = np.zeros_like(D)
        for l in self.prims:
            n = len(self.prims[l])
            Dl = np.zeros((n, n))
            for m in range(2 * l + 1):
                ii = [ix[m] for ix in self.idx[l]]
                Dl += D[np.ix_(ii, ii)]
            Dl /= (2 * l + 1)
            out[l] = 0.5 * (Dl + Dl.T)
            for m in range(2 * l + 1):
                ii = [ix[m] for ix in self.idx[l]]
                Davg[np.ix_(ii, ii)] = out[l]
        aniso = float(np.linalg.norm(D - Davg) / np.linalg.norm(D))
        return out, aniso

    def natural_shells(self, Dl):
        """{l: (occupation per spatial orbital, descending; coefficients over prims[l], columns)}."""
        out = {}
        for l in Dl:
            Sl = self.Sl[l]
            Sh = sla.sqrtm(Sl).real
            w, U = np.linalg.eigh(Sh @ Dl[l] @ Sh)
            o = np.argsort(-w)
            w, U = w[o], U[:, o]
            Cn = sla.solve(Sh, U)
            # natural shells of equal occupation (a frozen core of several shells of one l: all exactly 2)
            # are defined only up to a rotation; fix it by maximal overlap with the reference shells
            nref = len(self.shells[l])
            k0 = 0
            while k0 < nref:
                k1 = k0 + 1
                while k1 < nref and abs(w[k1] - w[k0]) < 1e-9:
                    k1 += 1
                if k1 - k0 > 1:
                    Rf = np.array(self.shells[l]).T[:, k0:k1]
                    M = Rf.T @ Sl @ Cn[:, k0:k1]
                    u, sv, vt = np.linalg.svd(M)
                    Cn[:, k0:k1] = Cn[:, k0:k1] @ (vt.T @ u.T)
                k0 = k1
            for k in range(Cn.shape[1]):
                if k < len(self.shells[l]):
                    if self.shells[l][k] @ Sl @ Cn[:, k] < 0:
                        Cn[:, k] *= -1
                elif Cn[np.argmax(abs(Cn[:, k])), k] < 0:
                    Cn[:, k] *= -1
            out[l] = (w, Cn)
        return out

    def shifts(self, nat):
        """Per reference shell: 1 - <NO_k|ref_k>^2 (NOs by occupation rank); per l the span defect
        1 - sigma_min^2 between span(dominant NOs) and span(reference shells)."""
        out = {}
        for l in self.shells:
            ns = len(self.shells[l])
            if ns == 0:
                continue
            R = np.array(self.shells[l]).T
            M = R.T @ self.Sl[l] @ nat[l][1][:, :ns]
            sv = np.linalg.svd(M, compute_uv=False)
            out[l] = dict(per_shell=[float(1 - M[k, k] ** 2) for k in range(ns)],
                          span=float(1 - sv.min() ** 2), overlap_matrix=M.tolist())
        return out


# ---------------------------------------------------------------- correlated routes
def run_route(ab, route, frozen_core=True, verbose=0, fci_nroots=1, fci_spin=None, fci_ms2=None):
    """Return dict(e_tot, e_corr, dm_ao (spin-summed, AO basis of ab.mol)).
    route: 'scf' | 'ump2' | 'ucisd' | 'uccsd' | 'fci'."""
    mf = ab.fake_uhf()
    frozen = ab.frozen_list(frozen_core)
    if route == 'scf':
        return dict(e_tot=ab.e_ref, e_corr=0.0, dm_ao=ab.dm_ref[0] + ab.dm_ref[1])
    if route == 'ump2':
        m = mp.UMP2(mf, frozen=frozen)
        m.conv_tol = 1e-10
        m.conv_tol_normt = 1e-8
        m.max_cycle = 200
        m.kernel(with_t2=True)
        dm = m.make_rdm1()
        return dict(e_tot=float(m.e_tot), e_corr=float(m.e_corr), dm_ao=ab.mo_to_ao_dm(mf, dm))
    if route == 'ucisd':
        m = ci.UCISD(mf, frozen=frozen)
        m.conv_tol = 1e-10
        m.max_cycle = 200
        m.kernel()
        assert m.converged
        dm = m.make_rdm1()
        return dict(e_tot=float(m.e_tot), e_corr=float(m.e_corr), dm_ao=ab.mo_to_ao_dm(mf, dm))
    if route == 'uccsd':
        m = cc.UCCSD(mf, frozen=frozen)
        m.max_memory = 2000        # MB; PySCF then keeps the v^4 integrals on disk
        m.conv_tol = 1e-10
        m.conv_tol_normt = 1e-8
        m.max_cycle = 300
        m.kernel()
        assert m.converged
        m.solve_lambda()
        assert m.converged_lambda
        dm = m.make_rdm1()
        return dict(e_tot=float(m.e_tot), e_corr=float(m.e_corr), dm_ao=ab.mo_to_ao_dm(mf, dm))
    if route == 'fci':
        ncore = ab.ncore if frozen_core else 0
        C = ab.C
        ncas = C.shape[1] - ncore - ab.ndrop
        if fci_ms2 is None:
            neleca, nelecb = ab.nelec[0] - ncore, ab.nelec[1] - ncore
        else:
            nv = sum(ab.nelec) - 2 * ncore
            neleca, nelecb = (nv + fci_ms2) // 2, (nv - fci_ms2) // 2
        mol, h = ab.mol, ab.hcore
        Cc = C[:, :ncore]
        Dc = 2 * Cc @ Cc.T
        if ncore:
            vj, vk = scf.hf.get_jk(mol, Dc)
            vc = vj - 0.5 * vk
            ecore = float(np.einsum('ij,ji->', h + 0.5 * vc, Dc))
        else:
            vc, ecore = 0, 0.0
        Cas = C[:, ncore:C.shape[1] - ab.ndrop]
        h1 = Cas.T @ (h + vc) @ Cas
        eri = ao2mo.kernel(mol, Cas)
        # no spin penalty: at M_S = S the lowest root is the (Hund) ground term; excited terms are
        # picked from several roots by <S^2> and degeneracy. fci_spin=0 selects the singlet-adapted solver.
        solver = fci.direct_spin0.FCI(mol) if fci_spin == 0 else fci.direct_spin1.FCI(mol)
        solver.conv_tol = 1e-10
        solver.max_cycle = 400
        solver.nroots = fci_nroots
        solver.max_space = 14 if fci_nroots == 1 else max(14, 6 * fci_nroots)
        solver.verbose = verbose
        e, civ = solver.kernel(h1, eri, ncas, (neleca, nelecb), ecore=ecore)
        if fci_nroots == 1:
            e, civ = [e], [civ]
        out = []
        for ee, cv in zip(e, civ):
            d1 = solver.make_rdm1(cv, ncas, (neleca, nelecb))
            s2v = fci.spin_op.spin_square(cv, ncas, (neleca, nelecb))[0] if fci_nroots > 1 else float('nan')
            out.append(dict(e_tot=float(ee), e_corr=float(ee - ab.e_ref), dm_ao=Dc + Cas @ d1 @ Cas.T,
                            s2=float(s2v)))
        return out[0] if fci_nroots == 1 else out
    raise ValueError(route)


def analyse(ab, res):
    Dl, aniso = ab.spherical_average(res['dm_ao'])
    nat = ab.natural_shells(Dl)
    ne = sum((2 * l + 1) * nat[l][0].sum() for l in nat)
    assert abs(ne - ab.nel) < 1e-6, ne
    return dict(nat=nat, shifts=ab.shifts(nat), aniso=aniso, Dl=Dl)


# ---------------------------------------------------------------- augmentation scheme
def shell_r2(Z):
    """[(n, l, <r^2>, is_core)] of the tabulated shells."""
    prims, shells = table_reference(Z)
    ncs = config(Z)['ncore_shells']
    out = []
    for l in shells:
        for k, co in enumerate(shells[l]):
            out.append((l + k + 1, l, r2_of_shell(co, prims[l], l), k < ncs.get(l, 0)))
    return out


def augmented_primitives(Z, nlo=1, nhi=2, lextra=2, core=False, nlo_core=None, nhi_core=None, lmax_core=None):
    """Primitive set for the correlated atom.

    For every angular momentum l <= lv + lextra (lv the highest occupied valence l) and every shell to be
    correlated (the valence shells; with core=True the core shells too), the members
    k = kc-nlo .. kc+nhi of an even-tempered sequence alpha0*beta^k are present, where
    kc = round(log(alpha_c/alpha0)/log(beta)), alpha_c = (2l+3)/(4 <r^2>_shell) is the exponent of the
    single Gaussian of that l with the shell's <r^2>. The sequence is the tabulated one of that l if the
    table has one (alpha0 its most diffuse member, so k<0 or k>=nprim adds functions and the tabulated
    members are always all kept), otherwise the sequence of the highest tabulated l.

    Returns (prims {l: exponents diffuse->tight}, shells {l: [reference coefficient vectors, zero-padded]},
    info)."""
    prims, shells = table_reference(Z)
    cf = config(Z)
    lv = 1 if cf['n_p'] > 0 else 0
    lt = max(prims)
    nlo_core = nlo if nlo_core is None else nlo_core
    nhi_core = nhi if nhi_core is None else nhi_core
    targets = [t for t in shell_r2(Z) if core or not t[3]]
    out_p, out_s, info = {}, {}, dict(windows={}, sequences={})
    for l in range(0, lv + lextra + 1):
        a0, beta = sequence(prims[l] if l in prims else prims[lt])
        info['sequences'][l] = dict(alpha0=a0, beta=beta, from_l=l if l in prims else lt)
        ks = set(range(len(prims[l]))) if l in prims else set()
        wins = []
        for (n, lsh, r2, is_core) in targets:
            if is_core and lmax_core is not None and l > lmax_core:
                continue
            ac = (2 * l + 3) / (4 * r2)
            kc = int(np.round(np.log(ac / a0) / np.log(beta)))
            lo, hi = (nlo_core, nhi_core) if is_core else (nlo, nhi)
            wins.append(dict(shell=f'{n}{"spdf"[lsh]}', kc=kc, k_from=kc - lo, k_to=kc + hi))
            ks |= set(range(kc - lo, kc + hi + 1))
        ks = sorted(ks)
        info['windows'][l] = dict(targets=wins, k=ks)
        out_p[l] = a0 * beta ** np.array(ks, dtype=float)
        if l in prims:
            # tabulated members verbatim, so the table's coefficients apply unchanged
            for i, k in enumerate(ks):
                if 0 <= k < len(prims[l]):
                    out_p[l][i] = prims[l][k]
            out_s[l] = []
            for co in shells[l]:
                v = np.zeros(len(ks))
                for i, k in enumerate(ks):
                    if 0 <= k < len(prims[l]):
                        v[i] = co[k]
                out_s[l].append(v)
        else:
            out_s[l] = []
    return out_p, out_s, info


def fno_keep(nat, n_ref_shells, ncore_shells, nelec_val, max_det=6.0e5, max_orb=40, max_flops=6.0e10):
    """Choose leading natural shells (by per-orbital occupation) for a truncated-space FCI.
    Returns ({l: coefficient columns}, list of kept (l, rank))."""
    from math import comb
    cand = []
    for l in nat:
        for k in range(nat[l][0].size):
            cand.append((-nat[l][0][k], l, k))
    cand.sort()
    nk = {l: n_ref_shells.get(l, 0) for l in nat}

    def nact(nk):
        return sum((2 * l + 1) * (nk[l] - ncore_shells.get(l, 0)) for l in nk)
    for (_, l, k) in cand:
        if k < nk[l]:
            continue
        if k != nk[l]:
            continue
        trial = dict(nk)
        trial[l] += 1
        n = nact(trial)
        nd = comb(n, nelec_val[0]) * comb(n, nelec_val[1])
        # PySCF's direct CI costs ~ n_det * n_orb^4 per sigma vector
        if n > max_orb or nd > max_det or nd * float(n) ** 4 > max_flops:
            break
        nk = trial
    keep = {l: nat[l][1][:, :nk[l]] for l in nat if nk[l] > 0}
    return keep, {l: nk[l] for l in nk}
