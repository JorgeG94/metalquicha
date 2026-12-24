"""DMRG ground state in the QUAO basis, atoms contiguous on the chain, and its
projection on 'every atom neutral'. SU(2) x U(1) MPS (block2)."""
import itertools, os, resource, shutil, sys, time
import numpy as np
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
from pyblock2.algebra.io import MPSTools
HERE = os.path.dirname(os.path.abspath(__file__))
def peak(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6

def orient(D, at, sweeps=200):
    """Rotations inside each atom that maximise the sum over pairs of orbitals on
    different atoms of D_ij^4: one hybrid per bond. Changes no row."""
    n = len(at); R = np.eye(n); th = np.linspace(-np.pi/2, np.pi/2, 361)
    c, s = np.cos(th), np.sin(th)
    for _ in range(sweeps):
        big = 0
        for i in range(n):
            for j in range(i):
                if at[i] != at[j]: continue
                T = R.T @ D @ R; off = at != at[i]
                f = ((np.outer(c, T[i, off]) + np.outer(s, T[j, off]))**4 + (np.outer(c, T[j, off]) - np.outer(s, T[i, off]))**4).sum(1)
                k = f.argmax()
                if f[k] > f[180] + 1e-10:
                    ri, rj = R[:, i].copy(), R[:, j].copy()
                    R[:, i], R[:, j] = c[k]*ri + s[k]*rj, c[k]*rj - s[k]*ri; big = 1
        if not big: break
    return R

def order(D, at, seed=1, steps=60000):
    """Atom order and order inside each atom, annealed on sum D_ij^2 |i-j|^2."""
    rng = np.random.default_rng(seed); W = D**2; natm = at.max()+1
    cost = lambda o: (W[np.ix_(o, o)] * K).sum()
    K = np.subtract.outer(np.arange(len(at)), np.arange(len(at)))**2.
    best = (np.inf, None)
    for start in range(4):
        A = list(rng.permutation(natm)); B = [list(np.where(at == a)[0]) for a in range(natm)]
        flat = lambda: [p for a in A for p in B[a]]
        cur = cost(flat())
        for t in range(steps//4):
            T = 3.0 * (1 - t/(steps/4))**2 + 1e-3
            if rng.random() < .5:
                i, j = rng.integers(natm, size=2); L = A
            else:
                L = B[rng.integers(natm)]; i, j = rng.integers(len(L), size=2)
            L[i], L[j] = L[j], L[i]; new = cost(flat())
            if new < cur or rng.random() < np.exp((cur-new)/T): cur = new
            else: L[i], L[j] = L[j], L[i]
            if cur < best[0]: best = (cur, flat())
    return np.array(best[1])

class DMRG:
    def __init__(self, d, tag, threads=2, stack=2.5e9, oriented=True):
        n = d["n"]; u = d["u"]; at = np.asarray(d["atom_v"])
        # Hartree-Fock valence density in the QUAOs: orientation and order only.
        S = d["mf"].get_ovlp(); X = d["space"] @ u; P = X.T @ S @ d["mf"].make_rdm1() @ S @ X
        R = orient(P, at) if oriented else np.eye(n)
        o = order(R.T @ P @ R, at); self.o = o; self.at = at[o]
        self.R = R[:, o]                           # QUAO -> site
        w = u @ self.R; self.n = n; self.e_core = d["e_core"]
        self.h = w.T @ d["h"] @ w
        self.X = d["space"] @ w; self.frame(d)
        g = d["eri"]
        for _ in range(4): g = np.tensordot(g, w, axes=(0, 0))
        self.g = g
        print("chain atoms", self.at.tolist(), flush=True)
        self.cuts = [i for i in range(n-1) if self.at[i] != self.at[i+1]]
        assert len(self.cuts) == d["natm"]-1
        self.fill = {i: sum(d["neutral"][a] for a in dict.fromkeys(self.at[:i+1])) for i in self.cuts}
        self.dir = f"{HERE}/tmp_{tag}"; shutil.rmtree(self.dir, ignore_errors=True)
        self.dr = DMRGDriver(scratch=self.dir, symm_type=SymmetryTypes.SU2, n_threads=threads, stack_mem=int(stack))
        self.dr.initialize_system(n_sites=n, n_elec=sum(d["nelec"]), spin=0)
        t = time.time(); self.mpo = self.dr.get_qc_mpo(h1e=self.h, g2e=self.g, ecore=self.e_core, iprint=0)
        self.idn = self.dr.get_identity_mpo(); print(f"mpo {time.time()-t:.0f}s", flush=True)
        self.ket = None
    def frame(self, d):
        """The QUAOs of this call of formation(): degenerate orbitals come back
        turned from one call to the next, so the density matrices are returned
        in the caller's own, through the overlap with the sites."""
        r = self.X.T @ d["mf"].get_ovlp() @ d["space"] @ d["u"]
        assert abs(r.T @ r - np.eye(self.n)).max() < 1e-7, "another valence space"
        self.back = r
    def solve(self, M, sweeps=8, noise=1e-5, tol=1e-9, thrd=1e-9):
        if self.ket is None: self.ket = self.dr.get_random_mps(tag="KET", bond_dim=min(M, 100), nroots=1)
        t = time.time()
        half = max(sweeps//2, 1)
        e = self.dr.dmrg(self.mpo, self.ket, n_sweeps=sweeps, bond_dims=[M]*sweeps, tol=tol,
                         noises=[noise]*(half//2) + [noise/10]*(half-half//2) + [0], thrds=[thrd]*sweeps, iprint=0)
        bd, dw, es = self.dr.get_dmrg_results()
        self.sweep_e = [float(x[0]) for x in es]; self.dw = float(dw[-1]); nd = len(es)
        self.t = (time.time()-t)/nd
        return float(e)
    def rdms(self, mps):
        """Spin-traced, chemists' order, in the original QUAOs."""
        nrm = self.dr.expectation(mps, self.idn, mps)
        g1 = self.dr.get_1pdm(mps)/nrm; g2 = self.dr.get_2pdm(mps).transpose(0, 3, 1, 2)/nrm
        e = np.sum(g1*self.h) + .5*np.sum(g2*self.g) + self.e_core
        r = self.back
        g1 = r.T @ g1 @ r
        for _ in range(4): g2 = np.tensordot(g2, r, axes=(0, 0))
        return nrm, e, g1, g2
    def project(self, mps, tag="PSI0"):
        """Strike out, at each bond between two atoms, the sectors whose electron
        number is not that of neutral atoms to the left. Exact for the stored state."""
        t = time.time(); m = self.dr.copy_mps(mps, tag="TMP")
        # MPSTools reads one-site forms with a definite centre
        if m.dot == 2: m = self.dr.adjust_mps(m, dot=1)[0]
        py = MPSTools.from_block2(m); full = py.deep_copy()
        for i in self.cuts:
            for k, leg in ((i, -1), (i+1, 0)):
                T = py.tensors[k]; T.blocks = [b for b in T.blocks if b.q_labels[leg].n == self.fill[i]]
        for i, T in enumerate(py.tensors): assert T.blocks, "nothing left"
        dims = [sum(x.values()) for x in py.get_left_dims()]
        import collections
        basis = [collections.Counter(b) for b in self.dr.basis]
        out = MPSTools.to_block2(py, basis, center=0, tag=tag)
        self.tp = time.time()-t; self.m0 = max(dims)
        return out
