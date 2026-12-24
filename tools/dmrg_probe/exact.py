"""Exact CI answer for a case: python exact.py name"""
import sys, time, pickle
import numpy as np
import hook; ref = hook.ref
from pyscf import fci, lib
from pyscf.fci import cistring
name = sys.argv[1]; case = ref.CASES[name]
def exact(d):
    n, nelec = d["n"], d["nelec"]; t = time.time()
    s = fci.direct_spin0.FCI(); s.conv_tol = 1e-13; s.max_cycle = 200; s.max_space = 10
    _, ci = s.kernel(d["h"], d["eri"], n, nelec); na = cistring.num_strings(n, nelec[0]); ci = np.asarray(ci).reshape(na, na)
    h2 = fci.direct_spin1.absorb_h1e(d["h"], d["eri"], n, nelec, .5)
    sig = fci.direct_spin1.contract_2e(h2, ci, n, nelec); e = np.vdot(ci, sig)
    print("E", e + d["e_core"], "res", np.linalg.norm(sig - e*ci), "S2", fci.spin_op.spin_square(ci, n, nelec)[0], time.time()-t, "s", flush=True)
    ci = fci.addons.transform_ci(ci, nelec, d["u"]); g1, g2 = fci.direct_spin1.make_rdm12(ci, n, nelec)
    st = cistring.make_strings(range(n), nelec[0])
    cnt = np.array([[(int(x) >> p) & 1 for p in range(n)] for x in st]) @ (d["atom_v"][:, None] == np.arange(d["natm"]))
    keep = np.ones((na, na), bool)
    for a in range(d["natm"]): keep &= cnt[:, None, a] + cnt[None, :, a] == d["neutral"][a]
    ci *= keep; r = np.vdot(ci, ci); ci /= np.sqrt(r)
    g10, g20 = fci.direct_spin1.make_rdm12(ci, n, nelec)
    return e + d["e_core"], g1, g2, r, g10, g20
r = hook.formation(exact, case[0], case[1], unit=case[2] if len(case) > 2 else "Bohr")
pickle.dump({k: r[k] for k in ("e_psi","e_zero","recovered","rows","g1","g1_0","g2_0","interference","e_scf")}, open(f"exact_{name}.pkl", "wb"))
import resource; print("peak GB", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
