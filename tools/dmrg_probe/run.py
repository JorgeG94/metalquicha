"""python run.py case M1,M2,... : DMRG against exact_<case>.pkl"""
import sys, time, pickle
import numpy as np
import hook, dmrgwf; ref = hook.ref
name = sys.argv[1]; Ms = [int(x) for x in sys.argv[2].split(",")]; case = ref.CASES[name]
ex = pickle.load(open(f"exact_{name}.pkl", "rb")); K = {}
def wf(M):
    def f(d):
        if "s" not in K: K["s"] = dmrgwf.DMRG(d, name)
        s = K["s"]; s.frame(d); e = s.solve(M, sweeps=14)
        t = time.time(); nrm, er, g1, g2 = s.rdms(s.ket); t2 = time.time()-t
        p = s.project(s.ket); rec, e0, g10, g20 = s.rdms(p)
        print(f"M {M} E_sweep-err {1e3*(e-ex['e_psi']):.5f} E_rdm-err {1e3*(er-ex['e_psi']):.5f} mEh dw {s.dw:.1e} sweep {s.t:.1f}s x{len(s.sweep_e)} rdm {t2:.1f}s norm {nrm:.10f} | recovered {rec:.8f} err {rec-ex['recovered']:.1e} proj {s.tp:.1f}s M0 {s.m0} peak {dmrgwf.peak():.2f}GB", flush=True)
        return er, g1, g2, rec, g10, g20
    return f
for M in Ms:
    r = hook.formation(wf(M), case[0], case[1], unit=case[2] if len(case) > 2 else "Bohr", verbose=False)
    print(f"   e_zero err {1e3*(r['e_zero']-ex['e_zero']):.5f} mEh")
    print('   interference of Psi0 below 1e-10 (asserted by the reference)')
    for k in ex["rows"]:
        print(f"   {k:28s} exact {1e3*ex['rows'][k][0]:12.4f}  err E/T/V", " ".join(f"{1e3*x:10.5f}" for x in r["rows"][k]-ex["rows"][k]), flush=True)
