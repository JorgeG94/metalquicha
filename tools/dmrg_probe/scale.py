"""python scale.py c2f4 M1,M2,... : no exact answer; energies, times, rows between Ms."""
import sys, time, pickle, resource
import numpy as np
import hook, dmrgwf
name = sys.argv[1]; Ms = [int(x) for x in sys.argv[2].split(",")]; nsw = int(sys.argv[3]) if len(sys.argv) > 3 else 6
thrd = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-7
a = np.radians(113/2); x, z = 1.32*np.sin(a), 1.31/2 + 1.32*np.cos(a)
mol = {"c2f4": [("C",(0,0,.655)),("C",(0,0,-.655)),("F",(x,0,z)),("F",(-x,0,z)),("F",(x,0,-z)),("F",(-x,0,-z))]}[name]
K = {}; prev = None
def wf(M):
    def f(d):
        if "s" not in K:
            print("CAS", d["nelec"], d["n"], "E_HF", d["mf"].e_tot, flush=True)
            K["s"] = dmrgwf.DMRG(d, name, stack=4e9)
        s = K["s"]; s.frame(d); e = s.solve(M, sweeps=nsw, tol=1e-7, thrd=thrd, noise=1e-4 if len(K)==1 and M==Ms[0] else 1e-5)
        print(f"M {M} E {e:.7f} dw {s.dw:.2e} {s.t:.0f} s/sweep  sweeps {['%.5f' % v for v in s.sweep_e]} peak {dmrgwf.peak():.2f}GB", flush=True)
        t = time.time(); nrm, er, g1, g2 = s.rdms(s.ket); t2 = time.time()-t
        p = s.project(s.ket); rec, e0, g10, g20 = s.rdms(p)
        print(f"   rdm {t2:.0f}s E_rdm {er:.7f} recovered {rec:.7f} proj {s.tp:.1f}s M0 {s.m0} E0 {e0:.6f} peak {dmrgwf.peak():.2f}GB cpu {time.process_time():.0f}s", flush=True)
        return er, g1, g2, rec, g10, g20
    return f
for M in Ms:
    r = hook.formation(wf(M), mol, "sto-3g", unit="Angstrom", verbose=False)
    pickle.dump(r["rows"], open(f"{name}_{M}.pkl", "wb"))
    for k in r["rows"]:
        v = 1e3*r["rows"][k]; print(f"   {k:28s} E/T/V", " ".join(f"{q:12.3f}" for q in v), " change", " ".join(f"{q:9.3f}" for q in (v-1e3*prev[k] if prev else v*0)), flush=True)
    prev = r["rows"]
