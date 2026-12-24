"""Correlated natural shells of the free atoms H..Ar by several routes.

usage: python study_atoms.py Z [Z ...]   -> results/atom_ZZ.json (one file per element)

Routes (all on the tabulated AAMBS shells as reference orbitals, in the augmented primitive set of
catom.augmented_primitives with the default windows):
  ump2_fc, ucisd_fc, uccsd_fc : frozen chemical core
  uccsd_ae                    : all electrons, primitive set augmented for the core shells too
  uccsd_fno, fci_fno          : UCCSD and full CI (frozen core) in the same truncated space, the leading
                                natural shells of uccsd_fc (catom.fno_keep); method sensitivity only
"""
import sys, json, time, os
import numpy as np
import pyscf
from catom import *
from aambs_io import SYMBOLS

NLO, NHI = 1, 2
NSTORE = 4      # natural shells stored per l beyond the reference shells


def pack(ab, res, an, frozen_core, extra=None):
    nat = an['nat']
    ncs = ab.cf['ncore_shells']
    shells = []
    for l in nat:
        nref = len(ab.shells[l])
        for k in range(min(nref + NSTORE, nat[l][0].size)):
            role = 'core' if k < ncs.get(l, 0) else ('valence' if k < nref else 'correlating')
            shells.append(dict(function_type='gto', region='', n=l + k + 1, angular_momentum=[l],
                               exponents=['%.10E' % x for x in ab.prims[l]],
                               coefficients=[['%.10E' % x for x in nat[l][1][:, k]]],
                               occupation=float(nat[l][0][k]), role=role,
                               correlating_rank=(k - nref + 1) if k >= nref else 0))
    d = dict(e_ref=ab.e_ref, e_tot=res['e_tot'], e_corr=res['e_corr'], frozen_core=bool(frozen_core),
             n_orbitals=int(ab.nao), n_dropped_virtuals=int(ab.ndrop), anisotropy_discarded=an['aniso'],
             occupations={str(l): [float(x) for x in nat[l][0]] for l in nat},
             shifts={str(l): v for l, v in an['shifts'].items()},
             electron_shells=shells)
    if 's2' in res and res['s2'] == res['s2']:
        d['s2'] = res['s2']
    if extra:
        d.update(extra)
    return d


def run_element(Z, routes=None, log=print, do_ae=False):
    out = dict(symbol=SYMBOLS[Z], Z=Z, config=config(Z), routes={})
    cf = config(Z)
    # --- SCF check against the table
    tprims, tshells = table_reference(Z)
    sref, escf = scf_reference(Z, tprims)
    ab0 = AtomBasis(Z, tprims, tshells)
    chk = {}
    for l in sref:
        R = np.array(ab0.shells[l]).T
        Q = np.array(sref[l]).T
        M = R.T @ ab0.Sl[l] @ Q
        chk[str(l)] = dict(span_defect=float(1 - np.linalg.svd(M, compute_uv=False).min() ** 2),
                           per_shell_defect=[float(1 - np.abs(M[k]).max() ** 2) for k in range(M.shape[0])])
    out['scf_check'] = dict(e_scf_recomputed=escf, e_table_determinant=ab0.e_ref, table_orth_defect=ab0.ref_orth_defect,
                            vs_table=chk)
    log(f'Z={Z} E_scf {escf:.10f} E(table det) {ab0.e_ref:.10f} {chk}')
    # --- frozen core
    prims, shells, info = augmented_primitives(Z, NLO, NHI)
    out['primitives_fc'] = dict(exponents={str(l): [float(x) for x in prims[l]] for l in prims},
                                info=json.loads(json.dumps(info, default=float)))
    ab = AtomBasis(Z, prims, shells)
    nval = (ab.nelec[0] - ab.ncore, ab.nelec[1] - ab.ncore)
    log(f'   fc basis nao={ab.nao} nval={nval}')
    nat_cc = None
    for route in ('ump2', 'ucisd', 'uccsd'):
        t = time.time()
        if sum(nval) < 2:
            res = run_route(ab, 'scf')
        else:
            res = run_route(ab, route, frozen_core=True)
        an = analyse(ab, res)
        out['routes'][route + '_fc'] = pack(ab, res, an, True)
        if route == 'uccsd':
            nat_cc = an['nat']
        log(f'   {route}_fc Ecorr {res["e_corr"]:.8f} t={time.time()-t:.1f}s shifts ' +
            str({l: ['%.2e' % x for x in v['per_shell']] for l, v in an['shifts'].items()}))
    # --- same-space FCI vs CCSD
    if sum(nval) >= 2:
        nref = {l: len(ab.shells[l]) for l in ab.prims}
        keep, nk = fno_keep(nat_cc, nref, cf['ncore_shells'], nval)
        abk = AtomBasis(Z, prims, shells, keep=keep)
        for route in ('uccsd', 'fci'):
            t = time.time()
            res = run_route(abk, route, frozen_core=True)
            an = analyse(abk, res)
            out['routes'][route + '_fno'] = pack(abk, res, an, True, extra=dict(kept_shells={str(l): int(v) for l, v in nk.items()}))
            log(f'   {route}_fno kept {nk} Ecorr {res["e_corr"]:.8f} t={time.time()-t:.1f}s shifts ' +
                str({l: ['%.2e' % x for x in v['per_shell']] for l, v in an['shifts'].items()}))
    # --- all electron
    if ab.ncore > 0 and do_ae:
        # core windows: two members per l (kc, kc+1), and only for l <= 2: memory (UCCSD lambda keeps
        # several v^4 arrays) is the limit here, not the method
        prims, shells, info = augmented_primitives(Z, NLO, NHI, core=True, nlo_core=0, nhi_core=1, lmax_core=2)
        out['primitives_ae'] = dict(exponents={str(l): [float(x) for x in prims[l]] for l in prims},
                                    info=json.loads(json.dumps(info, default=float)))
        abe = AtomBasis(Z, prims, shells)
        t = time.time()
        res = run_route(abe, 'uccsd', frozen_core=False)
        an = analyse(abe, res)
        out['routes']['uccsd_ae'] = pack(abe, res, an, False)
        log(f'   uccsd_ae nao={abe.nao} Ecorr {res["e_corr"]:.8f} t={time.time()-t:.1f}s shifts ' +
            str({l: ['%.2e' % x for x in v['per_shell']] for l, v in an['shifts'].items()}))
    return out


if __name__ == '__main__':
    os.makedirs('results', exist_ok=True)
    do_ae = os.environ.get('CAAMBS_AE', '0') == '1'
    for z in sys.argv[1:]:
        Z = int(z)
        t = time.time()
        out = run_element(Z, do_ae=do_ae)
        out['pyscf_version'] = pyscf.__version__
        fn = f'results/atom_{Z:02d}.json'
        if os.path.exists(fn) and not do_ae:
            # keep an all-electron route computed earlier
            old = json.load(open(fn))
            for k in ('uccsd_ae',):
                if k in old.get('routes', {}):
                    out['routes'][k] = old['routes'][k]
                    out['primitives_ae'] = old.get('primitives_ae')
        json.dump(out, open(fn, 'w'), indent=1)
        print(f'Z={Z} done in {time.time()-t:.1f}s', flush=True)
