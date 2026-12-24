#!/usr/bin/env python3
"""Generate the correlated accurate atomic minimal basis set (cAAMBS) with PySCF.

    python3 tools/aambs/generate_caambs.py --allow-uncorrelated --work caambs.work.json
    python3 tools/aambs/generate_caambs.py --install caambs.work.json --set caambs
    python3 tools/aambs/generate_caambs.py --install caambs.work.json --set caambs-scf --install-minimal table
    python3 tools/aambs/generate_caambs.py --check caambs.work.json

The first command runs the atoms and keeps everything it learns about each in
one work file; the second writes from it the two files the program reads,
``basis_sets/aambs/<set>.json`` (the minimal basis) and
``basis_sets/aambs/<set>-correlating.json`` (the atomic correlating shells),
and checks them. ``mqc_docs/source/developer_aambs_generation.rst`` is the
design; ``basis_sets/aambs/PROVENANCE.md`` records what the shipped set was
checked against and the measurements behind each choice below.

Definition
----------
For a free neutral atom in its ground Russell-Saunders term:

1. reference orbitals: the tabulated SCF AAMBS shells (aambs.json), i.e. the term-averaged
   open-shell SCF orbitals in the uncontracted even-tempered primitives;
2. primitives: the tabulated ones plus even-tempered correlating functions for l <= lv+2
   (catom.augmented_primitives, windows nlo=1, nhi=2 around the valence shells);
3. wave function: UCCSD on one real determinant of the ground term built from the reference
   orbitals, chemical core frozen; unrelaxed one-particle density from the lambda equations
   (for two valence electrons this is the full CI density);
4. the density is averaged over SO(3), D_l[i,j] = 1/(2l+1) sum_m D[(i,m),(j,m)], which is the
   equal-weight average over the M_L components of the term, and diagonalised per l in the
   metric of the primitives;
5. shells written, per l by descending occupation:
     core         the tabulated core shells, verbatim (they are frozen),
     valence      the dominant natural shells (one per tabulated valence shell); with
                  --minimal table the tabulated valence shells instead,
     correlating  the next natural shells; tier t = r + max(0, l - lv - 1) for the r-th
                  correlating shell of angular momentum l. Tier 1 is "one more shell for every
                  l <= lv + 1" (2s2p for He; 3s2p for Be; 3s3p3d for B-Ne; 4s3p for Mg;
                  4s4p3d for Al-Ar).
   All shells of one atom are orthonormal by construction.

H, Li and Na have one valence electron: the frozen-core neutral atom has no correlation, so the
definition yields no correlating shell. `--allow-uncorrelated` writes them with their tabulated
minimal shells, so that a molecule containing them can be analysed, and the correlating file
leaves them out. Z > 18 is not generated: the tabulated primitives are no longer even-tempered
and the transition-metal references are multi-term state averages that a single-determinant
UCCSD cannot represent.

Attribution: the minimal basis and its primitives are Ruedenberg's and co-workers' (Schmidt, Hull,
Windus, J. Phys. Chem. A 119, 10408 (2015); Lu, Wang, Schmidt, Bytautas, Ho, Ruedenberg,
J. Chem. Phys. 120, 2629 (2004); Schmidt, Ruedenberg, J. Chem. Phys. 71, 3951 (1979)), tabulated in
GAMESS (Barca et al., J. Chem. Phys. 152, 154102 (2020)). Contracting a primitive set by the natural
orbitals of a correlated atomic density is Almlof and Taylor's atomic natural orbital construction
(J. Chem. Phys. 86, 4070 (1987)), with the density averaging of Widmark, Malmqvist and Roos
(Theor. Chim. Acta 77, 291 (1990)).

Work file: Basis Set Exchange element schema as in aambs.json (`n` per shell, `n_core_orbitals`,
`n_valence_orbitals`), plus per shell `role`, `tier`, `occupation`; per element
`n_correlating_orbitals` and `provenance`. Minimal shells come first, in the order of
aambs.json, so the chemical core is still a contiguous prefix; correlating shells follow,
ordered by (tier, l, n). Exponents of one l are shared by all its shells (general contraction).
"""
import argparse
import json
import os
import sys

import numpy as np
import pyscf

import aambs_io
from aambs_io import SYMBOLS
from catom import (AtomBasis, analyse, augmented_primitives, config, run_route, scf_reference,
                   table_reference)

FMT = '%.10E'
TERM = {1: '2S', 2: '1S', 3: '2S', 4: '1S', 5: '2P', 6: '3P', 7: '4S', 8: '3P', 9: '2P', 10: '1S',
        11: '2S', 12: '1S', 13: '2P', 14: '3P', 15: '4S', 16: '3P', 17: '2P', 18: '1S'}
ONE_ELECTRON = (1, 3, 11)
SUPPORTED = tuple(z for z in range(1, 19) if z not in ONE_ELECTRON)
LSYM = 'spdfg'


def parse_elements(spec):
    out = []
    for part in spec.split(','):
        if '-' in part:
            a, b = part.split('-')
            out += list(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return sorted(set(out))


def prim_overlap(l, ea, eb):
    a, b = np.asarray(ea)[:, None], np.asarray(eb)[None, :]
    return (2 * np.sqrt(a * b) / (a + b)) ** (l + 1.5)


def determinant_label(Z):
    cf = config(Z)
    n = {0: '', 1: 'p_z(a)', 2: 'p_x(a) p_y(a)', 3: 'p_x(a) p_y(a) p_z(a)',
         4: 'p_x(a) p_y(a) p_z(ab)', 5: 'p_x(ab) p_y(ab) p_z(a)', 6: 'closed'}[cf['n_p']]
    return ('closed shells' + (' + s(a)' if cf['s_open'] else '') + (' + ' + n if n else '')).strip()


def generate_element(Z, nlo=1, nhi=2, tiers=1, minimal='natural', log=print, study_dir=None):
    cf = config(Z)
    lv = 1 if cf['n_p'] > 0 else 0
    tprims, tshells = table_reference(Z)
    table_el = aambs_io.table()['elements'][str(Z)]
    # ---- the tabulated shells must be the term-averaged SCF orbitals of these primitives
    sref, e_scf = scf_reference(Z, tprims)
    ab0 = AtomBasis(Z, tprims, tshells)
    span = 0.0
    for l in sref:
        M = np.array(ab0.shells[l]) @ ab0.Sl[l] @ np.array(sref[l]).T
        span = max(span, float(1 - np.linalg.svd(M, compute_uv=False).min() ** 2))
    if span > 1e-6 or abs(ab0.e_ref - e_scf) > 1e-6:
        raise RuntimeError(f'Z={Z}: tabulated shells are not the term-averaged SCF orbitals '
                           f'(span defect {span:.2e}, energy difference {ab0.e_ref - e_scf:.2e})')
    # ---- correlated density
    prims, shells, info = augmented_primitives(Z, nlo, nhi)
    ab = AtomBasis(Z, prims, shells)
    nval = (ab.nelec[0] - ab.ncore, ab.nelec[1] - ab.ncore)
    correlated = sum(nval) >= 2
    reused = None
    if study_dir is not None and correlated:
        # the density of study_atoms.py, route uccsd_fc: the same calls as below, stored as natural shells
        # (four correlating shells per l) and all occupations. Enough for --minimal natural, tiers <= 2.
        if minimal != 'natural':
            raise RuntimeError('--from-study carries natural shells only; --minimal table needs the density')
        reused = os.path.join(study_dir, f'atom_{Z:02d}.json')
        st = json.load(open(reused))
        r = st['routes']['uccsd_fc']
        if st.get('pyscf_version') != pyscf.__version__ or abs(r['e_ref'] - ab.e_ref) > 1e-9:
            raise RuntimeError(f'Z={Z}: {reused} does not belong to this reference/PySCF')
        nat = {}
        for l in ab.prims:
            sh = [x for x in r['electron_shells'] if x['angular_momentum'] == [l]]
            if not np.allclose([float(x) for x in sh[0]['exponents']], ab.prims[l], rtol=1e-9):
                raise RuntimeError(f'Z={Z}: primitives of {reused} differ')
            C = np.array([[float(x) for x in x_['coefficients'][0]] for x_ in sh]).T
            nat[l] = (np.array(r['occupations'][str(l)]), C)
        res = dict(e_tot=r['e_tot'], e_corr=r['e_corr'])
        Dl = {l: nat[l][1] @ np.diag(nat[l][0][:nat[l][1].shape[1]]) @ nat[l][1].T for l in nat}
        an = dict(nat=nat, Dl=Dl, aniso=r['anisotropy_discarded'])
    else:
        res = run_route(ab, 'uccsd' if correlated else 'scf', frozen_core=True)
        an = analyse(ab, res)
    nat = an['nat']
    # a second component of the term must give the same m-averaged reference density
    sph = 0.0
    if cf['n_p'] in (1, 2, 4, 5):
        Dref = ab.spherical_average(ab.dm_ref[0] + ab.dm_ref[1])[0]
        perm = np.arange(ab.nao)
        for ix in ab.idx[1]:
            perm[ix] = ix[[1, 2, 0]]                  # cyclic x -> y -> z
        D2 = (ab.dm_ref[0] + ab.dm_ref[1])[np.ix_(perm, perm)]
        D2l = ab.spherical_average(D2)[0]
        sph = max(float(abs(Dref[l] - D2l[l]).max()) for l in Dref)
    # ---- shells
    ncs = cf['ncore_shells']
    out_shells = []
    table_order = [(sh['n'], sh['angular_momentum'][0]) for sh in table_el['electron_shells']]
    kept_occ = 0.0
    shift = {}
    for (n, l) in table_order:                         # minimal part, in the order of aambs.json
        k = n - l - 1
        role = 'core' if k < ncs.get(l, 0) else 'valence'
        tab = np.asarray(shells[l][k])                 # tabulated, zero-padded
        if role == 'core' or minimal == 'table':
            coef = tab                                 # the core is frozen: verbatim in either mode
        else:
            coef = nat[l][1][:, k]
        occ = float(coef @ ab.Sl[l] @ an['Dl'][l] @ ab.Sl[l] @ coef)
        if role == 'valence':
            shift[f'{n}{LSYM[l]}'] = float('%.6e' % (1 - float(tab @ ab.Sl[l] @ nat[l][1][:, k]) ** 2))
        kept_occ += (2 * l + 1) * occ
        out_shells.append(dict(function_type='gto', region='', n=n, angular_momentum=[l],
                               exponents=[FMT % x for x in prims[l]], coefficients=[[FMT % x for x in coef]],
                               role=role, tier=0, occupation=FMT % occ))
    corr = []
    if correlated:
        for l in sorted(nat):
            nref = len(ab.shells[l])
            for r in range(1, tiers + 1):
                k = nref + r - 1
                tier = r + max(0, l - lv - 1)
                if tier > tiers or k >= nat[l][0].size:
                    continue
                corr.append((tier, l, l + k + 1, k))
    done = {}
    for (tier, l, n, k) in sorted(corr):
        coef = nat[l][1][:, k].copy()
        if minimal == 'table':
            # natural shells are not orthogonal to the tabulated valence shells: project and renormalise
            # (Gram-Schmidt in order of tier; with one tier there is one correlating shell per l)
            for r in list(shells[l]) + done.get(l, []):
                r = np.asarray(r)
                coef -= r * float(r @ ab.Sl[l] @ coef) / float(r @ ab.Sl[l] @ r)
            coef /= np.sqrt(float(coef @ ab.Sl[l] @ coef))
            done.setdefault(l, []).append(coef)
        occ = float(coef @ ab.Sl[l] @ an['Dl'][l] @ ab.Sl[l] @ coef)
        kept_occ += (2 * l + 1) * occ
        out_shells.append(dict(function_type='gto', region='', n=n, angular_momentum=[l],
                               exponents=[FMT % x for x in prims[l]],
                               coefficients=[[FMT % x for x in coef]],
                               role='correlating', tier=tier, occupation=FMT % occ))
    n_corr = sum(2 * s['angular_momentum'][0] + 1 for s in out_shells if s['role'] == 'correlating')
    added = {}
    for l in prims:
        told = tprims.get(l, np.zeros(0))
        added[LSYM[l]] = [FMT % x for x in prims[l] if not np.any(np.isclose(told, x, rtol=1e-9))]
    prov = dict(
        symbol=SYMBOLS[Z],
        reference=dict(term=TERM[Z], weights='equal over the M_L components of the ground term '
                       '(SO(3) average of the density of one component)',
                       determinant=determinant_label(Z),
                       orbitals='tabulated AAMBS shells (aambs.json), zero-padded on the added primitives',
                       e_reference_determinant=FMT % ab.e_ref, e_term_averaged_scf_recomputed=FMT % e_scf,
                       span_defect_table_vs_recomputed_scf=float('%.3e' % span)),
        correlation=dict(method='UCCSD, unrelaxed lambda one-particle density' if correlated else 'none (fewer than two valence electrons)',
                         density_source=('computed in this run' if reused is None else
                                         'study_atoms.py route uccsd_fc (identical calls), read from ' + os.path.basename(reused)),
                         frozen_core_orbitals=int(ab.ncore), e_correlation=FMT % res['e_corr'], e_total=FMT % res['e_tot']),
        primitives=dict(rule='even-tempered members k=kc-nlo..kc+nhi of alpha0*beta^k around alpha_c=(2l+3)/(4<r^2>) '
                             'of each valence shell, for l <= lv+2',
                        nlo=nlo, nhi=nhi, sequences={LSYM[l]: dict(alpha0=FMT % v['alpha0'], beta='%.8f' % v['beta'],
                                                                   from_l=LSYM[v['from_l']])
                                                     for l, v in info['sequences'].items()},
                        added=added),
        minimal_shells=('dominant natural shells' if minimal == 'natural' else
                        'tabulated AAMBS shells; correlating shells projected off them and renormalised; '
                        'occupations are diagonal elements of the averaged density'),
        valence_shift_from_table={k: v for k, v in shift.items()},
        natural_occupations={LSYM[l]: [FMT % x for x in nat[l][0]] for l in sorted(nat)},
        electrons=dict(total=Z, in_stored_shells=float('%.8f' % kept_occ)),
        checks=dict(discarded_anisotropic_norm_fraction=float('%.6e' % an['aniso']),
                    reference_density_second_component_max_dev=float('%.3e' % sph)),
        software=dict(pyscf=pyscf.__version__, numpy=np.__version__),
    )
    el = dict(electron_shells=out_shells, n_core_orbitals=int(table_el['n_core_orbitals']),
              n_valence_orbitals=int(table_el['n_valence_orbitals']), n_correlating_orbitals=int(n_corr),
              provenance=prov)
    log(f'Z={Z:2d} {SYMBOLS[Z]:2s} {TERM[Z]} E_ref {ab.e_ref:.8f} E_corr {res["e_corr"]:.8f} '
        f'correlating orbitals {n_corr} electrons in stored shells {kept_occ:.6f}')
    return el


def check(data, tol_norm=1e-7, tol_orth=1e-7, log=print):
    """Self-check of a written set. Returns the number of failures.
    The tolerances are those of ten-digit coefficients and of the tabulated core shells, which are
    written verbatim (their own normalisation is good to ~1e-8)."""
    bad = 0
    tab = aambs_io.table()['elements']
    for z, el in sorted(data['elements'].items(), key=lambda kv: int(kv[0])):
        by_l, msgs = {}, []
        for sh in el['electron_shells']:
            l = sh['angular_momentum'][0]
            ex = np.array([float(x) for x in sh['exponents']])
            co = np.array([float(x) for x in sh['coefficients'][0]])
            by_l.setdefault(l, []).append((ex, co, sh))
        worst_n = worst_o = 0.0
        for l, lst in by_l.items():
            ex = lst[0][0]
            if any(len(e) != len(ex) or not np.allclose(e, ex, rtol=1e-12) for e, _, _ in lst):
                msgs.append(f'l={l}: shells do not share one exponent list')
                continue
            G = np.array([c for _, c, _ in lst]) @ prim_overlap(l, ex, ex) @ np.array([c for _, c, _ in lst]).T
            worst_n = max(worst_n, float(abs(np.diag(G) - 1).max()))
            worst_o = max(worst_o, float(abs(G - np.diag(np.diag(G))).max()))
            occ = [float(s['occupation']) for _, _, s in lst]
            if any(occ[i] < occ[i + 1] - 1e-7 for i in range(len(occ) - 1)):
                # shells of one l are stored minimal first, then correlating by tier: occupations descend
                msgs.append(f'l={l}: occupations do not descend')
        if worst_n > tol_norm:
            msgs.append(f'normalisation defect {worst_n:.2e}')
        if worst_o > tol_orth:
            msgs.append(f'intra-atomic orthogonality defect {worst_o:.2e}')
        # layout: minimal prefix in table order, core a contiguous prefix, correlating last
        roles = [s['role'] for s in el['electron_shells']]
        nmin = sum(1 for r in roles if r != 'correlating')
        if any(r == 'correlating' for r in roles[:nmin]) or any(r != 'correlating' for r in roles[nmin:]):
            msgs.append('correlating shells are not a suffix')
        tsh = tab[z]['electron_shells']
        got = [(s['n'], s['angular_momentum'][0]) for s in el['electron_shells'][:nmin]]
        if got != [(s['n'], s['angular_momentum'][0]) for s in tsh]:
            msgs.append('minimal shells are not in the order of aambs.json')
        ncore = 0
        for s in el['electron_shells']:
            if s['role'] != 'core':
                break
            ncore += 2 * s['angular_momentum'][0] + 1
        if ncore != el['n_core_orbitals'] or any(r == 'core' for r in roles[roles.index('valence'):]):
            msgs.append('core is not the contiguous prefix n_core_orbitals says it is')
        nval = sum(2 * s['angular_momentum'][0] + 1 for s in el['electron_shells'] if s['role'] == 'valence')
        ncor = sum(2 * s['angular_momentum'][0] + 1 for s in el['electron_shells'] if s['role'] == 'correlating')
        if nval != el['n_valence_orbitals'] or ncor != el['n_correlating_orbitals']:
            msgs.append('orbital counts disagree with the shells')
        # core shells are the tabulated ones
        dcore = 0.0
        for s, t in zip(el['electron_shells'][:nmin], tsh):
            if s['role'] != 'core':
                continue
            # coefficient by coefficient on the tabulated exponents; zero on the added ones
            tex = np.array([float(x) for x in t['exponents']])
            tco = np.array([float(x) for x in t['coefficients'][0]])
            for a_, c_ in zip(s['exponents'], s['coefficients'][0]):
                j = np.where(np.isclose(tex, float(a_), rtol=1e-9))[0]
                dcore = max(dcore, abs(float(c_) - (tco[j[0]] if len(j) else 0.0)))
        if dcore > 1e-9:
            msgs.append(f'core shells differ from aambs.json ({dcore:.2e})')
        # electron count and sphericity of the generating density
        p = el['provenance']
        ne = sum((2 * LSYM.index(l) + 1) * sum(float(x) for x in v) for l, v in p['natural_occupations'].items())
        if abs(ne - int(z)) > 1e-6:
            msgs.append(f'natural occupations sum to {ne:.8f}, not {z}')
        if p['checks']['reference_density_second_component_max_dev'] > 1e-10:
            msgs.append('m-averaged reference density depends on the M_L component')
        if p['reference']['span_defect_table_vs_recomputed_scf'] > 1e-6:
            msgs.append('tabulated shells are not the recomputed term-averaged SCF orbitals')
        log(f'Z={int(z):2d} {p["symbol"]:2s} norm {worst_n:.1e} orth {worst_o:.1e} core-vs-table {dcore:.1e} '
            f'electrons {ne:.8f} ' + ('OK' if not msgs else 'FAIL: ' + '; '.join(msgs)))
        bad += len(msgs)
    return bad


def tabulated_minimal(el, table_el):
    """One element of a work file with its valence shells replaced by the tabulated ones.

    The work file holds the dominant natural shells as the minimal basis. This returns the same
    element with the tabulated AAMBS valence shells instead (zero on the added primitives), and
    the correlating shells projected off every minimal shell and renormalised, tier by tier, so
    the whole set stays orthonormal. Occupations become diagonal elements of the averaged density
    as far as the stored natural shells carry it, which leaves out only the natural shells beyond
    the stored tiers. Returns the new element and the largest 1 - <tabulated|natural>^2 among the
    valence shells, which is how far the two variants are apart.
    """
    shells = [dict(s) for s in el['electron_shells']]
    by_l = {}
    for s in shells:
        by_l.setdefault(s['angular_momentum'][0], []).append(s)
    worst = 0.0
    for l, lst in by_l.items():
        ex = np.array([float(x) for x in lst[0]['exponents']])
        S = prim_overlap(l, ex, ex)
        natural = [np.array([float(x) for x in s['coefficients'][0]]) for s in lst]
        density = sum(float(s['occupation']) * np.outer(c, c) for s, c in zip(lst, natural))
        kept = []
        for s, c in zip(lst, natural):
            if s['role'] == 'correlating':
                new = c.copy()
                for r in kept:
                    new -= r * float(r @ S @ new) / float(r @ S @ r)
                new /= np.sqrt(float(new @ S @ new))
            else:
                tab = next(t for t in table_el['electron_shells']
                           if t['n'] == s['n'] and t['angular_momentum'] == [l])
                tex = np.array([float(x) for x in tab['exponents']])
                tco = np.array([float(x) for x in tab['coefficients'][0]])
                new = np.zeros(len(ex))
                for i, a_ in enumerate(ex):
                    j = np.where(np.isclose(tex, a_, rtol=1e-9))[0]
                    if len(j):
                        new[i] = tco[j[0]]
                if np.count_nonzero(new) != np.count_nonzero(tco):
                    raise RuntimeError('a tabulated primitive is missing from the augmented set')
                if s['role'] == 'valence':
                    worst = max(worst, 1.0 - float(new @ S @ c) ** 2 / float(new @ S @ new))
            kept.append(new)
            s['coefficients'] = [[FMT % x for x in new]]
            s['occupation'] = FMT % float(new @ S @ density @ S @ new)
    out = dict(el)
    out['electron_shells'] = shells
    prov = dict(el['provenance'])
    prov['minimal_shells'] = ('tabulated AAMBS shells; correlating shells projected off them and '
                              'renormalised; occupations are diagonal elements of the averaged density '
                              'over the stored natural shells')
    out['provenance'] = prov
    return out, worst


def install(work, set_name, directory, minimal_shells='natural', log=print):
    """Write the two files the program reads from a work file, and check them.

    `<set>.json` holds the minimal shells and names `<set>-correlating.json`, which holds the
    correlating shells of every element that has any. The split is the format's, not the
    method's: every reader of an atomic minimal basis counts the minimal basis from
    `electron_shells`, so nothing else may be in that list.

    minimal_shells 'table' installs the tabulated valence shells in place of the dominant natural
    ones (`tabulated_minimal`): one minimal basis for every level of theory, with the correlating
    shells made orthogonal to it.
    """
    if minimal_shells == 'table' and work['generator_settings']['minimal'] != 'table':
        table = aambs_io.table()['elements']
        work = dict(work)
        settings = dict(work['generator_settings'])
        settings['minimal'] = 'table, from the natural shells at installation'
        work['generator_settings'] = settings
        elements = {}
        for z in sorted(work['elements'], key=int):
            elements[z], shift = tabulated_minimal(work['elements'][z], table[z])
            log(f'Z={int(z):2d} tabulated valence shells in place of natural ones: '
                f'largest 1 - overlap^2 {shift:.1e}')
        work['elements'] = elements
        work['description'] = work['description'].replace(
            'natural shells of the', 'the AAMBS shells as the minimal basis, with the correlating '
            'shells taken from the natural shells of the')
    companion = set_name + '-correlating'
    minimal = dict(molssi_bse_schema=work['molssi_bse_schema'], name=work['name'],
                   description=work['description'], relativistic='none',
                   correlating_basis=companion, function_types=work['function_types'],
                   generator_settings=work['generator_settings'], elements={})
    corr = dict(molssi_bse_schema=work['molssi_bse_schema'], name=work['name'] + '-correlating',
                description='Atomic correlating shells of ' + set_name + ': the natural shells that follow '
                            'the minimal ones in the spherically averaged frozen-core UCCSD density of '
                            'the free atom, orthonormal to them. An element with one valence electron '
                            'has none and is not in this file.',
                relativistic='none', minimal_basis=set_name, function_types=work['function_types'],
                generator_settings=work['generator_settings'], elements={})
    for z in sorted(work['elements'], key=int):
        el = work['elements'][z]
        mine = [s for s in el['electron_shells'] if s['role'] != 'correlating']
        theirs = [s for s in el['electron_shells'] if s['role'] == 'correlating']
        prov = el['provenance']
        minimal['elements'][z] = dict(
            electron_shells=mine, n_core_orbitals=el['n_core_orbitals'],
            n_valence_orbitals=el['n_valence_orbitals'],
            n_correlating_orbitals=el['n_correlating_orbitals'],
            # The free atom these shells are the natural orbitals of: its ground term at the
            # level the density was made at. No kinetic/potential split is recorded.
            free_atom=dict(term=prov['reference']['term'],
                           energy=float(prov['correlation']['e_total']),
                           reference_energy=float(prov['reference']['e_reference_determinant']),
                           correlation_energy=float(prov['correlation']['e_correlation']),
                           method=prov['correlation']['method']),
            provenance=prov)
        if theirs:
            corr['elements'][z] = dict(electron_shells=theirs)
    bad = check_installed(minimal, corr, log=log)
    for name, data in ((set_name, minimal), (companion, corr)):
        path = os.path.join(directory, name + '.json')
        with open(path + '.tmp', 'w') as f:
            json.dump(data, f, indent=1)
            f.write('\n')
        os.replace(path + '.tmp', path)
        log(f'wrote {path} ({len(data["elements"])} elements)')
    return bad


def check_installed(minimal, corr, tol_norm=1e-7, tol_orth=1e-7, log=print):
    """The installed pair, as the program will read it. Returns the number of failures."""
    bad = 0
    tab = aambs_io.table()['elements']
    for z, el in sorted(minimal['elements'].items(), key=lambda kv: int(kv[0])):
        msgs = []
        shells = list(el['electron_shells']) + list(corr['elements'].get(z, {}).get('electron_shells', []))
        by_l = {}
        for sh in shells:
            l = sh['angular_momentum'][0]
            by_l.setdefault(l, []).append((np.array([float(x) for x in sh['exponents']]),
                                           np.array([float(x) for x in sh['coefficients'][0]])))
        worst_n = worst_o = 0.0
        for l, lst in by_l.items():
            C = np.array([c for _, c in lst])
            G = C @ prim_overlap(l, lst[0][0], lst[0][0]) @ C.T
            worst_n = max(worst_n, float(abs(np.diag(G) - 1).max()))
            worst_o = max(worst_o, float(abs(G - np.diag(np.diag(G))).max()))
        if worst_n > tol_norm:
            msgs.append(f'normalisation defect {worst_n:.2e}')
        if worst_o > tol_orth:
            msgs.append(f'minimal and correlating shells not orthonormal ({worst_o:.2e})')
        n_min = sum(2 * s['angular_momentum'][0] + 1 for s in el['electron_shells'])
        if n_min != el['n_core_orbitals'] + el['n_valence_orbitals']:
            msgs.append('n_core + n_valence is not the minimal function count')
        if (el['n_core_orbitals'], el['n_valence_orbitals']) != (tab[z]['n_core_orbitals'],
                                                                  tab[z]['n_valence_orbitals']):
            msgs.append('orbital counts differ from aambs.json')
        if [(s['n'], s['angular_momentum'][0]) for s in el['electron_shells']] != \
                [(s['n'], s['angular_momentum'][0]) for s in tab[z]['electron_shells']]:
            msgs.append('minimal shells are not in the order of aambs.json')
        n_corr = sum(2 * s['angular_momentum'][0] + 1
                     for s in corr['elements'].get(z, {}).get('electron_shells', []))
        if n_corr != el['n_correlating_orbitals']:
            msgs.append('n_correlating_orbitals disagrees with the correlating file')
        log(f'Z={int(z):2d} installed: norm {worst_n:.1e} orth {worst_o:.1e} minimal {n_min} '
            f'correlating {n_corr} ' + ('OK' if not msgs else 'FAIL: ' + '; '.join(msgs)))
        bad += len(msgs)
    extra = set(corr['elements']) - set(minimal['elements'])
    if extra:
        log('FAIL: the correlating file holds elements the minimal file does not: ' + ', '.join(sorted(extra)))
        bad += 1
    return bad


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[1])
    ap.add_argument('--elements', default=','.join(str(z) for z in SUPPORTED),
                    help='atomic numbers, e.g. 2,4-10 (default: every supported element)')
    ap.add_argument('--work', '--out', dest='out', default='caambs.work.json',
                    help='the work file: every element with all its shells and its provenance')
    ap.add_argument('--install', metavar='WORK',
                    help='write <set>.json and <set>-correlating.json from a work file, and check them')
    ap.add_argument('--set', default='caambs', help='name of the set --install writes')
    ap.add_argument('--directory', default=os.path.dirname(aambs_io.AAMBS_JSON),
                    help='where --install writes (default: basis_sets/aambs)')
    ap.add_argument('--install-minimal', default='natural', choices=('natural', 'table'),
                    help='with --install: keep the dominant natural shells as the minimal basis, or put '
                         'the tabulated AAMBS valence shells in their place')
    ap.add_argument('--aambs', default=aambs_io.AAMBS_JSON, help='the tabulated SCF set (aambs.json)')
    ap.add_argument('--tiers', type=int, default=1, choices=(1, 2), help='correlating tiers to store')
    ap.add_argument('--minimal', default='natural', choices=('natural', 'table'),
                    help='valence shells: dominant natural shells (default) or the tabulated AAMBS shells')
    ap.add_argument('--nlo', type=int, default=1)
    ap.add_argument('--nhi', type=int, default=2)
    ap.add_argument('--allow-uncorrelated', action='store_true',
                    help='also write H, Li, Na: tabulated minimal shells, no correlating shell')
    ap.add_argument('--from-study', metavar='DIR',
                    help='take the correlated natural shells from study_atoms.py results in DIR instead of '
                         'recomputing the UCCSD (same calls; for machines where the UCCSD does not fit in memory)')
    ap.add_argument('--resume', action='store_true',
                    help='keep the elements already in --out (same settings) and compute only the missing ones')
    ap.add_argument('--check', metavar='FILE', help='only run the self-check on an existing file')
    a = ap.parse_args(argv)
    aambs_io.set_table(a.aambs)
    if a.check:
        return 1 if check(json.load(open(a.check))) else 0
    if a.install:
        work = json.load(open(a.install))
        if check(work):
            sys.exit(f'{a.install} fails its self-check; nothing installed')
        return 1 if install(work, a.set, a.directory, a.install_minimal) else 0
    zs = parse_elements(a.elements)
    for z in zs:
        if z in ONE_ELECTRON and not a.allow_uncorrelated:
            sys.exit(f'Z={z}: one valence electron, no correlating shell is defined for the free atom '
                     f'(--allow-uncorrelated writes the minimal shells alone)')
        if z < 1 or z > 18:
            sys.exit(f'Z={z}: not supported (H-Ar only; see the module docstring)')
    out = dict(molssi_bse_schema=dict(schema_type='element', schema_version='0.1'), name='cAAMBS',
               description='Correlated accurate atomic minimal basis set, non-relativistic: natural shells of the '
                           'spherically averaged frozen-core UCCSD density of the free atom over the AAMBS '
                           'primitives augmented with even-tempered correlating functions; core shells are the '
                           'AAMBS shells (GAMESS, J. Chem. Phys. 152, 154102 (2020)). Atomic natural orbitals: '
                           'Almlof and Taylor, J. Chem. Phys. 86, 4070 (1987); Widmark, Malmqvist and Roos, '
                           'Theor. Chim. Acta 77, 291 (1990).',
               function_types=['gto'], elements={})
    settings = dict(tiers=a.tiers, minimal=a.minimal, nlo=a.nlo, nhi=a.nhi)
    out['generator_settings'] = settings
    done = {}
    if a.resume and os.path.exists(a.out):
        old = json.load(open(a.out))
        if old.get('generator_settings') != settings:
            sys.exit(f'{a.out} was written with other settings; not resuming')
        done = old['elements']
    for z in zs:
        if str(z) in done:
            print(f'Z={z:2d} taken from {a.out}')
        else:
            done[str(z)] = generate_element(z, a.nlo, a.nhi, a.tiers, a.minimal, study_dir=a.from_study)
        # written after every element (elements in order of Z), through a temporary file
        out['elements'] = {k: done[k] for k in sorted(done, key=int) if int(k) in zs or a.resume}
        with open(a.out + '.tmp', 'w') as f:
            json.dump(out, f, indent=1)
            f.write('\n')
        os.replace(a.out + '.tmp', a.out)
    return 1 if check(out) else 0


if __name__ == '__main__':
    sys.exit(main())
