"""Read the tabulated AAMBS (basis_sets/aambs/aambs.json) and build
PySCF primitive (fully uncontracted) atoms from it.

Conventions
-----------
* Coefficients in aambs.json are over *normalised* primitive Gaussians and each
  contracted shell is normalised to 1; PySCF's uncontracted basis functions are
  normalised primitives as well, so a tabulated coefficient vector is directly
  an AO-coefficient vector over the primitive shells of that angular momentum
  (one coefficient per primitive, the same for every m).
* Exponents are listed diffuse -> tight, as in the table.
"""
import json
import os

import numpy as np
from pyscf import gto

AAMBS_JSON = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                           '..', '..', 'basis_sets', 'aambs', 'aambs.json'))
SYMBOLS = ['X', 'H', 'He', 'Li', 'Be', 'B', 'C', 'N', 'O', 'F', 'Ne',
           'Na', 'Mg', 'Al', 'Si', 'P', 'S', 'Cl', 'Ar']
LSYM = 'spdfgh'
_table = None


def set_table(path):
    """Use another aambs.json (default: the one in the metalquicha checkout)."""
    global _table, AAMBS_JSON
    AAMBS_JSON = path
    _table = None


def table():
    global _table
    if _table is None:
        _table = json.load(open(AAMBS_JSON))
    return _table


def aambs_shells(Z):
    """Return {l: (exponents ndarray, [(n, coeff ndarray), ...])} for element Z."""
    el = table()['elements'][str(Z)]
    out = {}
    for sh in el['electron_shells']:
        l = sh['angular_momentum'][0]
        ex = np.array([float(x) for x in sh['exponents']])
        co = np.array([float(x) for x in sh['coefficients'][0]])
        if l not in out:
            out[l] = (ex, [])
        assert np.allclose(out[l][0], ex)
        out[l][1].append((sh['n'], co))
    return out, el['n_core_orbitals'], el['n_valence_orbitals']


def even_tempered_ratio(ex):
    r = ex[1:] / ex[:-1]
    return float(np.exp(np.mean(np.log(r)))), float(r.max() - r.min())


def build_atom(Z, prims, spin=None, charge=0):
    """prims: {l: array of exponents}. Fully uncontracted spherical basis,
    shells ordered by l then by exponent as given."""
    sym = SYMBOLS[Z]
    bas = []
    for l in sorted(prims):
        for a in prims[l]:
            bas.append([l, [float(a), 1.0]])
    mol = gto.M(atom=f'{sym} 0 0 0', basis={sym: bas}, spin=spin if spin is not None else (Z - charge) % 2,
                charge=charge, cart=False, verbose=0, symmetry=False)
    return mol


def ao_index(prims):
    """AO offsets: idx[l][i] = slice of the 2l+1 AOs of primitive i of angular momentum l."""
    idx = {}
    off = 0
    for l in sorted(prims):
        idx[l] = []
        for _ in prims[l]:
            idx[l].append(np.arange(off, off + 2 * l + 1))
            off += 2 * l + 1
    return idx, off


def radial_overlap(mol, prims):
    """S_l[i,j]: overlap between normalised primitives i,j of angular momentum l (m-independent)."""
    S = mol.intor('int1e_ovlp')
    idx, _ = ao_index(prims)
    out = {}
    for l in idx:
        first = [ix[0] for ix in idx[l]]
        out[l] = S[np.ix_(first, first)]
    return out
