"""metalquicha from Python.

Set a molecule up here; the MPI lives in Fortran.

    import mqc

    with mqc.session():
        water = mqc.System.from_xyz("cluster.xyz")
        water.auto_monomers()

        mbe = mqc.MBE(water, level=3, method="gfn2")
        low = mbe.run("screen")

**Every rank runs this file until `session()` is entered, and only rank 0
comes out of it.** Under `mpirun -np 64 python script.py` there are 64
interpreters; 63 of them enter `session()` and never return, spending the rest
of their lives inside Fortran waiting to be told what to compute. So:

  * Enter the session first. Anything above it -- reading a structure,
    parsing arguments -- happens 64 times, on a shared filesystem.
  * Anything after it happens once. Which is what you want, and is not
    obvious from reading the script.

The session must be closed or the other 63 ranks wait forever on a message
that never comes, which on a batch system burns the allocation rather than
failing. `with mqc.session()` handles that including on an exception; the bare
`begin()`/`end()` pair is there for a REPL.
"""

import contextlib
import ctypes
import json
import os

from . import _ffi

__all__ = [
    "session",
    "begin",
    "end",
    "n_ranks",
    "rank",
    "System",
    "MBE",
    "Result",
    "MQCError",
    "ELEMENTS",
    "DRIVERS",
    "pka",
    "bde",
    "spectra",
]

HARTREE_TO_EV = 27.211386245988

ELEMENTS = (
    # H through Og, matching mqc_elements.f90 exactly. It is a second copy of
    # that table and there is no mechanism keeping the two in step, so if this
    # ever needs editing, the real fix is to stop parsing structures here --
    # see System.from_xyz.
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
    "Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I "
    "Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt "
    "Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr "
    "Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og"
).split()

_NUMBER = {sym.upper(): i + 1 for i, sym in enumerate(ELEMENTS)}

#: Cordero covalent radii in Angstrom, Z = 1-96, copied from mqc_atomic_radii.f90
#: so perceive_monomers draws bonds where the Fortran perception does.
_COVALENT_RADII = [
    0.31, 0.28, 1.28, 0.96, 0.84, 0.76, 0.71, 0.66,
    0.57, 0.58, 1.66, 1.41, 1.21, 1.11, 1.07, 1.05,
    1.02, 1.06, 2.03, 1.76, 1.70, 1.60, 1.53, 1.39,
    1.39, 1.32, 1.26, 1.24, 1.32, 1.22, 1.22, 1.20,
    1.19, 1.20, 1.20, 1.16, 2.20, 1.95, 1.90, 1.75,
    1.64, 1.54, 1.47, 1.46, 1.42, 1.39, 1.45, 1.44,
    1.42, 1.39, 1.39, 1.38, 1.39, 1.40, 2.44, 2.15,
    2.07, 2.04, 2.03, 2.01, 1.99, 1.98, 1.98, 1.96,
    1.94, 1.92, 1.92, 1.89, 1.90, 1.87, 1.87, 1.75,
    1.70, 1.62, 1.51, 1.44, 1.41, 1.36, 1.36, 1.32,
    1.45, 1.46, 1.48, 1.40, 1.50, 1.50, 2.60, 2.21,
    2.15, 2.06, 2.00, 1.96, 1.90, 1.87, 1.80, 1.69,
]

#: Alkali and alkaline-earth metals, except Be, which does form covalent bonds.
#: Their contacts with a solvent shell are ionic, not monomer boundaries.
_IONIC_METALS = frozenset((3, 11, 19, 37, 55, 87, 12, 20, 38, 56, 88))


#: Driver names the Fortran side accepts, lowercased. Mirrored from
#: `calc_type_from_string` in `src/mqc_calc_types.f90`, including the aliases:
#: GAMESS spells the fragment-potential run MAKEFP, "optimize" is the QCSchema
#: name the decks use, and CREST is what "conformers" drives. Kept here so a
#: misspelled driver is refused at the call rather than after the deck has been
#: written and handed to the library.
DRIVERS = frozenset(
    [
        "energy",
        "gradient",
        "hessian",
        "makefp",
        "makeefp",
        "optimize",
        "optimization",
        "opt",
        "optimise",
        "optimisation",
        "conformers",
        "conformer",
        "crest",
    ]
)


class MQCError(RuntimeError):
    """Something Fortran refused to do, with the reason it gave."""


def _check(status, reader, reversed_args=False):
    if status != 0:
        raise MQCError(_ffi.message(reader, reversed_args) or f"status {status}")


# ---------------------------------------------------------------------------
#  Session
# ---------------------------------------------------------------------------


def begin():
    """Start MPI. Returns on rank 0; every other rank never comes back."""
    _check(_ffi.session_begin(), _ffi.session_last_error)


def end():
    """Release the workers and shut MPI down. Not optional."""
    _check(_ffi.session_end(), _ffi.session_last_error)


@contextlib.contextmanager
def session():
    """A session that is closed even if the body raises.

    An uncaught exception on rank 0 would otherwise leave every other rank
    blocked on a broadcast that never arrives -- a hang rather than a
    traceback, and on a batch system a hang that costs the whole allocation.
    """
    begin()
    try:
        yield
    finally:
        end()


def n_ranks():
    return int(_ffi.session_size())


def rank():
    return int(_ffi.session_rank())


# ---------------------------------------------------------------------------
#  System
# ---------------------------------------------------------------------------


class System:
    """A molecule, its partition into monomers, and its bonds.

    Coordinates are Angstrom here and Bohr inside; the boundary converts.
    Atom indices are 0-based, as Python expects. Monomer indices, where they
    appear in a term list, are 1-based -- that is the expansion's own
    convention and is not worth hiding, because the CSV a screen reads back
    uses it too.
    """

    def __init__(self, symbols=None, coords=None, numbers=None, charge=0, multiplicity=1):
        self._handle = _ffi.system_new()
        if not self._handle:
            raise MQCError("could not allocate a system")
        self._monomers = None
        self._numbers = None
        self._coords = None
        self._charge = 0
        if symbols is not None or numbers is not None:
            self.set_geometry(symbols, coords, numbers, charge, multiplicity)

    # -- construction -------------------------------------------------------

    @classmethod
    def from_xyz(cls, path, charge=0, multiplicity=1):
        """Read an .xyz file. Angstrom, as the format says."""
        with open(path) as handle:
            lines = handle.read().splitlines()
        n = int(lines[0].split()[0])
        symbols, coords = [], []
        for line in lines[2 : 2 + n]:
            parts = line.split()
            symbols.append(parts[0])
            coords.append([float(x) for x in parts[1:4]])
        return cls(symbols=symbols, coords=coords, charge=charge, multiplicity=multiplicity)

    def set_geometry(self, symbols=None, coords=None, numbers=None, charge=0, multiplicity=1):
        if numbers is None:
            if symbols is None:
                raise ValueError("give either symbols or numbers")
            numbers = [_NUMBER[str(s).strip().upper()] for s in symbols]
        flat = [float(x) for atom in coords for x in atom] if coords and hasattr(
            coords[0], "__len__"
        ) else [float(x) for x in coords]
        if len(flat) != 3 * len(numbers):
            raise ValueError(f"{len(numbers)} atoms but {len(flat)} coordinates")
        _check(
            _ffi.system_set_geometry(
                self._handle, len(numbers), _ffi.ints(numbers), _ffi.doubles(flat),
                int(charge), int(multiplicity),
            ),
            _ffi.system_last_error,
        )
        self._numbers = [int(z) for z in numbers]
        self._coords = [flat[3 * i : 3 * i + 3] for i in range(len(numbers))]
        self._charge = int(charge)
        return self

    # -- partition ----------------------------------------------------------

    def auto_monomers(self, tolerance=1.2):
        """Work the monomers out from the geometry.

        Connected components under a covalent-radius criterion, so for a
        cluster of intact molecules this is exactly right and for anything
        held together by covalent bonds it returns one monomer and there is
        nothing to expand. Fine for water, wrong for a peptide -- there,
        say which atoms go where and which bonds you cut.
        """
        _check(_ffi.system_auto_monomers(self._handle, float(tolerance)), _ffi.system_last_error)
        self._monomers = None
        return self

    def set_monomers(self, monomers, charges=None, multiplicities=None):
        """The partition, as a list of lists of 0-based atom indices."""
        monomers = [list(m) for m in monomers]
        n = len(monomers)
        width = max(len(m) for m in monomers)
        # Column per monomer, which is what fragment_atoms already is.
        packed = []
        for m in monomers:
            packed.extend(list(m) + [0] * (width - len(m)))
        _check(
            _ffi.system_set_monomers(
                self._handle, n, width,
                _ffi.ints(len(m) for m in monomers),
                _ffi.ints(packed),
                _ffi.ints(charges if charges is not None else [0] * n),
                _ffi.ints(multiplicities if multiplicities is not None else [1] * n),
            ),
            _ffi.system_last_error,
        )
        self._monomers = monomers
        return self

    @property
    def numbers(self):
        """Atomic numbers, as given to `set_geometry`."""
        return list(self._numbers or [])

    @property
    def charge(self):
        """Total charge of the system."""
        return self._charge

    @property
    def monomers(self):
        """The partition set from Python, as lists of 0-based atom indices.

        `auto_monomers` runs inside libmqc and its result is not handed back,
        so after it this raises; `perceive_monomers` gives a partition that
        can be read.
        """
        if self._monomers is None:
            raise MQCError(
                "no monomers were set from Python; call perceive_monomers or set_monomers"
            )
        return [list(m) for m in self._monomers]

    def perceive_monomers(self, tolerance=1.2, atom_charges=None):
        """Partition into covalently connected molecules, then charge them.

        The same criterion as `auto_monomers` -- d(i,j) < tolerance * (r_i + r_j)
        with Cordero radii -- done here so the partition is readable and the
        rule for ions is explicit: alkali and alkaline-earth metals (not Be)
        bond to nothing, so Na+ in a water cluster is its own monomer. An
        element with no tabulated radius bonds to nothing either.

        `atom_charges` is {atom: formal charge}, 0-based; see
        `assign_monomer_charges`. Monomers come out ordered by lowest atom.
        """
        if self._numbers is None:
            raise MQCError("no geometry set")
        n = len(self._numbers)
        radii = [
            0.0 if z in _IONIC_METALS or not 1 <= z <= len(_COVALENT_RADII)
            else _COVALENT_RADII[z - 1]
            for z in self._numbers
        ]
        parent = list(range(n))

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        for i in range(n):
            if not radii[i]:
                continue
            for j in range(i + 1, n):
                if not radii[j]:
                    continue
                limit = tolerance * (radii[i] + radii[j])
                d2 = sum((a - b) ** 2 for a, b in zip(self._coords[i], self._coords[j]))
                if d2 < limit * limit:
                    parent[find(j)] = find(i)
        groups = {}
        for i in range(n):
            groups.setdefault(find(i), []).append(i)
        self._monomers = sorted(groups.values(), key=lambda m: m[0])
        return self.assign_monomer_charges(atom_charges)

    def assign_monomer_charges(self, atom_charges=None):
        """Give each monomer the sum of `atom_charges` over its atoms.

        Checks that the atom indices exist, that the monomer charges add up to
        the system charge, and that every monomer has an even electron count,
        since each is declared a singlet. Raises ValueError otherwise.
        """
        monomers = self.monomers
        atom_charges = dict(atom_charges or {})
        n = len(self._numbers)
        bad = [a for a in atom_charges if not 0 <= a < n]
        if bad:
            raise ValueError(f"atom charge on {bad}: atoms are 0..{n - 1}")
        charges = [sum(atom_charges.get(a, 0) for a in m) for m in monomers]
        if sum(charges) != self._charge:
            raise ValueError(
                f"the atom charges sum to {sum(charges)} but the system charge is "
                f"{self._charge}"
            )
        for index, (m, q) in enumerate(zip(monomers, charges)):
            if (sum(self._numbers[a] for a in m) - q) % 2:
                raise ValueError(
                    f"monomer {index + 1} (atoms {m}) has charge {q} and an odd "
                    "number of electrons, so it cannot be a singlet"
                )
        return self.set_monomers(monomers, charges=charges, multiplicities=[1] * len(monomers))

    def set_bonds(self, bonds, orders=None):
        """Declare the connectivity, as (i, j) pairs of 0-based atoms.

        A bond whose atoms land in different monomers is marked broken and
        capped; that is derived here from the declared partition, not
        declared, so there is no flag to get wrong. What cannot be derived is
        a bond you never mentioned -- see `missing_bonds`.

        The C entry point below takes the broken flags explicitly rather than
        deriving them -- an arbitrary term list has no one partition to read
        them from. This wrapper does have one (`set_monomers`), so it fills
        them in the way `monomer_of` would: a bond is cut when its atoms have
        different owners, and an atom in no monomer owns 0, so two unowned
        atoms are not a cut.
        """
        bonds = [tuple(b) for b in bonds]
        n = len(bonds)
        owner = {
            atom: index
            for index, monomer in enumerate(self._monomers or [], start=1)
            for atom in monomer
        }
        broken = [1 if owner.get(b[0], 0) != owner.get(b[1], 0) else 0 for b in bonds]
        _check(
            _ffi.system_set_bonds(
                self._handle, n,
                _ffi.ints(b[0] for b in bonds),
                _ffi.ints(b[1] for b in bonds),
                _ffi.ints(orders if orders is not None else [1] * n),
                _ffi.ints(broken),
            ),
            _ffi.system_last_error,
        )
        return self

    def perceive_bonds(self, tolerance=1.2):
        """Fill the bond list in from the geometry, and declare it."""
        _check(_ffi.system_perceive_bonds(self._handle, float(tolerance)), _ffi.system_last_error)
        return self

    def set_fragment_potentials(self, paths):
        """Name an effective fragment potential for each monomer, in order.

        This is what makes ``method="efp2"`` mean anything: EFP2 solves no
        wavefunction, it evaluates the interaction between potentials that were
        solved when they were made. One per monomer, all of them -- a fragment
        with no potential is not a quantum fragment here, it is a fragment the
        sum cannot include, and that mixed calculation is a deck-only feature.

        Make the potentials with ``driver="makefp"``, which writes
        ``<label>.efp`` for the system it is given:

            water = mqc.System.from_xyz("water.xyz")
            water.set_monomers([[0, 1, 2]])
            mqc.MBE(water, level=0, method="hf", basis="6-31g",
                    driver="makefp").run(label="water")

            dimer.set_fragment_potentials(["water.efp", "water.efp"])
            mqc.MBE(dimer, level=0, method="efp2").run()

        The files are read when the calculation runs, so a bad path fails
        there, with the parse error that comes with it, rather than here.
        """
        paths = [str(p) for p in paths]
        if not paths:
            raise ValueError("give one potential per monomer")
        encoded = [p.encode("utf-8") for p in paths]
        stride = max(len(p) for p in encoded)
        if stride > 256:
            raise ValueError("a potential path is longer than 256 characters")
        packed = b"".join(p.ljust(stride) for p in encoded)
        _check(
            _ffi.system_set_fragment_potentials(
                self._handle, len(paths), stride, packed
            ),
            _ffi.system_last_error,
        )
        return self

    def missing_bonds(self, tolerance=1.2):
        """Bonds the geometry implies across monomers that you did not declare.

        Non-zero means fragments with uncapped valences -- radicals, and a
        converged energy for them. `run` refuses rather than reporting this,
        so this is for looking before you get there.
        """
        return int(_ffi.system_count_missing_bonds(self._handle, float(tolerance)))

    # -- state --------------------------------------------------------------

    def compute_bond_orders(self, variant="gfn2", accuracy=0.0, basis="6-31g"):
        """Compute bond orders over the whole system and keep them.

        Two different calculations behind one call, and the difference is not
        a detail:

        * `variant="gfn2"` or `"gfn1"` runs one xTB single point and takes its
          Wiberg-Mayer orders. Cheap enough to ask again for every trial
          fragmentation, which is what these are for. `accuracy` <= 0 takes
          tblite's default; `basis` is ignored, xTB brings its own.
        * `variant="mayer"` converges a real RHF in `basis` and takes Mayer's
          orders off its density. Closed shell only, and it costs what an SCF
          costs -- on a large system pick the basis deliberately.

        The two are different quantities and agree only as a ranking. Checking
        that the ranking survives is the reason both are here: it says whether
        the cheap orders can be trusted to decide where a molecule is cut.
        Ask `bond_order_scheme` to see which is on the handle.

        Over the whole system, not the monomers: the point of these is to
        decide where the monomers should be, so a partition cannot be an
        input. Computed once and read many times.
        """
        if variant.lower() == "mayer":
            if _ffi.system_compute_mayer_bond_orders is None:
                raise MQCError(
                    "Mayer bond orders need the integrals backend, and this "
                    "build does not have it. Reconfigure with "
                    "-DMQC_ENABLE_CZT=ON, or use variant='gfn2', which is a "
                    "different quantity from a semi-empirical Hamiltonian."
                )
            name = basis.encode("utf-8")
            _check(
                _ffi.system_compute_mayer_bond_orders(self._handle, len(name), name),
                _ffi.system_last_error,
            )
            return self
        name = variant.encode("utf-8")
        _check(
            _ffi.system_compute_bond_orders(
                self._handle, len(name), name, float(accuracy)
            ),
            _ffi.system_last_error,
        )
        return self

    @property
    def bond_order_scheme(self):
        """Which calculation produced the current orders, or "" if none have.

        "xtb" or "mayer". Worth checking before comparing two systems or two
        runs: the numbers are only comparable if they came from the same
        question.
        """
        buf = ctypes.create_string_buffer(32)
        _ffi.system_bond_order_scheme(self._handle, 32, buf)
        return buf.value.decode("utf-8", "replace")

    def bond_order_valences(self):
        """The Mayer valence of each atom, `sum_B B_AB`, in input order.

        Only after `compute_bond_orders(variant="mayer")`: the xTB path
        reports no valence of its own, and summing its rows would be a number
        nobody computed. Raises otherwise.
        """
        n = self.n_atoms
        buf = (_ffi._c_double * max(n, 1))()
        _check(
            _ffi.system_get_bond_order_valences(self._handle, n, buf),
            _ffi.system_last_error,
        )
        return [buf[i] for i in range(n)]

    @property
    def has_bond_orders(self):
        """Whether `compute_bond_orders` has run on this system."""
        return bool(_ffi.system_has_bond_orders(self._handle))

    def bond_orders(self):
        """The full matrix, as a list of rows.

        Symmetric, zero on the diagonal. A real single bond comes back near
        one and a hydrogen bond near a few hundredths, which is the separation
        a distance criterion cannot make. Which definition produced it is
        `bond_order_scheme`.
        """
        n = self.n_atoms
        buf = (_ffi._c_double * max(n * n, 1))()
        _check(
            _ffi.system_get_bond_orders(self._handle, n, buf),
            _ffi.system_last_error,
        )
        # Column-major out of Fortran, and symmetric, so either reading gives
        # the same answer -- built row-wise here because that is what a caller
        # indexing [i][j] expects.
        return [[buf[j * n + i] for j in range(n)] for i in range(n)]

    def bond_order(self, i, j):
        """One pair, 0-based. Raises if the orders have not been computed."""
        value = float(_ffi.system_bond_order(self._handle, int(i), int(j)))
        if value < 0.0:
            raise MQCError(
                "bond order unavailable: compute_bond_orders() first, "
                "and check the atom indices are in range"
            )
        return value

    def compute_charges(self, scheme="chelpg", basis="6-31g"):
        """Run one RHF and keep its atomic partial charges.

        Unlike `compute_bond_orders`, this costs a real SCF in the basis you
        name -- xTB is cheap enough to point at anything, an RHF is not. On a
        large system pick the basis deliberately.

        `scheme` is "chelpg", "mulliken", "hirshfeld" or "mbis". Prefer CHELPG unless
        the question is specifically about basis-function populations: on
        water, going from 6-31G to aug-cc-pVDZ moves the Mulliken charge on
        oxygen from -0.79 to -0.30, while CHELPG moves from -0.94 to -0.74. The
        molecule did not change; one of the two numbers is mostly reporting the
        basis. Hirshfeld divides the density by fixed free-atom shares and
        moves little, -0.35 to -0.32 on the same oxygen, though its charges
        are smaller in magnitude; it needs a build with libxc, which its free
        atoms are solved with. MBIS fits its pro-atoms to the molecule, gives
        charges the size of CHELPG's, and moves least of all: -0.91 to -0.92.

        Closed shell only -- an odd electron count raises rather than being
        quietly paired up.
        """
        if _ffi.system_compute_charges is None:
            raise MQCError(
                "charges need the libcint integrals backend, and this build "
                "does not have it. Reconfigure with -DMQC_ENABLE_CZT=ON."
            )
        which = scheme.encode("utf-8")
        name = basis.encode("utf-8")
        _check(
            _ffi.system_compute_charges(
                self._handle, len(which), which, len(name), name
            ),
            _ffi.system_last_error,
        )
        return self

    @property
    def has_charges(self):
        """Whether `compute_charges` has run on this system."""
        if _ffi.system_has_charges is None:
            return False
        return bool(_ffi.system_has_charges(self._handle))

    @property
    def charge_scheme(self):
        """Which scheme produced the current charges, or "" if none have been.

        Worth checking before comparing charges between systems: Mulliken and
        CHELPG disagree by design, so the numbers are only comparable if they
        came from the same question.
        """
        if _ffi.system_charge_scheme is None:
            return ""
        buf = ctypes.create_string_buffer(32)
        _ffi.system_charge_scheme(self._handle, 32, buf)
        return buf.value.decode("utf-8", "replace")

    def charges(self):
        """The partial charges, one per atom, in input order.

        They sum to the molecular charge -- for CHELPG because the fit is
        solved under that constraint, for Mulliken because the trace says so.
        """
        if _ffi.system_get_charges is None:
            raise MQCError("this build has no charges; see compute_charges()")
        n = self.n_atoms
        buf = (_ffi._c_double * max(n, 1))()
        _check(
            _ffi.system_get_charges(self._handle, n, buf),
            _ffi.system_last_error,
        )
        return [buf[i] for i in range(n)]

    def charge_on(self, i):
        """One atom, 0-based. Raises if the charges have not been computed.

        A partial charge is legitimately negative, so there is no sentinel
        value available; the binding returns NaN and this turns it into an
        exception rather than letting it propagate into arithmetic.
        """
        if _ffi.system_charge_on is None:
            raise MQCError("this build has no charges; see compute_charges()")
        value = float(_ffi.system_charge_on(self._handle, int(i)))
        if value != value:  # NaN
            raise MQCError(
                "charge unavailable: compute_charges() first, and check the "
                "atom index is in range"
            )
        return value

    @property
    def n_atoms(self):
        return int(_ffi.system_n_atoms(self._handle))

    @property
    def n_monomers(self):
        return int(_ffi.system_n_monomers(self._handle))

    @property
    def n_bonds(self):
        return int(_ffi.system_n_bonds(self._handle))

    @property
    def bonds_declared(self):
        """Whether bonds were stated. Not the same as having any."""
        return bool(_ffi.system_bonds_declared(self._handle))

    def __repr__(self):
        return (
            f"<mqc.System {self.n_atoms} atoms, {self.n_monomers} monomers, "
            f"{self.n_bonds} bonds{'' if self.bonds_declared else ' (undeclared)'}>"
        )

    def __del__(self):
        handle, self._handle = getattr(self, "_handle", None), None
        if handle:
            _ffi.system_free(handle)


# ---------------------------------------------------------------------------
#  Terms and results
# ---------------------------------------------------------------------------


def _fragment_gradients():
    """The last run's rigid-fragment gradient, or None if it had none."""
    empty = _ffi.doubles([])
    n = _ffi.run_fragment_gradient(0, empty, empty, empty)
    if n <= 0:
        return None
    buffers = [_ffi.doubles([0.0] * (3 * n)) for _ in range(3)]
    _ffi.run_fragment_gradient(n, *buffers)
    names = ("translational_gradient", "rotational_gradient", "reference_point")
    return [
        {name: list(buffer[3 * k : 3 * k + 3]) for name, buffer in zip(names, buffers)}
        for k in range(n)
    ]


class Result:
    """What came back, and where the rest of it was written."""

    def __init__(self, energy, label, wrote, fragment_gradients=None):
        self.energy = energy
        self.label = label
        self.wrote = wrote
        #: What each rigid fragment feels, after a ``method="efp2",
        #: driver="gradient"`` run, else None. One dict per monomer:
        #: ``translational_gradient`` (dE/dX, Hartree/Bohr),
        #: ``rotational_gradient`` (dE/dw, Hartree/radian, axes fixed in
        #: space) and the ``reference_point`` it is turned about, the
        #: monomer's centre of mass in Bohr. **Gradients, not forces**: the
        #: force and the torque are minus these. Handed over in memory, so it
        #: is here whether or not the run wrote its output.
        self.fragment_gradients = fragment_gradients

    @property
    def fingerprint(self):
        """Identity of the calculation that produced this, or None.

        The thing to compare before reusing any of these energies. It covers
        the geometry, the partition, the bonds, the method and the thresholds,
        and deliberately not the logging or the rank count -- so a checkpoint
        from a batch run matches an interactive rerun of the same science and
        nothing else.
        """
        if not self.wrote:
            return None
        path = f"output_{self.label}.json"
        if not os.path.exists(path):
            return None
        with open(path) as handle:
            document = json.load(handle)
        for entry in document.values():
            if isinstance(entry, dict) and "fingerprint" in entry:
                return entry["fingerprint"]
        return None

    @property
    def gap_ev(self):
        """HOMO-LUMO gap of the whole system in eV, or None.

        Only an unfragmented run has one. A fragmented run returns None on
        purpose rather than a number assembled from its fragments, because no
        such assembly exists -- see `Term.gap_ev`.
        """
        document = self._output_document()
        if not document:
            return None
        return document.get("homo_lumo_gap_ev")

    @property
    def sapt(self):
        """The SAPT0 decomposition, term by term, or None.

        Only a ``method="sapt0"`` run has one, and only one that wrote its
        output: the terms travel in ``output_<label>.json`` rather than through
        the energy, which is a single number and here is the total interaction.
        The keys are the ones the deck path prints -- ``elst10``, ``exch10``,
        ``ind20_r``, ``disp20`` and the rest -- so a number can be compared
        against another program's term of the same name rather than against a
        sum that happens to match.
        """
        document = self._output_document()
        if not document:
            return None
        terms = document.get("sapt")
        return dict(terms) if isinstance(terms, dict) else None

    @property
    def efp(self):
        """The EFP2 interaction energy term by term, or None.

        ``electrostatics``, ``polarization``, ``exchange_repulsion``,
        ``dispersion``, ``charge_transfer`` and their ``total``, in Hartree.
        After a gradient run ``fragments`` holds what `fragment_gradients`
        does. Read from the run's output, so None without one.
        """
        return self._section("efp")

    @property
    def bonding(self):
        """The intrinsic energy decomposition, or None.

        Present when the run asked for one --
        ``properties={"bonding_analysis": {"type": "gms_quao",
        "energy_decomposition": True}}`` -- and wrote its output. Three keys:

        ``energy_of_formation``
            The molecule against its free atoms, in Hartree.
        ``atoms``
            One entry per atom, 0-based: its ``energy`` (everything happening
            inside that atom), the ``free_atom`` it would be on its own, and
            the ``adaptation`` between them -- what it cost to prepare it in
            the shape the molecule needs.
        ``pairs``
            One entry per pair, ``i < j``, carrying the full pair energy once:
            ``energy``, the ``classical`` part an electrostatic model could
            produce, and the ``interference`` that is left, which is where the
            analysis argues covalent binding lives.

        **For a single determinant the pieces add up exactly**:
        ``sum(atoms) + sum(pairs)`` is the total energy, because the
        decomposition is a regrouping of that sum rather than a model of it.
        That identity is the thing to assert when using this.

        For a correlated wave function it does not, and the gap is not an
        error: it is the part of the density living outside the quasi-atomic
        span the analysis is summed over. On water in 6-31G a CAS(4,4) leaves
        23 millihartree there. Take ``result.energy - sum(pieces)`` as the
        measure of how much of the wave function the decomposition is
        describing, not as a bug.

        The tables are printed too, whatever the verbosity; this is the same
        numbers in a form a script can screen on.
        """
        document = self._output_document()
        if not document:
            return None
        return document.get("bonding_energy")

    @property
    def bonding_formation(self):
        """The energy of formation, resolved into seven contributions, or None.

        Present after a ``properties={"bonding_analysis": {"type": "gms_quao",
        "adaptation_split": True}}`` run that wrote its output. Hartree
        throughout, atom indices 0-based.

        ``rows``
            The seven contributions of Del Angel Cruz, Gordon and Ruedenberg,
            J. Am. Chem. Soc. 147, 42262 (2025), Table 1, in the paper's
            order. Each has a ``name`` (``configurational_promotion``,
            ``orbital_modification``, ``antisymmetry_exclusion``,
            ``coulombic_interaction``, ``sharing_intra_atomic``,
            ``sharing_coulombic``, ``interference``) and its ``energy``,
            ``kinetic`` and ``potential`` part.
        ``no_sharing``, ``sharing``, ``energy_of_formation``
            Rows one to four, rows five to seven, and all seven, each with
            the same three parts.
        ``atoms``
            Per atom: the ``charge`` it was measured with (zero, or one for a
            bare proton), the ``free_atom`` and ``quasi_atom`` energies and the
            three intra-atomic steps between them, each with ``energy``,
            ``kinetic``, ``nuclear_attraction``, ``electron_repulsion`` and
            the same again by ``shells`` (``valence``, ``core_valence``,
            ``core``).
        ``energy``, ``energy_no_sharing``, ``neutral_weight``
            The full valence wave function the table resolves, its
            projection on the determinants that leave every atom neutral, and
            that projection's squared norm.
        ``s2``
            ``<S^2>`` of that full valence wave function: ``S(S+1)`` to
            rounding, of the spin the multiplicity names.
        ``free_atom``
            Which free atom the molecule was measured against, in words.

        **The rows sum to** ``energy_of_formation`` **exactly**, and that is
        ``energy`` less the atoms' ``free_atom`` energies: the identities to
        assert when using this. The first three rows and the total depend on
        the free atom, so compare them only between runs whose ``free_atom``
        reads the same; rows four to seven do not.

        On a Hartree-Fock run the wave function resolved is a full valence CI
        over the Hartree-Fock orbitals, so ``energy`` is not `energy`.
        """
        return self._section("bonding_formation")

    @property
    def bonding_correlating(self):
        """Where a correlated density sits outside the valence space, or None.

        Present after a bonding analysis of a correlated density -- a CASSCF
        or CASCI wave function, or closed-shell RI-MP2 with
        ``properties={"density": "relaxed", ...}`` -- on a ``minimal_basis``
        that carries atomic correlating shells (``"caambs"``,
        ``"caambs-scf"``). Electrons throughout, atom indices 0-based.

        ``electrons``
            The trace of the density analysed.
        ``quasi_atomic_electrons``, ``correlating_electrons``, ``remainder``
            The electrons in the quasi-atomic orbitals, in the quasi-atomic
            correlating orbitals, and in neither. **The three sum to**
            ``electrons``; ``remainder`` is how complete the resolution is.
        ``atoms``
            One entry per atom: how many correlating ``orbitals`` it has, the
            ``electrons`` in them, and the ``weakest_overlap`` any of them
            was claimed with -- how much of that orbital lies in the atom's
            own correlating shells. An atom whose element the set has no
            correlating shells for (hydrogen, lithium, sodium) has
            ``has_shells`` false, no orbitals and zeros; what it would have
            held is in ``remainder``.
        ``correlating_basis``
            The set the correlating shells came from.

        None for a Hartree-Fock reference, which has nothing outside the
        quasi-atomic orbitals to assign, and when the molecule's basis is too
        small to hold the correlating orbitals, which the log says.
        """
        return self._section("bonding_correlating")

    @property
    def gradient_norm(self):
        """Norm of the nuclear gradient in Hartree/Bohr, or None.

        Only a run that asked for one and wrote its output has this. The JSON
        carries the norm rather than the full array, which is enough to tell a
        correct gradient from a wrong one without moving 3N numbers through it.
        """
        document = self._output_document()
        if not document:
            return None
        return document.get("gradient_norm")

    @property
    def frequencies(self):
        """Harmonic frequencies in cm^-1, or None.

        Only a ``driver="Hessian"`` run that wrote its output has these.
        Imaginary modes come back negative, which is the convention the
        vibrational analysis writes and the one every other code prints: a
        first-order saddle point is one negative entry, not a complex number.

        The companion arrays -- reduced masses, force constants, IR
        intensities -- are on `vibrational_analysis`, which is this without
        the convenience.
        """
        analysis = self.vibrational_analysis
        if not analysis:
            return None
        modes = analysis.get("frequencies_cm1")
        return list(modes) if modes is not None else None

    @property
    def ir_intensities(self):
        """IR intensities in km/mol, one per mode, or None.

        Present only when the run computed dipole derivatives as well as the
        Hessian; a Hessian on its own gives frequencies and no intensities, so
        this returns None where `frequencies` does not.
        """
        analysis = self.vibrational_analysis
        if not analysis:
            return None
        intensities = analysis.get("ir_intensities_km_mol")
        return list(intensities) if intensities is not None else None

    @property
    def raman_activities(self):
        """Raman scattering activities in Angstrom^4/amu, one per mode, or None.

        Written when the Hessian deck asked for ``properties.raman``. An
        activity is a property of the molecule alone; the intensity a
        spectrometer records also carries the laser frequency and the
        temperature. The depolarization ratios are
        ``raman_depolarization_ratios`` on `vibrational_analysis`.
        """
        analysis = self.vibrational_analysis
        if not analysis:
            return None
        activities = analysis.get("raman_activities_A4_amu")
        return list(activities) if activities is not None else None

    @property
    def vibrational_analysis(self):
        """The whole vibrational block, or None.

        ``n_modes``, ``frequencies_cm1``, ``reduced_masses_amu``,
        ``force_constants_mdyne_ang`` and -- when dipole derivatives were
        computed -- ``ir_intensities_km_mol``. Returned raw rather than
        reshaped, so the keys match what the deck path writes and a number can
        be compared against another program's field of the same name.
        """
        return self._section("vibrational_analysis")

    @property
    def thermochemistry(self):
        """The RRHO thermochemistry block, or None.

        Follows a Hessian, since it is built from the frequencies. Carries the
        conditions it was evaluated at (``temperature_K``, ``pressure_atm``),
        what it assumed about the molecule (``symmetry_number``, ``is_linear``,
        ``n_real_frequencies``, ``n_imaginary_frequencies``), the zero-point
        energy in both units, and nested ``partition_functions``,
        ``thermal_corrections_hartree``, ``total_energies_hartree`` and
        ``moments_of_inertia_amu_ang2``.

        The imaginary count is worth reading before the free energy: RRHO has
        nothing to say about a saddle point, and the number is still printed.
        """
        return self._section("thermochemistry")

    @property
    def dipole(self):
        """The dipole moment, or None.

        ``x``, ``y``, ``z`` in atomic units and ``magnitude_debye`` beside
        them, which is the one to quote and the one that is basis-set
        sensitive enough to be worth comparing rather than trusting.
        """
        return self._section("dipole")

    @property
    def nmr_shielding(self):
        """Nuclear magnetic shieldings from the run, or None.

        ``units`` is ``"ppm"`` and ``atoms`` is one entry per nucleus in input
        order: ``atom`` (1-based), ``element``, ``isotropic``, ``anisotropy``
        and the full ``tensor``, first index the field's direction and second
        the nuclear moment's. A chemical shift is a reference compound's
        isotropic shielding minus this one, at the same level of theory.
        ``probes``, when the deck asked for points off the nuclei, has for
        each its ``position_angstrom``, ``isotropic``, ``anisotropy``,
        ``nics``, ``nics_zz`` and ``tensor``.
        """
        return self._section("nmr_shielding")

    @property
    def electric_field_gradient(self):
        """Electric field gradients at the nuclei from the run, or None.

        ``units`` is ``"atomic units"`` and ``atoms`` is one entry per nucleus
        in input order: ``atom`` (1-based), ``element``, the ``tensor``, its
        ``principal`` values ``[Vxx, Vyy, Vzz]`` ordered by magnitude and the
        ``asymmetry`` ``(Vxx - Vyy)/Vzz``. An element with a quadrupolar
        isotope also has ``isotope``, ``quadrupole_moment_barn`` and
        ``quadrupole_coupling_mhz``, the constant ``e Q Vzz / h``.
        """
        return self._section("electric_field_gradient")

    @property
    def spin_spin_coupling(self):
        """Indirect nuclear spin-spin couplings from the run, or None.

        ``terms`` lists the contributions the couplings are the sum of
        (``fermi_contact``, ``spin_dipole``, ``paramagnetic_spin_orbit`` and
        ``diamagnetic_spin_orbit``, or fewer), ``atoms`` gives each nucleus's
        ``isotope`` and ``g_factor``, and ``j_hz`` and
        ``reduced_1e19_T2_per_J`` are square symmetric matrices in the order
        of ``atoms``, zero on the diagonal. ``contributions`` has the same
        two matrices for each term, when more than the contact term was
        computed.
        """
        return self._section("spin_spin_coupling")

    @property
    def atomic_charges(self):
        """Partial charges from the run, or None.

        ``scheme`` names what produced them, ``sum`` is what they have to add
        up to, and ``atoms`` is one entry per atom in input order carrying
        ``atom`` (1-based), ``charge`` and, for an unrestricted run,
        ``spin_population``.

        This is the charges a *calculation* wrote. `System.compute_charges` is
        the other route and answers without running a driver; they agree when
        asked for the same scheme on the same density.
        """
        return self._section("atomic_charges")

    @property
    def bond_orders(self):
        """The run's bond orders, or None.

        Present after a ``properties={"bond_orders": {...}}`` run. ``scheme``
        names the definition (``"mayer"``, ``"wiberg_lowdin"`` or ``"xtb"``),
        ``matrix`` is the square matrix in input atom order, zero on the
        diagonal, and ``atoms`` carries each atom's ``valence``, the sum of
        its row.

        On a fragmented run over a many-body expansion the matrix is every
        term's expanded as the energy is, and ``mbe_level`` says to what
        order; it is absent for one calculation's matrix.

        This is the bond orders a *calculation* wrote.
        `System.compute_bond_orders` is the other route, for deciding where
        to cut a molecule before running anything.
        """
        return self._section("bond_orders")

    @property
    def quao_bond_index(self):
        """The quasi-atomic bond index, or None.

        Present after a ``properties={"bonding_analysis": {"type":
        "gms_quao"}}`` run. ``matrix`` is the atom-pair bond index, the sum of
        squared bond orders between the quasi-atomic orbitals of two atoms --
        Wiberg's bond order in that basis -- square, in input atom order,
        zero on the diagonal. ``kinetic_bond_order_kcal_mol`` sits beside it
        for one calculation; on a many-body expansion only the index is
        expanded, and ``mbe_level`` says to what order.

        Under ``driver="InteractionEnergy"`` the reference fragment's bonding
        is in `interaction_energy` instead, term by term.
        """
        return self._section("quao_bond_index")

    @property
    def fukui(self):
        """The Fukui analysis, or None.

        Present after a ``properties={"fukui": ...}`` run. ``atoms`` carries
        ``f_plus``, ``f_minus``, ``f_zero`` and ``dual`` per atom, and the
        global reactivity descriptors -- ``chemical_potential``,
        ``hardness``, ``electrophilicity``, ``ionisation_potential``,
        ``electron_affinity`` -- sit beside it.

        ``anion_bound`` is the one to check first. A negative electron
        affinity means the anion is unbound in this basis, and every f_minus
        derived from it describes a state that does not exist.
        """
        return self._section("fukui")

    @property
    def excited_states(self):
        """The linear-response spectrum, or None.

        Present after a run whose deck carried
        ``keywords.excited_states`` with ``n_states`` above zero, which is
        an unfragmented energy run -- every other driver, and every
        fragmented deck, is refused when the input is read, because the
        spectrum would be solved once per displacement or once per fragment
        and then discarded.

        ``method`` and ``spin`` record what was asked for: which response
        problem produced the roots is not recoverable from the numbers, and
        a TDA energy and an RPA one are different quantities. ``states`` is
        one object per root in ascending order, each carrying ``state``,
        ``spin``, ``excitation_energy_hartree`` and
        ``excitation_energy_ev``, with ``oscillator_strength`` and
        ``transition_dipole`` beside them once the run computed any.

        With ``keywords.excited_states.spin_orbit`` set, ``spin_orbit``
        holds the coupling: ``operator``, ``ground_triplet_cm1`` (one per
        triplet) and ``singlet_triplet_cm1`` (one row per singlet), each
        summed over the triplet's three components, in cm^-1; and
        ``levels``, the spin-orbit states ascending, each with
        ``energy_hartree`` from the spin-free ground state,
        ``excitation_energy_ev`` from the lowest level and
        ``singlet_weight``, averaged over a degenerate set.
        """
        return self._section("excited_states")

    @property
    def pie_terms(self):
        """The GMBE inclusion-exclusion terms, or None.

        Only an overlapping-fragment run has these. ``count`` is how many
        survived with a non-zero coefficient, and ``terms`` carries each
        subsystem's ``atom_indices``, ``coefficient``, ``energy`` and
        ``weighted_energy``. A term whose coefficient cancelled is not
        written, so the count is of what was actually evaluated.
        """
        return self._section("pie_terms")

    @property
    def interaction_energy(self):
        """One fragment's interaction energy, or None.

        Present after a ``driver="InteractionEnergy"`` run, which names the
        fragment with ``keywords.fragmentation.reference_fragment``. ``total``
        is the sum of every many-body correction whose term contains that
        fragment, in Hartree, with ``total_kcal_mol`` beside it, and
        ``by_level`` splits it by term size. ``reference_energy`` is the
        fragment's own energy. ``reference_fragment`` is 0-based as the deck
        wrote it, ``reference_monomer`` the same fragment numbered from 1 as
        in the breakdown.

        Such a run reports **no total energy**: its term list was reduced to
        what these corrections need, so ``energy`` on this result means
        nothing and this block is the answer.
        """
        return self._section("interaction_energy")

    def _section(self, name):
        """One object out of the output document, or None if it is absent.

        Every block below is optional: it is there when the run produced it
        and missing otherwise, and a caller asking for frequencies after an
        energy should get None rather than an exception.
        """
        document = self._output_document()
        if not document:
            return None
        section = document.get(name)
        return dict(section) if isinstance(section, dict) else None

    def _output_document(self):
        if not self.wrote:
            return None
        path = f"output_{self.label}.json"
        if not os.path.exists(path):
            return None
        with open(path) as handle:
            document = json.load(handle)
        for entry in document.values():
            if isinstance(entry, dict):
                return entry
        return None

    @property
    def breakdown_csv(self):
        """The per-fragment CSV, if files were written.

        This is where a screen reads from: one row per term, with the monomer
        indices, the term energy and its n-body delta.
        """
        return f"output_{self.label}_fragments.csv" if self.wrote else None

    @property
    def counterpoise(self):
        """The counterpoise scheme the run used, ``"vmfc"`` or ``"ssfc"``, or None."""
        document = self._output_document()
        scheme = document.get("counterpoise") if document else None
        return scheme if scheme and scheme != "none" else None

    def breakdown(self, include_auxiliary=False):
        """The per-term rows: monomers, energy, n-body delta, distance.

        Distinct from `MBE.terms`, which is only the monomer indices -- these
        rows carry what the calculation found, and are what a threshold is
        applied to.

        Under counterpoise the file also holds *auxiliary* rows: a subset
        solved in a larger basis, which its parent subtracts and the total
        never sums. Under VMFC that is every row with ghosts; under SSFC every
        ghosted row with one real monomer. They are left out unless
        `include_auxiliary` is set, so the rows that remain are the terms of
        the expansion, one per set of real monomers, each with its corrected
        delta. A row's ghosted monomers are in `Term.ghosts`.
        """
        path = self.breakdown_csv
        if not path or not os.path.exists(path):
            raise MQCError(
                f"no breakdown file for '{self.label}'; run with write_to_file=True"
            )
        scheme = self.counterpoise
        rows = []
        with open(path) as handle:
            header = next(handle).strip().split(",")
            # The monomer columns are m1, m2, ... -- m followed by digits.
            # Matching a bare "m" prefix also swallows sibling columns like
            # "mult", which would then read as a phantom extra monomer.
            mcols = [i for i, name in enumerate(header) if name[1:].isdigit() and name.startswith("m")]
            ie, idelta = header.index("energy"), header.index("delta_energy")
            idist = header.index("distance") if "distance" in header else None
            iscf = header.index("scf") if "scf" in header else None
            ihomo = header.index("homo") if "homo" in header else None
            ilumo = header.index("lumo") if "lumo" in header else None
            iconn = header.index("connected") if "connected" in header else None
            for line in handle:
                if not line.strip():
                    continue
                cells = line.split(",")
                ghosts = tuple(-int(cells[i]) for i in mcols if int(cells[i]) < 0)
                real = tuple(int(cells[i]) for i in mcols if int(cells[i]) > 0)
                if not include_auxiliary and _is_auxiliary(real, ghosts, scheme):
                    continue
                rows.append(
                    Term(
                        real,
                        float(cells[ie]),
                        float(cells[idelta]),
                        float(cells[idist]) if idist is not None else None,
                        _converged(cells[iscf]) if iscf is not None else None,
                        _number(cells, ihomo),
                        _number(cells, ilumo),
                        _connected(cells[iconn]) if iconn is not None else None,
                        ghosts,
                    )
                )
        return rows

    def unconverged(self):
        """Terms whose SCF did not converge, from the breakdown.

        Empty is the answer you want. Non-empty means this energy was built
        from those terms anyway -- which only happens when the run asked for
        it with allow_crap_scf, and is exactly the list to screen out or
        recompute.
        """
        return [t for t in self.breakdown() if t.converged is False]

    def __repr__(self):
        return f"<mqc.Result {self.energy:.10f} Ha>"


class Term:
    """One term of the expansion, as read back from a breakdown."""

    __slots__ = ("monomers", "energy", "delta", "distance", "converged", "homo",
                 "lumo", "connected", "ghosts")

    def __init__(self, monomers, energy, delta, distance, converged=None,
                 homo=None, lumo=None, connected=None, ghosts=()):
        self.monomers = monomers  # 1-based, as the expansion counts them; real monomers only
        self.ghosts = tuple(ghosts)
            #: Monomers present as ghost centres -- basis functions, no
            #: nucleus -- under counterpoise; empty otherwise. 1-based.
        self.energy = energy
        self.delta = delta  #: n-body contribution -- what a threshold is on
        self.distance = distance
        self.converged = converged
            #: True, False, or None when the method did not report. None is
            #: not a claim that it converged.
        self.homo = homo   #: Hartree, or None if the method reported no pair
        self.lumo = lumo   #: Hartree, or None
        self.connected = connected
            #: Two-body terms only; None on every other level and on a run
            #: that wrote no such column. True means the two monomers are
            #: joined by a covalent bond the partition cut, so `delta` carries
            #: the energy of re-forming it and is not an interaction energy.

    @property
    def gap_ev(self):
        """HOMO-LUMO gap of *this fragment*, in eV, or None.

        Per fragment, and there is no system-wide counterpart: gaps are not
        additive, so no sum of these is the molecule's gap. For that, run the
        system unfragmented and read `Result.gap_ev`.

        What these are good for is finding the fragments worth worrying
        about. A small gap is where an SCF struggles to converge and where a
        single determinant is the weakest description, so the tail of this
        column and the `NO` rows of the scf column tend to be the same rows.
        """
        if self.homo is None or self.lumo is None:
            return None
        return (self.lumo - self.homo) * HARTREE_TO_EV

    @property
    def level(self):
        return len(self.monomers)

    def __repr__(self):
        ghosts = f" ghosts={self.ghosts}" if self.ghosts else ""
        return f"<Term {self.monomers}{ghosts} delta={self.delta:+.3e}>"


def _is_auxiliary(real, ghosts, scheme):
    """Whether a counterpoise row is subtracted by its parent and never summed.

    The Python twin of `is_auxiliary_row`: under VMFC every ghosted row; under
    SSFC a ghosted row with one real monomer, the one-body term being each
    monomer in its own basis.
    """
    if not ghosts:
        return False
    if scheme == "ssfc":
        return len(real) == 1
    return True


# ---------------------------------------------------------------------------
#  MBE
# ---------------------------------------------------------------------------


class MBE:
    """A many-body expansion over a system.

    The settings become a JSON document -- the same one `mqc` reads from a
    deck, less the molecules -- which is what crosses to the other ranks.
    `keywords` is the escape hatch: anything the deck accepts can be put
    there, and it is merged over what the arguments produced.

    `level=0` is a single calculation on the whole system rather than an
    expansion over it, which is how every method that is not a fragmentation
    method is run from here -- coupled cluster, CASSCF, SAPT0 and the rest.
    The system still needs a partition, because the validator wants one
    whether or not the expansion uses it, and for SAPT0 and EFP2 the partition
    is the physics: those two read the monomers as the interacting pieces.

    The deck's keyword blocks are named arguments of their own -- `scf`,
    `correlation`, `cc`, `mcscf`, `dft`, `guess`, `xtb`, `pcm` -- each a dict
    taking the keys that block takes in a deck. They are dicts rather than
    scalars so that a key added to the schema is reachable without this
    signature moving, and named rather than left to `keywords` so that what a
    method needs is discoverable from `help(mqc.MBE)`: an active space is not
    an obscure setting for a CASSCF, it is the calculation.
    """

    def __init__(
        self,
        system,
        level=2,
        method="gfn2",
        basis=None,
        aux_basis=None,
        density_fitting=False,
        functional=None,
        relativistic=None,
        ecp=None,
        driver="Energy",
        cutoffs=None,
        unchecked=False,
        allow_crap_scf=False,
        checkpoint=None,
        verbosity="info",
        backend=None,
        pcm=None,
        scf=None,
        correlation=None,
        cc=None,
        mcscf=None,
        dft=None,
        hessian=None,
        optimization=None,
        efp=None,
        guess=None,
        xtb=None,
        properties=None,
        keywords=None,
        system_options=None,
    ):
        self.system = system
        self.level = int(level)
        self.method = method
        self.basis = basis
        self.aux_basis = aux_basis
        self.density_fitting = density_fitting
        self.functional = functional
        # Both change the Hamiltonian, so they are named here beside `basis`
        # and `functional`. `relativistic` is "sfx2c1e" or None; `ecp` names an
        # effective core potential such as "def2-ecp". The deck refuses the two
        # together, and either on a path that would drop it.
        self.relativistic = relativistic
        self.ecp = ecp
        if str(driver).strip().lower() not in DRIVERS:
            raise ValueError(
                f"unknown driver {driver!r}. Choose one of "
                f"{', '.join(sorted(DRIVERS))}."
            )
        self.driver = driver
        self.cutoffs = dict(cutoffs) if cutoffs else None
        self.unchecked = bool(unchecked)
        self.allow_crap_scf = bool(allow_crap_scf)
        self.checkpoint = checkpoint
            #: Append each fragment as it finishes, and resume from what is
            #: already there. Missing file -> created; existing -> resumed,
            #: unless it was written by a different calculation, which is
            #: refused rather than reused. A .h5 name gets the binary backend,
            #: which is required anyway once the driver needs derivatives.
        self.verbosity = verbosity
        # Continuum solvation. A dict rather than a set of scalars, so it reads the
        # way the deck does and gains keys without this signature moving. It could
        # go through `keywords` -- and did, before this existed -- but solvation
        # changes the Hamiltonian, and things that do that are named arguments
        # here alongside `functional` and `basis`.
        # "cuest"/"gpu", "libcint"/"cpu", "terco", or None for the build's default. A
        # request that cannot be honoured is refused rather than substituted.
        self.backend = backend
        self.pcm = dict(pcm) if pcm else None
        # One dict per keyword block of the deck, in the deck's own names, each
        # merged into `keywords` by `settings`. `scf` merges over what
        # `allow_crap_scf` and `density_fitting` produced rather than replacing
        # it, so the two spellings of a fitted SCF do not fight.
        self.scf = dict(scf) if scf else None
        self.correlation = dict(correlation) if correlation else None
        self.cc = dict(cc) if cc else None
        self.mcscf = dict(mcscf) if mcscf else None
        self.dft = dict(dft) if dft else None
        # The derivative blocks. `hessian` follows `driver="Hessian"` and
        # `optimization` follows `driver="Optimize"`, so they arrive with the
        # driver that needs them rather than on their own.
        self.hessian = dict(hessian) if hessian else None
        self.optimization = dict(optimization) if optimization else None
        self.efp = dict(efp) if efp else None
        self.guess = dict(guess) if guess else None
        self.xtb = dict(xtb) if xtb else None
        # `properties` is not a keyword block: it sits beside `keywords` in the
        # deck, and the distinction is the one the schema draws -- keywords say
        # how to compute the wave function and change the number that comes
        # out, properties ask for something further to be done with it and
        # change nothing. A bonding analysis is the second kind, which is why
        # it does not make the driver something other than an energy.
        self.properties = dict(properties) if properties else None
        self.keywords = dict(keywords) if keywords else {}
        self.system_options = dict(system_options) if system_options else {}
            #: Escape hatch for the deck's `system` block. Not called `system`
            #: because that is the molecule -- the first argument here.
        self._terms = None

    # -- the settings document ---------------------------------------------

    def settings(self):
        """The JSON that will be sent. Print it when a run surprises you."""
        model = {"method": self.method}
        if self.basis:
            model["basis"] = self.basis
        if self.aux_basis:
            model["aux_basis"] = self.aux_basis
        if self.functional:
            model["functional"] = self.functional
        if self.relativistic:
            model["relativistic"] = self.relativistic
        if self.ecp:
            model["ecp"] = self.ecp

        scf = {}
        if self.allow_crap_scf:
            # Off unless asked for. A non-converged SCF yields a number of the
            # right magnitude, so the run must stop rather than quietly fold it
            # into the total; this says "I know, keep going, tell me at the end".
            scf["allow_crap_scf"] = True
        if self.density_fitting:
            # Asked for, never inferred from aux_basis being set: that name
            # carries a default, so inferring would mean every Hartree-Fock
            # quietly fitted. The difference is around 5e-5 Hartree -- big
            # enough to matter, small enough to pass for convergence noise.
            scf["density_fitting"] = True

        fragmentation = {"method": "MBE", "level": self.level}
        if self.cutoffs:
            fragmentation["cutoff_method"] = "distance"
            fragmentation["cutoffs"] = self.cutoffs

        document = {
            "schema": {"name": "mqc-python", "version": "1.0"},
            "model": model,
            "driver": self.driver,
            "keywords": {"fragmentation": fragmentation, **({"scf": scf} if scf else {})},
            "system": {
                "logger": {"level": self.verbosity},
                "unchecked_input": self.unchecked,
            },
        }
        if self.checkpoint:
            document["system"]["checkpoint"] = str(self.checkpoint)

        # The keyword blocks, in the deck's own names. Merged rather than
        # assigned so that `scf={"maxiter": 200}` beside `allow_crap_scf=True`
        # keeps both, and written before `keywords` below so the escape hatch
        # still wins over everything -- it is the last word by construction, or
        # it is not an escape hatch.
        for name, block in (
            ("scf", self.scf),
            ("correlation", self.correlation),
            ("cc", self.cc),
            ("mcscf", self.mcscf),
            ("dft", self.dft),
            ("guess", self.guess),
            ("xtb", self.xtb),
            ("hessian", self.hessian),
            ("optimization", self.optimization),
            ("efp", self.efp),
        ):
            if block:
                _merge(document["keywords"], {name: dict(block)})
        if self.properties is not None:
            document["properties"] = dict(self.properties)

        # Both blocks get an escape hatch, and for the same reason: a key
        # added to the deck schema should be reachable from here without
        # waiting for a named argument. `checkpoint` was not, for a while,
        # which made restart invisible from Python.
        if self.backend is not None:
            document["backend"] = self.backend
        if self.pcm is not None:
            document["keywords"]["pcm"] = dict(self.pcm)
        _merge(document["keywords"], self.keywords)
        _merge(document["system"], self.system_options)
        return document

    # -- the term list ------------------------------------------------------

    def terms(self):
        """The terms this expansion will compute: tuples of 1-based monomers.

        Indices only -- no energies, because none have been computed yet. For
        the rows a finished run produced, see `Result.breakdown`.

        Generated on demand and cached, so screening is read-modify-write on
        one list rather than a new one each time.
        """
        if self._terms is None and self.level < 2:
            # `fraglist_generate` starts at pairs, so a monomers-only
            # expansion has no n-mers for it to make and it refuses. That is
            # right for the generator and wrong as an answer: MBE(1) is a
            # legitimate calculation -- it is the first term of every other
            # one -- and its term list is just the monomers.
            self._terms = [(i,) for i in range(1, self.system.n_monomers + 1)]
        if self._terms is None:
            handle = _ffi.fraglist_new()
            try:
                _check(
                    _ffi.fraglist_generate(handle, self.system.n_monomers, self.level),
                    _ffi.fraglist_last_error, True,
                )
                _check(_ffi.fraglist_close_subsets(handle), _ffi.fraglist_last_error, True)
                self._terms = _read_terms(handle)
            finally:
                _ffi.fraglist_free(handle)
        return list(self._terms)

    def keep(self, predicate):
        """Screen the term list, then close it under subsets.

        The predicate is handed one term at a time as a tuple of 1-based
        monomer indices -- `len(t)` is its level -- so a screen against a
        previous run reads that run's breakdown into a set and tests
        membership.

        The closure is not optional and not a convenience. An n-body term's
        delta is its energy less the delta of every proper subset, so a
        screen that keeps a trimer and drops one of its dimers has not
        approximated the expansion -- it has made one that cannot be
        assembled. Dropped subsets are put back, so the list that runs may be
        longer than the one the predicate chose. `run` refuses a list that is
        not closed, so leaving this out fails loudly rather than quietly.
        """
        kept = [t for t in self.terms() if predicate(t)]
        if not kept:
            raise MQCError("the screen kept nothing")
        handle = _ffi.fraglist_new()
        try:
            width = max(len(t) for t in kept)
            packed = []
            for term in kept:
                packed.extend(list(term) + [0] * (width - len(term)))
            _check(
                _ffi.fraglist_set(handle, _ffi.ints(packed), len(kept), width),
                _ffi.fraglist_last_error, True,
            )
            _check(_ffi.fraglist_close_subsets(handle), _ffi.fraglist_last_error, True)
            self._terms = _read_terms(handle)
        finally:
            _ffi.fraglist_free(handle)
        return self

    def set_terms(self, terms):
        """Hand over a list outright -- a restart, or a screen done elsewhere."""
        self._terms = None
        return self.keep(lambda t: t in {tuple(x) for x in terms})

    # -- running ------------------------------------------------------------

    def run(self, label="mqc", write_to_file=True):
        """Compute, on every rank of the job.

        Returns the energy and, with `write_to_file`, leaves the JSON summary
        and the per-fragment CSV behind. The two are independent: a screening
        pass wants the number to decide with *and* the breakdown to screen on.
        """
        payload = json.dumps(self.settings()).encode()
        name = _check_label(label).encode()

        handle = None
        try:
            if self._terms is not None:
                handle = _ffi.fraglist_new()
                width = max(len(t) for t in self._terms)
                packed = []
                for term in self._terms:
                    packed.extend(list(term) + [0] * (width - len(term)))
                _check(
                    _ffi.fraglist_set(handle, _ffi.ints(packed), len(self._terms), width),
                    _ffi.fraglist_last_error, True,
                )

            energy = ctypes.c_double(0.0)
            status = _ffi.run(
                self.system._handle, handle or None,
                len(payload), payload, len(name), name,
                1 if write_to_file else 0, ctypes.byref(energy),
            )
            _check(status, _ffi.run_last_error)
            return Result(
                energy.value, str(label), bool(write_to_file),
                fragment_gradients=_fragment_gradients(),
            )
        finally:
            if handle:
                _ffi.fraglist_free(handle)

    def __repr__(self):
        n = "?" if self._terms is None else len(self._terms)
        return f"<mqc.MBE level={self.level} {self.method} terms={n}>"


def _check_label(label):
    """Reject a label the output files will not come back under.

    The label names the output, and Fortran treats it as a *filename*: it
    strips any directory and everything after the last dot, the way it derives
    `output_water.json` from `water.json`. So a label like "tau0.001" writes
    `output_tau0_*`, and "tau0.002" writes over it -- two runs, one set of
    files, no complaint from anything. A later `breakdown()` then reads
    whichever run finished last while believing it has the one it asked for.

    Refused here rather than silently rewritten, because a label the caller
    chose and a file they cannot find is a better failure than a file they can
    find with the wrong numbers in it.
    """
    name = str(label)
    if not name:
        raise ValueError("a run needs a label; it names the output files")
    stem = name.rsplit("/", 1)[-1]
    if "." in stem:
        stem = stem.rsplit(".", 1)[0]
    if stem != name:
        raise ValueError(
            f"label {name!r} would write its output as {stem or '(nothing)'!r} -- "
            "the label names a file, so dots and slashes are eaten. Use "
            f"{name.replace('/', '_').replace('.', '_')!r} instead."
        )
    return name


def _number(cells, index):
    """A float from a breakdown cell, or None when the column is blank."""
    if index is None or index >= len(cells):
        return None
    text = cells[index].strip()
    if not text:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _connected(cell):
    """The connected column: True, False, or None where it does not apply.

    Blank on anything that is not a two-body term, because the question does
    not arise there and a False would read as a reassurance.
    """
    word = cell.strip().upper()
    if word == "YES":
        return True
    if word == "NO":
        return False
    return None


def _converged(cell):
    """Map the table's scf column back to a tri-state."""
    text = cell.strip().lower()
    if text == "yes":
        return True
    if text == "no":
        return False
    return None


def _read_terms(handle):
    count = _ffi.fraglist_count(handle)
    width = _ffi.fraglist_max_level(handle)
    buf = (ctypes.c_int * (count * width))()
    _check(_ffi.fraglist_get(handle, buf, count, width), _ffi.fraglist_last_error, True)
    return [
        tuple(m for m in buf[i * width : (i + 1) * width] if m > 0) for i in range(count)
    ]


def _merge(into, extra):
    """Deep-merge `extra` over `into`, so a keywords dict can override one key."""
    for key, value in extra.items():
        if isinstance(value, dict) and isinstance(into.get(key), dict):
            _merge(into[key], value)
        else:
            into[key] = value


# Last, because `pka` and `bde` reach back for `MBE`, `System` and `_check_label` and
# those have to exist by the time they are called; their arithmetic imports nothing
# from here.
from . import bde, pka, spectra  # noqa: E402
