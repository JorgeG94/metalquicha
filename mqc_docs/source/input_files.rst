.. _input_files:

==================
Input File Formats
==================

(this file was partially generated with an LLM but carefully checked by me, Jorge)

Metalquicha reads JSON input files.

.. contents::
   :local:
   :depth: 2

Overview
========

The workflow is:

1. Create a JSON file with your calculation setup
2. Run metalquicha with it

.. note::

   **Changed in 0.2.0.** Earlier versions read a separate section-based
   ``.mqc`` format, generated from your JSON by a ``mqc_prep.py`` helper.
   That intermediate step is gone: ``mqc`` reads the JSON directly, and both
   the ``.mqc`` format and ``mqc_prep.py`` have been removed. Your existing
   JSON inputs work unchanged -- drop the conversion step and pass the
   ``.json`` file where you used to pass the ``.mqc`` one. If you hand-wrote
   ``.mqc`` files, see :ref:`migrating_from_mqc` below.

JSON Input Format
=================

Complete JSON Schema
--------------------

Here is a complete example with all available options:

.. code-block:: json

   {
     "schema": {
       "name": "mqc-frag",
       "version": "1.0"
     },
     "molecules": [{
       "xyz": "path/to/geometry.xyz",
       "molecular_charge": 0,
       "molecular_multiplicity": 1,
       "fragments": [[0,1,2], [3,4,5]],
       "fragment_charges": [0, 0],
       "fragment_multiplicities": [1, 1]
     }],
     "model": {
       "method": "XTB-GFN1",
       "basis": "cc-pVDZ",
       "aux_basis": "cc-pVDZ-RIFIT"
     },
     "keywords": {
       "scf": {
         "maxiter": 300,
         "tolerance": 1e-6
       },
       "fragmentation": {
         "method": "gmbe",
         "level": 2,
         "embedding": "none",
         "cutoff_method": "distance",
         "distance_metric": "min",
         "cutoffs": {
           "dimer": 10.0,
           "trimer": 8.0
         }
       }
     },
     "system": {
       "logger": {
         "level": "Verbose"
       }
     },
     "driver": "Energy"
   }

Types of Values
---------------

Every value has to be of the type its key takes, and one that is not is refused
with the key, the type expected and the type given, as in
``molecules[0].geometry[5] must be a number, and the deck gives it a string``.
Entries of a list are counted from zero in such a message.

- A whole number does where a real is wanted, and ``50.0`` does for ``50``.
  ``1.5`` is not a count, ``"0.74 A"`` is not a number and ``"yes"`` is not
  ``true``.
- A section is an object: ``"scf": "tight"`` is refused, and ``"scf": {}`` asks
  for the defaults.
- ``schema.name`` and ``schema.version`` are strings, and a number does for
  either: no calculation reads them.
- ``null`` is no value of any key, section or list entry. To leave a key at its
  default, leave the key out.

Backend Selection
-----------------

Which integral backend runs, as a root-level key beside ``driver``:

.. code-block:: json

   "backend": "cuest"

- ``auto`` (default): cuEST when the build has it, the CPU path otherwise. This
  is the historical behaviour and what every existing deck gets.
- ``cuest``, or ``gpu``: require the GPU backend. A build without cuEST is
  **refused**, with the CMake flag that would fix it, rather than falling back --
  a deck that asked for cuEST and silently ran on the CPU would report a
  provenance and a timing that were not true. Asking for it alongside MP2 or
  coupled cluster is refused too, since those have no GPU implementation here.
- ``libcint``, or ``cpu``: force the CPU path even on a build that has cuEST,
  which is how the two are compared against each other.
- ``terco``: run the whole SCF inside terco, on the device. Energies,
  gradients, Hessians and the properties terco has, restricted to what its
  kernels cover -- see :doc:`installation`. Never selected by ``auto``: it has
  to be asked for by name.

An unrecognised name is refused rather than treated as ``auto``, so a typo
cannot quietly select a different implementation.

Schema Section
--------------

Required section that identifies the input format:

.. code-block:: json

   "schema": {
     "name": "mqc-frag",
     "version": "1.0"
   }

- ``name``: Must be ``"mqc-frag"``
- ``version``: Currently ``"1.0"``

Molecules Section
-----------------

Defines the molecular system(s) to calculate. Can contain multiple molecules for conformer/isomer studies.

Geometry Specification
^^^^^^^^^^^^^^^^^^^^^^

**Option 1: External XYZ file (recommended)**

.. code-block:: json

   "molecules": [{
     "xyz": "path/to/geometry.xyz",
     "molecular_charge": 0,
     "molecular_multiplicity": 1
   }]

**Option 2: Inline geometry**

.. code-block:: json

   "molecules": [{
     "geometry": {
       "symbols": ["H", "O", "H"],
       "coordinates": [
         [0.0, 0.0, 0.0],
         [0.0, 0.0, 0.96],
         [0.76, 0.0, -0.24]
       ]
     },
     "molecular_charge": 0,
     "molecular_multiplicity": 1
   }]

Fragment Definition
^^^^^^^^^^^^^^^^^^^

For fragmented calculations, specify which atoms belong to each fragment:

.. code-block:: json

   "fragments": [
     [0, 1, 2],      // Fragment 1: atoms 0, 1, 2
     [3, 4, 5],      // Fragment 2: atoms 3, 4, 5
     [6, 7, 8]       // Fragment 3: atoms 6, 7, 8
   ],
   "fragment_charges": [0, 0, 0],
   "fragment_multiplicities": [1, 1, 1]

**Notes**:

- Atom indices are **0-based** (first atom is 0)
- Fragment charges must sum to ``molecular_charge``
- Fragment multiplicities must be consistent with ``molecular_multiplicity``
- Fragments can overlap under ``method: "gmbe"``

Periodic Cell (Optional)
^^^^^^^^^^^^^^^^^^^^^^^^

The box a periodic system repeats in, in the unit of the geometry:

.. code-block:: json

   "cell": [12.42, 12.42, 12.42]

Three numbers are the edges of a rectangular box, six the edges and the angles in
degrees (``a b c alpha beta gamma``), nine the three vectors one after another. The
deck has to have a single molecule. See :ref:`periodic-systems` for which
calculations use it; every other one refuses it.

Connectivity (Optional)
^^^^^^^^^^^^^^^^^^^^^^^

For hydrogen capping at broken bonds:

.. code-block:: json

   "bonds": [
     {"atom_i": 2, "atom_j": 3, "bond_order": 1, "is_broken": true},
     {"atom_i": 5, "atom_j": 6, "bond_order": 1, "is_broken": true}
   ]

When a bond is marked ``is_broken: true``, metalquicha adds hydrogen caps at the break points.

Model Section
-------------

Specifies the quantum chemistry method:

.. code-block:: json

   "model": {
     "method": "XTB-GFN1",
     "basis": "cc-pVDZ",
     "ecp": "def2-ecp",
     "aux_basis": "cc-pVDZ-RIFIT",
     "unrestricted": false
   }

**Supported methods**. Spelling is case-insensitive, and an ``XTB-`` prefix is
stripped before matching, so ``XTB-GFN2`` and ``gfn2`` are the same request.

Semi-empirical, through tblite:

- ``GFN1`` (also ``GFN1-xTB``, ``XTB-GFN1``)
- ``GFN2`` (also ``GFN2-xTB``, ``XTB-GFN2``)

Ab initio, on the CPU through libfint:

- ``HF`` (also ``RHF``, ``UHF``, ``Hartree-Fock``) -- an odd electron count or a
  multiplicity above one selects the unrestricted path whatever the spelling says
- ``MP2``, and ``SCS-MP2`` / ``SOS-MP2`` for the spin-component-scaled variants
  (and their ``RI-`` / ``DF-`` forms). MP2 always runs on a Hartree-Fock
  reference: a ``model.functional`` in the deck is ignored, and a warning at the
  start of the run says so. For DFT with an MP2 term use a double hybrid --
  ``model.method`` ``dft`` with ``b2plyp``, ``b2gp-plyp`` or ``mpw2plyp``.
- ``CCSD`` and ``CCSD(T)``, on a Hartree-Fock reference too: a
  ``model.functional`` is ignored with the same warning
- ``RI-`` or ``DF-`` on any correlated method asks for the density-fitted route:
  ``RI-MP2``, ``RI-CCSD``, ``RI-CCSD(T)``
- ``DLPNO-MP2`` -- RI-MP2 in local pair natural orbitals, for large closed-shell
  molecules; see :doc:`dlpno_mp2`
- ``CASSCF`` (also ``MCSCF``) and ``CASCI`` -- one method with the orbitals free
  or frozen; both need ``keywords.mcscf`` to say what the active space is

**Basis sets.** ``basis`` is required by every ab initio method and ignored by the
semi-empirical ones, which carry their own parameters.

``aux_basis`` is where an auxiliary basis is named, and it serves both a
density-fitted reference and a density-fitted correlation treatment.
``keywords.correlation.aux_basis`` gives the correlation a set of its own, for a
run whose reference wants a ``-jkfit`` set and whose correlation wants an
``-rifit`` one. It is for energies only over a fitted reference.

Without that key one set covers both fits when a run does both. That is fine in the
direction it usually runs -- a RIFIT set fitting J and K is ordinary practice,
worth about 1.7 mHartree on a total energy against exact J and K and largely
cancelling in anything relative. The reverse is worth a warning and gets one: a
JKFIT set fitting a ``(ia|jb)`` block gives a correlation energy whose error is not
the RI error it is meant to be. Naming an auxiliary basis does **not** by itself
density-fit the reference -- that is ``keywords.scf.density_fitting``, asked for
rather than inferred.

``cartesian`` reads the basis in Cartesian form whatever its file declares --
6d rather than 5d, 10f rather than 7f. It defaults to false, meaning the file
decides, and it is a no-op for a basis with no shell above p, where the two
forms are the same functions.

It is not a preference. For a shell above p the two forms span different
spaces, so this changes the answer rather than its representation: water at
cc-pVDZ/B3LYP goes from 24 basis functions and -76.420342 Hartree to 25 and
-76.421536. Both are correct, and they are correct for different models.

It exists because the convention is not something a basis set *name* settles.
BSE is inconsistent about it -- 6-31G* is marked Cartesian and cc-pVDZ
spherical -- and GAMESS assumes Cartesian for the Pople sets throughout, so
reproducing a GAMESS number, or comparing against a program whose default runs
the other way, needs a way to say which was meant. Without it the run still
succeeds and still converges; it just answers a different question than the one
being compared against.

An auxiliary basis follows the orbital basis rather than its own file: a
three-centre integral is built in one angular form, so a spherical fitting
basis over a Cartesian orbital basis is not a mixture the integrals can
express.

It is a CPU-path keyword. cuEST builds its AO shells spherical whatever the
basis says, so asking for both is refused rather than quietly answered in the
other form -- ``backend: cuest`` with ``cartesian`` on is an error, and so is
leaving the backend at ``auto`` on a build that resolves it to the GPU. Ask for
``backend: libcint``, which honours the file and this keyword both. A basis
whose *file* is Cartesian, such as 6-31G*, was already refused on the GPU path
for the same reason.

Restricted or unrestricted
^^^^^^^^^^^^^^^^^^^^^^^^^^

``unrestricted`` forces an unrestricted reference (default: false). Most decks
never set it: an odd electron count or a multiplicity above one already selects
that path, and all but two of this repository's own open-shell validation cases
say nothing at all. It is for the case the electron count cannot express -- a
broken-symmetry singlet, where the multiplicity is 1 and the wavefunction is
still to be allowed to break spin symmetry.

It sits under ``model`` and not with the SCF settings because it is not one.
``keywords.scf`` is how an answer is reached -- iterations, tolerances, the
extrapolation -- and none of it changes the answer. This does: an unrestricted
reference is a larger variational space and a different wavefunction, so a
broken-symmetry singlet has its own energy. A deck using the old
``keywords.scf.unrestricted`` spelling is refused with a message naming the new
one rather than being silently ignored.

Restricted open shell
^^^^^^^^^^^^^^^^^^^^^

``restricted_open`` asks for restricted open-shell Hartree-Fock or Kohn-Sham
(ROHF, ROKS) on an open shell (default: false):

.. code-block:: json

   "model": {"method": "hf", "basis": "cc-pVDZ", "restricted_open": true}

Both spins then share one set of orbitals, some doubly occupied and
``multiplicity - 1`` of them singly, with the unpaired electrons all alpha. The
wavefunction is an eigenfunction of spin -- :math:`\langle S^2\rangle` is
exactly :math:`S(S+1)`, where an unrestricted one is contaminated -- and its
energy is higher than the unrestricted one for the same state, because it is the
same energy expression minimised under a constraint. For the water cation in
6-31G that is -75.57847 hartree against -75.58059, with
:math:`\langle S^2\rangle` of 0.7500 against 0.7553.

On a closed shell the keyword changes nothing, and it cannot be combined with
``unrestricted``.

What runs:

- Hartree-Fock and Kohn-Sham energies, from LDA to global and range-separated
  hybrids, with the exact, in-core or density-fitted Fock build, and in a
  continuum solvent.
- Analytic gradients, and therefore geometry optimisation and the
  semi-numerical Hessian with its frequencies and thermochemistry.
- The analyses that read a density: charges, bond orders, natural orbitals.

What is refused by name: MP2, coupled cluster and double hybrids (over this
reference they need single excitations that are not built), excited states, the
stability analysis, Fukui functions, ``keywords.scf.gdm`` and
``keywords.scf.second_order`` (both rotate the two spins independently), the
energy-based SCF accelerators, and the cuEST and terco backends.

Three things to know when reading the output:

- **The orbital energies are not unique.** A restricted open-shell energy fixes
  the three orbital spaces and nothing inside them, so every program makes a
  choice. What is reported here is, for each spin, the orbitals that diagonalise
  that spin's own Fock matrix within its occupied and within its virtual block.
  Alpha's and beta's orbitals therefore span the same spaces and are not the
  same vectors, and their energies are not the eigenvalues another program
  prints for the same state. Energies, densities and gradients are unaffected.
- **The SCF diagonalises Roothaan's effective Fock matrix.** That choice affects
  how the iterations go and not where they end.
- **A singly occupied orbital in a degenerate pair may not converge under a
  functional.** The hydroxyl radical with PBE is the example: its unpaired
  electron is in one of two degenerate :math:`\pi` orbitals, and the iterations
  swap between them. PySCF's ROKS fails on it the same way. It converges at
  Hartree-Fock, and unrestricted.

References are PySCF's ``scf.ROHF`` and ``dft.ROKS``: fourteen validation cases
under ``validation/inputs/cpu/mqc/rohf/``, energies to :math:`10^{-11}` hartree
and gradients to :math:`5\times10^{-9}`.

Effective core potentials
^^^^^^^^^^^^^^^^^^^^^^^^^

``ecp`` names a potential set, in its own file, resolved the same way ``basis``
is. It is a separate key rather than implied by the basis because the two are
separate choices: def2-SVP is used *with* def2-ECP above krypton and *without*
it below, and the same orbital basis serves both.

.. code-block:: json

   "model": { "method": "hf", "basis": "def2-svp", "ecp": "def2-ecp" }

An element the file does not cover is **not** an error. def2-ECP carries nothing
below krypton, so the deck above applied to water gives exactly the
all-electron energy, to the last bit. That is the ordinary case for a mixed
molecule -- the potential applies to the heavy atoms and the light ones stay
all-electron -- rather than something to be worked around.

The other way round **is** an error. When the basis describes only an element's
valence electrons, as every def2 set does above krypton, a calculation without a
potential for that element is refused, and the message names the element. Left
alone it would converge: HI in def2-SVP without ``ecp`` came out 1700 Hartree
too low, with nothing in the output to say so.

What an ECP changes, beyond adding a term to the core Hamiltonian: every atom
carrying one presents a **reduced nuclear charge** to the nuclear attraction
and the nuclear repulsion, and the SCF solves for **fewer electrons**. HI in
def2-SVP with def2-ECP solves for 26 rather than 54.

The integrals come from libfint, which translated them from PySCF; libcint has
no ECP code at all.

**What it supports, and where it is refused.** Each refusal below is a refusal rather than a silent
omission, and for one reason: an ECP that is quietly dropped produces a calculation that converges,
looks entirely normal, and is wrong by hundreds of Hartree. There is nothing in
the output to notice.

.. list-table::
   :header-rows: 1
   :widths: 32 68

   * - Asking for
     - What happens
   * - a nuclear gradient or a geometry optimisation
     - Supported, for Hartree-Fock, Kohn-Sham, MP2, RI-MP2, RI-CCSD and
       RI-CCSD(T): the gradient carries the potential's first derivative.
   * - a Hessian
     - Taken by central differences of the analytic gradient, with a
       warning that says so. The potential's second derivatives are not
       implemented, so every analytic Hessian declines.
   * - CASSCF, CASCI or ORMAS
     - Refused. The MCSCF path does not carry a potential yet and would run
       all-electron without saying so.
   * - SAPT, or an ``fmo`` fragmentation
     - Refused, for the same reason: each builds its own molecules and none
       hands them the potential. A many-body expansion (``MBE``, ``GMBE``)
       does carry it, since its fragments are ordinary calculations.
   * - GFN1, GFN2 or any xTB method
     - Refused. A semiempirical method has its own parameterised core and no
       all-electron basis for a potential to replace, so naming one means the
       deck is confused about something.
   * - the GPU backend
     - Refused. cuEST provides the entry points and this backend does not yet
       call them.
   * - an automatically counted frozen core
     - Refused. See below.

**Frozen cores need saying explicitly.** The automatic count works from the
atomic number, counting filled shells below the valence one. An ECP has already
removed a core, so those orbitals are not there to freeze and the count would
freeze *valence* orbitals instead -- silently, and by an amount that reads as a
small energy difference rather than a mistake.

The two cores are not the same size, which is why this refuses rather than
subtracting one from the other: iodine's def2-ECP replaces 28 electrons where
the conventional frozen core for iodine is 36, and no arithmetic relating those
is obviously right. Set ``keywords.correlation.n_frozen_core`` yourself, or turn
``freeze_core`` off.

Energies are correct wherever they are not refused. HF on HI in def2-SVP with
def2-ECP gives ``-297.231531663358`` against PySCF's ``-297.231531663360``, and
MP2 with ``n_frozen_core`` set agrees to 4e-09.

Nineteen cases in the CPU validation suite hold that, under
``validation/inputs/cpu/mqc/ecp/``: Hartree-Fock, Kohn-Sham, MP2, RI-MP2 and a
density-fitted reference, over all three core sizes def2-ECP tabulates. Water is
among them, with ``ecp`` named and no element carrying one -- it reproduces the
all-electron number exactly, which is the case that would fail if naming a
potential perturbed a molecule that has none.

The lanthanide local channel, the one case at l = 5 rather than l = 3, is
checked at the integral rather than through an SCF -- ytterbium is 81 basis
functions with a g shell, and too slow to sit in this suite. See
``test/test_mqc_ecp_matrix.f90``.

Scalar relativity
^^^^^^^^^^^^^^^^^

``relativistic`` selects the one-electron Hamiltonian. ``"none"`` is the
default; ``"sfx2c1e"`` is the spin-free, one-electron exact two-component
Hamiltonian (sf-X2C-1e), which decouples the electronic and positronic
solutions of the one-electron Dirac equation exactly in the decontracted basis
and keeps the scalar part.

.. code-block:: json

   "model": { "method": "hf", "basis": "cc-pvdz", "relativistic": "sfx2c1e" }

Only the core Hamiltonian changes, so Hartree-Fock, Kohn-Sham, density-fitted
references, MP2 and coupled cluster all take it, and so does a many-body
expansion, whose fragments are built the same way. The speed of light is
:math:`1/\alpha` from CODATA 2018.

It needs an all-electron basis: with ``ecp`` it is refused, because the
potential already stands in for a relativistic core. Refused by name as well:

- the two-component ``x2c`` with spin-orbit coupling, ``dkh`` and ``zora``,
  which are not implemented (spin-orbit coupling between excited states is
  ``keywords.excited_states.spin_orbit``, on top of ``sfx2c1e``);
- NMR shieldings and couplings, polarizabilities, Raman, the bonding analysis,
  Hirshfeld charges and Fukui indices over Hirshfeld populations (their default;
  ``"population": "chelpg"`` or ``"mulliken"`` is accepted), none of which is
  built or validated with it;
- xTB in any spelling, MCSCF, SAPT, EFP, MakeFP, NEO, and the FMO, EFMO and
  EE-MBE fragment solvers, which build their own molecules and would run
  non-relativistic, and the F12 methods;
- the GPU backends, when named. ``"backend": "auto"`` on a GPU build runs an
  X2C deck on the CPU backend, which carries it.

References are PySCF's ``.sfx2c1e()`` on this repository's basis files, with
PySCF's speed of light set to the same value: seven cases under
``validation/inputs/cpu/mqc/x2c/``, Hartree-Fock, density-fitted
Hartree-Fock, PBE, B3LYP, MP2 and CCSD(T) on HBr in cc-pVDZ to
:math:`4\times10^{-11}` hartree, and Hartree-Fock on HI in STO-3G, 132 hartree
below its non-relativistic energy, to :math:`5\times10^{-10}`. An eighth is a
many-body expansion: three HBr at MBE(2), against PySCF's monomer and dimer
energies summed, so a fragment of either kind that lost X2C would show.

Excited states run on the X2C orbitals; their transition moments are the
non-relativistic operators, as in PySCF. Three cases pin the spectra against
PySCF's ``.sfx2c1e()`` response: closed-shell TDA through the TeH\ :sub:`2`
spin-orbit case, RPA singlets of HBr in cc-pVDZ, and unrestricted TDA of
TeH\ :sub:`2`\ :sup:`+` in STO-3G. Spin-flip TDA has no reference over X2C
and is refused by name.

Analytic gradients are implemented for Hartree-Fock and Kohn-Sham,
restricted and unrestricted: the derivative of the decoupling follows PySCF's
``sfx2c1e_grad`` (Cheng and Gauss, *J. Chem. Phys.* **135**, 084114 (2011)).
Five more cases hold them -- Hartree-Fock, PBE and B3LYP on HBr, an
unrestricted triplet HBr in STO-3G, and methyl iodide in STO-3G -- each to
:math:`2\times10^{-10}` hartree/bohr of PySCF's, with the functionals' grid
response included on both sides. A density-fitted reference is not yet among
them: on HBr its non-relativistic gradient is already :math:`2\times10^{-8}`
from PySCF's.

MP2 gradients carry it too, conventional and RI-MP2, the latter also over an
unrestricted reference: the relaxed density is contracted with the same X2C
derivative. Conventional MP2 on HBr in cc-pVDZ, with and without a frozen
core, and on methyl iodide in STO-3G is held against PySCF's analytic
gradient. RI-MP2 has none there: the restricted case is held against
``ri_mp2_gradient.py``, and the unrestricted one against PySCF's analytic
unrestricted Hartree-Fock gradient plus differences of its correlation energy.

RI-CCSD, RI-CCSD(T) and double hybrid gradients go through the same
derivative. On HBr in cc-pVDZ the two coupled cluster ones are held against
``ri_ccsd_gradient.py``, and B2PLYP, its perturbative term from exact or from
fitted integrals, against PySCF's analytic Kohn-Sham gradient plus differences
of that term. With exact integrals it agrees to :math:`3\times10^{-10}`; the
fitted routes differ by up to :math:`10^{-6}`, with or without X2C, because the
program fits the response equations and the references do not.

A Hessian is taken by central differences of the gradient: the analytic Hessian declines under X2C, with the reason in the log,
because it needs the second derivative of the X2C core Hamiltonian. The cases
for it are Hartree-Fock, frozen-core MP2 and frozen-core RI-CCSD on HBr in
cc-pVDZ and B2PLYP on HBr in STO-3G, against central differences of the
reference gradients at the same step.

The dipole moment, the charges fitted to the electrostatic potential and a
continuum's surface potential use the untransformed operators: no picture
change. For the dipole it is negligible, at most :math:`9\times10^{-7}` atomic
units over HBr, HI, CH\ :sub:`3`\ I and TeH\ :sub:`2`, where relativity itself
moves it by 0.007 to 0.04. It would not be negligible for an operator that
weighs the region of a heavy nucleus, and no such property is reported.

Kohn-Sham DFT, on the CPU through libfint and libxc:

- ``DFT`` (also ``KS``, ``Kohn-Sham``) selects the method; **which** functional is
  ``model.functional``, not part of the method name. The two are separate fields
  because a functional names the theory the way a basis names the space it is
  solved in.

The F12 methods are energies over a closed shell; see `Explicitly correlated
methods`_. MP2, coupled cluster, their ``ri-`` forms and the double hybrids also
run over an unrestricted reference, as energies; which of them have a gradient
there is in :doc:`capabilities`.

Unrestricted **Kohn-Sham** does work, over a spin-polarised functional
evaluation, and needs nothing said in the deck: a multiplicity above one or an
odd electron count selects it.

Functionals
^^^^^^^^^^^

Named to `libxc <https://libxc.gitlab.io/>`_, so a functional is available by its
libxc name -- ``gga_x_pbe``, ``hyb_gga_xc_b3lyp``, ``mgga_c_tpss`` and most of the
several thousand others. Nothing here shadows that list.

**What to cite comes from libxc too.** A Kohn-Sham run logs, at the default
``info`` level and under its ``functional:`` line, the papers libxc records for
every component of the functional, each with its DOI and each paper once::

    functional: b3lyp, grid level 3
    functional references (from libxc):
      [B3LYP] P. J. Stephens, F. J. Devlin, C. F. Chabalowski, and M. J. Frisch,  J. Phys. Chem. 98, 11623 (1994), doi:10.1021/j100096a001

These are read through libxc's own reference API, so they follow whichever libxc
the build linked. A double hybrid is assembled here from libxc components with
weights of its own, so its list names the components' papers and not the paper
that defined the double hybrid.

**Range-separated hybrids are supported** -- CAM-B3LYP and the ωB97 family split
their exchange into short and long range over an erf-attenuated kernel, and libfint
computes those integrals from the same entry points with a range parameter set. So
the long-range part is a second exchange pass rather than new integral code, and
the two are combined on the coefficients libxc reports for the functional itself.
One consequence is worth knowing: **a range-separated functional requires the
direct Fock build**, which is the default. Asking for one together with in-core or
density-fitted integrals is refused rather than run, because those tensors are
built for the full Coulomb kernel and the long-range exchange would simply be
absent.

**Functionals carrying non-local correlation** -- VV10, so ωB97X-V, ωB97M-V and
B97M-V -- are evaluated rather than refused. That term is a double integral over
the density rather than a functional of it at a point, so libxc supplies only the
semilocal half and reports the two parameters ``b`` and ``c`` through
``xc_nlc_coef``; the integral itself is this program's work. See
`Non-local correlation (VV10)`_ below for the grid it runs on.

**One family is still refused rather than approximated**, checked on libxc's own
report of the functional rather than a list of names kept here:

- **meta-GGAs needing the density Laplacian**, which is a second derivative of every
  basis function. Detected by the ``XC_FLAGS_NEEDS_LAPLACIAN`` flag.

The refusal names what is missing. Why it is a refusal rather than an
approximation is worth stating: a functional whose exchange coefficient is taken
at face value when it does not mean what a global hybrid's means returns a
converged energy several Hartree out -- 3.4 for CAM-B3LYP, 6.4 for ωB97X, before
range separation was handled -- and nothing about either run looks wrong. Dropping
VV10 is the same kind of error at a smaller size: on water/STO-3G it moves ωB97X-V
by 43 mHa, 27 kcal/mol, on three atoms, and the run converges and prints a
plausible number either way.

What metalquicha adds on top is friendly names for combinations libxc has the
parts for but not a name for the pair, plus double hybrids, which libxc does not
carry at all:

.. list-table::
   :header-rows: 1

   * - Name
     - Rung
     - Composition
   * - ``svwn``, ``svwn5``, ``lda``, ``lsda``
     - LDA
     - ``lda_x`` + ``lda_c_vwn`` (VWN5, matching the name the GPU path uses)
   * - ``pbe``
     - GGA
     - ``gga_x_pbe`` + ``gga_c_pbe``
   * - ``blyp``
     - GGA
     - ``gga_x_b88`` + ``gga_c_lyp``
   * - ``b3lyp``
     - hybrid
     - ``hyb_gga_xc_b3lyp`` (libxc reports its own exchange fraction)
   * - ``pbe0``, ``pbeh``
     - hybrid
     - ``hyb_gga_xc_pbeh``
   * - ``tpss``
     - meta-GGA
     - ``mgga_x_tpss`` + ``mgga_c_tpss``
   * - ``m06-l``, ``m06l``
     - meta-GGA
     - ``mgga_x_m06_l`` + ``mgga_c_m06_l``
   * - ``scan``
     - meta-GGA
     - ``mgga_x_scan`` + ``mgga_c_scan``
   * - ``r2scan``
     - meta-GGA
     - ``mgga_x_r2scan`` + ``mgga_c_r2scan``
   * - ``r2scan01``
     - meta-GGA
     - ``mgga_x_r2scan01`` + ``mgga_c_r2scan01`` (the larger-η regularisation)
   * - ``scan0``
     - hybrid meta-GGA
     - ``hyb_mgga_x_scan0`` + ``mgga_c_scan`` (libxc reports the 25% from the
       exchange component)
   * - ``r2scan0``
     - hybrid meta-GGA
     - ``hyb_mgga_xc_r2scan0`` (25% exact exchange, libxc's to report)
   * - ``r2scanh``
     - hybrid meta-GGA
     - ``hyb_mgga_xc_r2scanh`` (10%)
   * - ``r2scan50``
     - hybrid meta-GGA
     - ``hyb_mgga_xc_r2scan50`` (50%)
   * - ``wb97x``
     - range-separated hybrid
     - ``hyb_gga_xc_wb97x`` (ω = 0.3)
   * - ``cam-b3lyp``, ``camb3lyp``
     - range-separated hybrid
     - ``hyb_gga_xc_cam_b3lyp`` (ω = 0.33)
   * - ``wb97x-v``, ``wb97xv``
     - range-separated hybrid + VV10
     - ``hyb_gga_xc_wb97x_v``
   * - ``wb97m-v``, ``wb97mv``
     - range-separated meta-GGA hybrid + VV10
     - ``hyb_mgga_xc_wb97m_v``
   * - ``b97m-v``, ``b97mv``
     - meta-GGA + VV10
     - ``mgga_xc_b97m_v``
   * - ``b2plyp``
     - double hybrid
     - 0.53 exact exchange, 0.47 B88; 0.27 MP2, 0.73 LYP
   * - ``b2gp-plyp``
     - double hybrid
     - 0.65 / 0.36
   * - ``mpw2plyp``
     - double hybrid
     - 0.55 / 0.25 over mPW91

Every one of these is validated against a reference: the semilocal and hybrid
ones against ``pyscf.dft.RKS`` at the same grid level, agreeing to 7.7e-11 or
better; the three double hybrids against ``pyscf.dh.DFDH``, whose reported
coefficients match the table above exactly. ``blyp`` is the exception in kind
rather than in rigour -- it has no standalone energy case in the generated CPU
suite, and is instead checked against PySCF through the exchange-correlation
kernel and potential-derivative programs, where it is the reference functional
precisely because it is B2PLYP's semilocal part at full weight.

Anything beyond meta-GGA is refused, as is a functional needing the density
Laplacian -- on libxc's own say-so rather than a guess about which ones are safe.

**Half a functional is refused too.** A libxc name may be spelled directly, but
only if it is a whole functional. libxc splits most semilocal functionals into an
exchange half and a correlation half, and either half alone is a valid libxc
functional that initialises, evaluates and converges -- to an energy that is not
the functional anyone meant. On water/STO-3G ``mgga_x_r2scan`` alone lands 0.32
Hartree from r2SCAN and ``mgga_c_r2scan`` alone nine Hartree, both silently.
Nothing downstream can catch that, because nothing about the calculation is
wrong; only the choice of functional is. So a name whose libxc role is ``_x_`` or
``_c_`` is refused at the deck, and the pair belongs in the table above -- which
is where every functional in that position already is. Names carrying ``_xc_``
pass through untouched; a ``_k_`` name is refused as well, being a kinetic-energy
functional rather than an exchange-correlation one.

Continuum Solvation
^^^^^^^^^^^^^^^^^^^

A polarizable continuum, on both ab initio backends. See
:doc:`continuum_solvation` for what the model is, the worked example, and the
cavity conventions that decide whether a comparison against another code can
succeed. This section is the keyword reference.

.. code-block:: json

   "keywords": {
     "pcm": {
       "method": "cpcm",
       "dielectric": 78.3553,
       "angular_points": 302,
       "radii_scale": 1.2
     }
   }

Naming the block is what turns solvation on -- there is no separate flag, because
a deck that states a dielectric wants solvent and two switches could disagree.

- ``correlation``: how an MP2 method meets the continuum, ``"pte"`` or
  ``"ptd"``. There is no default: MP2 with ``keywords.pcm`` and no scheme is
  refused, because the two give different energies. ``"pte"`` solvates the
  reference and leaves the reaction field at the Hartree-Fock level;
  ``"ptd"`` runs the reference and ``ri-mp2`` in the gas phase and evaluates
  the solvation once with the relaxed MP2 density. CPU backend only. See
  :doc:`continuum_solvation`.
- ``method``: which continuum model the surface charges solve. ``"cpcm"``
  (conductor-like, the default) or ``"iefpcm"`` (the integral equation
  formalism) on the CPU backend. They are different models with different
  energies -- on the hydroxide anion in water they differ by 5.1e-5 Hartree --
  so the choice is named rather than implied. The cuEST backend's solver is
  fixed and accepts only the default; asking it for ``"iefpcm"`` is refused
  rather than substituted.
- ``dielectric``: the solvent's dielectric constant. **Required.** There is no
  solvent-name table on this path: tblite has one for its own CPCM, and a second
  table here that disagreed with it would make the same word mean two things.
- ``angular_points``: Lebedev points per atom on the cavity surface. 302 by
  default, and not a knob to economise on: 110 was the default until it was
  measured, and it gave a dielectric energy 21% short of the converged one. The
  surface integrand has cusps where the atomic spheres intersect. On the CPU
  backend the order must also carry a fitted SWIG exponent -- 6, 14, 26, 38,
  50, 86, 110, 146, 170, 194, 302, 350, 434, 590 or denser; the odd orders
  74, 230 and 266 exist in the grid tables but are refused, because the
  exponent table [J. Chem. Phys. 122, 194110 (2005)] does not cover them.
- ``radii_scale``: multiplies the van der Waals radii in ``mqc_pcm_radii``, which
  are Bondi's filled in from Mantina's. 1.2 is the usual convention. **The radii
  are the cavity and the cavity is most of the answer** -- see
  :doc:`continuum_solvation` before comparing against another code's defaults.
- ``zeta``: **cuEST only** -- the Gaussian switching prefactor for its smooth
  cavity surface, used as :math:`\zeta_i = \zeta \sqrt{n_{ang}} / R_i`, an
  empirical constant of that interface. The CPU backend refuses a deck that
  sets it: its exponents are the fitted per-point SWIG values and have no free
  prefactor, so the keyword would be silently ignored -- which is exactly what
  this program does not do.
- ``tolerance``, ``max_iter``: bounds on cuEST's iterative (conjugate gradient)
  surface-charge solve; a final solve that did not converge is refused rather
  than reported. The CPU backend factorizes the charge equations once and
  solves directly, which meets any tolerance these could ask for -- the keys
  are accepted and moot there.

This is **not** ``keywords.xtb.solvation_model: cpcm``. That configures tblite's
continuum, which builds its own cavity with its own defaults, and the two are
separate models rather than one keyword with two backends.

What each backend supports, refuses, and how each was validated is on
:doc:`continuum_solvation`.


DFT Options
^^^^^^^^^^^

The integration grid, and how the quadrature walks it:

.. code-block:: json

   "dft": {
     "grid_level": 3,
     "nlc_grid_level": 1,
     "screening_tolerance": 1e-12,
     "small_rho_cutoff": 1e-7,
     "block_size": 128
   }

- ``grid_level``: 0 to 9, from the standard per-element tables -- the same tables
  PySCF uses, which is what makes a level-for-level comparison meaningful. Default
  3, and where a production calculation should start.
- ``nlc_grid_level``: the level of the *separate* grid VV10's double integral runs
  on, for a ``-V`` functional. Default 1. Negative keeps the default. Ignored
  entirely by a functional with no non-local term. See
  `Non-local correlation (VV10)`_.
- ``radial_points`` / ``angular_points``: override the level for every atom, which
  is what a convergence study wants. Supplying these takes the level out of
  charge; supplying one without the other is refused rather than half-applied.
- ``screening_tolerance``: the value below which a basis function is treated as
  absent from a block of grid points, so that the block's work skips it. Default
  ``1e-12``.

  **Zero or negative evaluates the whole basis.** That is a supported setting
  rather than an error: it is how a run measures what the screening is worth, and
  how a disagreement gets bisected without rebuilding. The two paths should agree
  to a few times the threshold -- on glycine tripeptide in 6-31G* they give
  ``-700.413700086596`` and ``-700.413700086592``.
- ``small_rho_cutoff``: drop grid points where the density is negligible, as
  PySCF's ``small_rho_cutoff`` does. Once per SCF, before the first quadrature,
  the density of the initial guess is evaluated on the grid (alpha plus beta for
  an unrestricted run) and every point with ``abs(rho * weight)`` not above this
  value divided by the number of grid points is removed -- PySCF's rule, so the
  same number prunes the same points; the number of points and the electrons they carried are
  logged. Default ``0``, off, as in PySCF; ``1e-7`` is the usual value to turn it
  on, and on ten waters in def2-SVP it removes 14 per cent of the points, takes 14
  per cent off the quadrature, and moves the energy by 3e-10 hartree. It moves a
  meta-GGA Hessian more -- about 2e-7 on water in STO-3G -- which is why it is
  not on by default. **Zero or negative keeps the whole grid.** A guess
  that integrates more than two per cent away from the electron count leaves the
  grid whole. Later stages that reuse the SCF's grid (gradient, Hessian, response)
  use the pruned one. The separate VV10 grid is not pruned, and neither is a grid
  built outside an SCF.
- ``block_size``: grid points per block. Default 128; a non-positive value keeps
  it.

  This is two decisions wearing one name, which is worth knowing before turning
  it. A smaller block covers less space, so fewer shells reach it and the screen
  keeps less of the basis. The grid is reordered once, after it is built and again
  after small-density pruning, so that every run of ``block_size`` consecutive
  points is a compact region (recursive bisection along the longest axis), and
  that is what makes the screen effective: on ten waters in def2-SVP the mean
  number of functions reaching a block falls from 172 of 240 at 512 points to 129
  at 128 and 107 at 32; on thirty-two waters, from 275 of 768 to 197 and 171.
  A verbose run prints the mean and the largest figure for the grid in use. But
  the loop over blocks *is* the OpenMP loop, so the block count is also the
  thread granularity: at 4096 points a level-1 grid is only 72 blocks, which on a
  104-thread node leaves a third of the threads with nothing to do at all. Too
  small and the per-block bookkeeping starts to show instead. The useful value
  depends on the grid and the machine together, which is why it is a keyword
  rather than a constant.
- ``dispersion``: an empirical dispersion correction on top of the Kohn-Sham
  energy and gradient. ``"d3bj"`` is D3 with Becke-Johnson rational damping and
  no three-body term, which is what ``-D3(BJ)`` names in the literature.
  ``"d4"`` is D4 with rational damping **and** the Axilrod-Teller-Muto
  three-body term, which is what ``-D4`` names: the two flags are not the same
  choice made twice, because D4's two-body-only and ATM parameter sets are
  separately fitted tables and ATM is the library's own default.
  ``false``, or leaving the key out, is no correction; a bare ``true`` is
  refused, because D3(BJ), D3(0) and D4 are different numbers for the same
  functional and nothing downstream could say which was meant.

  **D4 depends on the total molecular charge.** It equilibrates atomic partial
  charges before interpolating any dispersion coefficient, so
  ``molecular_charge`` from the deck reaches it, and the same geometry run as a
  cation and as a neutral gives two different D4 energies. D3 has no such
  dependence.

  The corrections come from `simple-dftd3
  <https://github.com/dftd3/simple-dftd3>`_ and `dftd4
  <https://github.com/dftd4/dftd4>`_, both LGPL against this program's MIT, so
  each is **off at build time unless asked for**: configure with
  ``-DMQC_ENABLE_DFTD3=ON``, ``-DMQC_ENABLE_DFTD4=ON``, or both
  (``-DMQC_ENABLE_DCORR=ON`` is shorthand for both). The two are
  independent, and a build without the library a deck asks for refuses the deck
  -- naming the option that would have supplied it -- rather than quietly
  returning an undispersed energy. The correction is reported on its own line
  and kept in its own slot, not folded into the SCF energy.

  A functional with no published damping parameters for the requested
  correction is refused with the list of those that have them -- the two
  libraries are asked separately, since a D3 parametrisation does not imply a
  D4 one -- and so is a ``-V`` functional -- wB97X-V, wB97M-V, B97M-V -- whose
  own non-local correlation already accounts for dispersion. ``wb97x`` with D4
  is the functional of 2008 with the parameters dftd4 calls ``wb97x-2008``, not
  the later wB97X-D4, which is wB97X-V with D4 in place of VV10. Asking for a
  Hessian with dispersion on takes the finite-difference path, since neither
  library supplies second derivatives this code could add.

  Under **FMO and EE-MBE** it is added to every fragment and every n-mer on
  that group's own atoms, not once for the whole system; see
  :doc:`fmo` (Limits).

.. note::

   Both apply to every grid loop the exchange-correlation code has: the
   Kohn-Sham potential built during the SCF, restricted and unrestricted alike;
   the kernel behind CPHF, the response properties and the Z-vector a double
   hybrid or an RI-MP2 gradient solves; and the exchange-correlation gradient,
   again for either reference and including the reference-operator term a double
   hybrid needs. A ``Gradient`` or ``Optimize`` run therefore sees the benefit in
   the derivative as well as in the SCF iterations before it. The SCF-side paths
   are threaded over blocks of grid points as well.

   One part of the gradient is deliberately outside this. The derivatives of the
   Becke partition weights depend on the nuclear positions and the grid, not on
   the basis, so there is nothing for a basis-function screen to drop and these
   keywords do not reach them.

Non-local correlation (VV10)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

A ``-V`` functional -- ``wb97x-v``, ``wb97m-v``, ``b97m-v`` -- carries a
correlation term that is not a functional of the density at a point:

.. math::

   E_c^{nl} = \int \rho(\mathbf{r})
              \left[ \tfrac{1}{2} \int \rho(\mathbf{r}')\,
              \Phi(\mathbf{r},\mathbf{r}')\, d\mathbf{r}' + \beta \right]
              d\mathbf{r}

libxc evaluates the semilocal half and reports the functional's own ``b`` and
``c``; the double integral is evaluated here, folded into the potential, and the
SCF converges on the resulting density. It is not a correction applied to a
converged result afterwards.

Both spins are handled. VV10 depends on the total density only, with no spin
dependence anywhere in the kernel, so an unrestricted calculation evaluates it
once on :math:`\rho_\alpha + \rho_\beta` and adds the identical contribution
to each spin's matrix.

The **nuclear gradient** is available for a closed shell, so a ``-V`` functional
can be optimized. It needs no new integrals: the pair sum is spent producing
:math:`\delta E/\delta\rho` and :math:`\delta E/\delta\sigma`, the same two
quantities the Fock build consumes, after which the contraction is the one a GGA
uses. Two terms have no semilocal counterpart and are included -- the kernel
depends on *where* the grid points are, through :math:`|\mathbf{r}-\mathbf{r}'|`,
and a point's weight enters the energy twice rather than once. Leaving either
out costs 4.5e-4 on water and does not shrink when the grid is refined, since
neither is a quadrature error. The open shell is refused rather than
approximated. The second derivative is implemented as well, for a restricted
reference; see :doc:`analytic_hessians`.

Why it needs its own grid
"""""""""""""""""""""""""

The double integral costs the *product* of two point counts, per SCF iteration,
where everything else on the grid costs one. At the default ``grid_level`` of 3
that is 33,704 points on water and 84,712 on benzene -- 3.6 billion pairs an
iteration for benzene, which is not a calculation anyone would wait for. So the
non-local term runs on a grid of its own, and ``nlc_grid_level`` sets it.

Accuracy of the VV10 energy against PySCF's, water/STO-3G, by level:

.. list-table::
   :header-rows: 1
   :widths: 20 40 40

   * - ``nlc_grid_level``
     - Points (water)
     - Error in the VV10 energy
   * - 0
     - 2,328
     - 2.95e-05 Ha
   * - 1 (default)
     - 10,128
     - 4.44e-07 Ha
   * - 2
     - 21,952
     - 2.09e-09 Ha
   * - 3
     - 33,704
     - 8.00e-12 Ha

Level 1 is the default because 4.4e-07 Ha is below what the rest of the
calculation is uncertain by, at an eleventh of level 3's pair count. Raise it if
you are comparing against a published number computed on a fine non-local grid;
the term converges quickly, so there is rarely a reason to go past 2.

.. note::

   The nuclear gradient (closed shell) and the analytic Hessian (restricted)
   both carry the non-local term -- a ``-V`` functional can be optimized and
   its frequencies computed. See :doc:`analytic_hessians` for the second
   derivative and its NLC-grid caveat.

.. note::

   The GPU path calls cuEST's own ``cuestNonlocalXCPotential{RKS,UKS}Compute``
   for this term, rather than reimplementing it. Whether the functional carries
   VV10 is asked of the XC plan (``CUEST_XCINTPLAN_IS_VV10``) rather than
   matched against a list of names, so ``nlc_grid_level`` does not apply there:
   cuEST chooses its own quadrature for the non-local term.

   .. warning::

      The GPU wiring compiles and is type-checked against cuEST's headers, but
      **has not been run against the library**, which needs an sm_80 card. Until
      it has, check a ``-V`` energy on the GPU against the CPU path before
      trusting it. The GPU gradient is refused, as on CPU.

Driver Section
--------------

Specifies the calculation type:

.. code-block:: json

   "driver": "Energy"

**Supported drivers**:

- ``Energy``: Single-point energy calculation
- ``Gradient``: Energy + analytical gradient (if method supports it)
- ``Hessian``: Second derivatives, analytic where the method has them and by
  finite difference elsewhere (:doc:`analytic_hessians`), plus vibrational analysis
- ``Optimize``: Minimize the geometry, calling the method for a gradient at each
  step. ``Optimization`` and ``Opt`` are accepted for the same thing. Needs a build
  with the optimizer, and a method that has gradients. See
  :doc:`geometry_optimization`.
- ``Dynamics``: Propagate the nuclei in time at constant energy or temperature,
  one gradient per step. ``MolecularDynamics``, ``MD`` and ``AIMD`` are accepted
  for the same thing. See :doc:`molecular_dynamics`.
- ``Composite``: A G3-like recipe for one molecule: RI-MP2 geometry
  and frequencies, then RI-MP2 at the basis set limit corrected with RI-CCSD(T).
  Set up in ``keywords.composite``. See :doc:`composite`.

..
   Hidden until the feature is announced:

   - ``MakeFP``: Build an effective fragment potential and write it as a ``.efp``
     file, computing no energy. ``MakeEFP`` is accepted for the same thing. See
     the makefp page.

- ``InteractionEnergy``: The many-body interaction terms that contain one
  fragment, named by ``keywords.fragmentation.reference_fragment``, from a
  many-body expansion reduced to the terms they need. Reports that fragment's
  energy and its interaction energy, and **no total energy**.
  ``interaction_energy`` is accepted for the same thing. Needs a fragmented
  system and ``"level"`` 2 or more. See :doc:`interaction_energy`.

Keywords Section
----------------

SCF Options
^^^^^^^^^^^

.. code-block:: json

   "keywords": {
     "scf": {
       "maxiter": 300,
       "tolerance": 1e-9,
       "gradient_tolerance": 0.0,
       "guess": "auto",
       "accelerator": "diis",
       "density_fitting": false,
       "exchange": "exact",
       "cosx_grid": 2,
       "cosx_final_grid": true,
       "level_shift": 0.0,
       "allow_crap_scf": false,
       "linear_dependence_threshold": 1e-7
     }
   }

- ``maxiter``: Maximum SCF iterations (default: 300)
- ``tolerance``: Convergence on the *energy* change between iterations
  (default: 1e-9, as pyscf's ``conv_tol``)
- ``gradient_tolerance``: Convergence on the commutator :math:`FDS - SDF`, which
  is pyscf's ``conv_tol_grad`` (default: 0.0, meaning derive ``sqrt(tolerance)``).
  Both this and ``tolerance`` must be satisfied; the density change is printed
  and not tested. **Set it when what you want is the density rather than the
  energy** -- multipoles, charges, dipoles and anything differenced from them --
  because the energy's error falls as the commutator squared while the density's
  falls only linearly. See :ref:`gradient-tolerance`.
- ``guess``: Initial orbital guess (default: ``auto``). One of:

  - ``core`` -- the core Hamiltonian, ``F = H``. Cheapest and worst; on a
    46-atom peptide cation it does not converge at all in 100 cycles.
  - ``gwh`` -- generalized Wolfsberg-Helmholz, needing no atomic calculation.
  - ``sad`` -- superposition of spherically averaged atomic densities. Each
    element is solved once as a free atom and cached.
  - ``sac`` -- superposition of the free atoms' own spin densities. Arrives with
    its spatial symmetry already broken, which is what a radical wants and a
    closed shell does not.
  - ``auto`` -- let the backend choose, since the best starting point is a
    property of the backend: the CPU path resolves it to ``sad`` and the GPU path
    to ``gwh``, each having measured its own.
  - ``basis_set_projection`` -- converge in smaller bases first and project the
    density forward. Configured through its own ``keywords.guess`` block rather
    than by this name alone, since the ladder needs its rungs written down; see
    :ref:`basis-set-projection`.

  See :doc:`scf_guess` for what each one is for and when to reach for it. The
  Hartree-Fock run before a CASCI or CASSCF starts from ``gwh`` where the deck names
  no guess, and from the one it names otherwise, ``auto`` written out included.
  ``basis_set_projection`` is refused there, and so is a guess that cannot be built
  for the molecule, where a Hartree-Fock run would warn and take another.

- ``accelerator``: Which convergence scheme the SCF uses (default: ``diis``).
  One of ``diis``, ``ediis``, ``adiis``, ``soscf`` or ``gdm``. The energy-based pair run
  only while the error is large and hand over to DIIS for the endgame, so naming
  one asks for a different opening and not a different endgame. ``soscf`` is the
  other way round -- DIIS opens and trust-region Newton finishes -- and is the
  same request as ``second_order: true``; see :ref:`second-order-scf`. ``gdm``
  likewise leaves the opening to DIIS and finishes by geometric direct
  minimisation; see :ref:`gdm-convergence`. An
  unrecognised name is refused rather than run as DIIS. See :ref:`accelerators`
  for when the energy-based pair are worth doing and how to tell it happened.
- ``eri_path``: Which four-centre integral path the CPU backend takes
  (default: ``hybrid``). ``rys`` evaluates every quartet by Rys quadrature;
  ``rotaxis`` evaluates every quartet of s, p and L shells
  by the rotated-axis McMurchie-Davidson path libfint carries and the rest by
  Rys; ``hgp`` evaluates every quartet up to d by libfint's Obara-Saika path
  with the Head-Gordon-Pople contract-then-transfer split, and the rest by Rys;
  ``hybrid`` takes ``hgp`` up to d and Rys above, and ``rotaxis`` for part of the
  quartets of a gradient; ``auto`` is ``rotaxis``. The paths agree to about 1e-12 scaled
  and are not bit-identical.
- ``density_fitting``: Fit J and K in the reference (default: false). Asked for
  explicitly rather than inferred from ``aux_basis`` being present.
- ``exchange``: How the exchange matrix is built: ``"exact"`` (the default) or
  ``"cosx"``. ``"cosx"`` is chain-of-spheres exchange, integrated on a grid,
  and with ``density_fitting`` it is the RIJCOSX approximation: Coulomb from
  the fit, exchange from the quadrature. It needs ``density_fitting: true`` and
  an ``aux_basis`` that fits the Coulomb matrix well -- a ``-jfit`` or
  ``-jkfit`` set, not an ``-rifit`` one, whose Coulomb and exchange errors
  cancel only when both come from the fit. Implemented for a restricted
  Hartree-Fock or global-hybrid DFT energy on the CPU backend; gradients,
  Hessians, unrestricted references, range-separated functionals, double
  hybrids, correlated methods, excited states, the stability analysis and the
  second-order SCF are refused by name. The result depends on the exchange
  grid, so it is not identical to the exact-exchange energy: on water in
  def2-SVP it is 2.6e-5 hartree from Hartree-Fock, most of which is the fit of
  the Coulomb matrix and not the quadrature.
- ``cosx_grid``: Size of the chain-of-spheres grids, 1 to 3 (default: 2). Each
  level is three grids: a coarse one for the first iterations, a small one the
  rest run on, and a larger one for the final energy. All three are overlap
  fitted, which is what lets them be far smaller than a DFT grid. The first two
  are radially too coarse to take an energy from; they are there to converge
  the density. Measured on the exchange energy of eight small molecules in
  def2-SVP and def2-TZVP, against the analytic exchange: level 1 is within
  0.27 kcal/mol, level 2 within 0.02 and level 3 within 0.015. Only read with
  ``exchange: "cosx"``, and refused without it.
- ``cosx_final_grid``: Take the final energy on the level's larger grid, from
  the density converged on the smaller (default: true). Off, the iterations
  run on the larger grid throughout, which costs several times more and makes
  the energy self-consistent on that grid. The two energies differ at second
  order in the density -- under 1e-6 hartree on everything measured -- so
  leave it on unless that difference matters. Only read with
  ``exchange: "cosx"``.
- ``level_shift``: Hartree added to the virtual orbitals before each
  diagonalisation, to widen the gap the next density is built through (default:
  0.0, meaning off). Use it on an SCF that oscillates rather than one that
  crawls; 0.2 to 1.0 is the useful range. A negative value is refused, since it
  narrows the gap and makes convergence worse.

  The shift is tapered off before convergence, so the orbital energies reported
  at exit belong to the unshifted operator and stay usable as correlation
  denominators. See :ref:`level-shifting` for when it will not help, which is a
  shorter list than it sounds.
- ``allow_crap_scf``: Accept a non-converged SCF instead of stopping (default:
  false). Off because the energy of an SCF that ran out of iterations has the
  right magnitude and nothing downstream can tell. A run without it that resumes
  a ``system.checkpoint`` written with it computes the unconverged fragments
  again.
- ``linear_dependence_threshold``: Overlap eigenvalues at or below this are
  dropped when the orthogonaliser is built (default: 1e-7).

  Every SCF here runs in the canonical orthogonal basis :math:`X = U s^{-1/2}`,
  and a basis with diffuse functions on a compact or large system produces
  eigenvalues of the overlap near zero. Those modes are combinations the basis
  cannot really distinguish; dividing by their square root would put noise into
  every iteration, so they are discarded and the SCF runs in fewer orbitals than
  the basis set defines.

  **A run says which of three things happened, and the middle one is why this is
  worth setting.** Functions dropped: a warning naming the count, the eigenvalue
  and the orbital count everything downstream will use -- the basis is no longer
  the one named in the input, so energies do not compare with a run that kept
  them all. Nothing dropped but the smallest eigenvalue below 1e-5: also a
  warning, because :math:`X` then carries a large :math:`1/\sqrt{s}` into every
  iteration and the SCF can converge to different solutions from different
  guesses without ever failing. Otherwise a single line, at verbose level only.

  Raise it to shed more of a diffuse basis when the second case appears; lower it
  to keep modes the default discards. Both warnings are printed regardless of
  logger level, since a run that silently solves a smaller problem than the one
  asked for is the thing this exists to prevent.

  In a fragmented run this is often the only way to finish at all -- a few
  fragments out of millions will not converge, and stopping on the first one
  wastes the other million. What makes that safe rather than merely tolerable
  is that the fragments which failed are named in the output, with the monomers
  each was built from, so the run can be followed up rather than trusted. See
  :ref:`unconverged-fragments`.
- ``stability``: After the SCF converges, ask whether the solution it found is
  a *minimum* (default: false). See :ref:`scf-stability` below.
- ``stability_tolerance``: Root-mean-square residual at which that analysis
  accepts its lowest eigenpair (default: 1e-6).
- ``stability_maxiter``: Davidson iterations it may take (default: 100).
- ``second_order``: converge the SCF, restricted or unrestricted, by trust-region Newton on the
  orbital rotations once DIIS has brought it close (default: false).
  ``accelerator: "soscf"`` is the same request under the other keyword; either
  one turns it on and neither can turn the other off. See
  :ref:`second-order-scf`.
- ``soscf_start``: the commutator :math:`\max|FDS - SDF|` at which that
  handover happens (default: 1e-2). It governs both routes -- naming ``soscf``
  as the accelerator does not skip the DIIS opening, because nothing can.
- ``gdm``: finish the SCF, restricted or unrestricted, by geometric direct minimisation --
  L-BFGS on the orbital rotations, one Fock build a step, a step kept only if
  the energy did not rise -- once DIIS has brought it close (default: false).
  ``accelerator: "gdm"`` is the same request. Refused together with
  ``second_order``. See :ref:`gdm-convergence`.
- ``gdm_start``: the commutator :math:`\max|FDS - SDF|` at which that handover
  happens (default: 1e-1).
- ``gdm_max_rotation``: the largest element of one step's orbital rotation, in
  radians (default: 0.2).

.. _scf-stability:

Wavefunction Stability
^^^^^^^^^^^^^^^^^^^^^^

A converged SCF is a *stationary* point: the energy does not change to first
order in any rotation of the orbitals. It is not necessarily a *minimum*. The
same convergence test is passed by a saddle point, and an SCF that has landed on
one reports a perfectly ordinary energy, a perfectly ordinary set of orbital
energies, and nothing at all to say that a lower solution exists a short
rotation away. Everything built on top of it -- a correlation energy, a
gradient, a frequency -- then describes the wrong reference.

``keywords.scf.stability`` asks the question directly. It builds the electronic
Hessian, the matrix of second derivatives of the energy with respect to the
non-redundant occupied-virtual orbital rotations, and finds its lowest
eigenvalue. A positive lowest eigenvalue means a minimum. A negative one means a
saddle point, and the eigenvector that goes with it is the rotation that lowers
the energy.

.. code-block:: json

   "keywords": {
     "scf": {
       "stability": true
     }
   }

The output carries a ``stability`` block:

.. code-block:: json

   "stability": {
     "stable": true,
     "curvature_known": true,
     "lowest_curvature": 0.5230513,
     "rotations": 10,
     "wrt": "real closed-shell orbital rotations"
   }

``rotations`` is the size of the space that was searched, :math:`n_{occ}
n_{vir}`, and ``lowest_curvature`` is the eigenvalue in hartree.
``curvature_known`` says whether that number is there at all, so a consumer
reading the block can tell an absent number from an absent feature.

**Read the verdict for exactly what it says.** ``wrt`` is in the output for this
reason. The matrix examined is :math:`(A+B)`, the *real singlet*
orbital-rotation Hessian, so a stable verdict means the reference is a minimum
among real closed-shell determinants -- the RHF-to-RHF question. It does not
rule out a triplet instability, which is the RHF-to-UHF question and lives in a
different combination of the same integrals, nor a complex one, which lives in
:math:`(A-B)`. Neither is computed here.

Restricted, closed-shell references only; an unrestricted reference is refused
rather than answered in the wrong space. A Kohn-Sham reference is supported, and
the exchange-correlation kernel enters the Hessian the same way it enters an
analytic Hessian's coupled-perturbed solve.

**It costs one Fock build per Davidson iteration**, which is why it is off by
default: the energy is already finished by the time this starts. A converged,
well-behaved molecule typically needs a number of iterations comparable to the
number of rotations, so this is cheap on a small basis and not free on a large
one. ``stability_tolerance`` and ``stability_maxiter`` are the two levers, and
loosening the tolerance is the cheaper one -- the answer wanted is the *sign* of
an eigenvalue, not its last digits.

The Eigensolver
"""""""""""""""

The lowest eigenvalue is found by this program's own Davidson -- the same solver
that finds the lowest eigenpairs of a CI Hamiltonian -- preconditioned on the
orbital-energy differences and started from the smallest of them, which over
this space is the HOMO-LUMO rotation. It is deterministic, needs no random seed,
and always reports the eigenvalue, whether the reference turned out to be a
minimum or not.

It is checked against a dense diagonalisation of the same operator, built column
by column through it, in ``test/test_mqc_czt_stability.f90`` -- a reference that
depends on no eigensolver being right.

.. _second-order-scf:

Second-Order SCF
^^^^^^^^^^^^^^^^

DIIS is a first-order method: it extrapolates a sequence of Fock matrices and
knows nothing about the curvature of the energy. That is usually enough and is
very cheap. Where it is not -- an SCF that oscillates, one that stalls, one that
lands on a saddle point and reports success -- ``keywords.scf.second_order``
converges the closed-shell reference by trust-region Newton in the
orbital-rotation space instead.

.. code-block:: json

   "keywords": {
     "scf": {
       "second_order": true,
       "soscf_start": 1e-2
     }
   }

**There are two spellings and one feature.** ``accelerator: "soscf"`` asks for
exactly what ``second_order: true`` asks for, and is there because a second-order
SCF *is* the convergence scheme a deck chooses, alongside ``diis``, ``ediis``
and ``adiis``, rather than a modifier hanging off one:

.. code-block:: json

   "keywords": { "scf": { "accelerator": "soscf" } }

Either one turns it on, neither turns the other off, and ``soscf_start`` means
the same thing under both. ``second-order`` and ``second_order`` are accepted
spellings of the accelerator name, and the name is matched without regard to
case.

**It does not start second order, and that is deliberate.** A Newton step is a
step on a quadratic model of the energy, and the model is the energy only near
the point it was built at. An initial guess is not near the solution, and a
Newton step from one is long, arbitrary in direction, and routinely uphill. So
the DIIS SCF above runs first and hands over when :math:`\max|FDS - SDF|` falls
below ``soscf_start``; the iteration at which that happened is logged, and the
switch is what makes the method robust rather than a curiosity. Raising
``soscf_start`` hands Newton a worse starting point; lowering it spends DIIS
iterations that the Newton steps would have done in fewer.

One second-order iteration:

1. **Semicanonicalise.** The Fock matrix is diagonalised within the occupied
   block and within the virtual block. A rotation leaves off-diagonal elements
   there and the Hessian expression needs them gone. This moves no density and
   costs no Fock build -- the energy before and after is the same number.
2. **Differentiate.** The gradient is :math:`4 F_{ai}`; the Hessian is four
   times the same :math:`(A+B)` the stability analysis diagonalises, applied to
   a vector for one Fock build and never written down.
3. **Step.** The level-shifted Newton equations are solved in a Krylov subspace
   built from the preconditioned gradient, seeded also with the softest
   diagonal direction. Every eigenvalue of the projected Hessian is raised by a
   single shift until the smallest reaches a floor, and a mode with negative
   curvature and no gradient on it -- a saddle -- is displaced instead of
   divided. This is the same step control the CASSCF orbital optimizer uses.
4. **Backtrack.** The step is scaled to the trust radius, the orbitals are
   rotated by the exact matrix exponential :math:`C \to C \exp(\kappa)`, and
   the energy is rebuilt. If it did not fall, the radius is halved and the step
   retried. Nothing is accepted that does not lower the energy.

Convergence is the same rule the DIIS phase used -- the energy change and the
same commutator -- **and** no negative curvature. The second half is the whole
reason to have a second-order method: a first-order SCF stops wherever the
gradient vanishes, and on a symmetric guess that can be a saddle whose
symmetry-breaking rotations have exactly zero gradient. The curvature test is
one sided, because the value available from a Krylov subspace is an upper bound
on the true smallest eigenvalue: it can prove a saddle and refuse to converge,
and it cannot prove a minimum. ``keywords.scf.stability`` is what proves a
minimum.

**The honest cost.** Count Fock builds, not iterations. One second-order
iteration costs one Fock build per trial step -- accepted or rejected -- plus
one per Hessian-vector product inside the Newton solve, of which there are up to
twenty. The run prints the product count, because it is an integral pass each
and appears in no row of the timing table.

Measured on seven closed shells -- water, methane, ethane, HCN, a water trimer
and N2 in 3-21G through cc-pVDZ, plus water with PBE0 -- all converged on the
same commutator threshold of 1e-9:

.. list-table::
   :header-rows: 1

   * - path
     - iterations
     - Fock builds (energies)
     - Hessian-vector products
   * - DIIS
     - 9-14
     - 10-15
     - 0
   * - second order
     - 5-6
     - 7-8
     - 13-18

So on a well-behaved closed shell it converges in *fewer iterations and roughly
twice the integral passes*, and is the wrong choice. The energies agree with the
DIIS ones to between 0 and 9e-13 hartree, which is arithmetic noise at that
threshold -- they are the same stationary point.

It earns its cost in two places: where DIIS oscillates or stalls, and where the
answer has to be a minimum rather than merely a stationary point. For the
second, N2 at 1.6 A in 6-31G is the case to keep in mind. DIIS converges from
the core, GWH and SAD guesses alike to a stationary point ``stability`` reports
as a saddle -- curvature -1.29e-1 from core, -6.77e-2 from the other two. With
``second_order: true`` the same run reaches -108.5718 hartree, between 0.020 and
0.242 hartree lower, at a curvature of -1e-12: a minimum. It costs 225 integral
passes against DIIS's 12, and DIIS's answer is wrong.

Closed-shell restricted references only. A restricted Kohn-Sham reference is
supported -- the exchange-correlation kernel enters the Hessian through the same
operator the analytic Hessian's coupled-perturbed solve uses. An unrestricted
reference is refused, before the SCF, because the open-shell rotation space is
larger and is not implemented. A continuum solvent is refused, because the
orbital-rotation Hessian carries no response of the surface charges and the step
would be taken on the wrong curvature. A Fock projector -- frozen orbitals -- is
refused, because the rotations it forbids are not excluded from the Newton
step's parameter space. None of these is approximated silently.

The same goes for the places the accelerator name can be written but the
Newton phase cannot run. ``soscf`` is refused by name -- not quietly demoted to
DIIS -- by the GPU backend, which has no orbital-rotation Hessian; by the
reference SCF under an MCSCF, whose orbitals are reoptimised by the MCSCF's own
second-order step; and by the Fukui ions, which are open shell. The one place it is accepted and deliberately ignored is
the ``basis_set_projection`` guess ladder: those rungs are a guess for the
target SCF and are about to be projected into a larger basis, so there is
nothing for a Newton step to add. The target SCF still runs second order.

One asymmetry is worth knowing about rather than discovering: with a
density-fitted reference the Hessian is still built from exact integrals, so it
is the curvature of a slightly different surface than the one being minimised.
That degrades the convergence *rate* and not the answer -- the gradient and the
energy a step is accepted on are the fitted ones, so the stationary point
reached is the fitted SCF's.

Guess Options
^^^^^^^^^^^^^

An alternative to ``keywords.scf.guess`` that carries settings alongside the
name. Required for ``basis_set_projection``, which needs its ladder written out:

.. code-block:: json

   "guess": {
     "type": "basis_set_projection",
     "subscf": {
       "steps": [
         { "basis": "sto-3g", "maxiter": 30, "tolerance": 1e-4 },
         { "basis": "6-31g" }
       ]
     }
   }

- ``type``: the guess, spelled as in ``keywords.scf.guess``. Setting both this
  and ``keywords.scf.guess`` is refused -- they are two spellings of one choice.
- ``subscf.steps``: the ladder, cheapest first, one entry per preliminary SCF.
  ``basis`` is required; ``maxiter`` (default: 50) and ``tolerance`` (default:
  1e-5) are per rung. The target basis comes from ``model.basis`` and is **not**
  a step. ``subscf`` is only meaningful under ``basis_set_projection``, and a
  projection guess with no steps is refused.

See :ref:`basis-set-projection` for what the ladder is for and how it fails.

Correlation Options
^^^^^^^^^^^^^^^^^^^

Shared by every post-Hartree-Fock method, and deliberately not under ``scf``: a
density-fitted reference followed by a conventional correlation treatment is a
combination someone will ask for, and one shared flag could not express it.

.. code-block:: json

   "correlation": {
     "freeze_core": true,
     "n_frozen_core": -1,
     "density_fitting": false,
     "scs": false,
     "aux_basis": "cc-pvdz-rifit",
     "local": {"accuracy": "normal"}
   }

- ``freeze_core``: Leave core orbitals uncorrelated (default: true)
- ``n_frozen_core``: How many to freeze (default: -1, counted from the elements;
  anything below that is refused)
- ``density_fitting``: Fit the correlation integrals (default: false, or true if
  the method name carries an ``RI-``/``DF-`` prefix -- an explicit keyword wins)
- ``scs``, ``scs_ss``, ``scs_os``: Spin-component scaling and its factors
  (defaults 1/3 and 1.2, applied only when ``scs`` is on or the method name asks)
- ``cabs_basis``: The complementary basis of an F12 method (default: the orbital
  basis with ``-optri`` appended, which exists for every ``cc-pVnZ-F12`` set
  but has no helium)
- ``f12_exponent``: The exponent of the Slater geminal, in inverse Bohr
  (default: 1.0). The integrals are tabulated for a range that depends on the
  basis sets, and a value outside it is refused with the range
- ``aux_basis``: A fitting set for the correlation alone (default:
  ``model.aux_basis``). Refused where nothing correlated is fitted, and over a
  fitted reference for anything but an energy
- ``local``: The thresholds of ``dlpno-mp2``, and for a double hybrid the request
  for it. Every key is in :doc:`dlpno_mp2`

``cabs_basis`` and ``f12_exponent`` are refused beside a method that is not
explicitly correlated.

Explicitly correlated methods
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``ri-mp2-f12``, ``ri-ccsd-f12`` and ``ri-ccsd(t)-f12`` (or ``df-``) add a term in
the interelectronic distance to the pair functions, so that the correlation
energy needs a much smaller basis:

.. code-block:: json

   "model": {
     "method": "ri-mp2-f12",
     "basis": "cc-pvdz-f12",
     "aux_basis": "aug-cc-pvtz-rifit"
   }

The correction is ansatz 3C with fixed amplitudes, 1/2 for singlet and 1/4 for
triplet pairs, over an exact Slater geminal. For MP2 the coupling to the
conventional doubles is kept. For coupled cluster ``keywords.cc.f12_variant``
chooses how the geminals enter:

- ``(2)``, the default: the perturbative CCSD(2)\ :sub:`F12` correction,
  evaluated once from the converged amplitudes of ordinary CCSD.
- ``f12a`` and ``f12b``: CCSD-F12a and CCSD-F12b. The geminals enter the
  amplitude equations, truncated the same way for both; F12b adds to the energy
  the terms F12a leaves out.
- ``(f12*)``, also ``f12c``: CCSD(F12\*). It keeps more of both the equations
  and the energy.

.. code-block:: json

   "cc": {"f12_variant": "(f12*)"}

The four differ at finite basis and share a basis set limit. The triples are the
ordinary (T), neither corrected nor scaled; in the last three they are evaluated
from amplitudes the geminals have changed.

Root-mean-square error of the valence CCSD energy, in millihartree, over water,
HF, N\ :sub:`2`, NH\ :sub:`3` and H\ :sub:`2`. The limits are conventional
RI-CCSD in aug-cc-pVnZ extrapolated from n = 5 and 6, or Q and 5 for
NH\ :sub:`3` and H\ :sub:`2`, and are uncertain by about 0.6:

.. list-table::
   :header-rows: 1

   * - Basis, exponent
     - ``(2)``
     - ``f12a``
     - ``f12b``
     - ``(f12*)``
   * - cc-pVDZ-F12, 0.9
     - 10.2
     - 3.7
     - 9.2
     - 7.4
   * - cc-pVTZ-F12, 1.0
     - 3.8
     - 1.3
     - 2.9
     - 2.4
   * - cc-pVQZ-F12, 1.1
     - 1.2
     - 1.5
     - 0.9
     - 1.0

``f12a`` overshoots the limit in the largest basis, so its small errors are
partly cancellation; ``(f12*)`` is the one to prefer.

Two numbers come out beside the conventional components: ``f12``, the correction to the
correlation energy, and ``cabs_singles``, a second-order correction to the
Hartree-Fock energy from single excitations into the complementary space. Both
are in the total and in ``correlation_energy``.

``model.aux_basis`` or ``keywords.correlation.aux_basis`` has to be named: it
fits every two-electron integral of the correlation step. One cardinal number
above the orbital basis is a good choice.
For water in cc-pVDZ-F12, aug-cc-pVDZ-RIFIT leaves an error of 8e-5 Hartree in
the F12 correction and aug-cc-pVTZ-RIFIT one of 9e-6.

Valence CCSD correlation energy of water, Hartree, at an exponent of 1.0. The
two larger conventional numbers extrapolate to about -0.298:

.. list-table::
   :header-rows: 1

   * - Basis
     - Conventional
     - With F12
   * - cc-pVDZ-F12
     - -0.2465
     - -0.2883
   * - cc-pVTZ-F12
     - -0.2775
     - -0.2938
   * - cc-pVQZ-F12
     - -0.2893
     - -0.2967

The build needs ``-DMQC_ENABLE_F12=ON``, which is off by default; see
:doc:`installation`. Energies only, over a closed-shell, non-relativistic,
all-electron reference in a spherical basis. A gradient, an open shell, an
effective core potential, a continuum solvent, spin-component scaling and the
spin-orbital coupled cluster are each refused by name.

Coupled Cluster Options
^^^^^^^^^^^^^^^^^^^^^^^

What only an iterative correlation method needs.

.. code-block:: json

   "cc": {
     "maxiter": 100,
     "tolerance": 1e-8,
     "diis": true,
     "diis_size": 8
   }

- ``maxiter``: Maximum amplitude iterations (default: 100)
- ``tolerance``: Correlation energy convergence (default: 1e-8)
- ``diis`` / ``diis_size``: Extrapolate the amplitudes (default: true, 8)
- ``triples``: Override whether (T) runs. Ordinarily the method name settles it,
  since ``ccsd`` and ``ccsd(t)`` are separate methods rather than one method with
  a flag; set this only to contradict the name.
- ``spin_adapted``: Which closed-shell formulation runs (default: true). Both are
  exact for a closed shell and agree to machine precision, so this chooses how a
  number is computed and not which number; spatial orbitals are roughly sixteen
  times smaller and several times faster.
- ``f12_variant``: ``(2)`` (default), ``f12a``, ``f12b`` or ``(f12*)``. Only for
  the F12 methods; see `Explicitly correlated methods`_

**Open-shell systems** need no keyword. A multiplicity other than 1, an odd
electron count, or ``model.unrestricted`` puts the reference in an
unrestricted SCF, and coupled cluster follows it there. ``spin_adapted`` is then
ignored: ``ri-ccsd`` and ``ri-ccsd(t)`` run in the spatial orbitals of each spin,
and ``ccsd`` and ``ccsd(t)`` in spin orbitals, at sixteen times the storage. Use
the fitted methods for anything but a small molecule. These are energies: a
gradient is refused, and so are a density-fitted reference
(``keywords.scf.density_fitting``) and a restricted open-shell one
(``model.restricted_open``).

Active Space Options
^^^^^^^^^^^^^^^^^^^^

For ``casscf``, ``casci`` and ``mcscf``. A complete active space calculation
starts from a restricted SCF, partitions its orbitals into doubly occupied
*inactive*, an *active* set the CI distributes electrons over in every possible
way, and empty *virtual* ones, and then -- for CASSCF -- optimises the orbitals
alongside the CI coefficients.

.. code-block:: json

   "mcscf": {
     "n_active_electrons": 6,
     "n_active_orbitals": 6,
     "n_inactive_orbitals": -1,
     "optimize_orbitals": true,
     "max_macro_iter": 100,
     "orbital_convergence": 1e-6
   }

- ``n_active_electrons`` / ``n_active_orbitals``: The active space, written
  CAS(e,o). **Required unless** ``avas`` chooses it -- there is no default,
  because the right active space is a property of the chemistry rather than of
  the molecule, and a guess would produce a converged energy for a calculation
  nobody asked for.
- ``n_inactive_orbitals``: Doubly occupied orbitals below the active space
  (default: -1, derived as ``(nelec - n_active_electrons) / 2``). Set it only to
  ask for a partition other than the obvious one; the electrons still have to
  add up.
- ``optimize_orbitals``: Move the orbitals as well as the CI coefficients
  (default: true, or false if the method is spelled ``casci``). All three
  spellings are one method type, so this is the only thing that distinguishes
  CASSCF from CASCI; set it only to contradict the name.
- ``freeze_core``: Leave the core orbitals as the reference SCF made them while
  the others are optimised (default: false)
- ``n_frozen_core``: How many of them, the lowest inactive orbitals. The default,
  -1, counts them from the elements and may be written; anything below it is
  refused, and so is a count without ``freeze_core``
- ``checkpoint``: A file the orbitals are written to at the start of every
  macro-iteration and at the end, and that a run starts from where it exists
  (default: none). See below
- ``max_macro_iter``: Orbital optimisation iterations (default: 100)
- ``orbital_convergence``: Largest orbital gradient element accepted as
  converged (default: 1e-6, or 1e-8 when ``properties.bonding_analysis`` asks
  for ``adaptation_split``, or for ``restrict_localization`` beside ``ormas``,
  which are first order in the orbitals). Because of that second default,
  writing ``1e-6`` out is not the same request as leaving the key out, and a
  ``system.checkpoint`` of the one is refused by the other

Each macro-iteration solves the CI exactly at the current orbitals, then takes
one trust-region Newton step on the orbitals and backtracks if the energy rises.
The step is level shifted so every curvature is at least 1e-3, and a direction
of negative curvature with no gradient on it (a saddle) is followed out rather
than accepted as converged. Up to 800 orbital rotations the orbital Hessian is
built and diagonalised. Above that the step comes from a Krylov subspace of
Hessian-vector products, with the same shift and saddle rule applied to the
projected Hessian. That is the solver the second-order SCF uses. It reaches the
same orbitals in the same number of iterations and is several times faster for
large rotation spaces: PSB3 CAS(6,6)/6-31G* (2139 rotations) takes about 2.5 s
per macro-iteration on 4 threads. There is no keyword for the choice.

``freeze_core`` leaves out every rotation of a core orbital: with the active
orbitals, with the virtual ones and with the other inactive ones. Convergence,
and whether the orbitals are at a minimum, are then of the rotations left. The
energy is a little higher than with the core let go, by 0.01 millihartree for N2
at 1.6 Angstrom, CAS(6,6)/6-31G. The kinetic and potential energies change by far
more, since the energy is no longer at its minimum in the core: by 22 millihartree
each in ethane's energy of formation, where the energy changes by 0.012
(:doc:`bonding_analysis`). It is PySCF's ``frozen`` and GAMESS's ``FCORE``.
It matters most for a space that lets electrons out of the lone pairs, where a
core orbital let go changes places with one of them (see
`Restricting the Occupations`_ below). It is for the energy of one
state: a gradient or any other driver, a state average, ``avas`` and a CASCI are
refused with it.
``keywords.correlation.freeze_core`` is another keyword and does not reach here.

A long optimisation is worth a ``checkpoint``::

    "mcscf": {"full_valence": true, "checkpoint": "molecule.orb"}

Run the same deck again after the job was stopped and it goes on from the
orbitals of the last macro-iteration, or, where the optimisation had finished,
from the converged ones. The file has the orbitals and not the CI vector, so what
is lost is the CI solve that was under way and one more. It is text, replaced
whole at every step. Orbitals that are not orthonormal under the run's overlap
matrix, which are those of another geometry or basis, are refused, as are another
active space, a frozen core that is not the reference's and orbitals divided into
other ``ormas`` subspaces, or into none: only their order says which orbitals are
the lone pairs. The windows may differ, and the log then says so: a run with two
lone-pair holes may start from the orbitals of one with a single hole, by copying
that run's file to its own name. So may the ``lone_pair_partition``, unless the
file's lone pairs are so spread over several atoms that their number on each
cannot be told. A different start can lead to a different
minimum. It is for driver ``Energy``
without fragments, and not for a CASCI, which has no orbitals to keep.

The spin split is not a keyword. ``molecular_multiplicity`` settles it: every
inactive orbital is doubly occupied and contributes nothing to Ms, so the whole
of the excess alpha population sits in the active space and
``n_alpha - n_beta = multiplicity - 1`` exactly. The reference is closed-shell
Hartree-Fock for an even electron count, whatever the multiplicity, and
restricted open-shell Hartree-Fock for an odd one. An open-shell state of an
even count starts from the second as well under ``model.restricted_open`` or
with ``full_valence`` or ``avas``. A CASCI's energy depends on which. An odd
electron count has an energy only, over a complete active space given by counts,
by ``full_valence`` or by ``avas``: a gradient, ``pt2`` and ``ormas`` are refused
with it.

**The multiplicity names the spin of the state, too.** A CASCI or CASSCF of one
state returns the lowest state with :math:`S = (\text{multiplicity} - 1)/2`. That
takes saying because the electron counts alone allow every higher spin as well,
and one of those can lie lower: a nitrogen atom's doublet has the quartet below
it, and B\ :sub:`2`'s first singlet a quintet. The CI is solved without regard to
that, its :math:`\langle S^2 \rangle` is computed, and a state of another spin is
solved for again with a penalty on spin, which a CASSCF then keeps for the rest
of its iterations. That second CI is the expensive part, several times the
matrix-vector products of the first (B\ :sub:`2` in six electrons and eight
orbitals takes 208 in all where a plain solve takes 26); each later one of a
CASSCF starts from the last and costs about twice an ordinary CI. An ``ormas``
space is treated the same way. The value is printed with the energy, as
``<S^2> of the CI state``. A CI that cannot be brought to the spin asked for is
an error and not another state's energy. Two limits:

- a CASSCF picks its state at the starting orbitals and follows it, so a state of
  the same spin that only drops below it as the orbitals move is not found.
  Near dissociation, where many states lie within a few millihartree, the
  orbitals then settle on one of several solutions of the right spin and it need
  not be the lowest: full valence C\ :sub:`2` at 8 bohr in 6-31G stops at
  -75.389730 hartree with a singlet at -75.391519 below it, and B\ :sub:`2` at
  -49.105759 with one at -49.106169. Tightening
  ``orbital_convergence`` can help: some of those points are saddles that an optimisation
  leaves only when it is asked to go on;
- a state average takes the lowest roots it finds, with triplets excluded and
  quintets not. A root of another spin is reported in a warning, with its
  :math:`\langle S^2 \rangle`.

Choosing the Active Space Automatically
"""""""""""""""""""""""""""""""""""""""

Deciding which orbitals belong in the active space is the hardest part of using
CASSCF, and getting it wrong gives a converged, plausible, wrong answer. AVAS
does it from a description of the chemistry instead: name the *atomic* orbitals
the interesting physics lives in, and the projection works out which molecular
orbitals carry that character.

.. code-block:: json

   "mcscf": {
     "avas": {"orbitals": ["N 2s", "N 2p"], "threshold": 0.2},
     "max_macro_iter": 300
   }

- ``orbitals``: Atomic orbital labels, each an element symbol, a space, a
  principal quantum number and a subshell letter -- ``"N 2p"``, ``"Cr 3d"``.
  Required inside the block. Only shells a *free atom* occupies exist to be
  asked for, so there is no ``"N 3d"``.
- ``threshold``: How much of the requested atomic character a molecular orbital
  needs to join the active space, between 0 and 1 (default: 0.2).

Every molecular orbital is scored by how much of it is the atomic orbitals
named, and everything above the threshold becomes active. For N\ :sub:`2`
asking for ``"N 2p"``, the occupied orbitals score 0.000, 0.000, 0.000, 0.779,
0.959, 0.991, 0.991 -- three with no nitrogen 2p character at all and four made
almost entirely of it, with nothing in between. Four occupied plus the matching
antibonding orbitals gives CAS(8,7): the triple bond and its antibonds, which is
what a careful person would have chosen by hand.

For a multiplicity above one the reference is restricted open-shell
Hartree-Fock. Its doubly occupied and its empty orbitals are scored as above,
and the singly occupied ones are active whatever they score: triplet
O\ :sub:`2` asking for ``"O 2p"`` is CAS(10,7) with six alpha and four beta
electrons.

That gap is why ``threshold`` rarely needs touching. Anywhere in it gives the
same answer. A request that produces a *continuum* of scores instead is telling
you the question was badly posed, not that the threshold needs tuning.

Naming an active space twice -- an ``avas`` block *and* ``n_active_electrons``
-- is refused rather than resolved by precedence, since the counts would be
silently discarded in favour of whatever the projection decided.

Reference: Sayfutyarova, Sun, Chan and Knizia, *J. Chem. Theory Comput.* **13**,
4063 (2017). The projection here uses this code's own free-atom minimal basis
rather than the MINAO set of the paper; the two select the same spaces, which is
what the width of that gap predicts.

Taking the Whole Valence Shell
""""""""""""""""""""""""""""""

The third way of naming an active space, and the one that asks nothing of the
reader:

.. code-block:: json

   "mcscf": {"full_valence": true}

Every occupied orbital that is not core, plus the valence-virtual orbitals that
complete the free-atom minimal basis. There is no threshold and no list of
labels -- the size is ``n_mbs - n_occupied`` from counting the elements, so the
same molecule gives the same space in any basis set. N\ :sub:`2` comes out
CAS(10,8): two 1s cores inactive, five valence occupied, three valence virtual.

The valence-virtual orbitals are the same ones :doc:`bonding_analysis` extracts;
there they are a basis to analyse in, here they are the empty half of an active
space. The run prints the diagnostic that says whether the split is clean --
for N\ :sub:`2`, a smallest-kept singular value of 0.999 against a
largest-rejected 0.201. A narrow gap there means the minimal basis is not
finding a valence space and only the counting is holding the answer together.

It grows with the molecule rather than with what is interesting in it, so a
complete expansion over the valence shell is out of reach past small systems.
That is what ``ormas`` above is for, and the two are meant to be used together.

Naming the space twice -- ``full_valence`` with counts, or with an ``avas``
block -- is refused rather than resolved by precedence, for the reason given
there.

Restricting the Occupations
""""""""""""""""""""""""""""

A complete active space distributes its electrons over its orbitals in every
way there is, and the determinant count grows factorially: CAS(14,14) is 11.8
million and CAS(16,16) is 166 million. Most of that is excitations nobody
believes in. ORMAS -- occupation restricted multiple active space -- cuts the
active orbitals into consecutive subspaces and puts a window on how many
electrons each may hold, which keeps the part of the expansion that matters and
discards the rest.

.. code-block:: json

   "mcscf": {
     "n_active_electrons": 6,
     "n_active_orbitals": 6,
     "optimize_orbitals": false,
     "ormas": {
       "subspaces": [1, 4],
       "min_electrons": [4, 0],
       "max_electrons": [6, 2]
     }
   }

- ``subspaces``: The **active** orbital each subspace starts at, ascending. The
  first entry is always 1, and the subspaces run to the end of the active space,
  so ``[1, 4]`` on six active orbitals means 1--3 and 4--6. These are positions
  within the active space, not molecular orbital numbers: an inactive orbital is
  not part of the partition.
- ``min_electrons`` / ``max_electrons``: The fewest and most electrons a
  subspace may hold, counting **both spins together**. This is what lets the
  restriction be independent of how the spins are arranged.

All three lists have the same length, and a deck where they do not is refused
with the key names rather than an error from further down.

The example is singles and doubles: at least four of the six electrons stay in
the lower three orbitals, so at most two are promoted. What that costs is worth
seeing -- for N\ :sub:`2` in cc-pVDZ it is 118 determinants where the complete
space is 400, and the energy rises accordingly, because a restricted space is
variationally above the space that contains it.

Some shapes worth knowing:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Wanted
     - How to write it
   * - Truncated CI (singles and doubles)
     - Two subspaces, ``max_electrons`` of 2 on the upper one
   * - RAS1/RAS2/RAS3
     - Three subspaces; ``min_electrons[0] = 2*n1 - holes`` and
       ``max_electrons[2] = particles``
   * - Two non-communicating active spaces
     - ``min_electrons`` equal to ``max_electrons`` everywhere, so no charge
       moves between them
   * - Fragments with limited charge transfer
     - One subspace per fragment, windows one either side of neutral

The windows are tightened before use. A subspace cannot hold more than the rest
of the partition can spare, so a maximum that promises more is reduced, and the
numbers reported back may not be the numbers written. This removes promises that
could not have been kept and never changes which determinants exist.

In place of the three lists, ``"ormas": {"lone_pair_holes": n}`` beside
``"full_valence": true`` makes the partition from the molecule: the one-centre
lone pairs, which may lose at most ``n`` electrons between them, and the rest
of the valence space. It is meant for the bonding analysis, which needs
subspaces of whole atomic orbitals; see :doc:`bonding_analysis`. A molecule
without lone pairs is refused, and so are one with nothing else and any
multiplicity but one: the lone pairs are told from the bonds in a closed-shell
reference.

``"lone_pairs": [...]`` beside it counts them, one number per atom, instead of
leaving it to how much of each localized orbital lies on one atom. **A scan needs
it**: a polar bond can cross that line as it stretches, and the partition and the
energy jump with it.

``"lone_pair_partition"`` beside them says what the lone pairs are while the
orbitals are optimised:

- ``"energy"`` (default): whatever makes the energy lowest. In a molecule of more
  than two atoms those are not orbitals of one atom.
- ``"atomic"``: each stays on its atom, a combination of that atom's quasi-atomic
  orbitals in the valence space as it is at the end. This is for the bonding
  analysis with ``restrict_localization``, and needs ``"freeze_core": true``:

  .. code-block:: json

     "mcscf": {
       "full_valence": true,
       "freeze_core": true,
       "ormas": {"lone_pair_holes": 1, "lone_pair_partition": "atomic"}
     }

  The energy is then **not a minimum of the active space's energy**, nor of any
  other, and lies above the default's. By how much is particular to the molecule:
  with one hole from 0.8 millihartree in NH\ :sub:`3` to 25 in BF, with 10 to 12 in
  CH\ :sub:`2`, ozone and CO and 20 in CF\ :sub:`2`, and 93 in
  C\ :sub:`2`\ F\ :sub:`4`, where twelve lone pairs share the hole. Run
  ``"energy"`` beside it to know. More holes bring it down fast.
  `What it holds and what it does not`_ is below, and :doc:`bonding_analysis` has
  what it is for. How many lone pairs each atom has is decided as without it.
  Refused with lists of ``subspaces``, with a CASCI, with the core free, and
  with every driver but ``Energy``.

``"coupled_steps": false`` beside ``"atomic"`` lone pairs with one hole or more steps
the orbitals at a fixed CI vector, and not together with it. It holds 19 to 39 CI
vectors where coupled steps hold 45 to 149, and is what a run does by itself where
the 45 do not fit. The key asks for it outright; ``true``, the default, does not
forbid it. `Steps at a fixed CI vector`_ is below.

A run says how many determinants the space has and what it will hold at its peak
before it allocates any of it: a CI solve keeps 37 vectors of that length, and an
orbital optimisation whose windows are open four more during a solve and up to 148
during a step, as many as half the free memory or half of ``system.memory_gb``
holds. With ``"atomic"`` lone pairs there is one more in both, and in a minimal
basis no step. Where the machine, or
``system.memory_gb``, has less than a solve needs, the Davidson is given a
smaller subspace, down to six vectors in place of sixteen, and takes more
iterations. What does not fit then is refused with the two numbers. That is worked
out once, before the first vector, and holds for the whole optimisation. The plan
is of the CI vectors, and of the buffers of the threads that build the orbital
Hessian between two solves: where one for each thread does not fit beside the
vectors there are then, fewer threads build it, and the log says how many.

With ``optimize_orbitals`` the orbitals are optimised for the restricted space.
Rotating one active orbital into another of a different subspace stops being
redundant once the space is not complete, and those rotations are parameters
like the rest; a subspace held full or empty is inactive or virtual in all but
name. The optimiser alternates between the CI and the orbitals. Where the
windows let electrons move between subspaces, its orbital step also carries how
the CI vector follows the orbitals, since the excitations a window allows do
nearly what those rotations do; an iteration then costs some twenty to thirty
products of the CI Hamiltonian, and showing at the end that the orbitals are at
a minimum about a hundred and one or two more for every pair of orbitals in
different subspaces. The log says how many were spent. A run that does not reach
``orbital_convergence``, or reaches it where the orbitals cannot be shown to be
at a minimum, is an error, not a result; the message says which. A negative
curvature smaller than 1e-5 hartree per radian squared counts as none.

The minimum is of the space as given, and an inactive orbital can change places
with one of a nearly full subspace on the way there. Water in 6-31G with one
lone-pair hole ends with a lone pair inactive and the oxygen core among the lone
pairs. In a linear molecule such as F\ :sub:`2` or HF some lone pairs never have the
hole, and nothing in the energy tells those from the core: the two come out
mixed, differently on every run. The energy is right in both cases, and the
bonding analysis refuses both, as it does any core that is not the Hartree-Fock
one. ``"freeze_core": true`` keeps the core where it was, at 0.1 millihartree in
that water; so do ``lone_pair_holes: 0`` and a CI on the reference orbitals. HF
and F\ :sub:`2` with one hole have another freedom left, between the sigma lone
pair and the bond, which costs no energy: the last curvature in the log is zero,
and which orbital is the lone pair differs from run to run. The wave function is
the same one, and the bonding analysis chooses among its lone pairs by a rule of
its own (:doc:`bonding_analysis`). A space whose windows exclude almost nothing
can have several minima within a few microhartree.

.. _What it holds and what it does not:

With ``"lone_pair_partition": "atomic"`` the result satisfies four conditions:

1. every lone pair lies in the space of its own atom's quasi-atomic orbitals,
   which are those of the final valence space;
2. an atom's lone pairs are the fullest natural orbitals of its block of the
   density matrix: no density is shared between a lone pair and a bonding
   orbital of one atom. With ``lone_pair_holes: 0`` every choice of them is full,
   and the energy chooses instead;
3. the energy is stationary, with a positive curvature, in the rotations of the
   valence space into the empty orbitals **if each atom's lone pairs and bonding
   orbitals are carried along rigidly**: they stay in their atom's space and as
   close as they can to what they were;
4. turned a little out of what the second condition asks for, by 0.02 radians and
   every one by another angle, the lone pairs come back.

These are conditions met together, and not the minimum of one energy. The second
sets the lone pairs back to natural orbitals between the steps the third counts,
which may raise the energy. Lone pairs that were natural orbitals all along the
way would end 0.0004 to 0.006 millihartree lower in NH\ :sub:`3`, water and HF, but
with rows of the energy of formation up to 7 millihartree different in energy and 16
in kinetic energy (:doc:`bonding_analysis`). The convention in the third is a
choice, and those are its size.

The fourth is there because the first three can hold at a point the lone pairs
would leave, which no curvature of the energy shows. Between stationary points
that pass, nothing chooses. It costs a few macro-iterations; a run that has none
left for it is not converged, and says so.

.. _Steps at a fixed CI vector:

**Steps at a fixed CI vector** (``"coupled_steps": false``, or a run whose coupled
steps do not fit) are to the same conditions, thresholds and trial of the lone
pairs, and are told from the others only on the way:

- A step sees the curvature of the energy at the CI vector there is, which is
  higher than that of the energy with its CI solved again, by a factor of two for
  the softest rotations. What the last steps have shown of the difference is taken
  off it. Runs in 6-31G took about as many macro-iterations as coupled ones, up to
  half as many CI products again, and no transition densities.
- **The curvature that says minimum is still that with the CI solved again**, found
  by turning the orbitals 0.01 radian and solving the CI there, for some 15
  directions. It has to be: formaldehyde in 6-311++G(2d,2p) with two holes stops
  first at a point 1.8 millihartree up where the curvature at a fixed CI vector is
  +0.040 and the other -0.020. The log then says that the gradient has vanished at a
  saddle point, and goes on. A curvature that cannot be established is an error, as
  it is with coupled steps.
- The search turns the orbitals one way, and the mode it ends on is then measured
  both ways. Where either value is under 0.01 hartree per radian squared and the
  mode is not a saddle's, the search is made again both ways. The sign of what is
  reported can be relied on. Its value cannot where two modes lie close: 0.0455
  for 0.0442 in NH2F.

On 52 molecules, lengths and numbers of holes in 6-31G both routes end within 4e-8
hartree of one another, at an ``orbital_convergence`` of 1e-6. With the lone pairs
chosen by the energy the key is refused: a rotation of one into a bonding orbital
has next to no curvature with the CI solved again, and steps that do not see that
take thousands of iterations.

It is not stationary in any rotation of a lone pair into a bonding orbital, of
its own atom (but with no hole) or of another. The log gives the largest slope
left there, and says that this is no minimum of the active space's energy; the
curvature it prints is of the rotations in the third condition. A minimal basis
with the core frozen has none of those, and the second condition is all there is
to iterate.

A stretched single bond is the hard case. F\ :sub:`2` in 6-31G needs 30 to 90
macro-iterations beyond 2 Angstrom, and at 2.8 the default 100 are not enough.
The Hartree-Fock determinant it starts from is made from the ``gwh`` guess unless
the deck names another, and beyond 1.9 Angstrom that is not the lowest one: its
core, which stays frozen, puts the energy 3e-6 hartree off. With
``"scf": {"guess": "sad"}`` it is.

**The minimum is a local one, and which one it is depends on the start.** An
ORMAS-SCF has several more often than a CASSCF. That same water has another, 1.0
millihartree higher. CO in 6-31G at 1.13 Angstrom, six electrons in six orbitals
with a hole allowed in the first three, has one at -112.7478 and one at -112.7597
hartree, and with C written first the higher is found from the Hartree-Fock
orbitals. The order of the atoms and the orientation of the molecule decide it as
well: the same molecule with O written first ends in the lower, 11.8 millihartree
down, and so did one of nine random orientations with C first. Nothing in the
output says that a lower one exists: ``converged`` means that every small rotation
of the orbitals raises the energy. Where the energy itself matters, compare it
with that of another active space or window, or follow the state along a geometry
from one where it is not in doubt.

What does not choose the minimum is the number of threads. From closed-shell
Hartree-Fock orbitals the signs and the order within degenerate orbitals are set
by a rule, and so is the way off a saddle: 68 molecules and windows gave the same
energy to 1e-8 hartree on one, two and three threads.

Reference: Ivanic, *J. Chem. Phys.* **119**, 9364 (2003). The implementation
here is checked against GAMESS, which has had ORMAS since that paper: for water
in 3-21G with one frozen core and singles and doubles out of the valence, both
give -75.7103507602.

State Averaging
""""""""""""""""

``keywords.mcscf.n_states`` and ``.weights`` optimise the orbitals against
several CI roots at once (state-averaged CASSCF) instead of the lowest one
alone, with an analytic gradient of every requested root -- see
:doc:`sa_casscf` for the keys, the singlet rule, what is refused, and what
the output contains. ``pt2`` (below) is refused with ``n_states > 1``. A
single-state CASSCF has an analytic nuclear
gradient; CASCI does not, since its orbitals were never optimised for the
active space, and neither has a Hessian.

Perturbative Correction (NEVPT2)
""""""""""""""""""""""""""""""""

``keywords.mcscf.pt2`` adds second-order perturbation theory on the CAS wave
function, for the dynamic correlation the active space leaves out:

.. code-block:: json

   "mcscf": {"n_active_electrons": 6, "n_active_orbitals": 6, "pt2": "nevpt2"}

- ``"nevpt2"`` (also ``"sc-nevpt2"``): strongly contracted *n*-electron
  valence state perturbation theory (Angeli, Cimiraglia, Evangelisti, Leininger
  and Malrieu, *J. Chem. Phys.* **114**, 10252 (2001)). Its zeroth-order
  Hamiltonian is Dyall's, which keeps the two-electron interaction inside the
  active space, so it has no intruder states and needs no level shift.
- ``"none"``, or leaving the key out: no correction.

It runs after a ``casscf`` on the optimised orbitals, or after a ``casci`` on
the SCF's. The inactive and virtual orbitals are made semicanonical, the active
ones natural, and the converged CI vector is rotated into them. That is exact:
rotating the active orbitals changes neither the state nor its energy, so the CI
is never solved twice and the reference energy is the CAS energy unchanged. The
correction is the sum of eight classes of perturber, printed one by one, and
appears in the output as ``correlation_parts.nevpt2`` and in ``total_energy``.
The numbers are checked against PySCF's ``mrpt.NEVPT`` class by class, to
:math:`10^{-9}` hartree.

The cost is the three- and four-particle densities, which grow as the number of
determinants times the sixth power of the active orbital count. On four threads
a cc-pVDZ CAS(12,12) adds about 100 s to its CASCI. The memory is dominated by
one array of ``determinants x n_active^2`` doubles: 1 GB at CAS(12,12), 18 GB at
CAS(14,14). A run that would not fit is refused before it starts, with the
size it needs; ``system.memory_gb`` raises the budget where the machine reports
less than is really free.

**Degenerate orbitals make the last digits arbitrary.** Strong contraction
builds one perturber per orbital pair, so the correction is not invariant to a
rotation inside a set of degenerate inactive or virtual orbitals, and without
point-group symmetry nothing picks one basis for such a set over another. For a
linear molecule (the :math:`\pi` pairs of N\ :sub:`2`) this shows up around
:math:`10^{-8}` hartree, varying with the thread count; PySCF's own result moves
by as much between CI tolerances. Molecules without degenerate orbitals agree
with PySCF to :math:`10^{-10}`.

Refused by name rather than approximated: ``caspt2`` (and its ``rs2``,
``ms-``, ``xms-`` variants), ``pc-nevpt2`` and ``qd-nevpt2``; ``pt2`` together
with ``n_states > 1``, an ``ormas`` space, or a ``Gradient`` driver.

Hessian Options
^^^^^^^^^^^^^^^

Settings for second derivatives, whichever path produces them:

.. code-block:: json

   "hessian": {
     "displacement": 0.005,
     "response_batch": 12,
     "response_tolerance": 1e-9,
     "response_max_iter": 50,
     "method": "analytic",
     "temperature": 298.15,
     "pressure": 1.0
   }

- ``displacement`` (default: 0.005 Bohr): the finite-difference step, used by
  the ``semi-numerical`` and ``numerical`` methods and by any run that falls
  back to differences. ``finite_difference_displacement`` is accepted as a
  longer spelling of the same key.
- ``response_batch`` (default: 12): perturbation densities carried through one
  pass over the integrals in the coupled-perturbed solve. Analytic path only.
  Raising it trades memory for integral passes.
- ``response_tolerance`` (default: 1e-9) and ``response_max_iter`` (default:
  50): convergence and iteration cap for that solve.
- ``method`` (default: ``"analytic"``): how the Hessian is obtained. Case is
  ignored, and ``semi_numerical`` and ``seminumerical`` are accepted for
  ``semi-numerical``. Any other value is refused.

  - ``"analytic"``: the analytic Hessian where the method has one, and central
    differences of analytic gradients where it does not (the run says so).
    This is what every deck got before the keyword existed.
  - ``"semi-numerical"``: skips every analytic Hessian and takes central
    differences of analytic gradients, :math:`6N` of them for :math:`N` atoms.
    Useful when the analytic MP2 Hessian's memory, which grows as
    :math:`n_{mo}^4 \times 3N`, is too large. A double hybrid then reports no
    IR intensities.
  - ``"numerical"``: second differences of energies alone, with no gradient
    and no analytic Hessian anywhere. It is the only route to a Hessian for a
    method whose gradient is not implemented, such as coupled cluster. It costs
    :math:`1 + 18N^2` energy evaluations, and needs the SCF converged tightly;
    see :doc:`analytic_hessians`.

  The ``response_*`` keys are ignored unless the method is ``"analytic"``.
- ``temperature`` (default: 298.15 K) and ``pressure`` (default: 1.0 atm): the
  conditions the thermochemistry is reported at. They do not affect the Hessian
  itself.

The three ``response_*`` keys act on the analytic Hessian and are ignored where
a deck falls back to differences; see :doc:`analytic_hessians` for which
methods take which path, and for what ``response_batch`` costs in memory.

..
   Hidden until the feature is announced:

   Note that ``keywords.efp`` carries its own ``response_batch``, driving the EFP
   polarization response. They are different keys on different groups.

Excited State Options
^^^^^^^^^^^^^^^^^^^^^

Linear-response excitation energies -- TDHF and TDDFT -- out of a converged
reference:

.. code-block:: json

   "excited_states": {
     "n_states": 5,
     "method": "rpa",
     "spin": "singlet",
     "tolerance": 1e-6,
     "max_iter": 100,
     "max_subspace": 0,
     "batch": 12
   }

- ``n_states`` (default: 0): roots to converge. Zero, or the block absent
  altogether, is a plain ground-state calculation -- nothing else here is read.
- ``method`` (default: ``"rpa"``): ``"tda"`` for the Tamm-Dancoff
  approximation, the Hermitian problem over the **A** block alone, or
  ``"rpa"`` for the full Casida problem. Two different approximations with
  different energies; anything else is refused by name.
- ``spin`` (default: ``"singlet"``): ``"singlet"``, ``"triplet"`` or
  ``"both"``. Out of a closed shell the two spins are separate eigenproblems,
  so ``"both"`` is two solves rather than one, merged into one list ordered by
  energy with each root's spin recorded beside it -- and ``n_states`` then
  counts roots **per manifold**, so the run reports up to twice that many.
  **Over an unrestricted reference the key is refused whichever of the three
  words it names**, and naming none of them is how an unrestricted spectrum
  is asked for: such a reference is not a spin eigenfunction, so neither are
  its roots, and labelling them singlet or triplet would be labelling a
  mixture. Those roots are reported with ``"spin": "unrestricted"`` in the
  output document -- a fourth word that no deck may write, because it is a
  statement about what came back rather than a request.
- ``tolerance`` (default: 1e-6): residual at which a root is accepted.
  **Refused below 1e-8**: the exchange-correlation quadrature underneath
  carries more error than that on any grid a production run uses, so a tighter
  request buys iterations rather than accuracy. Refused rather than clamped, so
  a deck is never told it converged to a threshold it did not ask for.
- ``max_iter`` (default: 100): cycles that solve may take.
- ``max_subspace`` (default: 0): trial vectors the Davidson subspace may hold
  before it collapses. Zero derives it from the starting space, which is
  several vectors per root; set it only to bound memory, and not below that
  starting space -- a smaller cap truncates the guess, and a guess too narrow
  to reach a root converges the ones it can reach instead. Those are true
  excitation energies of the right operator; they are simply not the lowest
  ones, and nothing in the output can say so.
- ``batch`` (default: 12): trial vectors contracted against one pass over the
  integrals -- the same trade-off ``keywords.hessian.response_batch`` makes, on
  a different solve.
- ``spin_orbit`` (default: ``"none"``): couple the ground state and the roots
  through a spin-orbit operator and report the couplings and the mixed
  levels. ``"somf"`` is the spin-orbit mean field and the one to use;
  ``"one_electron"`` is the bare Breit-Pauli term and ``"koseki"`` that term
  over Koseki's effective charges (hydrogen to argon only). Needs ``"method":
  "tda"`` and ``"spin": "both"`` over a closed shell, and an all-electron
  basis; see :doc:`excited_states`.

Each root comes back with its excitation energy, its spin, the excited
state's own total energy, its transition dipole and oscillator strength in
both the length and the velocity gauge, and its leading natural transition
orbital weight. Restricted and unrestricted references are both supported, as
are Hartree-Fock and Kohn-Sham up to and including range-separated hybrids.

**Only an unfragmented energy run may ask for a spectrum.** The solve happens
on the converged orbitals of an SCF, and every driver reaches the same SCF --
a finite-difference Hessian would converge a full Davidson per displacement, a
geometry optimization one per step, and a fragmented run one per fragment,
and none of those roots is ever read back. So ``driver`` other than
``"energy"``, and any fragmented deck, are refused when the input is read
rather than computed and discarded. Excited-state gradients are a separate
piece of work -- a Z-vector solve for the relaxed density, not this solve run
more often.

A calculation that cannot have these states at all -- MP2 or coupled cluster,
a density-fitted reference, continuum solvation, a hydrogen-capped fragment, a
meta-GGA functional, a VV10 term, or the cuEST backend -- is refused by name,
rather than answered from an operator missing a term.

``"backend": "terco"`` runs singlets, triplets, unrestricted roots and
spin-flip TDA, the closed-shell ones over a density-fitted reference as well,
and refuses the rest by name.

One case is **not** refused and should be: an MCSCF deck carries this block
through to a driver that never
reads it, so the run reports its ground state and says nothing about the roots
it was asked for. That is a defect with a fix in flight, not a design. See
:doc:`excited_states` for the whole table, for the two amplitude
normalisations and for the transition-dipole origin.

Fragmentation Options
^^^^^^^^^^^^^^^^^^^^^

.. code-block:: json

   "fragmentation": {
     "method": "mbe",
     "level": 2,
     "max_intersection_level": 3,
     "counterpoise": "none",
     "reference_fragment": 0,
     "embedding": "none",
     "cutoff_method": "distance",
     "distance_metric": "min",
     "cutoffs": {
       "dimer": 10.0,
       "trimer": 8.0
     }
   }

**Parameters**:

- ``method``: **which expansion to run.** One of ``"mbe"``, ``"ee-mbe"``,
  ``"gmbe"`` or ``"fmo"``. Case and separator are not significant, so ``MBE``
  and ``EE_MBE`` read the same as ``mbe`` and ``ee-mbe``. A name this program
  does not know is refused.

  - ``mbe`` -- the many-body expansion over disjoint fragments
  - ``ee-mbe`` -- electrostatically embedded MBE; see :doc:`fmo`
  - ``gmbe`` -- the generalized MBE, over *overlapping* fragments, with the
    intersection terms supplied by inclusion-exclusion
  - ``fmo`` -- the fragment molecular orbital method; see :doc:`fmo`

- ``level``: Maximum fragment size (1=monomers only, 2=up to dimers, 3=up to trimers, etc.)
- ``max_intersection_level``: For GMBE only - maximum k-way intersection depth (default: level + 1)
- ``reference_fragment``: the fragment whose interactions ``driver:
  "InteractionEnergy"`` reports, as a **0-based** index into the molecule's
  ``fragments`` list -- ``0`` is the first fragment, counted the way atom
  indices are. The fragment table and the ``levels`` block of the output number
  fragments from 1, and the output names the reference both ways. Absent by
  default, which is the ordinary expansion; given with any driver other than
  ``InteractionEnergy``, or that driver given without it, the deck is refused
  rather than one of the two being ignored. Plain MBE only. See
  :doc:`interaction_energy`.

.. note::

   ``expansion`` and ``allow_overlapping_fragments`` were two further ways to
   name the same choice and have been **removed**. Until recently ``expansion``
   was what actually selected the expansion while ``method`` was required,
   validated for presence and then never read -- so every fragmented deck in
   this repository said ``"MBE"``, including the ones running FMO, and a
   misspelled ``method`` was accepted in silence.

   A deck still using either key is refused at parse time with the key named,
   rather than quietly running a different expansion. Move the value into
   ``method``: ``expansion: "fmo"`` becomes ``method: "fmo"``, and
   ``allow_overlapping_fragments: true`` becomes ``method: "gmbe"``.


Properties Section
------------------

Analyses to run once the wave function exists, beside ``keywords`` rather than
inside it. The distinction is worth keeping: ``keywords`` say how to compute the
wave function and change the number that comes out, while ``properties`` ask for
something further to be done with one already determined and change no energy.
The driver stays ``"energy"``.

.. code-block:: json

   "properties": {
     "bonding_analysis": {
       "type": "gms_quao",
       "energy_threshold": 1.0
     }
   }

- ``bonding_analysis``: The quasi-atomic bonding picture -- which atoms are
  bonded, by sigma or pi, how strongly, and where the lone pairs are. See
  :doc:`bonding_analysis`.

- ``fukui``: Where the molecule reacts.

  .. code-block:: json

     "properties": {
       "fukui": {}
     }

  Condensed Fukui indices, by difference in the electron count: the molecule is
  run again with one electron added and once with one removed, at the same
  geometry and in the same basis, and the atomic charges are differenced.
  ``f+`` says where the molecule accepts charge, ``f-`` where it gives charge
  up, and the dual descriptor ``f+ - f-`` separates electrophilic sites from
  nucleophilic ones in a single column. The three energies also give the
  ionisation potential, electron affinity, chemical potential, hardness and
  electrophilicity index, which cost nothing extra once the ions have been run.

  Computed by difference rather than from the frontier orbitals. Approximating
  ``f+`` by the shape of the LUMO costs one SCF instead of three and discards
  the relaxation of every other orbital in response to the added charge -- which
  on a polar molecule is most of the answer.

  Works with ``hf`` and with ``dft``, **double hybrids included**. Under DFT
  the two ions are run as unrestricted Kohn-Sham with the same functional as
  the neutral, so the three energies are comparable and the ionisation
  potential and electron affinity mean what they say.

  For a double hybrid the perturbative term is evaluated for all three states,
  the neutral's recomputed here rather than taken from the energy above it.
  That is deliberate: IP and EA are differences of total energies, so the term
  has to be present in all three or in none, and sourcing one of them
  elsewhere would make the result depend on two code paths agreeing about
  frozen cores and auxiliary bases. It costs one restricted MP2 beside the two
  unrestricted ones the ions already need.

  Naming an ``aux_basis`` fits that correlation, exactly as it does for the
  energy's own perturbative term -- the two follow the same choice, so the IP
  printed in the report and the total energy printed above it are never
  computed different ways.

  ``population`` is optional and defaults to ``hirshfeld``. It chooses how the
  density difference is condensed onto atoms:

  - ``hirshfeld`` -- the default. The density divided among the atoms by
    free-atom shares (see :doc:`charges_and_bond_orders`). The shares depend
    on the geometry alone, so the neutral and both ions are divided by one
    partition and an index is the share of the density difference itself;
    Hirshfeld-condensed indices are rarely negative for that reason. On the
    water of the 6-31G deck it gives ``f+`` of 0.29 on oxygen where CHELPG
    gives -0.16. Needs a build with libxc and covers H-Kr; a build without
    libxc has to name ``chelpg`` or ``mulliken``, and is told so rather than
    switched.
  - ``chelpg`` -- charges fitted to the molecule's own electrostatic potential,
    each state's separately. Better behaved than Mulliken, but a difference of
    two separate fits can come out negative.
  - ``mulliken`` -- **can be poor, and is offered because it is what much of
    the literature used.** It divides the overlap between two atoms straight
    down the middle regardless of what the atoms are, so it is sensitive to the
    basis set in a way that has nothing to do with chemistry, and it produces
    negative indices more readily. On formaldehyde it spreads ``f+`` as
    0.27/0.28/0.23/0.23 over the four atoms, ranking nothing, where CHELPG puts
    0.59 on the carbonyl carbon.

  ``mbis`` is refused here, although ``properties.charges`` takes it: its
  weights are refitted to each state's density, so the three states would not
  share a partition.

  ``guess`` chooses what each ion starts from, and defaults to ``neutral``:

  - ``neutral`` -- seed each ion from the converged neutral's orbitals, filled
    Aufbau at that ion's own occupation. Usually much the better start; an
    unseeded anion can begin a hartree or more above its own answer.
  - ``independent`` -- let each ion take the ordinary initial guess. Reach for
    this when an ion converges to the wrong state: seeding from the neutral
    puts the extra electron in the *neutral's* LUMO, and where that is a poor
    guess for the ion's own orbital the SCF can settle on a different
    stationary point rather than climb out of it.

  ``scf`` configures how the two ions converge. They are a second SCF beside
  the neutral's and are harder than it -- a charged species in a basis chosen
  to describe a neutral one -- so a deck can give them their own settings:

  .. code-block:: json

     "properties": {
       "fukui": {
         "population": "chelpg",
         "scf": {"maxiter": 300, "level_shift": 0.2}
       }
     }

  Every key here is spelled exactly as its ``keywords.scf`` counterpart and
  means the same thing: ``maxiter``, ``tolerance``, ``density_tolerance``,
  ``gradient_tolerance``, ``linear_dependence_threshold``, ``level_shift``,
  ``diis``, ``diis_size``, ``accelerator``, ``incremental_fock``,
  ``allow_crap_scf`` and ``guess``. A block can be moved between the two
  unchanged.

  **Anything not named is inherited from** ``keywords.scf``, per key. The
  example above gives the ions a longer iteration budget and a level shift
  while leaving them converging to the same tolerances, with the same
  accelerator, as the neutral. Naming one setting never resets the others.

  ``inherit_scf`` is the one key with no ``keywords.scf`` twin. It defaults to
  ``true``; setting it ``false`` drops the inheritance, so anything the block
  does not name falls back to the ordinary defaults rather than to the
  neutral's settings. That is for a neutral converged unusually tightly, or
  with an accelerator picked for it, where carrying that onto a charged species
  is the wrong starting point rather than a careful one. It changes only the
  fallback -- a key the block names wins either way.

  .. note::

     ``scf.guess`` and the ``guess`` beside ``population`` are different keys
     one level apart. The outer one takes ``neutral`` or ``independent`` and
     says whether the ion starts from the neutral's density at all; the inner
     one takes ``core``, ``gwh``, ``sad`` and so on, and says how a density is
     built when it starts from nothing. **The inner one only bites under**
     ``"guess": "independent"`` -- a seeded ion already has a density, so there
     is nothing left for a guess to decide, and naming one there does nothing
     rather than something surprising.

  ``linear_dependence_threshold`` is worth calling out, because the ions are
  where it matters most and it is inherited by default. A basis diffuse enough
  for the anion to bind its extra electron is also the one whose overlap goes
  near-singular, so the neutral can drop functions while the ions do not --
  which makes the three energies incomparable and the indices meaningless. The
  three SCFs share the threshold unless a deck says otherwise.

  There is no ``basis``, ``density_fitting`` or ``unrestricted`` here. The
  density difference is taken over the neutral's own basis functions by
  construction, and an ion that disagreed with the neutral about the
  Hamiltonian would not give a Fukui index -- it would give a difference
  between two different calculations.

  .. warning::

     **Negative indices are spurious. Take them with a grain of salt.**

     The exact Fukui function is a derivative of the density with respect to
     electron count, so ``f+`` and ``f-`` cannot be negative: no site gives up
     charge because the molecule gained an electron. A negative condensed value
     is an artefact of dividing a continuous density among atoms -- the two
     states are fitted independently, and they can disagree by more than the
     one electron that moved between them.

     They are printed rather than hidden, with a warning, because silently
     clamping them would hide the fact that the partitioning struggled. Read
     the *ranking* and not the number: a small negative index means the site is
     unreactive in that channel, not that it repels charge. Do not quote the
     value, and do not build anything further on it -- ``f0`` and the dual
     descriptor inherit the artefact from whichever index carried it.

     A larger basis usually shrinks it. If it survives that, the atom simply
     carries very little of that channel. If you saw it under ``mulliken``,
     rerun with ``chelpg`` before concluding anything. The CHELPG fitting grid
     is not exposed as a deck setting, so it is not a knob available here.

  **Use a finer integration grid than you would for the energy.** ``grid_level``
  defaults to 3, which is right for a total energy but marginal here: the Fukui
  descriptors are *differences* between three separately converged states, so
  the quadrature error does not cancel the way it does within one SCF. On
  formaldehyde in 6-31G, ``m06-l`` at level 3 gives an ionisation potential
  2.7e-5 hartree away from the converged value; level 4 brings that to 4e-6 and
  level 5 reaches it, with level 6 no different. **Level 4 or 5 is the
  recommendation**, and it costs three grids rather than one because all three
  states are integrated.

  How much this matters depends on the functional rather than on its cost. The
  LDA, GGA and hybrid functionals are already within about 1e-6 at level 3;
  what moves are the meta-GGAs, which sample the kinetic-energy density and are
  steeper on the grid -- ``m06-l`` is the most sensitive of the set -- and
  ``wb97x``, whose range separation adds its own grid dependence.

  Two limits. Only a closed-shell neutral is accepted, so that both ions are
  doublets; anything else is refused rather than having its multiplicities
  guessed. And a warning appears when the anion comes out *above* the neutral,
  which means nothing bound the added electron -- either the basis has no
  diffuse functions or the molecule has no bound anion, and the two are
  indistinguishable from here. Water is the second kind: adding diffuse
  functions moves its affinity from -0.19 to -0.04 hartree and never makes it
  positive.

  Unfragmented calculations only. Which fragment of a many-body expansion
  receives the electron is not a well-posed question.

System Section
--------------

Logger Configuration
^^^^^^^^^^^^^^^^^^^^

.. code-block:: json

   "system": {
     "logger": {
       "level": "Verbose"
     }
   }

**Supported log levels** (in order of verbosity):

- ``debug``: Most verbose, includes debug information
- ``verbose``: Detailed output
- ``info``: Standard output (default)
- ``performance``: Performance timing only
- ``warning``: Warnings only
- ``error``: Errors only
- ``knowledge``: Special knowledge-level output

Memory
^^^^^^

.. code-block:: json

   "system": {
     "memory_gb": 120
   }

How much memory this run may plan on, in gigabytes, above zero, for the decisions that
trade memory for time: which route builds a response Hessian,
whether its operator is formed at all or solved matrix-free, and how many
frequencies factorize at once. Absent, the machine decides -- 60 per cent of
what it reports available, divided among the MPI ranks of the run on that
node -- which is right on a dedicated node and is why a
545-function response calculation takes a minute and a half there rather than the fourteen
hours a fixed limit once sent it into. What it reports is the kernel's
``MemAvailable`` or what the job's control group (cgroup) has left, whichever is
less, and the runs that print a plan say which it was. Set it when the node is
shared, when a run should be held to less than it could take, and **under a batch
system**, which may hold a job to its memory in a way that cannot be read here.
The figure is per MPI
rank and taken whole: it is what you have decided each rank may have.

Running Calculations
====================

Basic Usage
-----------

.. code-block:: bash

   # Run calculation (serial)
   ./mqc input.json

   # Run calculation (parallel with MPI)
   mpirun -np 4 ./mqc input.json

   # Run on multiple nodes
   mpirun -np 64 --map-by ppr:32:node ./mqc input.json

Output Files
------------

Metalquicha generates:

- **Console output**: Human-readable calculation summary
- **output_<basename>.json**: Machine-readable results with fragment energies, PIE coefficients, and total energy

Examples
========

Unfragmented Calculation
-------------------------

JSON input (``h3o.json``):

.. code-block:: json

   {
     "schema": {"name": "mqc-frag", "version": "1.0"},
     "molecules": [{
       "xyz": "h3o.xyz",
       "molecular_charge": 1,
       "molecular_multiplicity": 1
     }],
     "model": {"method": "XTB-GFN1"},
     "driver": "Energy"
   }

Run:

.. code-block:: bash

   ./mqc h3o.json

Fragmented MBE Calculation
---------------------------

JSON input (``prism.json``):

.. code-block:: json

   {
     "schema": {"name": "mqc-frag", "version": "1.0"},
     "molecules": [{
       "xyz": "prism.xyz",
       "molecular_charge": 0,
       "molecular_multiplicity": 1,
       "fragments": [
         [0,1,2], [3,4,5], [6,7,8],
         [9,10,11], [12,13,14], [15,16,17]
       ],
       "fragment_charges": [0, 0, 0, 0, 0, 0],
       "fragment_multiplicities": [1, 1, 1, 1, 1, 1]
     }],
     "model": {"method": "XTB-GFN1"},
     "keywords": {
       "fragmentation": {
         "method": "MBE",
         "level": 2
       }
     },
     "driver": "Energy"
   }

Run:

.. code-block:: bash

   ./mqc prism.json

GMBE with Overlapping Fragments
--------------------------------

JSON input (``overlapping_gly3.json``):

.. code-block:: json

   {
     "schema": {"name": "mqc-frag", "version": "1.0"},
     "molecules": [{
       "xyz": "gly3.xyz",
       "molecular_charge": 0,
       "molecular_multiplicity": 1,
       "fragments": [
         [0,1,2,3,4,5,6,7],
         [5,6,7,8,9,10,11,12,13],
         [10,11,12,13,14,15,16,17,18]
       ],
       "fragment_charges": [0, 0, 0],
       "fragment_multiplicities": [1, 1, 1]
     }],
     "model": {"method": "XTB-GFN1"},
     "keywords": {
       "fragmentation": {
         "method": "gmbe",
         "level": 1,
         "max_intersection_level": 2
       }
     },
     "driver": "Energy"
   }

Note: Fragments 1-2 share atoms 5,6,7 and fragments 2-3 share atoms 10,11,12,13.

Run:

.. code-block:: bash

   ./mqc overlapping_gly3.json

Multi-Molecule Calculation
---------------------------

For calculating multiple conformers or isomers in one input:

.. code-block:: json

   {
     "schema": {"name": "mqc-frag", "version": "1.0"},
     "molecules": [
       {
         "xyz": "conformer1.xyz",
         "molecular_charge": 0,
         "molecular_multiplicity": 1
       },
       {
         "xyz": "conformer2.xyz",
         "molecular_charge": 0,
         "molecular_multiplicity": 1
       }
     ],
     "model": {"method": "XTB-GFN1"},
     "driver": "Energy"
   }

Each molecule is calculated independently, and results are organized by molecule index.

Best Practices
==============

1. **Keep your JSON decks in version control**: they are the input, not a
   generated artifact
2. **Start with small systems**: Test fragmentation schemes on small molecules first
3. **Check JSON output**: Verify fragment energies are reasonable
4. **Use appropriate log levels**: ``verbose`` for debugging, ``info`` for production
5. **Validate results**: Use the validation test suite (see :ref:`validation`)

Troubleshooting
===============

**"Invalid input file extension"**
   Ensure the file ends with ``.json``. Versions before 0.2.0 took ``.mqc``;
   see :ref:`migrating_from_mqc`.

**"Could not parse JSON input file"**
   The document is not valid JSON. Common causes are a trailing comma after
   the last entry of an object or array, and unquoted keys.

**"Missing required key"**
   ``schema.name``, ``schema.version``, ``model.method``, ``driver`` and
   ``molecules`` are all required, as are ``molecular_charge`` and
   ``molecular_multiplicity`` on each molecule.

**"Unknown key ..."**
   The deck is checked against the schema before it is read, so a key that is
   not part of the schema is an error rather than a setting that is silently
   ignored. The message names the key and lists what is allowed in its place;
   the usual cause is a misspelling or a key written at the wrong level.

**"... must be an integer, and the deck gives it a string"**
   A known key with a value of the wrong JSON type: see `Types of Values`_.

**"fragment charges sum to N but the molecular charge is M"**
   ``fragment_charges`` must add up to ``molecular_charge``. This is checked
   because the alternative is a calculation that runs to completion on the
   wrong number of electrons.

**Fragment charge/multiplicity mismatch**
   Ensure sum of fragment charges equals molecular charge

**"No fragments generated"**
   Check that ``fragments`` array is not empty and indices are valid

**Hydrogen capping not working**
   Check that the bond is listed in ``connectivity`` and that its two atoms
   fall in different fragments -- that is what makes a bond broken, and it is
   derived rather than declared

**"the geometry implies N bond(s) crossing monomer boundaries that were never
declared"**
   The partition cuts covalent bonds, and the deck's ``connectivity`` does not
   mention them -- when it is absent entirely, the message says so. Nothing is
   marked broken, so no fragment is capped and the expansion answers for a set
   of radicals rather than the molecule. List the bonds in the molecule's
   ``connectivity``, or set ``system.unchecked_input`` to ``true`` if the
   partition is deliberate, which turns the refusal into a warning.
   ``bond_breaking: "afo"`` is exempt: it perceives its own cuts and detaches
   each with a frozen orbital, so it needs no declared list.

.. _migrating_from_mqc:

Migrating from .mqc
===================

**Changed in 0.2.0.** ``.mqc`` and ``mqc_prep.py`` were removed; ``mqc`` reads
JSON directly.

If you drove metalquicha from JSON, as the documented workflow did, there is
nothing to change but the command: pass the ``.json`` file where you used to
pass the ``.mqc`` one, and drop the ``mqc_prep.py`` call. The schema is
unchanged.

If you hand-wrote ``.mqc`` files, they must be rewritten as JSON. The mapping
is direct -- each ``%section`` becomes an object of the same name:

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - ``.mqc``
     - JSON
   * - ``%schema`` / ``name``, ``version``
     - ``"schema": {"name": ..., "version": ...}``
   * - ``%model`` / ``method``, ``basis``, ``aux_basis``, ``functional``,
       ``cartesian``
     - ``"model": {...}``, same keys
   * - ``%driver`` / ``type = Energy``
     - ``"driver": "Energy"``
   * - ``%structure`` + ``%geometry``
     - an entry in ``"molecules"``, with either ``"xyz"`` naming a file or
       ``"symbols"`` plus a flat ``"geometry"`` list
   * - ``%fragments`` / ``%fragment`` blocks
     - ``"fragments"``, ``"fragment_charges"``, ``"fragment_multiplicities"``
   * - ``%connectivity`` rows ``i j order``
     - ``"connectivity": [[i, j, order], ...]``
   * - ``%scf``, ``%hessian``, ``%aimd``, ``%fragmentation``, ``%xtb``
     - ``"keywords": {"scf": {...}, "hessian": {...}, ...}``
   * - ``%system`` / ``log_level``
     - ``"system": {"logger": {"level": ...}}``

Two differences worth knowing:

* **Broken bonds are no longer written down.** ``.mqc`` marked each bond
  ``broken`` or ``preserved``, because ``mqc_prep.py`` worked that out before
  emitting the file. ``mqc`` now derives it: a bond is broken when its two
  atoms do not belong to the same set of fragments. Just list the bonds.
* **JSON has no comments.** ``.mqc`` accepted ``#`` and ``!``. If you
  annotated your decks, the ``.xyz`` files they reference still take a
  comment on their second line.
