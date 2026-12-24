Atomic charges and bond orders
==============================

Two properties exposed through the **Python interface**, and both also through a
deck. The Python surface is deliberate for both: neither is the output
of a calculation somebody asked for, they are inputs to deciding what
calculation to run. Working out where to cut a molecule means asking about the
same system many times over many trial partitions, which is a loop, not a JSON
key.

Both follow the same shape there -- compute once onto a system handle, read many
times.

Both have a second surface because they answer a second question. Once the
calculation you wanted has run, its charges and its bond orders are properties
*of that calculation*, and reading them off the density it already converged
costs no second SCF. Those are ``properties.charges`` and
``properties.bond_orders``, below, and they are the ones to reach for unless you
are in the trial-partition loop.

Four things called bond orders
------------------------------

Before any of the numbers: this code computes four different quantities under
that name, they do not agree beyond a trend, and none of them is an
approximation to any of the others.

======================  ================================  ================================
Quantity                Where                             What it is
======================  ================================  ================================
**Wiberg--Mayer, xTB**  ``compute_bond_orders("gfn2")``   Mayer's definition inside a
                                                          semi-empirical Hamiltonian, in
                                                          its own minimal basis
**Mayer**               ``properties.bond_orders``, or    The same definition over the
                        ``compute_bond_orders("mayer")``  converged ab initio density and
                                                          the AO overlap
**Wiberg (Lowdin)**     ``properties.bond_orders`` with   The sum of squared density
                        ``"scheme": "wiberg_lowdin"``     elements between two atoms, in
                                                          Lowdin's orthonormal basis
**QUAO kinetic**        ``properties.bonding_analysis``   Ruedenberg's definition in the
                                                          orthonormal quasi-atomic basis,
                                                          plus an energy-like partner
======================  ================================  ================================

Which to use. The xTB orders are for **deciding where to cut a molecule**: they
cost one semi-empirical single point, so a loop over trial partitions can afford
them. The Mayer orders are for **checking that decision**, and for reporting the
bonding of a calculation you were running anyway. The QUAO analysis is for
**taking a bonding picture apart** -- it comes with orbitals, an energy
decomposition and a table of which quasi-atomic orbitals are involved.

Wiberg's bond order, in the strict sense, is Mayer's sum of squares in an
*orthonormal* basis, where ``S`` is the identity and the ``D S`` product
collapses. Over non-orthogonal atomic orbitals it is not Wiberg's quantity and
not anyone else's, so it is never computed that way.
``"scheme": "wiberg_lowdin"`` orthogonalises the atomic orbitals symmetrically
first -- Lowdin's :math:`S^{1/2} D S^{1/2}`.

**The scheme is named for its basis, and the bare ``"wiberg"`` is refused.** A
Wiberg index is quoted from more than one orthonormal basis and the numbers
differ: an NBO analysis prints it over natural atomic orbitals, which is the
one most papers mean; this one is over Lowdin's; xTB's is over its own minimal
basis. Asking for ``"wiberg"`` returns an error naming ``"wiberg_lowdin"``
rather than a number that would be compared against the wrong thing. The
natural-atomic-orbital index is not implemented.

The Lowdin form is:

.. math::

   W_{AB} = \sum_{\mu \in A} \sum_{\nu \in B}
            \left(S^{1/2} D S^{1/2}\right)_{\mu\nu}^{2}

and, for an open shell, twice the sum of the same expression over the two spin
densities. Each orthonormal function is the closest one to the atomic function
it came from, so it still belongs to that function's atom.

It is a different number from Mayer's and neither is the right one. On water
in cc-pVDZ at Hartree-Fock the O--H order is 1.018 by Mayer and 1.061 by
Wiberg; on triplet O\ :sub:`2` Mayer gives 2.00 and Wiberg 2.24. Over the
quasi-atomic basis, which is orthonormal by construction, the QUAO analysis's
population bond order is the same sum again.

Mayer bond orders
-----------------

.. math::

   B_{AB} = \sum_{\mu \in A} \sum_{\nu \in B} (DS)_{\mu\nu} (DS)_{\nu\mu}

for a closed shell, with :math:`D` the total density. For an open shell it is
**not** that expression with the total density; it is

.. math::

   B_{AB} = 2 \sum_{\mu \in A} \sum_{\nu \in B}
            \left[ (D_\alpha S)_{\mu\nu} (D_\alpha S)_{\nu\mu}
                  + (D_\beta S)_{\mu\nu} (D_\beta S)_{\nu\mu} \right]

which reduces to the first when :math:`D_\alpha = D_\beta = D/2`. The
difference is silent on every closed shell and large on an open one -- triplet
O\ :sub:`2` in STO-3G is 2.00 by the right formula and 1.50 by the wrong one --
so the unrestricted case has its own test rather than an assumption.

From a deck
~~~~~~~~~~~

.. code-block:: json

   {
     "model": {"method": "hf", "basis": "6-31g"},
     "driver": "Energy",
     "molecules": [{"xyz": "ethane.xyz",
                    "molecular_charge": 0, "molecular_multiplicity": 1}],
     "properties": {"bond_orders": {"scheme": "mayer"}}
   }

The **object** is the request and ``scheme`` only says which definition, so
``"bond_orders": {}`` is a valid ask and takes Mayer -- the same shape
``properties.charges`` has. Whatever reference converged is what gets
partitioned: Hartree--Fock or Kohn--Sham, restricted or unrestricted, at no cost
beyond the SCF that was going to run anyway.

Unlike the charges, the table **is** printed, and the JSON carries the whole
matrix plus the per-atom valence :math:`V_A = \sum_{B \neq A} B_{AB}`:

.. code-block:: json

   "bond_orders": {
     "scheme": "mayer",
     "matrix": [[0.0, 0.9237, ...], ...],
     "atoms": [{"atom": 1, "valence": 3.7619}, ...]
   }

The matrix is written whole rather than as a list of bonded pairs, because where
the line between a weak bond and none falls is the reader's question and a
threshold applied here would answer it silently. The diagonal is zero: an atom
is not bonded to itself, and what the block sum would put there is a different
quantity.

On a fragmented run
~~~~~~~~~~~~~~~~~~~

Over a many-body expansion of disjoint fragments (``keywords.fragmentation``
``"method": "MBE"``, any driver but ``InteractionEnergy``) every term computes
its own matrix and the expansion sums them as it sums the energy: each term's
matrix weighted by that term's coefficient and added onto the system's atom
pairs. The same goes for the quasi-atomic bond index of
:doc:`bonding_analysis`. A pair with a hydrogen cap in it is dropped -- the cap
is not an atom of the system, and the bond it stands in for is whole in the
larger terms that hold both its ends. The section gains ``"mbe_level"``, and the
log prints the assembled pairs and each atom's sum.

At the order that reaches the whole system the result *is* the whole system's
matrix, and the validation suite holds it there against PySCF on the
unfragmented molecule. Below that order it converges as the energy does. For a
water hexamer in STO-3G the largest error in any element is 0.017 at MBE(2) and
0.0027 at MBE(3) (``wiberg_lowdin``), and the strongest hydrogen bond's order is
0.068, 0.082 and 0.084 at MBE(2), MBE(3) and unfragmented. n-Decane cut into five C\ :sub:`2`
units gives its cut C--C bonds 0.9918 at MBE(2) against 0.9923 unfragmented.

Nothing is assembled when a term failed to produce its matrix, or when the terms
used different schemes; the run says so and reports the energy. Counterpoise
leaves them unassembled for the reason it leaves the shieldings, and overlapping
fragments and the embedded schemes (GMBE, FMO, EE-MBE, EFMO) refuse the request
by name.

**Numbers to expect**, restricted Hartree--Fock:

===============  =======  ========  ========  ========
Molecule         Basis    Bond      Order     Valence
===============  =======  ========  ========  ========
Ethane           STO-3G   C--C      1.011     C 3.968
Ethane           STO-3G   C--H      0.984     H 0.997
Ethane           6-31G    C--C      0.924     C 3.762
Ethane           6-31G    C--H      0.961     H 0.931
Benzene          6-31G    C--C      1.444     C 3.857
Benzene          6-31G    C--H      0.943     H 0.943
Water            STO-3G   O--H      0.954     O 1.908
Water            6-31G    O--H      0.803     O 1.607
Triplet O2       STO-3G   O--O      2.000     O 2.000
===============  =======  ========  ========  ========

Benzene's 1.44 is the delocalised bond-and-a-half, and its para pair -- carbons
across the ring, bonded to nothing -- comes out at 0.10, which is the honest
answer for a conjugated system rather than a zero. None of that comes from a
distance criterion; there is no distance anywhere in the definition.

Small entries can be **negative**, and that is a property of the definition and
not a bug: ethane's carbon to a hydrogen on the other carbon is +0.002 in
STO-3G and -0.015 in 6-31G. :math:`B_{AB}` is a sum of products over a
non-orthogonal basis with no positivity to it, so anything near zero is near
zero from either side. Read the sign of a hundredth as noise; a bond order is a
count of shared pairs only where there is something to share.

The basis dependence is real but mild next to a Mulliken charge's: ethane's
C--C moves 9% between STO-3G and 6-31G, where the Mulliken charge on water's
oxygen moves by a factor of two over a comparable change.

A **multiconfigurational** wave function is refused rather than skipped, for the
same reason the charges are: the 1-RDM there is in the MO basis over fractional
occupations and the AO density this needs is not formed. On the **GPU backend**
the request is refused too -- the arithmetic is backend-independent but the spin
convention is not, and an unverified factor of two in the open-shell case is
worse than a message saying to run it on the CPU.

Wiberg--Mayer bond orders from xTB
----------------------------------

Over the whole system, from one semi-empirical single point.

.. code-block:: python

   import mqc

   s = mqc.System.from_xyz("cluster.xyz")
   s.compute_bond_orders()          # one xTB single point

   s.bond_orders()                  # the full matrix, as a list of rows
   s.bond_order(0, 1)               # one pair, 0-based
   s.has_bond_orders                # whether compute has run

``compute_bond_orders(variant="gfn2", accuracy=0.0)`` takes ``"gfn2"`` or
``"gfn1"``; an accuracy of zero or less uses tblite's default.
``variant="mayer"`` runs a real RHF in ``basis`` instead and takes Mayer's
orders off its density -- closed shell only, and it costs what an SCF costs:

.. code-block:: python

   s.compute_bond_orders(variant="mayer", basis="6-31g")
   s.bond_order_scheme            # "mayer" -- ask before comparing two runs
   s.bond_order_valences()        # sum_B B_AB, per atom; the Mayer variant only

Both variants land on the same handle and are read through the same
``bond_orders()``, which is what makes the comparison a two-line script. They
are still different quantities: ``bond_order_scheme`` says which one is
currently there, and a valence is offered only for the Mayer variant because
summing the rows of the other would be a number nobody computed.

The whole system, not the monomers: the point of these is to decide where the
monomers should be, so a partition cannot be an input. A caller wanting
fragment-local orders builds a handle per fragment.

**What they are good for.** On cases with known answers, GFN2 gives 1.03, 2.03
and 3.00 for the C--C bonds of ethane, ethene and ethyne, and 0.019 for a water
dimer's hydrogen bond. A real single bond and a hydrogen bond are separated by a
factor of fifty, which is a distinction a covalent-radius rule cannot make at
all -- it sees only the distance and calls both bonds or neither.

**What they are not good for.** They do not rank cuts within a molecule. Decane's
nine C--C bonds span 1.3%, so bond order says nothing about which to break.
Treat them as a veto on unsafe cuts rather than a ranking of good ones.

Do the cheap orders rank the same?
----------------------------------

The reason both are exposed through one call. Formic acid, xTB (GFN2) against
Mayer over an RHF/6-31G density, same geometry, both read off the same handle:

=========  ==========  ==========
Pair       xTB         Mayer
=========  ==========  ==========
C--O (=O)  1.777       1.825
C--O (-O)  1.205       0.924
C--H       0.941       0.887
O--H       0.871       0.769
O...O      0.181       0.012
O...H      0.032       0.010
=========  ==========  ==========

**The four real bonds rank identically**, and in the order chemistry expects:
the carbonyl above the hydroxyl C--O, then C--H, then O--H. The magnitudes
disagree -- xTB puts the single C--O at 1.21 where Mayer puts it at 0.92 -- so
the two are not interchangeable as numbers. Over all ten pairs Spearman is
0.82; the disagreement is entirely among the non-bonded pairs, which both codes
place near zero in an order neither of them means anything by.

Ethane is the same story: the seven bonds are the top seven for both, but xTB
ranks C--C above C--H (1.031 against 0.989) where Mayer in 6-31G ranks it below
(0.924 against 0.961). Spearman over its 28 pairs is 0.93.

The conclusion to draw for fragmentation: the cheap orders are sound for
**separating bonds from non-bonds**, which is what a cut decision needs, and
they should not be trusted to order two bonds that are close together -- a
caution the xTB section already gives for a different reason.

Atomic charges
--------------

Mulliken, Lowdin, CHELPG, Hirshfeld and MBIS partial charges. Through the Python
interface, from an RHF density; through a deck, from whatever reference the deck
converged.

**Lowdin charges** (``"scheme": "lowdin"``, deck only) are Mulliken's partition
in the same symmetrically orthogonalised basis the Wiberg index uses:
:math:`q_A = Z_A - \sum_{\mu \in A} (S^{1/2} D S^{1/2})_{\mu\mu}`. There is no
overlap population to divide, so no function's population can go negative, and
they move less with the basis than Mulliken's. The price is that each atom's
functions are mixed with its neighbours' before anything is counted. On water
in cc-pVDZ oxygen is -0.314 by Mulliken and -0.483 by Lowdin. An unrestricted
reference gets Lowdin spin populations as well.

From the Python interface
~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

   s = mqc.System.from_xyz("water.xyz")
   s.compute_charges(scheme="chelpg", basis="6-31g")

   s.charges()                      # one per atom, input order
   s.charge_on(0)                   # one atom, 0-based
   s.charge_scheme                  # which scheme produced them
   s.has_charges

Unlike bond orders these cost a real SCF in the basis you name -- xTB is cheap
enough to point at anything, an RHF is not. Measured: 32 atoms in 6-31G is about
twenty seconds, nearly all of it the SCF. So the basis is the knob that matters
and the choice of scheme is not; CHELPG adds about ten percent to a calculation
that has to run anyway.

Closed shell only, and Hartree-Fock only. An odd electron count raises rather
than being quietly paired. This entry point builds its own molecule and runs its
own SCF from a geometry and a basis name, so there is nowhere for a functional
or a spin multiplicity to come from; a deck has both, which is why the deck
surface below does not share the restriction.

From a deck
~~~~~~~~~~~

``properties.charges`` partitions the density the calculation already converged.

.. code-block:: json

   {
     "model": {"method": "dft", "basis": "6-31g", "functional": "b3lyp"},
     "driver": "Energy",
     "molecules": [{"xyz": "water.xyz",
                    "molecular_charge": 0, "molecular_multiplicity": 1}],
     "properties": {"charges": {"scheme": "mulliken"}}
   }

The **object** is the request and ``scheme`` only says how, so
``"charges": {}`` is a valid ask and takes Mulliken. A bare value,
``"charges": "mbis"``, is refused, and so is a scheme that is not one of
``mulliken``, ``lowdin``, ``chelpg``, ``hirshfeld`` or ``mbis``, in any case.
Every partition routine
takes a density matrix and none knows what produced it, so Hartree-Fock and
Kohn-Sham, restricted and unrestricted, all work and all cost nothing beyond the
SCF that was going to run anyway.

Note the default differs from ``properties.fukui``, which takes Hirshfeld. A
condensed Fukui index is a difference of two charges, where Mulliken's
basis-set sensitivity does not cancel and two separate CHELPG fits need not
agree on what they share; asked for on its own a charge is usually
wanted as the cheap population number, and Mulliken is one trace against an
overlap that already exists.

Where the numbers come out
~~~~~~~~~~~~~~~~~~~~~~~~~~

**Not on the terminal.** No scheme prints a table of charges however
verbose the logger is; they are written to the JSON output beside the deck, as
``output_<deck>.json``, under ``atomic_charges``. CHELPG prints a single line
saying how many grid points it fitted, which is a progress note and not the
result -- it is easy to read that line, see no table, and conclude the request
was dropped.

.. code-block:: console

   $ mqc water.json
   ...
     chelpg: fitted 3 charges to 4358 grid points
   $ python3 -c "import json; d=json.load(open('output_water.json'));
   >   k=list(d)[0]; print(json.dumps(d[k]['atomic_charges'], indent=2))"

.. code-block:: json

   {
     "scheme": "chelpg",
     "sum": -5.55e-17,
     "atoms": [
       {"atom": 1, "charge": -0.957464},
       {"atom": 2, "charge": 0.478851},
       {"atom": 3, "charge": 0.478613}
     ]
   }

``sum`` is the total charge the partition accounts for and should equal the
molecular charge; a value that does not is the fastest way to see that a fit
went wrong, which is why it is written rather than left to be added up.
Hirshfeld's and MBIS's are quadratures, and a grid resolves least of a diffuse
density: water's anion in aug-cc-pVDZ is short by 5.8e-6 electrons at the
default grid, and level 9 is the first to resolve it. The populations are
therefore renormalised to the density's exact count, Tr(D S), sharing what the
grid missed out by population, so ``sum`` is the molecular charge to round-off.
Without that, a condensed Fukui index -- a difference of two states' charges --
inherits the anion's deficit and fails its sum rule. A verbose log reports the
deficit, and a warning appears once it passes 1e-4 electrons, where the grid
rather than the partition is suspect.

The same water in the same basis gives -0.957 on the oxygen from CHELPG and
-0.800 from Mulliken. That spread is not an error in either -- they answer
different questions, one fitting the electrostatic potential and the other
dividing the overlap -- and it is the reason a scheme is named in the output
rather than assumed by whoever reads it.

For an unrestricted reference the charges come from ``P_alpha + P_beta``, and
Mulliken, Hirshfeld and MBIS additionally report **spin populations** from
``P_alpha - P_beta``:

.. code-block:: json

   "atomic_charges": {
     "scheme": "mulliken",
     "sum": 1.0,
     "atoms": [
       {"atom": 1, "charge": -0.123936, "spin_population": 1.104060},
       {"atom": 2, "charge": 0.561968, "spin_population": -0.052030},
       {"atom": 3, "charge": 0.561968, "spin_population": -0.052030}
     ]
   }

``sum`` is written out so a consumer can check rather than trust: charges sum to
the molecular charge, and spin populations to ``n_alpha - n_beta``. There is no
CHELPG spin analogue, and its absence is meaningful rather than a gap -- that
scheme fits the electrostatic potential, which the total density alone
determines.

Two things it will not do. A **multiconfigurational** wave function is refused
rather than skipped, because the 1-RDM there is in the MO basis over orbitals
with fractional occupation and the AO density both schemes want is not formed.
And on a **fragmented** run the charges are the fragment's own, hydrogen caps
included -- which is what makes them checkable, since the column then sums to
the charge of the molecule the SCF actually saw. Dropping the caps would leave
a column summing to nothing in particular.

Which scheme
~~~~~~~~~~~~

**Mulliken** splits the density by which basis function carries it, halving every
overlap between the two atoms it spans. Cheap, and notoriously basis-set
dependent.

**CHELPG** solves for the point charges that best reproduce the molecule's own
electrostatic potential on a shell of points outside its van der Waals surface,
constrained to sum to the molecular charge. That is a physically meaningful
question -- the potential is an observable of the density -- and the answer moves
far less when the basis changes.

**Hirshfeld** shares every point of space between the atoms in proportion to
the density each would put there on its own -- a fixed set of free atoms --
and integrates the molecule's density with those weights (Hirshfeld, Theor.
Chim. Acta 44, 129 (1977)). The weights belong to the geometry, not to the
basis, so the answer barely moves when the basis changes.

**MBIS** -- Minimal Basis Iterative Stockholder (Verstraelen et al., J. Chem.
Theory Comput. 12, 3894 (2016)) -- divides the same way, but its pro-atoms are
fitted to the molecule instead of solved as free atoms: each is a few
exponential shells, one per row of the periodic table, whose populations and
widths are iterated until each shell holds exactly what the partition gives it.
Nothing about a free atom has to be chosen, and an atom that has gained or
lost charge in the molecule is measured against a pro-atom that has done the
same -- which is why MBIS charges are about the size of CHELPG's where
Hirshfeld's are about a third of it.

The same water (``sample_inputs/w1.xyz``), two bases:

===========  ===========  ===========  ============  ===========
Basis        Mulliken, O  CHELPG, O    Hirshfeld, O  MBIS, O
===========  ===========  ===========  ============  ===========
6-31G        -0.80        -0.96        -0.35         -0.91
aug-cc-pVDZ  -0.31        -0.75        -0.32         -0.92
===========  ===========  ===========  ============  ===========

The molecule did not change. Mulliken moves by half an electron because a diffuse
function centred on hydrogen reaches well over the oxygen while still counting as
hydrogen's; CHELPG moves less than half as far, being fitted to a field rather
than to a basis; Hirshfeld moves by 0.03 and MBIS by 0.01. For anything downstream that treats a
charge as a field source -- embedding especially -- CHELPG is the defensible
input, because reproducing the potential is what it is fitted to do, though
MBIS's are comparable in size and far steadier across bases. Hirshfeld charges
are smaller in magnitude, which is the known price of dividing by neutral free
atoms, and are the ones to condense Fukui indices with (see below).

One caveat worth knowing: a nearly nonpolar molecule fits badly in *relative*
terms however good the code is. Methane has no dipole and no quadrupole, so its
potential outside the van der Waals surface is ten times smaller than water's and
is mostly charge penetration, which no arrangement of point charges can
reproduce. The charges themselves are still right (C -0.45, H +0.11); it is the
fit residual as a fraction of a tiny potential that looks poor.

Hirshfeld's free atoms
~~~~~~~~~~~~~~~~~~~~~~

A Hirshfeld charge is only as well defined as the free atoms it divides by, so
those are one fixed recipe whatever the calculation ran:

* **spherical by construction** -- each angular momentum's electrons spread
  evenly over its components, the ground-state configurations of Lehtola,
  Phys. Rev. A 101, 012516 (2020), rather than a symmetry-broken atom averaged
  afterwards;
* **spin-polarised**, Hund's rule within each shell. The spin-restricted form
  leaves a lone electron feeling half its own repulsion -- hydrogen comes out at
  -0.354 hartree rather than -0.499 -- with a density too diffuse to match;
* **wB97X in def2-TZVP**, on a fine grid. A fractional-occupation Hartree-Fock
  atom sits 0.21 hartree above the real oxygen atom, its fractional electrons
  only partly freed of their self-repulsion; with a functional the gap is about
  a hundredth of that. The basis is fixed so that a charge depends on the
  molecular density alone.

The approach follows the PySCF extension
`github.com/frobnitzem/hirshfeld <https://github.com/frobnitzem/hirshfeld>`_,
which uses the restricted form in the molecule's own functional and basis.

Each element is solved once per process and kept as a radial table: 0.3 s for
hydrogen and up to 12 s for a first-row transition metal on one core, so an
organic molecule pays about ten seconds once, and a fragmented run pays it
once rather than per fragment. The free atoms need **libxc** and cover
**H-Kr**. Asked for in a build without libxc, or on a heavier element, the
charges are skipped with a warning naming the reason, and the calculation
itself still completes -- as it does for any charge scheme that cannot run.

**For Fukui indices** this is the scheme to use, and the default. The weights depend on the
geometry and nothing else, so the neutral and both ions are divided by one
partition and a condensed index is the share of the density difference itself
-- where CHELPG fits each state's charges separately, and their difference can
come out negative. On the water of the 6-31G Fukui deck CHELPG puts ``f+`` at
-0.16 on oxygen; Hirshfeld puts it at 0.29, and every index positive.

MBIS
~~~~

The fit starts from each atom's shells filled in aufbau order -- 2, 8, 8, 18,
... electrons -- with exponents from a Slater-style screened charge,
:math:`2(Z-\sigma)/n`, and iterates

.. math::

   N_{Ai} = \int \rho\, w_{Ai}, \qquad
   a_{Ai} = \frac{3 N_{Ai}}{\int \rho\, w_{Ai}\, |\mathbf{r} - \mathbf{R}_A|}

with :math:`w_{Ai}` the shell's share of each point, until no population moves
by more than 1e-10 electrons and no exponent by more than 1e-10 of itself.
The iteration is extrapolated by DIIS, which matters: the plain fixed point
converges linearly, and a 46-atom peptide takes 154 iterations without it and
37 with. The density is evaluated on the grid once, so each iteration costs
exponentials and no basis functions -- about 0.8 s per iteration for that
peptide on one core, 1.5 million grid points and 68 shells, independent of the
basis, which enters only when the density is put on the grid.
It needs no libxc and no free atoms, and refuses an effective core potential,
whose missing core electrons the shell count does not know about.

A lone atom is not fitted at all: with nothing to share with, every weight is
one, and its charge is its nuclear charge less the integrated density. That is
the case of a bare cation monomer in an ion--water cluster, where the fit is at
its worst -- Li+ has two shells for one 1s pair, and the split between them is
undetermined. Once a fit has converged, a shell holding under 1e-4 electrons is
retired and two shells of one atom at the same exponent are merged, as denspart
does, and the smaller model is fitted again.

**The start decides which answer a nearly empty shell gets.** The fixed point
can have more than one stationary point when an atom has given almost all of
its valence away. From an even split with exponents 2Z down to 2, lithium in
LiF collapsed its valence shell onto its core and came out at +1.000; from the
aufbau start it reaches +0.940, denspart's answer. In Li+(H2O) the lithium
charge is flat to about 5e-3 across stationary points -- +1.004 here, +0.9998
from denspart, +0.9991 from this code started at denspart's table -- and no
code resolves that, since the method itself leaves it undetermined. Read MBIS
charges on almost-bare alkali cations to two decimals, not four.

It is checked against `denspart <https://github.com/theochem/denspart>`_, the
MBIS code of the method's author, which reaches the same pro-model by
minimising the extended Kullback--Leibler divergence from its own starting
table: charges, shell populations and spin populations agree to 2e-8 on water,
its cation, H2S and HCN, and to denspart's own convergence (about 3e-7) on
LiF and NaCl.

**Not for Fukui indices.** The weights are fitted to the density they divide,
so a neutral and its ions would each be divided by their own partition and an
index would mix a change of density with a change of partition.
``properties.fukui`` refuses ``"mbis"`` and points at ``"hirshfeld"``, whose
weights are the same for every state.

Which density: the reference's, or the correlated one
-----------------------------------------------------

Charges and bond orders partition a density, and after a correlated method
there are two. By default it is the reference's -- the Hartree-Fock density
under an MP2 deck -- and both sections of the output say so in a ``density``
field. ``properties.density`` chooses, for these and for the quasi-atomic
bonding analysis alike:

.. code-block:: json

   "model": {"method": "ri-mp2", "basis": "cc-pvdz", "aux_basis": "cc-pvdz-rifit"},
   "properties": {
     "density": "relaxed",
     "charges": {"scheme": "mulliken"},
     "bond_orders": {}
   }

It takes a string, ``"scf"`` (the default) or ``"relaxed"``, and anything else
is refused.

``"relaxed"`` partitions the relaxed MP2 density instead: the reference's plus
the correlation contribution, with the orbital response from the Z-vector
equations. It is the density whose trace with an operator is the derivative of
the MP2 energy, and so the one a correlated charge or bond order should come
from. Every charge scheme takes it; the bond orders are Mayer's closed-shell
expression applied to a density that is no longer idempotent, which is the
usual definition for a correlated wave function.

Water at RI-MP2/cc-pVDZ, frozen core:

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * -
     - ``scf``
     - ``relaxed``
   * - Mulliken charge on O
     - -0.3145
     - -0.2922
   * - Mayer O--H bond order
     - 1.0179
     - 0.9855

Correlation moves density back from oxygen toward the hydrogens and puts
occupation into antibonding orbitals, so the molecule comes out less polar and
its bonds a little weaker than Hartree-Fock says. Both columns agree with the
same quantities computed from PySCF's densities, the relaxed one being
``pyscf.mp.dfmp2_native``'s, to :math:`10^{-8}`.

**The dipole comes with it.** A correlated run reports no dipole by default,
on purpose: the reference's is the wrong one, and a missing number is noticed
where a plausible wrong one is not. Whenever the relaxed density is built --
for this, for :doc:`natural_orbitals`, or for PTD solvation
(:doc:`continuum_solvation`) -- its dipole is the right one and is reported.

**The bonding analysis follows it too.** With ``"relaxed"``,
``properties.bonding_analysis`` runs on the natural orbitals of the relaxed
density instead of on the reference determinant: its populations, bond orders
and kinetic bond orders are then the correlated ones, and with a minimal basis
that carries correlating shells the density outside the valence space is
assigned to atoms. A deck that asks for charges and the bonding analysis gets
both from the same density; there is no way to point one at the reference and
the other at the relaxed density in one run. The energy tables of the bonding
analysis need a two-particle density and are refused with it. See
:doc:`bonding_analysis`.

``"relaxed"`` exists for closed-shell ``ri-mp2`` only. Conventional,
spin-scaled and unrestricted MP2 and coupled cluster build no relaxed density
on this path and are refused, as is a deck with no correlated method at all,
a multiconfigurational method (``casscf``, ``casci``), whose own density the
analyses already use, and MP2 under ``keywords.pcm.correlation: "pte"``.

Requirements
------------

Charges and Mayer bond orders need an integrals backend, since they need a
density. In a build with none the Python methods raise with a message naming the
CMake option rather than failing at import. The xTB bond orders need tblite
instead, and nothing else -- the two refusals are worded differently on purpose,
because they are asking for different things to be installed.

Both backends compute Mulliken charges, from the same code: the partition is a
trace of ``D S`` against an AO-to-atom map, and only the map is arrived at
differently, so the two cannot drift apart. **CHELPG is CPU only.** It fits the
electrostatic potential at points away from the atoms, and the GPU backend
builds no integral for that; asking for it there is refused by name rather than
quietly answered with Mulliken, because the two schemes disagree by design.
**Hirshfeld and MBIS are CPU only** too: Hirshfeld's free atoms are solved by
the CPU backend's spherical-atom SCF, MBIS integrates on the CPU backend's grid,
and the GPU backend refuses both by name.

**Bond orders, Mayer and Wiberg in Lowdin's basis, are computed by one routine**
on the CPU backend and on terco: terco converges the density on the device and
hands it to the same code, so both schemes come from either backend and cannot
drift apart. cuEST refuses ``properties.bond_orders`` by name.

.. note::

   The GPU charge path is compiled and unit-tested but has not been run against
   cuEST, which needs an sm_80 card. The arithmetic it runs is the CPU path's,
   so what is unverified is the AO-to-atom map and the overlap it is handed --
   check a molecule with inequivalent atoms against the CPU backend before
   trusting a GPU charge.
