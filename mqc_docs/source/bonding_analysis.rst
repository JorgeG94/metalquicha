Quasi-atomic bonding analysis
=============================

A converged wave function is a set of delocalised molecular orbitals and a
number. It does not, on its own, say where the bonds are. This analysis
recovers that picture: which atoms are bonded, by what kind of orbital, how
strongly, and where the lone pairs are -- all from the wave function itself,
with no reference to a Lewis structure anyone drew.

.. code-block:: json

   "driver": "Energy",
   "properties": {
     "bonding_analysis": {
       "type": "gms_quao",
       "energy_threshold": 2.0
     }
   }

- ``type``: ``"gms_quao"`` (or ``"quao"``) for the Ruedenberg quasi-atomic
  analysis, ``"none"`` to switch it off. Required inside the block.
- ``energy_threshold``: Orbital pairs whose kinetic bond order is weaker than
  this, in kcal/mol, are counted rather than printed (default: 1.0).
- ``orientation_max_sweeps``: Jacobi sweeps the orientation of the orbitals may
  take (default: 2000, at least 1). See `When the orientation is slow`_.
- ``minimal_basis``: which free-atom minimal basis the molecule's orbitals are
  projected on (default: ``"aambs"``). See `Choosing the free-atom basis`_.
- ``cube``: write the quasi-atomic orbitals as Gaussian cube files. Absent
  means none. See `Viewing the orbitals`_.
- ``molden``: ``true`` writes the core and quasi-atomic orbitals to one Molden
  file (default: ``false``). See `Viewing the orbitals`_.
- ``energy_decomposition``, ``no_sharing``, ``no_sharing_ci``,
  ``restrict_localization``: the energy tables and the no-sharing wave
  function, each described where it is introduced below (all off by default).
- ``adaptation_split``: resolve the energy of formation into the seven
  contributions of Del Angel Cruz, Gordon and Ruedenberg, with what each atom
  pays to become its quasi-atom (default: false). See `Resolving the energy of
  formation`_.
- ``free_atom``: the free atom ``adaptation_split`` measures each atom against:
  ``"uhf"`` (default), ``"mcscf"`` or ``"mcscf_cartesian"``, the last being the
  paper's. Refused without ``adaptation_split``. See `The free atom, and which
  one`_.
- ``atom_charges``: the charge each atom has free, and keeps in the no-sharing
  wave function, one integer an atom. Required for a charged molecule with
  ``no_sharing`` or ``adaptation_split``, needed with ``energy_decomposition``
  for an energy of formation, refused without any of the three. See `Open shells
  and ions`_.

``properties`` sits beside ``keywords``, not inside it, and the distinction is
worth keeping. ``keywords`` say how to compute the wave function and change the
number that comes out; ``properties`` ask for something further to be done with
one already determined, and change no energy. That is why the driver stays
``"energy"`` -- this is a report on the calculation, not a different one.

What it produces
----------------

Formyl chloride in 6-31G::

    atoms
       atom      population      charge
      C 1          5.720976    0.279024
      O 2          8.343536   -0.343536
      Cl 3        17.100513   -0.100513
      H 4          0.834975    0.165025
      total       32.000000

    bonds
       bond              type        order    kcal/mol   orbitals
      C 1 - O 2         sigma          0.9658     -67.81     11 / 15
      C 1 - Cl 3        sigma          0.9216     -43.29      9 / 19
      C 1 - H 4         sigma          0.9495     -35.77     10 / 20
      C 1 - O 2         pi             0.9281     -28.12      8 / 14

    delocalization
       donor             into                order    kcal/mol   orbitals
      O 2 p-lone        C 1-Cl 3 sigma        0.3780      -9.21     13 / 9
      Cl 3 p-lone       C 1-O 2 pi            0.3065      -5.38     17 / 8

The C=O double bond appears as two rows, a sigma and a pi. The lone pairs are
found rather than assumed, and the delocalization block is where a lone pair
donates into a bond -- chemically a different phenomenon from a covalent bond,
so it is a different table.

Four tables follow: **bonds**, where both orbitals are bonding and point at
each other; **delocalization**, everything else above the threshold; **atom
pairs**, the bond index of each pair of atoms (below); and **orbitals**, one row
per quasi-atomic orbital with its occupation and its s/p/d composition.

Two numbers per interaction, and they are not interchangeable. The **bond
order** is a population and says how much density two orbitals share. The
**kinetic bond order** is an energy and says what that sharing is worth; it is
negative for a bonding interaction, and it is what the tables are sorted on.
They disagree about ordering more often than one would expect -- above, the
C--Cl bond order beats the C--H one while its kinetic bond order beats it by
more than twice as much, because the C--H kinetic integral is smaller.

The kcal/mol column is Paper II's kinetic bond order: the raw kinetic
interference energy scaled by an empirical tenth, which brings it onto the
scale of tabulated bond energies. That factor is admitted to be empirical in
the paper and should be read as such.

The atom-pair bond index
~~~~~~~~~~~~~~~~~~~~~~~~

The table's ``order`` belongs to one pair of orbitals. Summing the squares of
those orders over every pair of orbitals on two atoms gives one number per atom
pair, the **bond index**: Wiberg's bond order, taken in the quasi-atomic basis
rather than Lowdin's. It is the number to read when the question is "how bonded
are these two atoms" rather than "which orbitals bond them". For water in 6-31G
the O--H index is 0.871, against 0.927 for ``"scheme": "wiberg_lowdin"`` and
0.799 for Mayer. It is not the 0.934 in the bonds table: that is the order of
the one sigma pair, and the index is a sum of squares, 0.934\ :sup:`2` plus the
small contributions of every other pair of orbitals on the two atoms.

The log lists it under **atom pairs**, every pair whose index reaches 0.10 with
the kinetic bond order summed over the same orbital pairs, then each atom's
valence, the sum of its row:

.. code-block:: text

     atom pairs
       pairs with a bond index of at least 0.10:
        pair              bond index    kcal/mol
       O 1 - H 2               0.8714      -48.77
       O 1 - H 3               0.8714      -48.77

        atom              valence
       O 1                     1.7428
       H 2                     0.8714
       H 3                     0.8714

The JSON output carries both matrices whole, so the cut a bond is read off at is
the reader's:

.. code-block:: json

   "quao_bond_index": {
     "analysis": "gms_quao",
     "matrix": [[0.0, 0.8714, 0.8714], ...],
     "kinetic_bond_order_kcal_mol": [[0.0, -48.77, -48.77], ...]
   }

Symmetric, zero on the diagonal, atoms in deck order. On a fragmented
``driver: "Energy"``, ``"Gradient"`` or ``"Hessian"`` run over a many-body
expansion, every term computes its own and the expansion sums them, as it does
the energy; the section then carries ``"mbe_level"`` and no kinetic bond order,
which is left per term. :doc:`charges_and_bond_orders` describes how the sum is
taken and what it converges to.

Where the energy goes
---------------------

The tables above say which atoms are bonded and rank the interactions. They do
not say what the molecule's energy is made of, and the two questions have
different answers: the kinetic bond order carries an empirical factor of a tenth
to reach a familiar scale, so it is a gauge rather than an energy.

Four further tables resolve the actual energy. They are opt-in::

    "properties": {
      "bonding_analysis": {"type": "gms_quao", "energy_decomposition": true}
    }

and that is a cost decision rather than a taste one. The two-electron term needs
the dense ``n_ao**4`` integral array, where the bonding tables above need only
one-electron integrals -- at a hundred basis functions that is eight hundred
megabytes for an analysis a deck may not have asked for. Every term in

.. math::

   E = \sum_{pq} \gamma_{pq} T_{pq}
     + \sum_{pqA} \gamma_{pq} V^{A}_{pq}
     + \tfrac{1}{2}\sum_{pqrs} \Gamma_{pqrs} (pq|rs)
     + \sum_{A<B} \frac{Z_A Z_B}{R_{AB}}

has orbitals belonging to particular atoms, so each term belongs either to one
atom or to one pair of atoms. Nothing is modelled and nothing is discarded; the
tables are a regrouping of a sum, and they add back up.

The last of the four is the one to read::

    energy decomposition
       intra-atomic                    mhartree    kcal/mol
      O 1                             -73655.015  -46219.220
      H 2                                 -6.997      -4.391
      H 3                                 -6.997      -4.391

       interatomic                     mhartree    kcal/mol
      O 1      -- H 2              -1186.141    -744.314
      O 1      -- H 3              -1186.141    -744.314
      H 2      -- H 3                 56.511      35.461

            intra-atomic total      -73.669009 hartree
             interatomic total       -2.315771 hartree
                         total      -75.984780 hartree

**These are not bond energies.** ``intra-atomic`` is an atom as it exists in the
molecule -- deformed, and in water's case with the hydrogens stripped to about
0.64 electrons each -- not a free atom. The difference between the two is the
adaptation energy, which is a separate calculation and is not computed here. So
an O--H figure of -744 kcal/mol is the whole interaction between an oxygen and a
hydrogen sitting where they sit, nuclear repulsion included, and not the energy
of breaking the bond.

The signs are worth reading. H--H comes out positive: the two hydrogens carry
like charges and repel, which the bond-order table cannot show because there is
no bond there to rank.

The three tables the total is built from separate the physics. **Kinetic** is
where covalent binding comes from in this analysis -- the interatomic entries are
the interference energy of eq (1) unscaled, so the same quantity the kinetic bond
order is a tenth of. **Nuclear attraction** carries three atomic labels rather
than two, since the nucleus doing the attracting need not sit on either orbital;
an atom's own density in a foreign nuclear field is charged to the pair, not to
the atom. **Two-electron** carries four.

Checking it
~~~~~~~~~~~

Three lines follow the tables::

                          one-electron     -122.949561 hartree
                          two-electron       37.795213 hartree
                     nuclear repulsion        9.169569 hartree
                                 total      -75.984780 hartree
            from the orbitals directly      -75.984780 hartree

The last line is computed from the converged orbitals in the atomic-orbital
basis, with nothing quasi-atomic in it. For a single determinant the two agree
to rounding, and that agreement is the check worth having: every internal
consistency test the decomposition applies to itself would still pass if the
quasi-atomic basis failed to hold the whole density.

When it does not, a further line reports the difference, under ``outside the
quasi-atomic span``. That is the same shortfall the population sum reports for a
correlated density, and it arises for the same reason.


Correlated wave functions
~~~~~~~~~~~~~~~~~~~~~~~~~

The energy tables take an MCSCF wave function as well as a determinant, and
nothing extra is asked for. What changes is one term. A determinant's
two-particle density is fixed by its one-particle one,

.. math::

   \Gamma_{pqrs} = \gamma_{pq}\gamma_{rs} - \tfrac{1}{2}\gamma_{ps}\gamma_{rq}

and correlation is precisely what makes that false. The difference between the
true two-particle density and this expression is the cumulant, it is zero unless
all four of its indices are active, and it is added to the two-electron term.

That locality is what keeps the cost down: the determinant expression is
evaluated over the whole quasi-atomic basis whatever the wave function, and the
correction lives in the active space alone.

Two lines appear that do not for a determinant::

    active orbitals outside the quasi-atomic span   5.67E-02
    ...
       reported by the calculation     -109.090026 hartree
     outside the quasi-atomic span       -0.014857 hartree

The first says the active orbitals are not entirely inside the space the
quasi-atomic orbitals span, and they are not: the valence-virtual orbitals are
chosen to look like free-atom orbitals, while the active orbitals of a converged
MCSCF are chosen to lower an energy. Those are different choices and they do not
give the same space.

The second is what that costs. For N\ :sub:`2` in cc-pVDZ with a CAS(6,6) the
decomposition reaches -109.075169 hartree against a CASSCF that reported
-109.090026, so 14.9 of the 135.9 millihartree of correlation energy are outside
what this analysis can see -- about 89% described. The comparison is against the
energy the calculation reported, since the reference built from the orbitals
assumes a determinant and would be short by the whole correlation energy.



What is classical and what is not
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Each pair interaction is split into the part an electrostatic model could
produce and the part it could not::

    interatomic interactions
       pair                  total     classical  interference
      O 1      -- H 2          -1186.141      -329.244      -856.897
      O 1      -- H 3          -1186.141      -329.244      -856.897
      H 2      -- H 3             56.511        57.617        -1.106
       millihartree

**Classical** is one atom's density sitting in the other's nuclear field, the
repulsion between the two atomic charge clouds, and the repulsion of the two
nuclei. Each is large and they very nearly cancel, because a neutral atom is a
nearly neutral thing to be near.

**Interference** is what is left: density shared between the two atoms, which no
electrostatic model has any account of. The kinetic contribution is entirely
interference by construction -- two orbitals on different atoms is what the word
means.

The claim the papers make is that covalent binding comes from interference
rather than from electrostatics, and water says so plainly. Interference carries
857 of the 1186 millihartree of the O--H interaction. And the H--H pair, where
there is no bond at all, comes out at +57.6 millihartree classical against -1.1
of interference -- two like charges repelling, with essentially nothing shared.
That the analysis finds no interference where chemistry says there is no bond is
worth more than the O--H number, since nothing in the construction was told
where the bonds are.

Energy of formation
~~~~~~~~~~~~~~~~~~~

The intra-atomic terms above are large because they contain most of each atom's
own energy. Subtracting the atom as it would be on its own turns them into
something readable::

    energy of formation
       atom          in molecule      free atom     adaptation
      O 1            -73.655015     -74.780310       1.125295
      H 2             -0.006997      -0.498233       0.491236
      H 3             -0.006997      -0.498233       0.491236

              adaptation total        2.107766 hartree
             interatomic total       -2.315771 hartree
           energy of formation       -0.208004 hartree    -130.525 kcal/mol

**Adaptation is positive and that is the point.** An atom in a molecule is
promoted into the hybridisation the bonding needs, and in a polar bond it is
stripped of charge as well; both cost energy against the free atom. Water's
oxygen pays 1.13 hartree and each hydrogen 0.49. Binding happens because the
interatomic terms are more negative than the adaptation is positive, and the
difference is what the molecule is worth.

Each free atom is solved unrestricted at its Hund's-rule ground state in
**exactly the basis functions it contributes to the molecule**, which is the same
calculation the ``sad`` and ``sac`` guesses need and shares their cache. Because
neither side has seen the other atoms' functions there is no basis-set
superposition error to correct.

**That atom is not always the atom's lowest solution**, and this table's
energy of formation inherits whatever it is off by: it is one SCF from one
starting guess at the multiplicity of the Madelung filling, which is the wrong
spin for chromium (45 millihartree in def2-SVP) and reaches a solution 49 to
84 millihartree too high for iron, cobalt and nickel. Use it for main-group
molecules in a basis larger than minimal. The resolution under
``adaptation_split`` (below) searches for the lowest solution and is the one
to quote for anything with a transition metal.

One caveat for a correlated wave function: the free atoms are still solved at the
unrestricted Hartree--Fock level, so a CASSCF molecule is being measured against
uncorrelated atoms and the formation energy inherits that imbalance. The
molecular correlation is included and the atomic correlation is not.

This table takes an atom from free to in-the-molecule in one step. `Resolving
the energy of formation`_ divides that step in three, and the interatomic
total in four.


The no-sharing wave function
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Opt-in, because it costs a full valence CI on top of the decomposition, which
it implies::

    "properties": {
      "bonding_analysis": {"type": "gms_quao", "no_sharing": true}
    }

This asks what the molecule would be if its atoms shared electrons without ever
lending them. Every determinant in which some atom is not neutral is struck out,
and what remains is renormalised::

    no-sharing analysis
       full valence CAS(8,6) over the quasi-atomic orbitals
       CI solved in the molecular orbital basis and transformed (15 x 15 string rotation)
       CI iterations        11 (11 sigma products)
       neutral determinants 44 of 225, holding    31.52% of the squared norm
                        E(Psi)  -75.011224995270 hartree
                      E(Psi-0)  -73.342868821289 hartree
                  <S^2> of Psi    0.0000
               charge transfer       -1.668356 hartree   -1046.909 kcal/mol

Three things are worth knowing about what this is.

**The wave function is the lowest state of the deck's multiplicity in the full
valence space**: the lowest singlet for a multiplicity of 1, which is what this
section describes (`Open shells and ions`_ has the rest). It need not be the
lowest state of all:
O\ :sub:`2` given as multiplicity 1 has its triplet 31.8 millihartree lower in
the same space (def2-SVP, 1.2075 A), and the tables are of the singlet. States
of another spin are excluded and not looked for, so nothing says whether one
lies below; a line of the report repeats this. ``<S^2> of Psi`` is printed, and
an answer of another spin, or a CI that does not converge, is refused:
the analysis is dropped with a warning and the energy stands. A wave function
taken over from a ``casscf`` or ``casci`` run is that run's own and has to have
the spin too, but it is not solved for again, so whether it is the *lowest*
such state is that run's answer.

The solver starts from several determinants with a part of every other one
mixed in, and follows several roots until they have settled above the lowest.
That is what it takes: started from the determinant of lowest energy alone it
never leaves that determinant's symmetry, and for C\ :sub:`2` it converged on
a triplet 44.7 millihartree above the lowest singlet.

**It is a projection, not a separate optimisation.** A CI solved inside the
neutral space would give a lower energy and a different state; that is a
perfectly good wave function and it is not this one. The surviving amplitudes
here are the parent's, rescaled. E(Psi-0) is therefore an energy of a
constrained *state*, not a variational minimum, and it must come out above
E(Psi) -- which is asserted.

**It needs the quasi-atomic basis.** "How many electrons are on this atom" is a
question only an atomic basis can answer, so the CI has to be *expanded* over
the quasi-atomic orbitals. That is legitimate because a full valence CI is
invariant under rotation of its active orbitals, and the printed E(Psi) is the
check: water in STO-3G gives -75.011224995270 here and -75.011224995270 from an
ordinary ``casci`` deck with ``n_active_electrons: 8`` and
``n_active_orbitals: 6``.


Choosing how the quasi-atomic expansion is obtained
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Needing the expansion in that basis does not mean *solving* in it, and the
difference is most of the cost::

    "properties": {
      "bonding_analysis": {
        "type": "gms_quao",
        "no_sharing": true,
        "no_sharing_ci": "transform"
      }
    }

``transform`` (the default)
    Solve the valence CI in the molecular orbital basis, where the reference
    determinant dominates, and carry the vector into the quasi-atomic basis with
    the orbital transformation. The re-expansion is a pair of matrix products
    over a string-rotation matrix built from minor determinants of that
    transformation.

``resolve``
    Solve a second CI, in the quasi-atomic basis directly. This was the original
    behaviour and is kept because it is an independent route to the same number.

Both find the same state, the lowest of the deck's multiplicity, so the choice
changes how the number is reached and not the number.

Under ``transform``, if the calculation has *already* converged a state of that
multiplicity over this same full valence space -- which a ``casscf`` or ``casci`` deck may
have -- it is transformed and no CI is solved here at all. That is not assumed:
the offered wave function has to have the same inactive, active and electron
counts, and its active orbitals have to span the same space as the valence one,
which is tested by whether ``<active|S|valence>`` comes out orthogonal. When it
does not, the analysis says so with the size of the miss and solves its own::

    the no-sharing analysis cannot take over the converged wave function (its
    active orbitals span a different space from the valence one, by .301253054160),
    so it solves for the lowest singlet of the full valence space and decomposes
    that instead

The magnitude is the diagnosis. A deck naming its own ``n_active_orbitals``
gives something of order 0.1 -- a genuinely different subspace of the same
dimension. Anything of order 1e-6 is the same space reached by a different
route. Close is not the same, and the energy check downstream would reject it,
so it is declined.

When the offered active space *is* the full valence shell -- right dimension,
right electron count, right inactive count -- the analysis goes further and uses
those orbitals **as** the valence space, rather than deriving one of its own.
That is not an optimisation, it is the definition. The valence-virtual
construction is the recipe for a wave function that does not span the valence
shell; the paper introduces it as the route by which "good approximations to the
QUAOs can even be obtained from a wave function ... e.g., from a Hartree--Fock
wave function", recovering the missing part by projecting the atomic minimal
basis onto the virtual orbitals. A full-valence MCSCF has no missing part, and
re-deriving one would produce a different subspace of the same dimension --
necessarily, because orbital optimisation moves the active space against the
inactive and virtual ones, and those are precisely the rotations a CASSCF exists
to perform. The analysis would then decompose a wave function the calculation
never computed. GAMESS branches the same way, in ``VVOS`` (``vvos.src``; West, Schmidt, Gordon
and Ruedenberg, J. Chem. Phys. 139, 234107 (2013)).

The visible effect is that ``E(Psi)`` becomes the energy the calculation
reported, to every figure, instead of sitting some millihartree away from it.

When the active space is *not* the valence shell, the analysis says so and
carries on with its own::

    the no-sharing analysis cannot take over the converged wave function (it has
    4 active orbitals in 3 inactive, against 6 in 1), so it solves for the lowest
    singlet of the full valence space and decomposes that instead
    decomposing E =   -76.027496661520 rather than the calculation's   -76.037524986844

GAMESS refuses outright at that point. It can, because
its analysis reads the wave function from the run; this one builds its own, so
the result is still meaningful and the caller is told rather than stopped.


Occupation-restricted wave functions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An ORMAS wave function is inherited too, on fixed orbitals (``casci``) or
optimised ones (``casscf``). By default the localization is free, and the wave
function needs one extra step::

    restricted wave function written out over the complete space (93 of 225
    determinants carried amplitude)

A restricted space is **not closed under rotation of its active orbitals**:
mixing two active orbitals stops being redundant the moment the space is
incomplete. So rotating such a wave function into the quasi-atomic basis puts
amplitude on determinants the restriction excluded, and there is nowhere in the
restricted space to put them. The complete space is where the answer lives, and
the coefficients are written out over it first. Nothing is approximated -- the
same state, in a basis large enough to hold it -- and the invariance check
confirms it: ``E(Psi)`` comes back at the value the restricted CI converged to.

This is the opposite trade from the reference implementation, and the choice is
worth stating. GAMESS constrains the localization to be block-diagonal over the
ORMAS subspaces (``LOCAL_PPASVD`` builds it that way; ``LOCAL_BLOCK_ORMAS``
asserts it), which keeps the wave function an ORMAS wave function at the cost of
the orbitals: atomic character is then maximised only over rotations *within*
each subspace, and a maximum over a subset of the rotations cannot exceed the
maximum over all of them. Here the orbitals are localized freely and it is the
*labelling* that is given up -- the state, its energy and ``Psi-0`` are exact.
Since the quasi-atomic orbitals are what the analysis is about, and the
restriction is a device for making the solve affordable, that is the way round
this code chooses.

The cost is real and bounded. The restriction buys a cheap solve and the
expansion spends the complete space to store the result: for ethane, 16,500
determinants converged against 11,778,624 stored, which is ninety-four megabytes
and the right trade. Past roughly 2.7e8 determinants the expansion is refused
rather than attempted.

For a wave function too large for that, the localization can be constrained
instead::

    "properties": {
      "bonding_analysis": {
        "type": "gms_quao",
        "no_sharing": true,
        "restrict_localization": true
      }
    }

No orbital then moves between two subspaces, the rotation to the quasi-atomic
orbitals keeps every occupation class, and the whole analysis -- the rotated
vector, the neutral projection, ``<S^2>`` and both sets of density matrices --
stays on the restricted space's own determinants::

    restricted wave function kept in its own space of 853776 determinants

Nothing is allocated at the size of the complete space. A deck that needs the
complete space where it does not fit, because ``restrict_localization`` is off,
is refused before the SCF; where the wave function turns out not to be usable
only once it exists, the analysis is refused and the energy stands.

**Off by default, and the default is a measurement rather than a preference.**
Constraining the rotations means atomic character is maximised only over
rotations *within* each subspace, and a maximum over a subset of the rotations
cannot exceed the maximum over all of them. The same water ORMAS wave function,
analysed both ways -- identical ``E(Psi)``, since it is the same state:

.. list-table::
   :header-rows: 1
   :widths: 40 25 35

   * - Localization
     - Atomic character
     - Norm kept by ``Psi-0``
   * - Unconstrained, wave function expanded
     - 0.856
     - 20.11%
   * - Constrained to the subspaces
     - 0.730
     - 0.15%

The constraint costs 0.13 of atomic character and takes the no-sharing wave
function from a fifth of the norm to essentially none of it. (The second row is
from before such a partition was refused; see below.) That is the
expected direction and a larger magnitude than one might guess, and it is why
this is not the default: the quasi-atomic orbitals are what the analysis is
*about*, while the occupation restriction is a device for making the solve
affordable. Spending the former to keep the latter is the wrong way round unless
the expansion genuinely will not fit.

One more thing can go wrong, and it says something about the method rather than
the implementation. Quasi-atomic orbitals are atomic; occupation-restricted
subspaces are usually grouped by orbital energy. The two need not be compatible,
and then a strong atom takes the orbitals the others need. Four outcomes are
told apart:

- **An atom gets no orbital at all.** GAMESS stops there (``ISVMOR HAS VALUES
  LESS THAN 1``, offering a manual override). Here the localization falls back
  to unconstrained and the wave function is expanded instead, with a warning
  saying so, wherever the complete space is small enough to hold.
- **An atom gets orbitals and cannot be neutral in them.** The run is refused
  before the CI, naming the atom. Water cut into occupied and virtual orbitals
  gives oxygen four closed shells and the hydrogens an empty orbital each. The
  0.3% of the norm the windows let back was once resolved, into an orbital
  modification of 4707 millihartree where the same vector localized freely
  gives 316.
- **Every atom can be neutral, in orbitals that are less atomic.** The table is
  printed. Where the confinement costs more than 0.05 of the mean atomic
  character, a warning gives both characters and each atom's valence electrons
  in either set: N\ :sub:`2` with its two lowest orbitals apart keeps 43% of the
  norm and the right charges, and in 6-31G reads a Coulombic interaction of
  -3280 millihartree, against -369 with its two lone pairs apart instead.
- **An atom's orbitals are not the ones it claims.** The overlap of its
  quasi-atomic orbitals with its own claims on the whole valence space falls
  under 0.5 in some direction, and the resolution of the energy of formation is
  refused, the bond orders not. Boron fluoride (0.46), carbon monoxide (0.37)
  and nitrogen (0.32) in STO-3G with one hole and optimised orbitals are. Localized
  freely all three have a table, at 0.88 to 0.92.

The norm ``Psi-0`` keeps does not decide the second, because it falls with every
atom the molecule has: 2% is right for ethane, and 0.04% is wrong for sodium
hydroxide. The question asked is one atom's: how often independent electrons
with this density leave it neutral, in the confined orbitals against freely
localized ones. An ionic atom is seldom neutral in either and passes. One tenth
is the line. Over 73 molecule and basis pairs cut into lone pairs and the rest,
the 57 partitions that leave every atom a bond gave 0.41 or more (boron
trifluoride the lowest, water and tetrafluoroethylene above 0.93) and the 16
that do not gave 0.017 or less. It is judged on the reference determinant before
the CI and on the converged density after it.

A partition for the constrained analysis therefore has to be made of whole
atomic orbitals. The one-centre lone pairs against everything else is such a
partition, and ``keywords.mcscf.ormas`` makes it from the molecule::

    "mcscf": {
      "full_valence": true,
      "ormas": {"lone_pair_holes": 0}
    }

The occupied valence orbitals are localized (Foster--Boys), and those with nine
tenths of themselves on the quasi-atomic orbitals of one atom are the lone
pairs. In water, fluoromethane and tetrafluoroethylene the gap is wide: 0.97 or
more for every lone pair, and 0.70 or less for every bond, C--F and O--H
included. **More polar bonds fill it.** In 6-31G near equilibrium B--F is 0.91,
Al--F 0.92, Be--F 0.98 and Na--O 0.99, all counted as lone pairs. Every
localized orbital is printed with its share and what it was taken for, and a
share within 0.05 of the line is warned about.

Counting a polar bond as a lone pair can leave an atom nothing to bond with, and
the run is then refused before the CI, as above: BeHF, MgHF, AlH\ :sub:`2`\ F,
NaOH and LiOH are. The deck can count the lone pairs instead, one number per
atom in the order of the geometry::

    "ormas": {"lone_pair_holes": 0, "lone_pairs": [0, 1, 0]}

Each atom's localized orbitals of largest share are then its lone pairs,
whatever the shares are. That line is for linear BeHF, atoms in the order Be, F,
H, whose fluorine localizes into one lone pair behind it and three equivalent
bent bonds toward beryllium. ``Psi-0`` keeps 2.8% of the norm there and in the
complete space alike, which is what so ionic a molecule has. A count the
molecule cannot meet is refused, and so is one that divides orbitals equivalent
by symmetry, as two or three would here.

**Hold the partition fixed along a scan.** A line drawn through a continuous
quantity makes the energy discontinuous where it is crossed. In BH\ :sub:`2`\ F
the share of one of the B--F bonds goes from 0.892 to 0.908 as the bond stretches from
1.30 to 1.32 Angstrom; two lone pairs become three, the energy jumps from
-125.3260 to -125.3167 hartree and rows of the table move by hundreds of
millihartree. With ``"lone_pairs": [0, 2, 0, 0]`` it is one curve. Compare
molecules, too, only with partitions that mean the same thing in each.

The localization is followed to a point where its gradient vanishes and no
rotation raises the functional; one that does not get there is an error. It is a
maximum, and not known to be the highest where there are several.

The lone pairs may lose at most ``lone_pair_holes``
electrons between them; the bonds and every valence-virtual orbital are the
other subspace, correlated completely. An atom then finds its lone pairs in the
first subspace and all its hybrids in the second, and the constraint costs
little. Water in 6-31G on Hartree--Fock orbitals keeps 25.6% of the norm in
``Psi-0`` with the two lone pairs closed, against 25.9% for the same wave
function localized freely.

.. list-table:: Water, 6-31G on Hartree--Fock orbitals, millihartree
   :header-rows: 1
   :widths: 32 17 17 17 17

   * - Row
     - No hole
     - One hole
     - Two holes
     - Complete space
   * - Configurational promotion
     - 298.9
     - 282.7
     - 277.0
     - 344.9
   * - Orbital modification
     - 315.5
     - 315.9
     - 316.1
     - 315.2
   * - Antisymmetry exclusion
     - 712.8
     - 716.0
     - 716.8
     - 736.3
   * - Coulombic interaction
     - 11.0
     - 10.6
     - 10.2
     - -1.3
   * - Sharing, intra-atomic + Coulombic
     - 24.5
     - 33.5
     - 36.6
     - 48.5
   * - Interference
     - -1609.2
     - -1606.5
     - -1607.0
     - -1693.8
   * - Energy of formation
     - -246.5
     - -247.9
     - -250.3
     - -250.3

The holes change little and the confinement of the orbitals changes more: at
two holes the energy is the complete space's to a microhartree and the rows are
still up to 87 millihartree away, because the quasi-atomic orbitals are not
the same ones. **Compare tables made with the same partition.**

**A wave function can have its lone pairs in more than one place.** In a
diatomic molecule with a single bond and one hole allowed, the holes are a pair,
a symmetric matrix ``M`` over the valence orbitals, and lone pairs ``l`` hold it
with one hole at most where ``l.M l' = 0`` for all of them. That is met by a
closed curve of partitions near equilibrium and by two separate ones when the
bond is stretched, all for one wave function and one energy, and an orbital
optimisation stops anywhere on them. The density, the kinetic energy and the
freely localized table are then the same from run to run, and the confined one is
not: wherever the optimisation of F\ :sub:`2` in 6-31G stops, with its core held,
its two atoms can have 8.96 and 9.04 electrons.

The analysis writes both curves down from ``M``, looks all the way round each,
and uses **the partition whose confined quasi-atomic orbitals are the most
atomic**, since atomic character is what quasi-atomic orbitals maximise in the
first place. The log says which of two rules gave the table::

    lone pairs                  the wave function lies in several partitions; one that holds the free orbitals is used
    lone pairs                  the wave function lies in several partitions; the most atomic is used

- *A partition holds the freely localized orbitals*, as in HF and HCl. No
  partition is more atomic, the quasi-atomic orbitals are the free ones, and the
  table is that of the free localization, every row of it. Two partitions do
  this, which call different orbitals of the halogen its bond; the one with the
  fuller lone pairs decides what the orbital tables name, and no energy.
- *None does*, as in F\ :sub:`2`, Cl\ :sub:`2` and ClF. The most atomic is used, of
  two that are level the one with the fuller lone pairs, and its table differs
  from the free one as that of any confined analysis does.

.. list-table:: One hole, 6-31G, optimised orbitals, core held, millihartree
   :header-rows: 1
   :widths: 40 20 20 20

   * - Row
     - HF, confined and free
     - F\ :sub:`2`, confined
     - F\ :sub:`2`, free
   * - Configurational promotion
     - 206.2
     - 19.9
     - 36.5
   * - Orbital modification
     - 478.4
     - 134.2
     - 132.8
   * - Antisymmetry exclusion
     - 661.6
     - 261.7
     - 386.0
   * - Coulombic interaction
     - -363.2
     - -104.7
     - -181.8
   * - Sharing, intra-atomic + Coulombic
     - -4.2
     - 168.1
     - 198.9
   * - Interference
     - -1129.1
     - -485.2
     - -578.3

What else can leave the partition open:

- *The restriction took nothing from the wave function.* The windows exclude no
  determinant, as with two holes in HF or F\ :sub:`2`, or symmetry keeps the state
  out of the ones they do, as in triplet O\ :sub:`2` in STO-3G at 1.208 Angstrom
  with one hole allowed in one orbital. The state is one of the complete space,
  there is nothing to confine to, and the localization is free. The second is
  asked by one product with the complete Hamiltonian, which may put at most 2e-4
  hartree outside the subspaces: half converged orbitals leave up to 6e-5, and
  the least a restriction that does take something has shown is 8e-4. In 6-31G
  the same O\ :sub:`2` has 4e-3 outside, and is refused as the next kind is. Above
  20 million determinants in the complete space the question is not asked, and
  the log says so.
- *A symmetric wave function in a partition that leans to one side.* It has the
  mirror image too. Where that gives the atoms other electrons the analysis is
  refused by name.
- *A subspace that does not divide among equivalent atoms*, such as three lone
  pairs for the two atoms of O\ :sub:`2`, or the bond orbitals at one minimum of
  CF\ :sub:`2` in STO-3G with two holes. Two claims on the last orbital are equal,
  and rounding gave it to one atom: 7.54 and 8.46 electrons in O\ :sub:`2`.
  Refused by name.
- *Any other free rotation* between subspaces is refused as well.

The ways out are to localize freely (``restrict_localization: false``) or to
close the lone pairs (``lone_pair_holes: 0``). Of isolated partitions the ones
looked for are the images of the one given under sign changes of the natural
orbitals, which covers reflections and an inversion. A rotation that mixes
degenerate orbitals, as about a threefold axis, is not tried.

The rows follow the orbitals the optimisation left. Near equilibrium they do so
to 1e-4 millihartree at the default ``orbital_convergence`` of 1e-8. **As a single
bond is stretched there is a length where the second curve appears**, and the
fourth eigenvalue of ``M`` passes through zero there. Orbital modification does not
notice; the exclusion, Coulombic and interference rows do. In STO-3G, over five
starts of the optimisation, a row spreads by

.. list-table::
   :header-rows: 1
   :widths: 40 30 30

   * - Largest spread of a row, millihartree
     - Cl\ :sub:`2`
     - F\ :sub:`2`
   * - Equilibrium
     - 9e-5 (1.99 Angstrom)
     - 5e-5 (1.41)
   * - Approaching that length
     - 0.03 to 0.10 (3.40 to 3.47)
     - 0.03 (2.45)
   * - At it
     - 0.14 (3.475)
     - 0.37 (2.455)
   * - Beyond it
     - 0.007 (3.50)
     - 0.01 (2.49)

and the exclusion falls from 33.0 to 25.1 millihartree between 3.475 and 3.480
Angstrom in Cl\ :sub:`2`, from 28.7 to 19.8 between 2.45 and 2.46 in F\ :sub:`2`. The
log warns where the eigenvalue is between 1e-10 and 5e-4, which is where a
row spreads by 0.01 millihartree or more. At a convergence of 1e-10 the spread is
5e-4 to 8e-4 short of that length and still 0.14 at 2.455 Angstrom in F\ :sub:`2`.
With `Lone pairs held to their atoms`_ there is no warning, for there is no second
curve to be near: the confined orbitals are the free ones, and what the rows
depend on is the convergence itself. F\ :sub:`2` in 6-31G with one hole has them
within 0.012 millihartree at every ``orbital_convergence`` from 1e-5 to 1e-8,
between 1.41 and 2.50 Angstrom, though the eigenvalue is in that range.

**A bond scan can also jump because the wave function does.** Past those lengths the
orbital optimisation has more than one state to end in, by its starting
orbitals. F\ :sub:`2` in STO-3G at 2.60 Angstrom ends at -195.973357 hartree or
1.5e-4 above it, Cl\ :sub:`2` at 3.65 1.6e-4 apart and ClF at 2.60 1.5e-4, and
each state has rows of its own. Compare the energies along a scan first.

**In a larger molecule the partition is the energy's choice and not the atoms'.**
None of the polyatomic molecules tried has a free rotation, so the table repeats.
But tilting the lone pairs into the bonds lowers the energy, by 2 to 6
millihartree against the partition made of atomic orbitals in water,
H\ :sub:`2`\ O\ :sub:`2`, N\ :sub:`2`\ H\ :sub:`2` and CF\ :sub:`2` with one or two holes, and
the optimisation takes it whatever becomes of the atoms. Water with one hole ends
with its two hydrogens at 0.619 and 0.660 electrons, where the free localization
of the same wave function has them equal to 4e-5.

The tilt does not show in every row. Orbital modification comes close to its free
value, since the molecule-adapted orbitals are claimed of the whole valence space
whatever the partition; **antisymmetry exclusion and the Coulombic interaction
take the tilt up, and neither is comparable from one partition to another**:

.. list-table:: STO-3G, optimised orbitals, core held, confined and free, millihartree
   :header-rows: 1
   :widths: 31 23 23 23

   * - Molecule
     - Orbital modification
     - Antisymmetry exclusion
     - Coulombic interaction
   * - H\ :sub:`2`\ O\ :sub:`2`, no hole
     - 373 and 363
     - 1494 and 1228
     - -575 and -127
   * - H\ :sub:`2`\ O\ :sub:`2`, one hole
     - 376 and 364
     - 2183 and 1230
     - -1242 and -129
   * - CF\ :sub:`2`, no hole
     - 461 and 418
     - 1976 and 1306
     - -1386 and -339
   * - CF\ :sub:`2`, two holes
     - 534 and 425
     - 7241 and 1308
     - -6814 and -349

Such a table says as much about the partition as about the molecule. **Where the
partition is spanned by quasi-atomic orbitals the confined table is the free one
to the last row**, which was checked on those molecules and on F\ :sub:`2`, HF and
HCl, and which `Lone pairs held to their atoms`_ makes it. Compare the two characters
printed, and the equivalent atoms.

.. _Lone pairs held to their atoms:

**Lone pairs held to their atoms** are the way out where the free localization
does not fit::

    "mcscf": {
      "full_valence": true,
      "freeze_core": true,
      "ormas": {"lone_pair_holes": 1, "lone_pair_partition": "atomic"}
    }

The paper asks two things of a wave function shorter than the full valence
one: that "all orbitals of the full orbital valence space must occur" in it, and
that its "formal configurational structure ... must be invariant under the
transformation that generates the quasi-atomic orbitals"; and it wants the
subspaces "based on approximate QUAO first order density assessments" (*J. Am.
Chem. Soc.* **147**, 42262 (2025)). Lone pairs chosen by the
energy fail the second. With ``"atomic"`` each subspace is spanned by
quasi-atomic orbitals, those of the converged valence space, and an atom's lone
pairs are the fullest natural orbitals of its own density block. The confined
localization then finds the freely localized orbitals: in eleven small molecules,
four of them in two basis sets, ``Psi-0`` and all seven rows agree to 1e-6
millihartree in energy, kinetic and potential part, and equivalent atoms to 1e-7
electrons. With such a partition ``restrict_localization`` changes what the
analysis costs and not what it says. N\ :sub:`2`, CO and BF in STO-3G with one hole,
whose confined tables are refused for the lone pairs of the energy, have one here;
their wave functions lie 6.5, 12 and 25 millihartree above the energy's.

.. list-table:: Interference row, one hole (CF\ :sub:`2`: two), core held, millihartree
   :header-rows: 1
   :widths: 28 18 18 18 18

   * -
     - Energy above ``"energy"``
     - ``"energy"``, confined
     - ``"energy"``, free
     - ``"atomic"``, either
   * - H\ :sub:`2`\ O, 6-31G
     - 2.0
     - -1893
     - -2172
     - -2182
   * - NH\ :sub:`3`, 6-31G
     - 0.8
     - -2982
     - -3044
     - -3049
   * - HF, 6-31G
     - 1.8
     - -1129
     - -1129
     - -1136
   * - F\ :sub:`2`, 6-31G
     - 5.0
     - -485
     - -578
     - -579
   * - H\ :sub:`2`\ CO, 6-31G
     - 5.5
     - -3616
     - -3901
     - -3931
   * - H\ :sub:`2`\ O\ :sub:`2`, STO-3G
     - 6.2
     - -2199
     - -2598
     - -2599
   * - N\ :sub:`2`\ H\ :sub:`2`, STO-3G
     - 3.7
     - -3313
     - -3455
     - -3452
   * - HCN, STO-3G
     - 3.7
     - -2541
     - -3407
     - -3403
   * - CO\ :sub:`2`, STO-3G
     - 4.4
     - -3891
     - -4396
     - -4394
   * - CF\ :sub:`2`, STO-3G
     - 2.6
     - -2698
     - -2591
     - -2592
   * - CF\ :sub:`2`, 6-31G
     - 11.5
     - -2186
     - -2931
     - -2928

**What it costs has to be looked at in every molecule.** With one hole it has been
0.8 millihartree (NH\ :sub:`3`) and 25 (BF): most molecules of the table are under
6, and CH\ :sub:`2` in 6-31G is at 10, ozone in STO-3G at 11, CO at 12 and
CF\ :sub:`2` at 20. **It depends on the holes there are for the lone pairs.** A lone
pair gives to a neighbour by leaning towards it or by an excitation, and only the
second is left. One hole is one lone pair's at a time. CF\ :sub:`2` in STO-3G, six
lone pairs on its fluorines and the carbon's left with the bonds, is 73.7
millihartree above the energy's choice with no hole, 20.4 with one, 2.6 with
two and 0.2 with three, and in 6-31G 11.5 with two; H\ :sub:`2`\ O\ :sub:`2` 18.2, 6.2 and 0.1 with none, one
and two. C\ :sub:`2`\ F\ :sub:`4` in STO-3G has twelve lone
pairs for one hole, and is 93 millihartree above: too much for its table to be
taken for the molecule's. With no hole the run warns. Look at the energy with another
hole, or with ``"energy"``, before reading a table as the molecule's.

**It is not variational in what it holds.** The energy still has a slope along
every rotation of a lone pair into a bonding orbital, so the virial theorem does
not hold even in the limit of the basis, and kinetic and potential energy move by
more than their sum: 9 and 11 millihartree in water where the energy of formation
moves by 2, 29 and 24 in formaldehyde for 6. The lone-pair hybrids themselves are
chosen by the density and not by the energy, since the energy does not choose
well: with it the two oxygens of H\ :sub:`2`\ O\ :sub:`2` hold 8.223 and 8.230
electrons, water's hydrogens differ by 0.001, and different starts end on
different minima. The freely localized orbital modification of HF moves by 64
millihartree between the two rules, so it depends on this choice, which is
stated here for that reason.

**Nor is it the minimum of another energy, and the rows know.** The orbitals are
stationary for hybrids carried along rigidly as the valence space rotates, and
the hybrids are natural orbitals where it ends. That they are carried is a choice.
Made the natural orbitals of every valence space on the way, they give another
energy to minimise, whose slope at the point reported here is 1 to 3
millihartree per radian and whose minimum is close by in energy and not in the rows:

.. list-table:: From hybrids carried to hybrids that follow, 6-31G, one hole, millihartree
   :header-rows: 1
   :widths: 28 24 24 24

   * -
     - Energy
     - Largest change of a row
     - Largest in its kinetic part
   * - NH\ :sub:`3`
     - -0.0004
     - 1.3 (orbital modification)
     - 3.0
   * - H\ :sub:`2`\ O
     - -0.0018
     - 2.5 (exclusion)
     - 6.7
   * - HF
     - -0.0056
     - 6.7 (exclusion)
     - 15.6

So the rows of these tables mean something to a few millihartree and not beyond,
however many digits repeat; that is also the reason to compare only tables made
by the same rule. :doc:`input_files` has the exact conditions.

**A stretched single bond is where this can fail.** The rule has places it leads
away from: in F\ :sub:`2` from about 1.9 Angstrom, one with the bonding orbital of
one fluorine a pi orbital, 2 to 25 millihartree too high, with 8.997 and 9.003
electrons on the two atoms and its own exclusion and interference. Everything is
stationary there and the curvature is positive. The hybrids are therefore turned a little
before the run is called converged, and have to come back (the log says "lone
pairs turned a little"). F\ :sub:`2` in 6-31G converges on the lower state at all
the lengths tried from 1.3 to 2.6 Angstrom, in up to 93 macro-iterations; at 2.8 it
does not in 100 and is refused, as it is in STO-3G. From 2.6 on two states are all but
degenerate and the bonding orbitals tilt off the axis.

**Tetrafluoroethylene** is what this is for: 36 valence electrons in 24
orbitals, 18,116,083,216 determinants. With the twelve fluorine lone pairs
closed and the six bonds correlated completely it is 853,776. Planar, C=C 1.31,
C--F 1.32 Angstrom, F--C--F 113 degrees:

.. list-table:: C\ :sub:`2`\ F\ :sub:`4`, no lone-pair hole, millihartree
   :header-rows: 1
   :widths: 34 22 22 22

   * - Row
     - STO-3G, HF orbitals
     - 6-31G, HF orbitals
     - 6-31G, optimised
   * - Configurational promotion
     - 1131.4
     - 1127.7
     - 567.6
   * - Orbital modification
     - 1432.6
     - 1847.8
     - 3043.7
   * - Antisymmetry exclusion
     - 4601.2
     - 4530.4
     - 4161.5
   * - Coulombic interaction
     - -2653.6
     - -2826.7
     - -3337.0
   * - Sharing, intra-atomic + Coulombic
     - 1029.1
     - 675.6
     - 321.2
   * - Interference
     - -6239.2
     - -5946.9
     - -5391.3
   * - Energy of formation
     - -698.5
     - -592.2
     - -634.2

Each fluorine has its four quasi-atomic orbitals, three lone pairs and one
hybrid toward carbon, and each carbon has four; equivalent atoms agree. The two
columns on Hartree--Fock orbitals are checked row by row against the PySCF
reference script, within 1e-6 hartree. The third is this program's alone, and
an orbital optimisation can have more than one minimum. One hole is 18,417,168
determinants and past what the solver does in a sitting: its intermediate runs
over 1.7e8.

Over a complete space there is one more choice, ``no_sharing_ci``: whether the
vector is carried into the quasi-atomic orbitals (``"transform"``) or solved for
again in them (``"resolve"``). Beside ``keywords.mcscf.ormas`` the second is
refused before the SCF, with ``restrict_localization`` or without it: the solve
is over the complete space, and finds another wave function than the restricted
one.

The two describe the same wave function, so this chooses how a number is
computed and not which number it is. Del Angel Cruz, Gordon and Ruedenberg say
which to prefer (*J. Am. Chem. Soc.* **147**, 42262 (2025), Section 3.3): the
re-solve "is laborious in the QUAO basis because of the lack of a small dominant
configurational part."

That is a statement about the Davidson rather than about the Hamiltonian. The
orbital transformation is orthogonal, so the CI matrix in the two bases is the
same matrix up to a similarity and has the same spectrum and the same gap. What
degrades is the starting space -- the solver begins from the determinants of
lowest energy, which carry nearly the whole wave function in the molecular
orbital basis and a fraction of it in the quasi-atomic one -- and the diagonal
preconditioner, which assumes a diagonal dominance the quasi-atomic basis does
not have.

The ``CI iterations`` line reports the difference. A water dimer in 6-31G,
CAS(16,12) and 245,025 determinants:

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 40

   * - Route
     - Sigma products
     - Wall clock
     - E(Psi-0)
   * - ``transform``
     - 24
     - 26.9 s
     - -148.748256988193
   * - ``resolve``
     - 71
     - 88.8 s
     - -148.748256988193

Those counts are from before the solver followed several roots, and compare the
two routes with each other; both take several times as many products now.
Ethane's 11,778,624 determinants take 95 where one root takes 26, and the
deck in the paper's basis five and a half minutes on four cores.

The transform route asserts at runtime that the vector it produced has the
energy it was solved at, and refuses otherwise. A complete active space is
invariant under rotation of its active orbitals, so any disagreement there is a
defect in the transformation rather than a tolerance to widen.

The percentage is a squared norm and not an overlap. A polar molecule keeps
little of itself in the neutral space -- water's oxygen genuinely carries about
6.7 valence electrons rather than 6 -- so 31% is a statement about water and not
a defect.

**The cost is factorial in the valence shell** and is the reason this is off by
default. Water is 225 determinants and ethane is 11,778,624; benzene, at
2.4 x 10^16, is out of reach by any engineering.

Resolving the energy of formation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The no-sharing wave function divides the energy of formation in two: what it
costs to turn free atoms into quasi-atoms that share nothing, and what sharing
then returns. Del Angel Cruz, Gordon and Ruedenberg (*J. Am. Chem. Soc.*
**147**, 42262 (2025), Section 5) resolve each half further, into seven
contributions with a kinetic and a potential part each. This asks for that
table::

    "properties": {
      "bonding_analysis": {"type": "gms_quao", "adaptation_split": true}
    }

It runs the no-sharing analysis, whose density matrices it is built from, so
the cost is that analysis's: a full valence CI. It does **not** switch on the
atom and atom-pair tables above, which go through the dense ``n_ao**4``
integral array; the resolution needs only the packed integrals, a quarter of
the size. Ask for ``energy_decomposition`` as well if both are wanted.

Water in 6-31G::

    resolution of the energy of formation
         interaction                                      E            T            V
       quasi-atom adaptations, no sharing
         configurational promotion                   344.869     -262.934      607.802
         orbital modification                        315.175     -424.776      739.951
       quasi-atoms in the molecule, no sharing
         antisymmetry exclusion                      736.264     2347.672    -1611.408
         Coulombic interaction                        -1.278                    -1.278
       electron sharing between quasi-atoms
         intra-atomic energy change                  544.727     1649.494    -1104.767
         Coulombic interaction change               -496.233                  -496.233
            the two together                          48.494     1649.494    -1601.000
         interference                              -1693.783    -3049.024     1355.242

         no sharing, Psi0 less the free atoms       1395.030     1659.963     -264.932
         sharing, Psi less Psi0                    -1645.289    -1399.530     -245.759
         energy of formation                        -250.258      260.433     -510.691
       millihartree

The rows are the paper's Table 1, and they sum to the energy of formation.

**Configurational promotion** (eq 5.20) is the free atom's own orbitals
carrying the density matrices the atom has in the no-sharing wave function,
against the free atom: the cost of going from a ground-state configuration to
the hybridised valence state, with no orbital changed.

**Orbital modification** (eq 5.21) holds those density matrices and deforms
the orbitals, from the free atom's to the *molecule-adapted atomic orbitals*.

**Antisymmetry exclusion** (eq 5.17) holds them again and replaces the
molecule-adapted orbitals by the quasi-atomic ones. The only difference
between the two sets is that the quasi-atomic orbitals are orthogonal between
atoms, so this is what orthogonality to the neighbours costs. It is the
largest of the three, and nearly all kinetic.

**Coulombic interaction** is everything between the quasi-atoms that share
nothing: each atom's density in the others' nuclear fields, the repulsion of
the atomic charge clouds with the exchange antisymmetry adds to it, and the
nuclear repulsion. Large terms that nearly cancel.

The two **changes** are what sharing does to the first two kinds of term, and
**interference** is what exists only because density is shared between
orbitals on different atoms. The claim the paper makes is in the last row and
its T column: bonding is the kinetic interference.

Open shells and ions
^^^^^^^^^^^^^^^^^^^^

Radicals, triplets and one-electron bonds are resolved on two kinds of deck::

    "model": {"method": "hf", "basis": "cc-pvtz", "restricted_open": true}

or a ``casscf`` with ``mcscf.full_valence``, whose reference is then restricted
open-shell Hartree--Fock. The papers work on ethane and state the method for a
wave function "of a given spin symmetry" and a neutral molecule. What follows is
how it is applied here, and which parts of it are choices.

**The orbitals** come from one set, never two. The occupied space of a
restricted open-shell reference is its doubly *and* singly occupied orbitals;
the valence-virtual ones complete it to the minimal basis, as for a closed
shell. An unrestricted reference has no such space and is refused. *Choice:*
the energy of a restricted open shell does not fix a rotation among its doubly
occupied orbitals, and that rotation decides what is core. They are taken to
diagonalise the average of the two spins' Fock matrices, Roothaan's choice and
PySCF's. On a full valence CASSCF the core is optimised and nothing is chosen.

**The state** is the lowest with the spin the multiplicity names,
``S = (multiplicity - 1)/2``, in the component ``M_S = S``. The component does
not matter: every density matrix here is summed over spin, and O\ :sub:`2` and
NH give the same seven rows from ``M_S = 0`` and ``M_S = 1`` to 1e-12 hartree.

**No sharing** still means that each atom holds as many electrons as its nucleus
has charge, an odd number on some atoms included, with nothing said about their
spins. Counting electrons on atoms commutes with total spin, so the projection
has the spin of the wave function. The atoms' own spins stay coupled to the
molecule's: the quasi-atoms of a stretched triplet O\ :sub:`2` are two 3P atoms
coupled to a triplet.

**The free atoms** are the ones a closed shell is measured against, each at the
multiplicity of its own ground term. All seven rows are defined.

**An ion needs the deck to say where the charge is.** No determinant of
H\ :sub:`2`\ :sup:`+` has both atoms neutral, and the papers do not say what
replaces it. *Choice:* the deck does::

    "bonding_analysis": {"type": "gms_quao", "adaptation_split": true,
                         "atom_charges": [0, 1]}

measures H\ :sub:`2`\ :sup:`+` against a hydrogen atom and a proton, and its
no-sharing wave function has the electron on the first atom. ``[1, 0]`` gives
the same table, by symmetry, and so does the average of the two, which is the
quasi-classical state of one-electron bonding with half an electron on each
atom. Where the atoms are not equivalent the choice changes the rows, and a
charged molecule without ``atom_charges`` is refused. The charges have to add
up to the molecule's. The only charged atom is a hydrogen with 1: a bare
nucleus has no energy to compute, and no other free ion is implemented.

``energy_decomposition`` by itself is not refused, since the atom and atom-pair
energies do not depend on where the charge is. Only the free atoms do: a
charged molecule without ``atom_charges`` gets the tables and a warning in place
of the energy of formation, and its output has no ``energy_of_formation``,
``free_atom`` or ``adaptation``. Measured from neutral atoms the number would
carry an ionisation energy: H\ :sub:`2`\ :sup:`+` in 6-31G at 2 bohr, bound by
0.0858 hartree against H and H\ :sup:`+`, came out unbound by 0.4124.

With one electron the table can be written down. Promotion is zero, and so are
both changes on sharing: ``Psi`` has half an electron on each atom and ``Psi0``
one on one of them, which is the same energy twice over. All of electron sharing
is interference. In 6-31G at 2 bohr::

         configurational promotion                     0.000        0.000        0.000
         orbital modification                         25.947      164.827     -138.880
         antisymmetry exclusion                       45.177      106.898      -61.721
         Coulombic interaction                        57.971                    57.971
         intra-atomic energy change                    0.000        0.000        0.000
         Coulombic interaction change                  0.000                     0.000
         interference                               -214.899     -185.222      -29.677
         energy of formation                         -85.803       86.503     -172.306

``ieda_formation_reference.py --check-h2-cation`` holds the general code to the
closed one-electron expressions to 1e-12 hartree. Two things to know:

- *the odd orbital is not determined by the energy.* The one electron is in the
  even one, so a CASSCF of it is its Hartree--Fock and leaves the other where it
  started: the free atoms' accurate 1s, made orthogonal. At long range that
  leaves the difference between this 1s and the basis set's in the kinetic
  parts of orbital modification and interference, with opposite signs: 0.50
  millihartree in 6-31G, 0.14 in cc-pVTZ and 0.03 in cc-pVQZ. The sums go to
  zero.
- *past about 8 Angstrom the even and odd states are degenerate to 1e-6 hartree*,
  and an SCF may stop with the electron on one atom.

``tools/bond_scan/examples/h2_cation_hf`` has the table from 0.5 to 8 Angstrom.
``energy_decomposition`` and ``no_sharing`` work on both kinds of deck too.
Refused: an unrestricted reference, open-shell Kohn--Sham orbitals (the same
code would take them and nothing has been held to a reference), and on an
open-shell *term* of an expansion of Hartree--Fock fragments the analysis is
skipped, as it was.

The molecule-adapted atomic orbitals
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The paper's QUAO* set (its Section 3.2). A quasi-atomic orbital is built in
three steps: each atom claims the combinations of valence orbitals that best
match its own free-atom minimal basis; the claims of different atoms overlap,
so they are orthogonalised symmetrically across the molecule; and each atom's
set is then rotated to point along its bonds. The molecule-adapted orbitals
undo the second step and keep the third. Each atom's oriented quasi-atomic
orbitals are projected back on the span of that atom's own claims and
orthogonalised symmetrically *among themselves*. Nothing is done between
atoms, so two atoms' sets overlap: the "minimally deformed free-atom orbitals
that lie in the molecular orbital space".

Each atom claims of the whole valence space, as in the paper, and it does so with
``restrict_localization`` too: the quasi-atomic orbitals are then confined to
the subspaces and the molecule-adapted ones are not. An atom the subspaces give
another number of orbitals than the free localization does keeps their claims,
with a warning. Where an atom's quasi-atomic orbitals and its claims do not
correspond, an overlap under 0.5 in any direction, the resolution is refused.

The free atom, and which one
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The first two rows and the energy of formation are measured from a free atom,
chosen by name::

    "bonding_analysis": {"type": "gms_quao", "adaptation_split": true,
                         "free_atom": "mcscf"}

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - ``free_atom``
     - The atom
   * - ``"uhf"`` (default)
     - Unrestricted Hartree--Fock, the lowest solution at the multiplicity of
       the ground term. Hydrogen to krypton.
   * - ``"mcscf"``
     - Full valence MCSCF of the ground term, averaged over its orbital
       components, in the functions the atom has in the molecule. Hydrogen to
       calcium and gallium to krypton.
   * - ``"mcscf_cartesian"``
     - The same in the Cartesian form of those functions, six d and ten f to a
       shell, which reproduces the free atoms of the paper's Table 2. The same
       elements, shells up to g.

The table and the output file say which one was used. For the default::

    free atoms: unrestricted Hartree-Fock at the multiplicity of the ground
    term, the lowest solution found, each atom in its own basis functions;
    orbitals from its spherically averaged density

**The default is not the paper's free atom**, which is a full valence MCSCF
of the ground term, and the difference is in the numbers. An unrestricted
determinant has no near-degeneracy correlation, so a correlated molecule is
measured against uncorrelated atoms. It is also not spherical and has a
spatial orbital per spin, so it has no minimal set of orbitals to hand over:
the ones used are the leading natural orbitals of its *spherically averaged*
spin-summed density, one radial function per shell, with shells of one
angular momentum told apart by the Fock operator of that averaged density.

**The atom's energy enters the energy of formation as it comes, so it has to
be the atom's lowest solution**, and an atom has several. The multiplicity is
the ground term's -- Hund's rule on the usual filling, except for chromium
and molybdenum (septets), niobium (a sextet) and palladium (a singlet) -- and
at that multiplicity the solution is searched for in three ways, keeping the
lowest:

- several starting guesses. From a single one, carbon in STO-3G settles on
  the 2s2p\ :sup:`3` configuration, 0.29 hartree above its ground state;
- a pair of electrons leaning apart: the highest doubly occupied orbital
  mixed with an empty one, oppositely for the two spins. Beryllium is 0.6
  millihartree lower that way than spin-restricted;
- the occupied valence orbitals of each spin exchanged for, or mixed with,
  the empty ones of the valence shell, repeated from every lower solution.
  This is what an open d shell needs: two d electrons of one spin have a
  self-consistent solution for every pair of d orbitals, and only some pairs
  are the ground term.

The third is not a refinement. Cobalt in def2-SVP converges from every
ordinary guess 84 millihartree above its lowest solution, on a solution that
is stable, and iron, nickel and vanadium behave the same in one basis or
another. Measured against that cobalt atom, CoH at 1.54 A had an energy of
formation of -44.7 millihartree; against the right one it is +39.3. CrO at
1.62 A read -48.2 with chromium as a quintet and reads -2.8. (All four are of
the triplets that lie lowest in the two valence spaces; the table now resolves
the lowest singlet, which puts CoH at +95.1 and CrO at +42.7.)

The search has been held to an independent one, made with PySCF, for
**hydrogen to krypton**, in def2-SVP and cc-pVDZ: the two agree on all
seventy-one atoms to 1e-10 hartree. **An element past krypton is refused by
name** rather than measured against an atom nobody has checked. A basis is
not: any all-electron one is accepted, and in another than those two the
search is the same and its answer has not been compared with anything.

The search is slow for an open d shell, up to two minutes for vanadium in
cc-pVDZ on two threads, so a line says when each atom's begins. A search that
stops at its limit of eight rounds while still going down is a warning. At the
``verbose`` log level each atom reports how many guesses converged, how far
apart they were, and how much the rearranged starts lowered the best.

The free atom's energy is the determinant's own. Promotion, which compares
the two, therefore also contains what it costs the atom to give up its spin
polarisation and its orientation -- visible as the small non-zero promotion
of oxygen's *core* above, which a spin-restricted free atom would not have.

**The multiconfigurational atom** has the ns and np orbitals of the minimal
basis active and the core below them inactive, all of them optimised for the
equal-weight average over the one or three orbital components of the ground
term at the highest spin projection. The average makes the density spherical,
so the optimised orbitals are whole shells and are the minimal set as they
stand, and the promotion of a core is exactly zero. A deck in 6-31G or any
other basis without d functions gives the same table for both forms of it.

From nitrogen on in a row -- three p electrons or more -- the ns pair is full
in every component, by symmetry, and the energy then does not change when the
core's s is rotated into it. That rotation is fixed by the Fock operator of the
averaged density, whose lowest eigenvectors are the core. In boron and carbon
the pair is correlated by the empty p orbitals and the optimisation fixes it.

**The Cartesian form is there to compare with the paper, and not to measure a
molecule by.** Six Cartesian d functions hold an s and ten f a p, so that atom
has functions the molecule was not given, and its kinetic energy differs by
much more than its energy does: carbon in 6-311++G(3df,3pd) is 0.48
millihartree lower and has 14.1 less kinetic energy than in the spherical
functions the molecule uses. Ethane's kinetic energy of formation moves by 28
millihartree. Prefer ``"mcscf"`` otherwise.

Refused by name before any SCF: scandium to zinc, whose valence d shell has
terms this does not average over; an element past krypton; a minimal basis with
a valence p shell the ground configuration leaves empty; and for
``"mcscf_cartesian"`` a shell above g. The third takes a minimal basis of your
own, a non-relativistic one with a 2p on lithium, say. Of the shipped sets only
``aambs-x2c`` has such shells, and this table refuses that one earlier, because
its Hamiltonian is not the molecule's.

Rows three to seven do not involve the free atom at all.

The free atom is one swappable piece of the code (``free_atom_provider_t`` in
``mqc_czt_free_atom``, and ``mcscf_free_atom_t`` in
``mqc_czt_mcscf_free_atom``): a different one changes the first two rows and
the total, and nothing else.

Putting the molecule's density on the free atom's orbitals needs the two sets
of orbitals to correspond one to one. The paper asks for the free atom's
orbitals "symmetry adapted to the hybridization of the QUAOs". Here that is
the free atom's minimal orbitals rotated by the **orthogonal factor of their
overlap with the atom's molecule-adapted orbitals**, core and valence
separately: the combination of free-atom orbitals closest to each adapted
one. Where the adapted orbitals were built against the same free-atom
orbitals, this is exactly the rotation that carries an atom's claims into its
adapted orbitals, applied to their free-atom partners. Two diagnostics say
how well defined it was::

    QUAO on its adapted orbital      0.9142   smallest singular value of the overlap
    free atom on adapted orbital     0.9922   smallest singular value of the overlap

Near one, the correspondence is unambiguous. A free atom whose orbitals
overlap the atom's by less than 0.5 does not correspond to it at all, and the
resolution is refused: orbitals that correspond overlap by 0.9 or more, and
the weakest case met in a molecule whose table made sense is CaO in def2-SVP,
at 0.84.

Atom by atom
^^^^^^^^^^^^

Two more tables give the first three rows per atom, with the potential divided
into nucleus-electron and electron-electron (the paper's Table 5), and each
step again by valence, core-valence and core (its Table 6)::

    intra-atomic adaptation, free atom to quasi-atom of Psi0 (Table 5)
      atom      step                               E            T            V       V(n-e)       V(e-e)
      O 1       promotion                     344.869     -262.934      607.802      570.825       36.977
                orbital modification           46.846     -952.551      999.398     1791.440     -792.042
                exclusion                     259.804     1805.105    -1545.301    -2481.707      936.406
                free atom to quasi-atom       651.519      589.620       61.899     -119.442      181.341
      H 2       promotion                       0.000        0.000        0.000        0.000        0.000
                orbital modification          134.164      263.888     -129.723     -129.723        0.000
                exclusion                     238.230      271.284      -33.053      -33.053        0.000
                free atom to quasi-atom       372.394      535.171     -162.777     -162.777        0.000

A hydrogen atom has one electron and nothing to promote; the zero is exact.
The valence electrons' attraction to their own nucleus is divided between
core-valence and valence in the ratio of the charge the core screens to the
charge it leaves, as the paper divides it.

Every number in these tables is a sum over one atom's orbitals, so none of
them depends on how the orbitals are oriented within the atom.

What is checked
^^^^^^^^^^^^^^^

The table is refused, not printed, unless: the intra-atomic, Coulombic and
interference parts of each wave function sum to that wave function's energy;
the no-sharing wave function has no interference between any pair of atoms;
each quasi-atom's energy comes out the same from the molecule's resolution and
from the one-atom expression the steps use; and the seven rows sum to the
energy of formation. All to 1e-8 hartree.

The **virial ratio of formation**, ``-V/T`` of the bottom row, is eq 6.3. It
is 2 only where the wave function and the free atoms are both variationally
optimised and the geometry is the equilibrium one, so it is printed as a
diagnostic and not enforced: a fixed-orbital CASCI at an arbitrary geometry
measured against Hartree-Fock atoms has no reason to satisfy it.

On a ``casscf`` deck with ``mcscf.full_valence`` the wave function resolved
is the calculation's own, as it is for the no-sharing analysis. **Its orbitals
are converged harder than the energy needs.** Every row is first order in the
orbitals where the energy is second order, and the rotation that trades the
core's 1s for 2s character is soft in the energy and steep in the kinetic
energy by shell. At an orbital gradient of 1e-6, the default of
``mcscf.orbital_convergence`` everywhere else, water in 6-31G has an energy
good to 1e-12 hartree and rows 5e-6 from where they settle, and ethane in
6-311++G(3df,3pd) rows 1.1e-4 from it. None of the sums checked above sees
this: they close at any orbitals.

So a deck that asks for ``adaptation_split``, or for ``restrict_localization``
over occupation-restricted subspaces, and does not name
``mcscf.orbital_convergence`` is converged to **1e-8**, and the log says so::

    orbital convergence tightened from 1.00E-06 to 1.00E-08 for the resolution
    of the energy of formation, whose rows are first order in the orbitals

A value the deck names is used as it stands, with a warning if it is looser
than 1e-8. An optimisation that cannot reach the threshold is an error, as with
any other; the message says where the threshold came from. That happens along
a stretched bond, where the softest rotation costs nothing and the rows are not
defined.

No other program available here computes this resolution. The reference is
``tools/cpu_validation/ieda_formation_reference.py``, which rebuilds every
number in numpy over PySCF integrals and shares nothing with the Fortran but
the paper -- its own valence-virtual and quasi-atomic orbitals, its own CI and
projection, its own free atoms, and no orientation step. H\ :sub:`2` and
water in 6-31G agree with it to 5e-8 hartree in every row and every per-atom
entry, on a Hartree--Fock deck and, for water, on a full valence CASSCF one.
H\ :sub:`2`\ :sup:`+`, CH\ :sub:`3`, OH, NH and O\ :sub:`2` agree with it to 1e-7
on both.

The numbers are also written to the output file, under ``bonding_formation``:
``rows`` (name, energy, kinetic, potential), the ``no_sharing``, ``sharing``
and ``energy_of_formation`` totals, and per atom the three steps with their
kinetic, ``nuclear_attraction`` and ``electron_repulsion`` parts and
``shells``, and the ``charge`` it was measured with. Hartree, atom indices from
0, ``free_atom`` naming the free
atom used, and ``s2`` the ``<S^2>`` of the wave function resolved.

Refused by name, with an error before any SCF runs: a charged molecule whose
deck does not say which atoms carry the charge (`Open shells and ions`_), a
fragmented run, a continuum solvent, chain-of-spheres exchange,
``model.relativistic: "sfx2c1e"``, ``properties.density: "relaxed"``, an
effective core potential, and a basis with Cartesian d or higher functions (a
Cartesian d shell holds an s, so the free atom's density cannot be averaged
shell by shell). One thing is known only once the orbitals exist, and is a
warning that leaves the energy standing: a localization confined to
occupation-restricted subspaces that leaves some atom without its own minimal
set.

Ethane, beside the paper
^^^^^^^^^^^^^^^^^^^^^^^^

The paper's example is ethane in 6-311++G(3df,3pd) at the geometry of its
Table 3, a full valence CAS(14,14) of 11,778,624 determinants. Two tables of
it stand beside the paper's Table 4 below, and **only the second, on optimised
orbitals, is a reproduction**.

- ``validation/inputs/cpu/mqc/quao/cpu_ethane_6-311++g(3df,3pd)_quao_formation.json``
  is that molecule, geometry, basis and determinant space over orbitals that
  are not optimised. The deck is Hartree--Fock, so the CI is over the
  Hartree--Fock valence orbitals and the valence-virtual ones; the paper's
  wave function is the MCSCF in that space. ``E(Psi)`` is -79.392640 hartree
  against the paper's -79.409900.
- The same deck with ``"method": "casscf"`` and ``mcscf.full_valence``
  optimises the orbitals: ``E(Psi)`` -79.409909 hartree. metalquicha and the
  PySCF reference, ``tools/cpu_validation/ethane_casscf_table.py``, give the
  same table, to 0.001 millihartree in every entry. It is not in the
  validation suite, which it would hold up for a quarter of an hour or more.

In both the free atoms are unrestricted Hartree--Fock, the default,
-37.690252 hartree for carbon against the paper's MCSCF -37.703000. The same
CASSCF measured against the other free atoms follows below.

.. list-table:: Ethane, millihartree: E, T and V of each row
   :header-rows: 1
   :widths: 25 25 25 25

   * - Row
     - Hartree--Fock orbitals (the deck)
     - Full valence CASSCF (metalquicha and PySCF)
     - Paper, Table 4
   * - Configurational promotion
     - 465.5, -560.0, 1025.5
     - 507.4, -582.3, 1089.7
     - 621.8, -358.4, 980.3
   * - Orbital modification
     - 935.9, 2165.8, -1229.9
     - 926.7, 2638.9, -1712.2
     - 837.4, 2417.0, -1579.6
   * - Antisymmetry exclusion
     - 2489.0, 6793.8, -4304.8
     - 3802.7, 9466.9, -5664.2
     - 3801.5, 9465.0, -5663.6
   * - Coulombic interaction
     - -252.1
     - -888.0
     - -887.6
   * - Sharing, intra-atomic + Coulombic
     - 786.0, 644.6, 141.4
     - 913.8, 986.1, -72.2
     - 914.0, 985.0, -71.1
   * - Interference
     - -5437.5, -8227.4, 2789.9
     - -6293.1, -11502.1, 5208.9
     - -6292.0, -11500.2, 5208.2
   * - Energy of formation
     - -1013.2, 816.8, -1830.0
     - -1030.5, 1007.5, -2038.0
     - -1005.0, 1008.4, -2013.4

**metalquicha runs this to the end, and the orbital threshold is what it takes
to agree.** On four cores it needs about 25 minutes at an
``orbital_convergence`` of 1e-9, and stops at a gradient of 6e-10 on
-79.409908942828 hartree, the reference on -79.409908942827. In full:

.. list-table:: Ethane on the full valence CASSCF in metalquicha, unrestricted free atoms, millihartree
   :header-rows: 1
   :widths: 40 20 20 20

   * - Row
     - E
     - T
     - V
   * - Configurational promotion
     - 507.375
     - -582.289
     - 1089.665
   * - Orbital modification
     - 926.725
     - 2638.894
     - -1712.169
   * - Antisymmetry exclusion
     - 3802.739
     - 9466.899
     - -5664.160
   * - Coulombic interaction
     - -888.031
     -
     - -888.031
   * - Interference
     - -6293.147
     - -11502.080
     - 5208.933
   * - Energy of formation
     - -1030.496
     - 1007.512
     - -2038.008

The two sharing changes together are 913.84, of which the Coulombic one is
-1497.878. Each entry is within 0.001 millihartree of the reference's.
At a threshold of 1e-6 the same deck takes about 15 minutes, stops at a gradient
of 5e-7 with the same energy, and has rows up to 0.11 millihartree off. One soft
direction does it, the rotation of the 1s into the 2s. That is why the
threshold is 1e-8 here when a deck does not name one.

**With the orbitals optimised, the rows no free atom enters are the paper's.**
Exclusion, the Coulombic interaction, sharing and interference agree within
1.2 millihartree in the energy and 1.9 in any kinetic or potential part, of
numbers as large as 11,500. It holds atom by atom: exclusion costs 819.8 per
carbon and 360.5 per hydrogen against the paper's 819.8 and 360.3, and the
orbital modification of a hydrogen 88.5 against 88.4. The no-sharing wave
function keeps 75,720 determinants, the count the paper gives.

The first two rows and the total differ by the free carbon atom: twice the
difference between the two carbon atoms is the 25.5 millihartree between the
totals.

**What the paper's free atom is, is inferred from its Table 2.** The text gives
no active space, averaging or angular form for it and points to the Supporting
Information, which has not been consulted. Table 2 prints E, V and T of both
atoms, and of the calculations tried one has all six to the digits printed:

.. list-table:: Free atoms in 6-311++G(3df,3pd), millihartree
   :header-rows: 1
   :widths: 52 16 16 16

   * - Carbon
     - E
     - V
     - T
   * - Paper, Table 2
     - -37703.0
     - -75397.8
     - 37694.9
   * - CAS(4,4), average of the three components of :sup:`3`\ P, Cartesian d and f
     - -37702.991
     - -75397.844
     - 37694.853
   * - the same, spherical d and f
     - -37702.512
     - -75411.477
     - 37708.965
   * - the same as the first, 1s active as well
     - -37703.004
     - -75397.871
     - 37694.867
   * - one component, Cartesian
     - -37705.006
     - -75401.86
     - 37696.85
   * - unrestricted Hartree--Fock, spherical
     - -37690.253
     - -75386.01
     - 37695.76
   * - **Hydrogen**, paper
     - -499.818
     - -999.178
     - 499.360
   * - Cartesian
     - -499.8180
     - -999.1779
     - 499.3599
   * - spherical
     - -499.8179
     - -999.1810
     - 499.3631

Its ethane, by the same kind of inference, is in spherical functions:
``E(Psi)`` here, in spherical ones, is the paper's to its last digit, and the
Hartree--Fock energy of ethane is 0.57 millihartree lower in Cartesian ones,
with 11.4 less kinetic energy. If both inferences are right, the paper's
energy of formation takes a molecule from one basis and atoms from another.

.. list-table:: Ethane on the full valence CASSCF, millihartree: E, T and V
   :header-rows: 1
   :widths: 25 25 25 25

   * - Row
     - ``"mcscf"``
     - ``"mcscf_cartesian"``
     - Paper, Table 4
   * - Configurational promotion
     - 534.4, -395.5, 929.9
     - 534.6, -385.7, 920.3
     - 621.8, -358.4, 980.3
   * - Orbital modification
     - 924.2, 2425.7, -1501.5
     - 925.0, 2444.2, -1519.2
     - 837.4, 2417.0, -1579.6
   * - The two together
     - 1458.6, 2030.2, -571.6
     - 1459.6, 2058.4, -598.9
     - 1459.2, 2058.6, -599.3
   * - Energy of formation
     - -1006.0, 981.1, -1987.1
     - -1005.0, 1009.3, -2014.4
     - -1005.0, 1008.4, -2013.4

**The total and the sum of the two rows are the paper's; how the sum divides
is not. The likely reason is inferred from its Table 5.** Section 5.2.3 of the
paper puts the density matrices of ``Psi0`` on "the orbitals ... of the free
atom, symmetry adapted to the hybridization of the QUAOs", which is what this
analysis does. The printed numbers are what comes out when the free carbon's 2s
and 2p are *not* hybridised: the density matrices over the four oriented
quasi-atomic orbitals put on the 2s and three 2p as they are, the 2s in the
place of a C-H hybrid. The evidence is that match, to 0.3 millihartree in ten
numbers, and nothing in the text says it was done.

Section 6.2.1, which discusses Table 5, can be read either way. Promotion
"generally consists of changes in the values of the density matrix elements of
the free atoms without changes in the free-atom orbitals [see eq 5.20]", which
fits a 2s and 2p left alone; but also "the hybridizations among the free-atom
(minimal basis) valence orbitals are accounted for in the configurational
promotion", which fits section 5.2.3. For one carbon:

.. list-table:: One carbon in ethane, millihartree
   :header-rows: 1
   :widths: 50 10 10 10 10 10

   * - Step
     - E
     - T
     - V
     - V(n-e)
     - V(e-e)
   * - Promotion, on hybrids, as the text says and as here
     - 267.3
     - -192.9
     - 460.2
     - 588.3
     - -128.2
   * - Promotion, on the 2s and 2p themselves
     - 310.9
     - -179.2
     - 490.1
     - 546.7
     - -56.5
   * - Promotion, Table 5
     - 310.9
     - -179.2
     - 490.1
     - 546.7
     - -56.6
   * - Orbital modification, from the hybrids
     - 197.1
     - 727.1
     - -530.0
     - -1052.3
     - 522.2
   * - Orbital modification, from the 2s and 2p
     - 153.4
     - 713.4
     - -560.0
     - -1010.6
     - 450.6
   * - Orbital modification, Table 5
     - 153.4
     - 713.6
     - -560.2
     - -1010.9
     - 450.7

The two readings are different states of the atom. ``Psi0`` holds 0.93
electrons in carbon's 2s; put on unhybridised orbitals the same matrices hold
1.00, because the elements between hybrids, which are what a shortfall from
one is made of, then connect a 2s with a 2p. The hybridised promotion is the
one kept here. The other is not offered as a keyword: its value depends on
which hybrid the 2s stands for (0.5 millihartree in ethane) and on how the
quasi-atomic orbitals are oriented, where every number of this analysis is
independent of that. ``tools/cpu_validation/ethane_casscf_table.py`` prints
both.

The millihartree left in rows three to seven is not convergence, since two
programs at a gradient of 1e-9 or below agree on them to 0.001, and has not
been traced. It may be the geometry, which Table 3 gives to 0.001 A.

On Hartree--Fock orbitals the structure is already there and the sizes are
not. Every entry has the paper's sign but one, the potential part of the
sharing row, a small difference of two large numbers; interference is the
largest term and bonding, nearly all of it kinetic; exclusion is the largest
cost, kinetic against a potential gain. Per carbon the three steps come out
at 232.8, 142.4 and 642.5 millihartree against the paper's 310.9, 153.4 and
819.8, and per hydrogen at 0, 108.5 and 200.7 against 0, 88.4 and 360.3. By
shell, every kinetic, nucleus-electron and electron-electron part of carbon's
valence, core-valence and core has the sign of the corresponding entry of the
paper's Table 6 wherever that entry is not zero; the one the paper has at
zero and this does not is the promotion of the core, -0.2 millihartree here,
which is the spin polarisation of the unrestricted free atom. But exclusion
is two thirds of the paper's, the Coulombic row less than a third,
interference 86%. Those rows
depend on the orbitals the CI is over, so **do not read a Hartree--Fock
deck's table as the paper's**. Water in 6-31G, the same deck with and without
the orbital optimisation, moves the same way:

.. list-table:: Water in 6-31G, millihartree
   :header-rows: 1
   :widths: 40 30 30

   * - Row
     - Hartree--Fock orbitals
     - Full valence CASSCF
   * - Antisymmetry exclusion
     - 736.3
     - 1497.0
   * - Coulombic interaction
     - -1.3
     - -557.5
   * - Interference
     - -1693.8
     - -2196.6

metalquicha's own ``casscf`` deck with ``"free_atom": "mcscf_cartesian"`` has
the first two rows at 534.585 and 924.976 millihartree and the energy of
formation at -1005.019, 1009.343 and -2014.362, the ``"mcscf_cartesian"`` column
above to the digit printed there. The free atoms are seconds of the run. On
optimised orbitals the suite pins the water deck
``cpu_water_6-31g_quao_formation_casscf.json``, and on multiconfigurational
atoms C\ :sub:`2` and water in def2-SVP.

Reading the diagnostics
-----------------------

Two numbers at the end say whether to believe the tables::

    atomic character     0.9029   (6 refinement sweeps)
    valence gap          0.9977   against rejected   0.1807

**Atomic character** is how much of each quasi-atomic orbital stayed on its own
atom, one meaning the orbitals are exactly free-atom ones. The deficit is the
deformation the molecule imposes.

**Valence gap** is the separation the valence-virtual selection cut through.
Paper I reports 0.99999 against 0.105--0.272; anything much narrower means the
valence space was not cleanly separable and the analysis rests on a choice
rather than on a fact.

Which orbitals are core
~~~~~~~~~~~~~~~~~~~~~~~

The chemical core is counted by the minimal basis -- one orbital for
fluorine, nine for potassium -- and **chosen by where the orbitals lie, not
by their energy**: the occupied orbitals with the most weight in the atoms'
core minimal-basis shells. Usually those are the lowest ones and nothing is
said. Where a ligand's valence shell lies below a metal's outermost core
shell they are not, and a line says which orbitals changed places::

    core orbitals               not the lowest: orbital 8 ( 0.022 in the atoms'
    core shells) is valence, orbital 11 ( 0.959) is core

That is KF, whose fluorine 2s lies below the potassium 3p. Counted from the
bottom, the fluorine 2s was taken for core and a potassium 3p left in the
valence space: the bonding tables then showed four fluorine lone pairs of
p type and no donation into potassium, and the energy of formation resolved
into an orbital-modification row of +17.2 hartree against a Coulombic one of
-18.4. Chosen by weight, the fluorine keeps an s lone pair that donates 0.24
into the potassium, and the two rows are +1.02 and -0.83.

The orbitals are taken as given, never rotated, because a correlated
density's natural orbitals cannot be. If an occupied orbital is neither --
less than 0.75 of it in the core shells for a core orbital, or more than 0.25
for a valence one -- the molecule's orbitals have no core to set apart, and
the analysis says so instead of guessing.

**A correlated wave function's core is also held to the Hartree-Fock one it
started from.** Optimising orbitals can carry a core orbital into the active
space, and a core orbital is so deep that a tenth of a lone pair in it moves
hartrees between the rows of the energy of formation while their sum stays
right. The most any combination of the Hartree-Fock core orbitals has outside
the core is printed, for every wave function but a determinant::

    core                         4.1E-03 of an orbital outside the Hartree-Fock core at most

and two things are refused, with the energy kept:

- **a core the wave function does not determine**. Where another orbital is
  full in every determinant, exchanging it with the core, or mixing the two,
  changes neither the wave function nor the energy. An optimisation with
  ``keywords.mcscf.ormas.lone_pair_holes`` of one or more leaves such lone pairs
  in a linear molecule -- the hole goes to a pair along the axis -- and mixes
  them with the core at no cost. F\ :sub:`2` in 6-31G printed an orbital
  modification of 1.9, 2.6, 6.0, 11.1, 16.3 and 37.2 hartree in six runs of one deck
  that agree on the energy to 1e-12, against 0.33 with the lone pairs closed.
  AVAS does the same to orbitals it leaves inactive. More than 0.001 of an orbital there is refused,
  and any after an optimisation over a complete valence shell that left one
  full;
- **a core that is another space**. Where more than 0.035 of a core orbital is
  outside, what replaced it has to lie better in the atoms' core shells, and
  that is asked of every direction the core lost. No core shell of an atom may
  lose more than that of itself either. Water with one hole exchanges its oxygen
  core with a lone pair, which is 1.0; NH\ :sub:`2`\ F moves 0.05 to
  0.11, and its orbital modification is 9.5 hartree for 0.7. GaF's full valence
  CASSCF moves 0.067 and is taken: Hartree--Fock's canonical orbitals mix the
  gallium 3d with the fluorine 2s, whose levels lie close together, and the
  optimised ones separate them. A full valence CASSCF moves some by right --
  0.004 in water in 6-31G, 0.025 in AlF in cc-pVTZ, the most met -- so the line
  is a judgement, and the printed number says how near a run came.

Neither is about how far a sound core relaxed: the optimised core of a complete
valence CASSCF, or of an ORMAS-SCF with its lone pairs closed, is the one to
analyse, and it passes. ``keywords.mcscf.freeze_core: true`` is for the first
refusal, a core the wave function leaves open, which is what one or more holes in
the lone pairs lead to; ``"lone_pair_holes": 0`` settles it too, since closed lone
pairs are told from the core by their orbital energies. For the second there is a
CI on the reference orbitals, ``"optimize_orbitals": false`` with
``"full_valence": true``. An AVAS space is best replaced by ``full_valence``. A
relaxed density's core comes with it: analyse the Hartree--Fock one.

**Freezing the core has a price that the energy does not show.** A frozen core is
not variational, so the kinetic and potential energies no longer balance.
Ethane in the paper's basis, full valence CASSCF, against ``mcscf_cartesian``
atoms, in millihartree:

.. list-table::
   :header-rows: 1
   :widths: 46 18 18 18

   * -
     - Core relaxed
     - Core frozen
     - Paper
   * - Energy of the molecule, above relaxed
     - 0
     - 0.012
     -
   * - Energy of formation, E
     - -1005.0
     - -1005.0
     - -1005.0
   * - its kinetic part T
     - 1009.3
     - 1031.5
     -
   * - its potential part V
     - -2014.4
     - -2036.5
     -
   * - T + E, zero by the virial theorem at the minimum
     - 4.3
     - 26.5
     -
   * - Antisymmetry exclusion
     - 3802.7
     - 3746.9
     - 3801.5

So freeze it where it is undetermined and nowhere else.

A core that relaxed moves the rows it is in: by 20 to 45 millihartree in the core
shell of the orbital modification per 0.001 of an orbital, in water's CASSCF in
6-31G, whose orbital modification is 496 millihartree with the core relaxed and
697 with it frozen. The share is printed again below the resolution of the energy
of formation. Rows that involve the core are not comparable between a table with
a frozen core and one without.

When the orientation is slow
----------------------------

The orientation rotates orbitals within each atom until no rotation angle
exceeds 1e-6. Usually that takes a handful of sweeps. When two orbitals on one
atom are coupled to a partner's across a bond, such as the carbonyl C and O of
a peptide residue, the angle can shrink by only about 0.08% per sweep. The
functional stops changing long before the angle passes the test. In
glycine tripeptide with a water, in STO-3G, three of seven fragments reached
2000 sweeps with the angle still at 2.7e-6 and each rotation gaining 3e-11.

Hitting the limit is judged on the gain, not the angle. If the last sweep's
largest single-rotation gain is below 1e-9 the orientation is accepted, with a
warning::

    the orientation reached its sweep limit with the functional converged
    (largest gain per rotation 2.7E-11) but hybrids still turning by up to
    2.7E-06 rad; bond orders are reliable, hybrid directions to that angle.

If anything is still gaining more than that, the analysis is refused and the
message names the key to raise. A molecule whose orientation settles is
unaffected by either branch, and gives exactly the numbers it gave before the
limit was configurable. The same tripeptide settles in full with
``"orientation_max_sweeps": 4000``.

Viewing the orbitals
--------------------

The tables say which orbital is which; ``molden`` and ``cube`` write them out
so they can be looked at. Use ``molden`` for a viewer that computes the surface
from a basis set and coefficients (wxMacMolPlt, Avogadro, Jmol, ...): one small
file holds every orbital, and the grid and isovalue are chosen in the viewer.
Use ``cube`` for a viewer that only draws values on a grid (VMD, PyMOL,
ChimeraX). Either key works without the other.

Molden
~~~~~~

.. code-block:: json

   "properties": {
     "bonding_analysis": {"type": "gms_quao", "molden": true}
   }

The file is ``output_<deck>_quao.molden``, beside ``output_<deck>.json`` (a
``cube.prefix`` replaces ``quao`` here too), and its path is logged. It holds:

- **every orbital, in the report's order**: the core orbitals the analysis
  leaves out first, labelled ``core``, then all the quasi-atomic orbitals,
  empty ones included. A closed core has occupation 2; for a relaxed density it
  is what that density puts in each core orbital. The n-th orbital of the file is
  orbital n of the tables.
- **a label** in ``Sym=``: element and atom, then the strongest bonding partner
  if the orbital has one, then the type, as in ``O1_p-lone`` or
  ``O1-H2_sigma``. Atoms count from 1 here, as in the report, and labels are
  cut at 31 characters. Some viewers show only the first few.
- **the occupation** in ``Occup=``. ``Ene=`` is zero: these orbitals have no
  orbital energy.

The basis is always written as **Cartesian functions**, each normalised by
itself, also when the calculation used spherical ones: the coefficients are
transformed, the orbitals are the same, and viewers without spherical harmonics
can draw them. The sign of each orbital is fixed as in the cube files. Molden
has no order for functions above g, so a basis with h or higher shells is
refused before the SCF. With the terco backend it is only a warning after the
SCF, and no file is written.

Cube files
~~~~~~~~~~

The object being present is the request, and every key in it is optional:

.. code-block:: json

   "properties": {
     "bonding_analysis": {
       "type": "gms_quao",
       "cube": {
         "orbitals": "occupied",
         "spacing": 0.2,
         "margin": 4.0,
         "prefix": "quao",
         "single_file": false
       }
     }
   }

- ``orbitals``: ``"occupied"`` (default) writes every orbital the analysis
  does not call empty, that is with an occupation of at least 0.4; ``"all"``
  writes every one, empty ones included; a list such as ``[2, 3, 7]`` writes
  just those.
- ``spacing``: Bohr between grid points (default: 0.2). Must be positive.
- ``margin``: Bohr of grid beyond the outermost nucleus on every side
  (default: 4.0). Not negative.
- ``prefix``: the tag in every file name (default: ``"quao"``). Letters,
  digits, ``_`` and ``-``.
- ``single_file``: one multi-orbital file instead of one file per orbital
  (default: false). See below.

**Orbital numbers are the report's.** The bonds and delocalization tables
print an ``orbitals`` column, and the JSON rows carry the same numbers: 1-based,
counting the core orbitals the analysis leaves out. Water has one oxygen core
orbital, so its first quasi-atomic orbital is number 2. The list in
``orbitals``, the file names and the first comment line of every file use that
numbering, so a cube can be matched to a table row directly. Atoms are numbered
as everywhere else in a deck, from 0, which is not how the report labels them
(``O 1``); the file names carry the 0-based number.

Files go in the working directory beside ``output_<deck>.json``, named::

   output_<deck>_<prefix>_<orbital>_<element><atom>_<type>.cube
   output_w2_quao_011_O3_sigma.cube

where ``type`` is the report's name for the orbital with ``-`` and ``/``
turned into ``_`` (``sigma``, ``pi``, ``p_lone``, ``empty_bnd``, ...). The
second comment line of each file gives the occupation and the integral of
:math:`\phi^2` over the grid. That integral should be close to 1; a value
well off it means the margin is too small or the spacing too coarse for that
orbital. For a 0.2 Bohr grid and a 4 Bohr margin it comes out within half a
per cent on valence orbitals. Everything in the files is in Bohr. The sign of
each orbital is arbitrary; each is chosen so its largest coefficient is
positive, which makes a rerun give the same file.

With ``"single_file": true`` every selected orbital goes into one file,
``output_<deck>_<prefix>_orbitals.cube``, in the standard multi-orbital cube
layout: the atom count is written negative, a record after the atoms lists the
number of orbitals and their numbers, and the values for all orbitals at one
grid point are written together. Every orbital must then be held in memory at
once, so a request over 2 GiB is refused; write one file per orbital for a
big grid.

To view the cube files:

- **VMD**: ``mol new file.cube``, then *Graphics > Representations* with draw
  style *Isosurface* and an isovalue of about 0.05; add a second
  representation at -0.05 for the other phase. A multi-orbital file loads as
  one volume per orbital, and each representation picks its volume with the
  volume selector.
- **ChimeraX**: ``open file.cube``. A multi-orbital file opens as one volume
  per orbital. Set the levels with ``volume #1 level -0.05 level 0.05``.
- **PyMOL**: ``load file.cube, orb`` then ``isosurface pos, orb, 0.05`` and
  ``isosurface neg, orb, -0.05``.
- **Jmol**: ``isosurface sign cutoff 0.05 "file.cube"`` draws both lobes,
  each phase in its own colour.
- **Avogadro**: open the file and add the cube as a surface from the surfaces
  extension.

PyMOL, Jmol and Avogadro read the one-orbital layout most reliably, so use the
default of one file per orbital with them. The isovalue is in units of
:math:`\phi` (atomic units to the power 3/2), so 0.05 to 0.1 shows the shape
of a valence orbital.

Cube and Molden output are for a single geometry of the whole system, so both
are refused with a fragmented calculation (every fragment would write the
orbitals of the fragment, and the many-body expansion has no way to combine
them) and with any driver but ``Energy`` or ``Gradient``.

For correlated wave functions
-----------------------------

The analysis works on an MCSCF density as well as a reference determinant.
Nothing extra is asked for -- request it on a ``casscf`` deck and the correlated
density is what gets analysed.

The bond orders drop when it does, which is the point. N\ :sub:`2` in cc-pVDZ
gives a sigma and two pi bonds of order exactly 1.0000 at Hartree--Fock, and
0.9828, 0.9425, 0.9425 at CAS(6,6), because correlation puts occupation into the
antibonding orbitals.

One line appears that does not for a reference determinant::

    outside the valence space   0.003729 of 14 electrons

This is not an error. The quasi-atomic orbitals span the occupied valence space
plus the valence-virtual one and nothing else. A single determinant puts every
valence electron inside that span, so its populations sum exactly. A correlated
density does not, because the valence-virtual orbitals are chosen to look like
free-atom orbitals rather than to be natural orbitals. The number is the honest
measure of how much of the wave function the analysis is describing, and it is
printed rather than hidden.

The core is counted the same way: each atom's population includes what the
density holds in its core orbitals, which is two electrons apiece for a wave
function that keeps the core closed and need not be for a relaxed density,
whose occupations are not bounded by two. The atoms table's total is then the
``in the quasi-atomic orbitals`` line of `Beyond the valence space`_.

Choosing the free-atom basis
----------------------------

Every space in this analysis is defined by how a molecule's orbitals overlap
the minimal-basis orbitals of its free atoms, so those orbitals are part of the
answer. ``minimal_basis`` names the set by the stem of a file under
``basis_sets/aambs/``:

.. list-table::
   :header-rows: 1
   :widths: 16 84

   * - set
     - what it is
   * - ``aambs``
     - The default. The non-relativistic accurate atomic minimal basis sets of
       Schmidt, Hull and Windus, transcribed from GAMESS with permission, H-Xe.
       Its valence shells are the ones occupied in the ground state: ``4s`` and
       ``3d`` for a transition metal, ``4s`` alone for potassium.
   * - ``aambs-nr``
     - The same sets regenerated from the same primitives, H-Xe. Fifty elements
       agree with ``aambs`` to its own precision; zinc, cadmium and xenon have
       the shells the transcribed table has wrong made canonical (its Zn ``4s``
       and Xe ``5p`` are not orthogonal to the shells inside them), and
       ruthenium's ``5s`` differs by 1.5e-4. ``basis_sets/aambs/PROVENANCE.md``
       has the comparison element by element.
   * - ``aambs-x2c``
     - Scalar-relativistic (sf-X2C-1e) and *full valence*, H-Xe: ``np`` is
       added for the transition metals and ``np`` and ``(n-1)d`` for the s
       block, following Schoendorff *et al.* (2017). For
       ``model.relativistic: "sfx2c1e"`` only.
   * - ``caambs``
     - The correlated set, H-Ar: the core of ``aambs``, the valence shells
       replaced by the leading natural orbitals of the correlated free atom
       -- correlation in the minimal basis itself -- and atomic correlating
       shells from the same atom beside it. Against ``aambs`` it moves bond
       orders in the fourth decimal; what it adds is
       `Beyond the valence space`_.
   * - ``caambs-scf``
     - The same correlating shells beside the valence shells of ``aambs``
       unchanged, so its bonding tables are ``aambs``'s to every digit: one
       minimal basis for a Hartree-Fock and a correlated analysis of the
       same molecule.

The sets other than ``aambs`` are written by ``tools/aambs/generate_aambs.py``;
:doc:`developer_aambs_generation` describes how, and what each was checked
against. A set covers the elements its file holds: an element whose free atom
did not converge is left out rather than filled in another way, and a molecule
containing it is refused with the set and the element named. So is a name no
file answers to. Both are errors before the SCF.

.. code-block:: json

   "model": {"method": "hf", "basis": "cc-pvtz", "relativistic": "sfx2c1e"},
   "properties": {
     "bonding_analysis": {"type": "gms_quao", "minimal_basis": "aambs-x2c"}
   }

**The set and the molecule must share a Hamiltonian.** A scalar-relativistic
core orbital is contracted relative to its non-relativistic counterpart, and
projecting one on the other reports that contraction as a deformation of the
atom. A non-relativistic set with ``model.relativistic: "sfx2c1e"``, or the
reverse, is refused with an error before the SCF. That includes the default:
a deck with ``model.relativistic: "sfx2c1e"`` and no ``minimal_basis`` asks
for ``aambs``, which is non-relativistic, and has to name ``aambs-x2c``.

Under sf-X2C-1e the kinetic bond orders are made of the kinetic energy of the
picture the orbitals are in -- the part of the X2C core Hamiltonian that does
not come from the nuclear potential -- and not of the non-relativistic
operator, which for a 1s electron of zinc is 26 hartree too high. The orbitals,
populations, bond orders and kinetic bond orders all run. The energy tables
(``energy_decomposition``, ``no_sharing``, ``adaptation_split``) do not: they
need the attraction to each nucleus separately in that picture, which is not
built, and are refused.

**Full valence changes the picture, by design.** With ``np`` in the minimal
basis of a transition metal there are three more places for density to be
assigned to the metal, so back-donation into them appears as bonds that a
truncated valence space cannot show. That is the result of the 2017 paper, not
an artefact. Cuprous chloride at RHF/cc-pVTZ, 2.051 A::

    model.relativistic "sfx2c1e", minimal_basis "aambs-x2c"

     donor             into                order    kcal/mol
    Cl 2-Cu 1 sigma   Cu 1 empty/bnd        0.7620     -24.28
    Cl 2 p-lone       Cu 1 empty            0.3996      -6.04
    Cl 2 p-lone       Cu 1 empty            0.3996      -6.04
    Cl 2 p-lone       Cu 1 empty            0.3067      -2.22

    non-relativistic, minimal_basis "aambs-nr"

    Cl 2-Cu 1 sigma   Cu 1 empty/bnd        0.6748     -15.53

One bond of order 0.67 without the copper 4p, and four of total order 1.87
with it: a sigma bond into an sp hybrid that is 71 % s and 27 % p, a second
sigma, and two pi back-donations. The paper's Figure 1 has 0.69 against 0.76,
0.31, 0.40 and 0.40.

Beyond the valence space
------------------------

A wave function with dynamic correlation puts a little density in orbitals
that have no counterpart in any free atom's minimal basis. The line

::

    outside the valence space   0.003729 of 14 electrons

is that density, and with the default set it is all that is said about it.

A correlated minimal basis carries, for every element, the natural-orbital
shells that follow the minimal ones in the correlated free atom. With such a
set the analysis builds *quasi-atomic correlating orbitals* from them -- the
orbitals outside the valence space that are closest to each atom's correlating
shells, orthogonalised between atoms -- and resolves the density onto them::

    Quasi-atomic correlating orbitals (caambs-correlating)
    ------------------------------------------------------------
      atom      orbitals   electrons   weakest overlap
      N    1         9     0.038215        0.4720
      N    2         9     0.038215        0.4720
    ------------------------------------------------------------
      electrons in the density analysed        14.000000
      in the quasi-atomic orbitals             13.915070
      in the correlating orbitals               0.076430
      in neither                                0.008501

That is N\ :sub:`2` at RI-MP2/cc-pVTZ: of the 0.085 electrons the relaxed
density has outside the quasi-atomic orbitals, nine correlating orbitals on
each nitrogen -- a ``3s``, a ``3p`` and a ``3d`` shell -- hold 0.076.

``weakest overlap`` is the smallest singular value an orbital was claimed
with: how much of it lies in its atom's correlating shells. ``in neither`` is
what remains unassigned, and is the measure of how complete the resolution is.

The same numbers are written to the output file, under
``bonding_correlating``: ``correlating_basis`` (the set the shells came from),
``electrons`` (the trace of the density analysed), ``quasi_atomic_electrons``,
``correlating_electrons`` and ``remainder``, which add up to it, and ``atoms``,
one entry per atom with its ``orbitals`` count, the ``electrons`` in them, the
``weakest_overlap`` and ``has_shells``. Atom indices from 0. An atom the set
has no correlating shells for is listed with no orbitals and zeros, so the
list is as long as the molecule. From Python it is ``Result.bonding_correlating``,
beside ``Result.bonding_formation`` for the energy of formation.

A fragmented run does not assemble these: every term would build its own
correlating orbitals and nothing sums them. Such a run -- fragments, a
correlated density, and a ``minimal_basis`` that carries correlating shells
-- is refused by name before anything is computed. On ``aambs`` the same run
assembles its bond index as before.

The molecule's basis has to have room: at least as many orbitals outside the
minimal-basis span as the correlating shells have functions. When it does not,
the analysis says so and prints the tables above it unchanged.

Hydrogen, lithium and sodium have no correlating shells: one valence electron
has no valence correlation in the free atom to make one from. Such an atom is
listed with ``no correlating shells in this set``, and what it would have held
stays in the last line. In water at the same level the oxygen's nine orbitals
hold 0.068 of 0.080 electrons, and 0.013 are in neither.

Which densities reach it:

- a ``casscf``, ``casci`` or occupation-restricted wave function, as before;
- the relaxed density of closed-shell ``ri-mp2``, when ``properties.density``
  is ``"relaxed"``. The whole analysis then runs on that density's natural
  orbitals rather than on the reference's. It is a one-particle density, so
  the energy tables are refused with it.

.. code-block:: json

   "model": {"method": "ri-mp2", "basis": "cc-pvtz", "aux_basis": "cc-pvtz-rifit"},
   "properties": {
     "density": "relaxed",
     "bonding_analysis": {"type": "gms_quao", "minimal_basis": "caambs"}
   }

What is refused, and when
-------------------------

Whatever the deck alone decides is an **error before any SCF runs**, with the
keyword named, and the run stops:

- an unrestricted open-shell reference, and a restricted open-shell Kohn-Sham
  one -- a multiplicity above one or an odd electron count, without
  ``model.restricted_open`` or with a functional. An open-shell
  *term* of a fragment expansion is not an error: its analysis is skipped with
  a warning, its energy is kept, and the whole system's bond index is then not
  assembled, which a second warning says;
- ``no_sharing_ci: "resolve"`` beside ``keywords.mcscf.ormas``;
- with ``restrict_localization``, occupation-restricted subspaces that leave an
  atom no way to be neutral, or that cannot be divided among the atoms. This
  one needs the reference orbitals: it comes after the SCF and before the CI,
  and for an open shell or an ion after the CI;
- an effective core potential: the minimal basis is all-electron, and its core
  shells would count orbitals a potential has removed;
- a ``minimal_basis`` that does not exist, does not hold one of the molecule's
  elements, or was made with another one-electron Hamiltonian than the
  molecule's;
- the energy tables (``energy_decomposition``, ``no_sharing``,
  ``adaptation_split``) under ``keywords.pcm``, chain-of-spheres exchange,
  ``model.relativistic: "sfx2c1e"`` or ``properties.density: "relaxed"``;
- ``adaptation_split`` or ``no_sharing`` on a charged molecule without
  ``atom_charges``; ``atom_charges`` that do not add up to the molecule's
  charge, that charge anything but a hydrogen by one, that no table would
  read, or in a fragmented run. A charged term of an expansion only loses its
  no-sharing analysis and its energy of formation, with a warning;
- ``adaptation_split`` in a fragmented run, or in a basis with Cartesian d or
  higher functions;
- ``adaptation_split`` with an element past krypton, whose free atom has not
  been verified, and with a ``free_atom`` other than ``"uhf"`` what that atom
  is not implemented for (`The free atom, and which one`_);
- ``free_atom`` without ``adaptation_split``, which nothing would read;
- ``energy_decomposition``, ``no_sharing`` or ``adaptation_split`` set to
  ``true`` beside ``"type": "none"``, which would run nothing and say nothing;
- any of it on the cuEST backend, which does not run the analysis, and the
  energy tables under ``keywords.pcm`` on the terco backend;
- a fragmented run on a correlated density with a ``minimal_basis`` that
  carries correlating shells, whose correlating orbitals nothing assembles.

What only the converged wave function decides is a **warning**, and the energy
stands: an orientation that stalls, a valence space the minimal basis cannot
separate, occupied orbitals that mix core and valence, a correlated wave
function that did not keep the Hartree-Fock core (`Which orbitals are core`_),
occupation-restricted subspaces the wave function does not determine and no rule
here settles, a free atom whose orbitals do not correspond to its atom's, a molecular basis too
small for the correlating shells, a decomposition that fails one of its own checks, a full
valence CI that does not converge on a state of the multiplicity asked for, a
singly occupied orbital that lies in the core. So is ``model.unrestricted``
where the solution breaks spin symmetry; where it is the closed shell after
all, the analysis runs and gives the restricted answer.

Limits
------

- Restricted references only, closed shell or open-shell Hartree-Fock; see
  above.
- A correlated energy decomposition describes only the part of the wave
  function lying inside the quasi-atomic span, and reports the rest rather than
  hiding it. N\ :sub:`2` in cc-pVDZ with a CAS(6,6) accounts for about 89% of
  the correlation energy.
- The two-electron transformation goes through the dense ``n_ao**4`` integral
  array, which is the practical ceiling on molecule size for the energy tables.
- Hydrogen through xenon, or fewer: a set covers the elements its file holds,
  and the correlated ones stop at argon.
  Nothing past xenon is shipped, and the analysis refuses rather than using a
  basis that does not describe the atom.
- Under ``model.relativistic: "sfx2c1e"`` the reference is Hartree-Fock or
  Kohn-Sham, because the multiconfigurational methods do not run with it; the
  energy tables are refused there.
- The tables are printed, and of them the atom-pair bond index and kinetic
  bond order (``quao_bond_index``), the atom and atom-pair energies
  (``bonding_energy``), the resolution of the energy of formation
  (``bonding_formation``) and the correlating orbitals' electrons
  (``bonding_correlating``) are written to the JSON output; the orbital-pair
  tables are not. Under ``driver: "InteractionEnergy"`` the
  bonding between the reference fragment and the rest of each term is written
  instead; see :doc:`interaction_energy`.
- Over fragments, only a many-body expansion of disjoint fragments assembles
  the bond index. Overlapping fragments (GMBE) and the embedded schemes refuse
  the request.

References
----------

West, Schmidt, Gordon and Ruedenberg, *J. Chem. Phys.* **139**, 234107 (2013) --
the quasi-atomic orbitals and the valence-virtual space.

West, Schmidt, Gordon and Ruedenberg, *J. Phys. Chem. A* **119**, 10368 (2015)
-- the kinetic bond order and the orientation of the orbitals.

Del Angel Cruz, Gordon and Ruedenberg, *J. Am. Chem. Soc.* **147**, 42262
(2025) -- the intrinsic energy decomposition the energy tables implement: the
resolution into intra-atomic, Coulombic and interference energies (Section 4),
the no-sharing wave function, the molecule-adapted atomic orbitals and the
resolution of the energy of formation (Sections 3.2 and 5).

The orbital labels and the thresholds that assign them follow GAMESS's
implementation rather than the papers, which define neither; the quantities
being labelled are the papers'. Validated against GAMESS to 1e-6 on formyl
chloride in 6-31G.
