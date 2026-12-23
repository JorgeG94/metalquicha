Generating atomic minimal basis sets
====================================

The quasi-atomic bonding analysis (:doc:`bonding_analysis`) projects a
molecule's orbitals on the minimal-basis orbitals of its free atoms. Until now
those orbitals were one table, transcribed from GAMESS. This page is the design
for generating them here -- non-relativistic, scalar-relativistic, and with
electron correlation built into the atomic reference -- and for what the
analysis has to learn to use each. It is written for whoever maintains it, and
it ends with the decisions that were taken on the owner's behalf and can be
overruled.

Nothing here is original method. It reproduces and extends the work of Klaus
Ruedenberg and his co-workers; `Attribution`_ lists it.

.. contents::
   :local:
   :depth: 2

What a set is
-------------

An accurate atomic minimal basis set (AAMBS) holds, for every element, one
radial function per occupied shell of the free atom -- ``1s``, ``2s``, ``2p``
for carbon -- expanded over a large uncontracted Gaussian set, one exponent
list per angular momentum. The functions are the orbitals of a free-atom
calculation that is *spherical by construction*: every ``m`` component of a
shell shares one radial function, and the state is an equally weighted average
over all ``M_L`` components of one or more Russell-Saunders terms.

Three things distinguish the sets this page describes: the Hamiltonian, which
valence shells are in the minimal basis, and the atomic wave function.

==================  ================  ================================  ===================================
set                 Hamiltonian       valence shells                    atomic wave function
==================  ================  ================================  ===================================
``aambs``           non-relativistic  ground-state occupied only        term-averaged SCF / MCSCF
``aambs-nr``        non-relativistic  ground-state occupied only        the same, regenerated
``aambs-x2c``       sf-X2C-1e         full valence (``ns np (n-1)d``)   the same, two steps
``caambs``          non-relativistic  dominant natural shells, H-Ar     frozen-core UCCSD, natural orbitals
``caambs-scf``      non-relativistic  those of ``aambs``, H-Ar          ``aambs`` plus correlating shells
==================  ================  ================================  ===================================

``aambs`` is the transcribed table and stays what it is: the default, with its
provenance and permission statement intact, never overwritten. Everything else
is a new file beside it.

Architecture
------------

::

    tools/aambs/                       the generators: Python on PySCF
        aambs_atom.py                    term-averaged spherical atomic MCSCF
        make_recipes.py, recipes/        per-element recipe, as data
        saturate_primitives.py           which primitives a recipe adds, by the 1 microhartree rule
        exponents.py                     even- and well-tempered formulas, fitted to the table
        generate_aambs.py                recipe -> basis_sets/aambs/<set>.json
        check_aambs.py, compare_aambs.py the acceptance checks; one set against another
        verify_terms.py, crosscheck.py   term selection against exact relations; second routes
        free_atom.py                     the free atom each element records
        catom.py, study_atoms.py         correlated free atoms and their natural shells
        generate_caambs.py               correlated set and its correlating shells
        x2c_kinetic_reference.py         reference for the X2C kinetic / potential split
    basis_sets/aambs/                  the sets, tracked
        aambs.json                       transcribed from GAMESS (default)
        <set>.json                       generated; one file per set
        PROVENANCE.md                    where each came from and how it was checked
    src/basis/mqc_aambs.f90            finds a set by name, counts, metadata
    backends/cenzontle/analysis/
        mqc_czt_quao.f90                 the construction, on a named set
        mqc_czt_correlating.f90          quasi-atomic correlating orbitals
        mqc_czt_bonding.f90              the driver; consistency checks
    backends/cenzontle/integrals/
        mqc_czt_x2c.f90                  the X2C kinetic / potential split

The generator is a tool and the program is the consumer. The physics of the
atomic calculation lives in the generator; the program never solves a free
atom to build a set, it reads the file. That division is an owner decision
(`Open decisions`_, item 1).

The atomic calculation
----------------------

One engine does every set: a state-averaged MCSCF on a single atom in an
uncontracted primitive basis.

Orbitals
   Every orbital is a radial vector over the primitives of its ``l`` times one
   real spherical harmonic, and the ``2l+1`` orbitals of a shell share the
   radial vector. Orbital rotations are restricted to pairs with the same
   ``(l, m)``, and after convergence the radial functions are read off the
   ``m``-averaged projectors and the energy recomputed with them, so radial
   equivalence holds exactly in what is written rather than to the noise of an
   optimiser.

States
   The CI is dense -- the open shells of one atom at one spin projection are a
   few hundred determinants at most. Its roots are resolved by diagonalising
   :math:`L^2` and :math:`S^2` with the Hamiltonian, and whole terms are
   averaged: every ``M_L`` component of each requested ``(L, S)`` term, each
   term with the weight the recipe gives it. The averaged one- and
   two-particle densities are then scalars under rotation, which is what makes
   every mean field the optimiser sees spherical.

   The orbital angular momentum in the real harmonics of the basis is taken
   from the integrals (:math:`\mathbf{r}\times\nabla`), not from a table of
   phase conventions.

Configurations
   An occupation restriction per shell (the ORMAS idea) confines the CI to the
   configurations a recipe names: ``d^7 s^2`` and ``d^8 s^1`` for cobalt, but
   not ``d^9``. All determinants of the allowed configurations mix; only the
   requested terms enter the average.

Two steps
   Shells that are empty in the ground state -- ``np`` for a transition metal,
   ``np`` and ``(n-1)d`` for the s block -- are optimised in a second
   calculation in which the first step's orbitals are frozen, one electron is
   promoted, and the average runs over the terms of the promoted
   configuration (Tables 2 and 3 of the 2017 paper). The starting guess for a
   new shell is the lowest canonical virtual orbital of its ``l``.

Canonicalisation
   The energy does not determine how a block of closed shells of the same
   ``l`` is divided into ``1s`` and ``2s``; a Fock operator does, and which
   one is a convention with consequences, because the core/valence split
   downstream is made on those labels. Two conventions reproduce the
   transcribed table, and the recipe says which an element uses:

   ``average``
      the closed-closed block of :math:`h + J(D) - \tfrac12 K(D)` with
      :math:`D` the state-averaged total density -- the generalised Fock
      operator of an MCSCF. Reproduces the elements GAMESS did by GVB, ORMAS
      or MCSCF.

   ``roothaan``
      the closed-closed block of
      :math:`-\tfrac12 F_\alpha + \tfrac32 F_\beta`, Roothaan's single-matrix
      canonicalisation, GAMESS's default for ROHF. Reproduces the elements
      GAMESS did by ROHF -- H, Li, N, Na, P, K, Rb, each a half-filled shell
      in a high-spin state. For nitrogen it moves ``1s`` and ``2s`` by
      :math:`3.8\times10^{-5}` in squared overlap against the other
      convention while the two span the same space.

   Generated sets other than the reproduction use ``average`` throughout
   (`Open decisions`_, item 5).

Relativity
   The scalar-relativistic sets use the spin-free one-electron exact
   two-component Hamiltonian (sf-X2C-1e) in the uncontracted primitive basis.
   The 2017 paper used the infinite-order two-component method (IOTC). Both
   are exact decouplings of the one-electron Dirac Hamiltonian that neglect
   the picture change of the two-electron operator; they differ in how the
   decoupling is reached, not in the one-electron spectrum. This page and the
   provenance say sf-X2C-1e, never IOTC (`Open decisions`_, item 4).

Recipes
~~~~~~~

A recipe is data: for each element the shells and their roles, the electrons
in the open shells, the allowed configurations, the terms and their weights,
the canonicalisation, and the primitive set. ``tools/aambs/recipes.py`` holds
them and says, element by element, which table of which paper each comes from.

* Main group, ground term only: :math:`^2P`, :math:`^3P`, :math:`^4S`,
  :math:`^3P`, :math:`^2P`, :math:`^1S` across a p row, the s-block and noble
  gases by ROHF or RHF.
* Transition metals: the ground term and the low-lying excited terms of
  ``(n-1)d^m ns^2``, ``(n-1)d^{m+1} ns^1`` and ``(n-1)d^{m+2} ns^0`` in Table 1
  of the 2017 paper, each term weighted equally, the d shell radially
  degenerate.
* Empty valence shells: Tables 2 and 3 of the same paper.

Primitive sets
~~~~~~~~~~~~~~

The reproduction uses the exponents of the transcribed table as they stand.
For everything else ``tools/aambs/exponents.py`` implements the two families
the table was built from, so a set can be extended rather than only reused:

* even-tempered, :math:`\zeta_k = \alpha\beta^{k-1}` (Schmidt and Ruedenberg,
  1979), used for H-Ar;
* well-tempered (Huzinaga and Klobukowski, 1993), eqs 1-2 of the 2017 paper,

  .. math::

     \zeta_N = \alpha, \qquad
     \zeta_{N-k+1} = \zeta_{N-k+2}\,\beta\left[1 + \gamma\left(\frac{k}{N}\right)^{\delta}\right],
     \quad k = 2, \dots, N

  used from potassium on.

Tight functions are added for relativity and diffuse ones for promoted shells
by continuing the same formula, until the atomic energy changes by less than
one microhartree -- the 2017 paper's criterion, and one of the acceptance
checks below.

File format
~~~~~~~~~~~

Basis Set Exchange schema with the two additions ``aambs.json`` already has
(``n`` on every shell; ``n_core_orbitals`` and ``n_valence_orbitals`` on every
element), and these for a generated set:

``relativistic`` (top level)
   ``"none"`` or ``"sfx2c1e"``, spelled as ``model.relativistic`` spells them.
   Absent means ``"none"``. The analysis refuses a set whose value differs
   from the molecule's Hamiltonian.

``correlating_basis`` (top level, correlated sets only)
   The stem of a second file in the same directory and schema whose shells are
   the atomic correlating shells. They are kept out of ``electron_shells`` on
   purpose: every existing reader takes ``electron_shells`` to be the minimal
   basis and counts orbitals from it.

``free_atom`` (per element)
   The free atom the shells were made from: its term, its total energy in the
   set's orbitals, and its kinetic and potential energies where the generator
   splits them. Read by ``aambs_free_atom`` in ``mqc_aambs``; it is what a
   balanced energy of formation needs (`Free atoms for the energy of
   formation`_).

Provenance
   Generator and PySCF versions, the recipe as run, and for each element the
   terms with their weights and energies, the state-averaged energy, the
   occupation of each shell, the convergence reached and the sphericity
   measured. For the term-averaged sets it is a file beside the set,
   ``<set>.provenance.json``; the correlated sets carry it on each element.
   The program reads none of it.

Two invariants are the generator's to keep because the program relies on them:

* the chemical core is a contiguous prefix of an element's shells (which is
  why Sc-Zn list ``4s`` before ``3d``), and
* ``n_core_orbitals`` is the same in every set. The energy resolution reads
  core counts without asking which set is in use, and may: a full-valence set
  adds valence shells and never moves the core.

Acceptance checks
~~~~~~~~~~~~~~~~~

``tools/aambs/check_aambs.py`` runs on a written file, and
``basis_sets/aambs/PROVENANCE.md`` records the outcome per set:

* every shell normalised; same-``l`` shells of an atom orthonormal (the test
  the transcribed Zn 4s and Xe 5p fail);
* sphericity of the density the orbitals were read from;
* ``n_core + n_valence`` equal to the function count, the core on a shell
  boundary, and the core count equal to the transcribed table's;
* for ``aambs-nr``: squared overlap of every shell with its transcribed
  counterpart, element by element, each disagreement explained;
* convergence of the atomic energy with respect to the primitive set;
* agreement of two independent routes where two exist (for a single-
  configuration ground term, PySCF's own state-averaged CASSCF without any of
  the symmetry machinery).

An element whose atom does not converge, or whose recipe cannot be run, is
left out of the file and listed with the reason. It is never filled in from
another route.

Correlated sets
---------------

Definition
~~~~~~~~~~

For each element, in the primitive set of the uncorrelated set augmented with
correlating functions (an even-tempered window around each valence shell, for
every angular momentum up to two above the valence):

1. The reference orbitals are the shells of ``aambs``: the term-averaged SCF
   orbitals of their primitives.
2. The valence electrons are correlated out of one determinant of the ground
   term built from them -- UCCSD, which is full CI for two electrons -- with
   the chemical core frozen, and the one-particle density formed.
3. It is averaged over rotations: the ``m``-average within each ``l``, which
   for a state inside one term is the average over the term's ``M_L``
   components.
4. Each ``l`` block is diagonalised. The natural shells with the largest
   occupations, as many per ``l`` as the minimal basis has valence shells, are
   the correlated minimal basis: a minimal atomic-natural-orbital contraction
   over the AAMBS primitives. The core shells are the reference's, unchanged,
   so the core/valence split is the uncorrelated one.
5. The next natural shell for every ``l`` up to one above the valence is the
   *atomic correlating basis*, written to the companion file: ``3s 3p 3d`` for
   B-Ne, ``4s 4p 3d`` for Al-Ar, ``2s 2p`` for He.

This is the atomic natural orbital construction of Almlof and Taylor (1987)
and of Widmark, Malmqvist and Roos (1990), cut at the minimal basis and with
one more shell kept for a different purpose than theirs: not to span the
correlation energy, but to give a molecule's correlating orbitals an atom to
belong to.

What the measurements said, and what was shipped because of them
(``basis_sets/aambs/PROVENANCE.md`` has the numbers):

* **Step 4 buys almost nothing.** The dominant natural shells differ from the
  SCF shells by :math:`4\times10^{-6}` to :math:`2.4\times10^{-3}` in one
  minus squared overlap, less than the choice of terms moves them, and change
  nothing measurable in a molecule. So two sets are shipped: ``caambs`` takes
  step 4; ``caambs-scf`` keeps the ``aambs`` valence shells (step 4 skipped,
  the correlating shells made orthogonal to them), which gives one minimal
  basis for a Hartree-Fock and a correlated analysis of the same molecule.
* **Step 5 is the part worth having.** After the minimal shells the natural
  occupations fall by a factor of 7 to 25 before the next tier, so "one more
  shell per ``l``" is a definition and not a threshold, and minimal plus that
  tier spans 94-96 % of the weakly occupied part of a molecular CCSD density
  against 36-62 % for the minimal basis alone.
* **The core must be frozen.** Correlating it interleaves core-correlating
  shells with the valence-correlating ones.
* **One valence electron gives nothing.** H, Li and Na have no valence
  correlation and so no correlating shell; they are in the minimal file and
  absent from the companion, and the analysis says so atom by atom.
* **Past argon is not attempted.** The primitives stop being even-tempered,
  and the transition metals need multi-term references that one determinant
  cannot represent.

What the densities can come from
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

======================  =========================  ===========================================
route                   where                      standing
======================  =========================  ===========================================
frozen-core FCI         generator, PySCF           exact; the reference for few valence electrons
CCSD (lambda density)   generator, PySCF           size-extensive; open shells as UCCSD on one
                                                   component, made spherical by step 3
CISD from the term      generator, PySCF           variational, not size-extensive; fine for
average                                            one atom, the model the brief asked for
CASSCF / ORMAS          program, molecules         one- and two-particle densities; the route
                                                   that feeds the energy resolution
RI-MP2, relaxed         program, molecules         one-particle only; closed shells; the
                                                   practical route for a large molecule
coupled cluster         program, molecules         densities exist for the RI-CCSD gradient and
                                                   are not exposed to analyses -- refused
NEVPT2                  program, molecules         no density -- refused
======================  =========================  ===========================================

The atomic and molecular levels need not be the same method to be *balanced*;
they need to recover the same kind of correlation. The set's provenance names
the atomic route so that a study can state what it compared.

The molecular side
~~~~~~~~~~~~~~~~~~

A correlated molecular density is diagonal in its natural orbitals, with
occupations that are no longer two and zero. The analysis already accepts
that (``occupations`` in ``run_quao_analysis``): the strongly occupied natural
orbitals stand in for the occupied orbitals, the valence-virtual orbitals are
recovered from the rest by the usual singular value decomposition against the
minimal basis, and the density is projected on the resulting valence space.
What is outside that space was reported as one number and dropped.

``mqc_czt_correlating`` assigns it to atoms when the minimal basis names a
correlating basis:

1. the *external* space is the orthogonal complement of the core and
   valence-internal orbitals within the molecular orbital space;
2. the part of it closest to the correlating shells of all atoms is selected
   by a singular value decomposition, exactly as valence-virtual orbitals are
   selected against the minimal shells;
3. each atom claims, within that part, the orbitals closest to its own
   correlating shells; the claims are orthogonalised symmetrically.

The result is an orthonormal set of quasi-atomic correlating orbitals, one
atom each, and three numbers that add up to the electron count: electrons in
the quasi-atomic orbitals, in the correlating orbitals, and in neither. The
last is the diagnostic the definition is judged by.

How the valence space is chosen for a dynamically correlated wave function is
`Open decisions`_, item 3. Which molecular densities reach the analysis:

* CASSCF, CASCI and ORMAS wave functions, as before;
* the relaxed RI-MP2 density, when ``properties.density`` is ``"relaxed"``:
  the bonding analysis then runs on its natural orbitals instead of the
  reference's. No energy resolution -- there is no two-particle density -- and
  asking for one is refused by name.

Using a set
-----------

.. code-block:: json

   "properties": {
     "bonding_analysis": {
       "type": "gms_quao",
       "minimal_basis": "aambs-x2c"
     }
   }

``minimal_basis`` is the stem of a file under ``basis_sets/aambs/``; absent
means ``aambs``. The schema refuses a value that could not be a file stem, and
``mqc_aambs`` refuses a set with no file, or an element the set does not hold,
naming both.

Scalar relativity
~~~~~~~~~~~~~~~~~

The bonding analysis used to be refused outright under
``model.relativistic: "sfx2c1e"``, because it took the kinetic energy to be
the non-relativistic operator. Three things had to be true for it to run, and
the first two now are:

1. *A free-atom basis from the same Hamiltonian.* The set's ``relativistic``
   field is compared with the molecule's and a mismatch refused either way.

2. *The kinetic energy of the picture the orbitals are in.* The X2C core
   Hamiltonian is :math:`R^\dagger L R` with
   :math:`L = V + TX + X^\dagger T + X^\dagger(W/4c^2 - T)X`. The terms that
   carry the nuclear potential and the rest separate cleanly,

   .. math::

      h^{\mathrm{X2C}} = T^{\mathrm{X2C}} + V^{\mathrm{X2C}}, \qquad
      T^{\mathrm{X2C}} = R^\dagger\,(TX + X^\dagger T - X^\dagger T X)\,R, \qquad
      V^{\mathrm{X2C}} = R^\dagger\,(V + X^\dagger W X/4c^2)\,R

   and they are the expectation values of the Dirac kinetic energy (rest
   energy removed) and of the nuclear attraction. ``apply_sfx2c1e`` stores
   the first as ``mol%relativistic_kinetic`` and the kinetic bond orders use
   it. For the 1s state of Zn\ :sup:`29+` it gives the closed-form Dirac
   values, where the non-relativistic operator on the same state is 26
   hartree too high.

3. *The nuclear attraction nucleus by nucleus.* The energy resolution needs
   :math:`V_A^{\mathrm{X2C}} = R^\dagger(V_A + X^\dagger W_A X/4c^2)R`, which
   is well defined -- :math:`V` and :math:`W` are sums over nuclei and
   :math:`X`, :math:`R` are fixed -- but needs :math:`W_A` and the decoupling
   matrices kept. It is not built. ``energy_decomposition`` and
   ``no_sharing`` are refused by name under X2C; the orbitals, populations,
   bond orders and kinetic bond orders run.

Free atoms for the energy of formation
--------------------------------------

The energy-of-formation table takes its free atoms from an unrestricted
Hartree-Fock calculation at Hund's ground state, which is unbalanced against a
multiconfigurational molecule. The atom a set was generated from is the
balanced reference, and it travels with the set: ``free_atom`` on each element
carries its term and energy, and its kinetic and potential parts where they
were split; the orbitals are the set's own shells. The interface for the energy
resolution is ``aambs_free_atom(atomic_number, atom, error, set)``, which
returns that block for the set in use and says when a set records none, as the
transcribed table does not. It is deliberately not
wired into ``mqc_czt_ieda`` here: the split of adaptation into configurational
promotion, orbital modification and exclusion (eqs 5.16-5.21 of the 2025
paper) and the molecule-adapted atomic orbitals are being added on another
branch, and the free atom is theirs to plug in.

Refusals
--------

By name, in the schema or at the point of use, never approximated:

* a ``minimal_basis`` that is not a file stem; a set with no file; an element
  the set does not hold (including one left out because its atom did not
  converge);
* a set made with a different one-electron Hamiltonian than the molecule;
* the energy resolution under sf-X2C-1e;
* the energy resolution on a relaxed MP2 density;
* an analysis of a coupled-cluster or NEVPT2 density;
* a molecular basis with fewer functions outside the minimal-basis span than
  the correlating shells ask for (reported, and the rest of the analysis
  stands);
* in the generators: a correlated set for an element with one valence electron
  or past argon; an element whose atom does not converge.

Not refused, and worth knowing: an atom whose element the correlating basis
does not hold is kept as a centre with no correlating functions and listed as
such, because the alternative is to refuse every hydride.

Validation plan
---------------

Generator
   The acceptance checks above, per set, recorded in ``PROVENANCE.md``.

Program
   ``test_mqc_aambs`` (set selection and refusals, counts and metadata of
   every shipped set), ``test_mqc_czt_x2c`` (the kinetic part against the
   Dirac closed form and against the same split in PySCF's integrals),
   ``test_mqc_json_reader`` (the keyword), ``test_mqc_correlating`` (the
   quasi-atomic correlating orbitals), and validation decks generated by
   ``tools/cpu_validation/gen_cpu_validation.py`` that pin the bonding tables
   with each set.

Reproduction and study campaign
   In the order it should be run; each item names what it is checked against
   and where it stands.

   1. *Regeneration*: ``aambs-nr`` against the transcribed table, Z = 1-54.
      **Done.** Fifty elements to the table's own precision; Zn, Cd and Xe
      differ by design, Ru is not reproduced. ``PROVENANCE.md`` has the table.
   2. *Sanity*: the bonding tables of a few molecules with each set against
      the transcribed one. **Done** for water, HCl, HBr, N\ :sub:`2`; five
      validation decks pin them.
   3. *CuCl, ScF, NiSi* (2017 paper, Figures 1-3): occupations and bond orders
      of the oriented quasi-atomic orbitals with and without the ``np`` shell.
      **CuCl reproduced** to the paper's printed digits (bond orders 0.762,
      0.307, 0.400, 0.400 against 0.76, 0.31, 0.40, 0.40) at RHF/cc-pVTZ under
      sf-X2C-1e, and pinned as a validation deck. **ScF reproduced in kind**:
      every bond order 0.03-0.05 above the paper's, the gain from the 4p shell
      the same; cause not found. **NiSi not attempted**: it needs a CASSCF
      wave function and the multiconfigurational methods are refused under
      sf-X2C-1e, because they build their own molecules. Lifting that is the
      prerequisite.
   4. *Ethane* (2025 paper, Tables 2-4): full-valence CAS(14,14) is
      11,778,624 determinants; the machinery is to be verified first on a
      molecule whose full valence space fits comfortably (H\ :sub:`2`,
      LiH, CH\ :sub:`2`, N\ :sub:`2` at CAS(10,8)) and the same basis family.
      Depends on the adaptation split from the other branch. **Not started.**
   5. *What drives the bond*: H\ :sub:`2`\ :sup:`+`, H\ :sub:`2`,
      N\ :sub:`2`, F\ :sub:`2`, C\ :sub:`2`, a charge-shift bond, a
      three-electron bond (He\ :sub:`2`\ :sup:`+`), a hydrogen bond
      ((H\ :sub:`2`\ O)\ :sub:`2`), along the dissociation coordinate, with
      kinetic and potential parts separately and the virial ratio at each
      point. Full-valence CASSCF first; then with dynamic correlation through
      ``caambs`` where it changes the answer (F\ :sub:`2`). **Not started.**
      Two things it needs that do not exist: the bonding analysis is closed
      shell only, so H\ :sub:`2`\ :sup:`+` and He\ :sub:`2`\ :sup:`+` are
      refused today; and the free atoms in the energy of formation are still
      unrestricted Hartree-Fock ones, where the sets now carry the
      term-correct atom for the other branch to use.

Attribution
-----------

The method, in the order it was developed:

* K. Ruedenberg, *Rev. Mod. Phys.* **34**, 326 (1962) -- the kinetic origin of
  covalent binding.
* M. W. Schmidt and K. Ruedenberg, *J. Chem. Phys.* **71**, 3951 (1979) --
  even-tempered exponents.
* W. C. Lu, C. Z. Wang, M. W. Schmidt, L. Bytautas, K. M. Ho and
  K. Ruedenberg, *J. Chem. Phys.* **120**, 2629 (2004) -- molecule-intrinsic
  minimal basis sets from free-atom orbitals.
* J. Ivanic, G. J. Atchity and K. Ruedenberg, *Theor. Chem. Acc.* **120**, 281
  (2008) -- oriented quasi-atomic orbitals.
* A. C. West, M. W. Schmidt, M. S. Gordon and K. Ruedenberg, *J. Chem. Phys.*
  **139**, 234107 (2013); *J. Phys. Chem. A* **119**, 10360 (2015) --
  quasi-atomic, bonding and correlating orbitals.
* M. W. Schmidt, E. A. Hull and T. L. Windus, *J. Phys. Chem. A* **119**,
  10408 (2015) -- valence virtual orbitals and the tabulated AAMBS.
* G. Schoendorff, A. C. West, M. W. Schmidt, K. Ruedenberg, A. K. Wilson and
  M. S. Gordon, *J. Phys. Chem. A* **121**, 3588 (2017) -- relativistic
  full-valence AAMBS for Li-Xe; the recipe the generator follows.
* G. Schoendorff, M. W. Schmidt, K. Ruedenberg and M. S. Gordon,
  *J. Phys. Chem. A* **123**, 5242 (2019) -- Cs-Rn.
* D. Del Angel Cruz, M. S. Gordon and K. Ruedenberg, *J. Am. Chem. Soc.*
  **147**, 42262 (2025) -- the intrinsic energy decomposition analysis.

Around it:

* S. Huzinaga and B. Miguel, *Chem. Phys. Lett.* **175**, 289 (1990);
  S. Huzinaga and M. Klobukowski, *Chem. Phys. Lett.* **212**, 260 (1993) --
  well-tempered exponents.
* J. Ivanic, *J. Chem. Phys.* **119**, 9364 (2003) -- ORMAS.
* J. Almlof and P. R. Taylor, *J. Chem. Phys.* **86**, 4070 (1987);
  P.-O. Widmark, P.-A. Malmqvist and B. O. Roos, *Theor. Chim. Acta* **77**,
  291 (1990) -- atomic natural orbital contractions.
* G. M. J. Barca *et al.*, *J. Chem. Phys.* **152**, 154102 (2020) -- GAMESS,
  from which ``aambs.json`` was transcribed with permission, and against which
  the regenerated set is checked.
* Q. Sun *et al.*, *J. Chem. Phys.* **153**, 024109 (2020) -- PySCF, which the
  generator runs on.

Open decisions
--------------

Each was a real choice. What was chosen is recorded so that it can be
overruled; none is irreversible, because a set is a file and a new choice is a
new file.

1. **Generate in PySCF or in the program.** *Decided by the owner: PySCF.*

   In the program: one code base, the atom available at run time for a
   balanced energy of formation, no Python dependency to regenerate. It needs
   a term-resolved atomic MCSCF that does not exist -- state averaging there
   is singlets only, and nothing ties the radial parts of a shell together --
   so several thousand lines before the first number. In PySCF: the engine is
   a few hundred lines on tested integrals and a tested optimiser, and the
   sets exist now. *Given up:* the program cannot regenerate or extend a set
   by itself, and the free atom reaches it as numbers in a file rather than as
   something it can recompute in another basis; a second, independent
   implementation to check PySCF against.

2. **Reuse the molecular MCSCF on one atom, or write a radial solver** (moot
   after item 1, recorded because it will come back if item 1 is reopened).

   The molecular code would need state averaging beyond singlets, ORMAS with
   several states, term selection and symmetry-restricted rotations -- deep
   changes to a 1700-line optimiser to make it do something it is not for. A
   solver over per-``l`` radial blocks, with the dense CI above and integrals
   from libfint on a one-atom molecule, is smaller and exact: the mean field
   of a spherical density reduces to radial supermatrices of about a million
   numbers for xenon, and only the active two-particle term needs the full
   integrals. *Recommended if reopened:* the radial solver, reusing the
   determinant and rotation utilities and nothing of the molecular optimiser.

3. **The valence space of a dynamically correlated molecule.** *Chosen:* the
   strongly occupied natural orbitals (as many as the reference has occupied
   orbitals) kept exactly, plus valence-virtual orbitals from the remaining
   natural orbitals by SVD against the minimal basis -- the existing
   construction, fed natural orbitals.

   Alternatives: (a) the reference determinant's valence space, with the
   correlated density projected on it -- simplest, but the quasi-atomic
   orbitals then ignore how correlation reshapes the occupied space; (b) the
   leading ``n_mbs`` natural orbitals by occupation -- wave-function-defined,
   but in a large basis the weakly occupied valence antibonding orbitals and
   the first correlating orbitals interleave by occupation, and the space
   stops resembling atoms; (c) a full-valence CASSCF first and dynamic
   correlation on top -- the cleanest conceptually and the paper's own
   starting point, but it limits the analysis to molecules whose full valence
   space can be solved. The chosen route degrades gracefully: for a CASSCF
   wave function it is what the analysis already does.

4. **sf-X2C-1e standing in for IOTC.** *Chosen:* use it and say so.

   Both decouple the one-electron Dirac Hamiltonian exactly and neglect the
   two-electron picture change. Implementing IOTC only to match the paper's
   name would add a second relativistic Hamiltonian to maintain with no
   difference a bonding analysis could see. *Cost:* numbers will not match the
   paper's GAMESS tables digit for digit; the relativistic GAMESS table
   (``aambsrel``) is therefore a comparison, not a reference, for
   ``aambs-x2c``.

5. **The canonicalisation that defines the core/valence labels.** *Chosen:*
   per element in the recipe; ``aambs-nr`` reproduces GAMESS's choice element
   by element, every other set uses ``average`` throughout.

   One convention for every element is the principled choice and ``average``
   is the one that exists for any wave function. Reproducing GAMESS's mixture
   in the new sets would carry an accident of which program module ran which
   atom into sets that have no table to agree with. *Cost:* for the seven
   ROHF elements the regenerated and the new sets differ in how closed shells
   of one ``l`` are divided, at the :math:`10^{-5}` level in squared overlap;
   the spaces are identical.

6. **How generated sets are named, stored and selected.** *Chosen:* one file
   per set under ``basis_sets/aambs/``, selected by file stem through
   ``properties.bonding_analysis.minimal_basis``, the default unchanged.

   Alternatives: an enumerated keyword (``"relativistic": true``) -- cannot
   name a set someone generates; a path -- makes a deck depend on the machine;
   several sets in one file -- breaks the Basis Set Exchange schema every
   other reader relies on. Correlating shells go in a companion file for the
   same reason.

7. **The definition of the correlated set, and the densities it rests on.**
   *Chosen, on the evidence of a prototype study:* frozen-core UCCSD on the
   ground term, rotationally averaged, natural shells; ``caambs`` takes the
   dominant natural shells as its valence shells and adds the first tier of
   correlating shells, ``caambs-scf`` adds the same tier to the ``aambs``
   valence shells unchanged.

   The owner asked for correlation built into the minimal orbitals, and that
   object is ``caambs``. The study found it differs from ``aambs`` by
   :math:`10^{-5}` to :math:`10^{-3}` and changes nothing systematic in a
   molecule, while the correlating shell changes a great deal. *Which of the
   two carries the unsuffixed name was decided by the owner*: the natural
   shells, since they and the correlating shells are then the natural
   orbitals of one atomic density. ``caambs-scf`` is kept for the case the
   study argued for -- a minimal basis that does not change with the level
   of theory, so that a difference between two analyses is the wave
   function's.

   Alternatives considered: optimising the minimal shells variationally for a
   correlated energy (an auxiliary problem with no unique answer once the
   basis is minimal); natural orbitals of a full-valence MCSCF only (static
   correlation, which a minimal active space already describes, and none of
   the dynamic correlation the set is for); state-specific instead of
   term-averaged densities (not spherical); an unrelaxed MP2 density (differs
   from CISD, CCSD and full CI by :math:`10^{-3}` to :math:`10^{-2}` in the
   correlating shells, where those three agree to :math:`4\times10^{-4}`);
   correlating the core (the first correlating shell is then a core one);
   anions for the one-electron atoms (the anion's dominant orbital is 15 %
   away from the neutral atom's). *Left open:* correlating shells for H, Li
   and Na -- the one-centre block of the homonuclear diatomic works for
   hydrogen and is not a free-atom quantity; a second tier, which no clean
   gap separates; anything past argon.

8. **Which systems the campaign runs first, and at what level.** *Chosen:*
   the order under `Validation plan`_: regeneration, sanity, the three
   diatomics of the 2017 paper, then the discriminating systems at
   full-valence CASSCF in a polarised triple-zeta basis along the dissociation
   coordinate, then dynamic correlation where it changes the picture. Ethane
   at the paper's level waits for the adaptation split and for a machine with
   room for 11.8 million determinants and the integrals beside them.
