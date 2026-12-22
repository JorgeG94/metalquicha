DLPNO-MP2: local MP2 for large molecules
========================================

Canonical RI-MP2 correlates every pair of occupied orbitals in the whole
virtual space, and its cost grows with the fifth power of the molecule.
``dlpno-mp2`` localises the occupied orbitals, gives each pair of them a small
virtual space of its own, and leaves out what is too far apart to matter
[Pinski2015]_. Its cost grows close to linearly once the molecule is larger
than one pair's domain. What it leaves out is set by thresholds, and with all
of them at zero it is canonical RI-MP2.

.. code-block:: json

   {
     "schema": {"name": "mqc-frag", "version": "1.0"},
     "model": {
       "method": "dlpno-mp2",
       "basis": "cc-pvdz",
       "aux_basis": "def2-universal-jkfit"
     },
     "driver": "Energy",
     "molecules": [{"xyz": "molecule.xyz",
                    "molecular_charge": 0, "molecular_multiplicity": 1}],
     "keywords": {
       "scf": {"density_fitting": true, "exchange": "cosx"},
       "correlation": {
         "aux_basis": "cc-pvdz-rifit",
         "local": {"accuracy": "normal"}
       }
     }
   }

The reference is the expensive half of a large run, so the deck above takes it
through :doc:`rijcosx`. An exact reference works too: then
``model.aux_basis`` is the correlation fitting set, and neither ``scf`` nor
``correlation`` has to appear at all.

What it computes
----------------

1. **Localised orbitals.** The correlated occupied orbitals, by the Boys
   criterion or as intrinsic bond orbitals. Core orbitals, when they are
   correlated, are localised apart from the valence.
2. **Projected atomic orbitals.** The virtual space is spanned by the atomic
   basis functions with their occupied part projected out, which are as local
   as the basis functions were.
3. **Domains.** Each orbital takes the projected orbitals of the atoms it
   overlaps, and the fitting functions of the atoms it has charge on. A pair
   has the domains of both its orbitals.
4. **Distant pairs.** A pair whose orbitals neither overlap nor have a
   sizeable dipole-dipole interaction energy is not correlated, and that energy
   stands in for it.
5. **Pair natural orbitals.** Each pair's first amplitudes give it a density,
   whose eigenvectors with an occupation above a threshold are the pair's
   virtual orbitals: about twenty of them in cc-pVDZ, whatever the size of the
   molecule. The energy the discarded ones carried in the first amplitudes is
   added back.
6. **Amplitude equations.** Localised orbitals are not eigenfunctions of the
   Fock operator, so the pairs are coupled and the amplitudes are iterated.

Only the three-centre integrals some pair will use are kept.

The settings
------------

All under ``keywords.correlation.local``, all optional:

.. list-table::
   :header-rows: 1
   :widths: 26 14 60

   * - Key
     - Default
     - What it does
   * - ``accuracy``
     - ``"normal"``
     - ``"loose"``, ``"normal"``, ``"tight"`` or ``"exact"``: sets every
       threshold below. A threshold given beside it wins
   * - ``localization``
     - ``"boys"``
     - ``"boys"`` or ``"ibo"``. A Boys localisation that does not converge
       says so in a warning, and the energy then depends a little on where it
       stopped
   * - ``pno_threshold``
     - 1e-8
     - Occupation at or below which a natural orbital is dropped. A pair with a
       core orbital uses a hundredth of it. **The setting that matters most**
   * - ``domain_threshold``
     - 1e-2
     - Overlap of an orbital with a projected atomic orbital above which the
       atom joins the orbital's domain
   * - ``fitting_threshold``
     - 1e-3
     - Mulliken charge of an orbital on an atom above which the atom's fitting
       functions are used
   * - ``pair_threshold``
     - 1e-6
     - Dipole interaction energy, in hartree, below which a pair may be
       dropped
   * - ``pair_overlap_threshold``
     - 1e-5
     - Overlap of the two orbitals below which a pair may be dropped. Both have
       to be small
   * - ``fock_threshold``
     - 1e-5
     - Occupied Fock matrix elements at or below this couple no pairs
   * - ``integral_threshold``
     - 1e-10
     - Bound below which a block of three-centre integrals is skipped
   * - ``convergence``
     - 1e-7
     - Largest residual at convergence, in hartree
   * - ``max_iter``
     - 50
     - Iterations allowed; running out is an error, not a warning

``loose`` is ``pno_threshold`` 1e-7 and ``domain_threshold`` 2e-2; ``tight`` is
1e-9 and 5e-3 with ``pair_threshold`` 1e-7; ``exact`` puts every threshold at
zero, and is there to check against canonical RI-MP2, not to be used.

The frozen core, spin-component scaling and the choice of a separate fitting
set are the ones every correlated method has: ``freeze_core``,
``n_frozen_core``, ``scs``, ``scs_ss``, ``scs_os`` and ``aux_basis`` under
``keywords.correlation``.

Double hybrids
--------------

A double hybrid takes its second-order term the same way when the deck has a
``local`` block, empty or not:

.. code-block:: json

   {
     "model": {"method": "dft", "functional": "b2plyp",
               "basis": "def2-tzvp", "aux_basis": "def2-universal-jkfit"},
     "keywords": {
       "scf": {"density_fitting": true, "exchange": "cosx"},
       "correlation": {"aux_basis": "def2-tzvp-rifit", "local": {}}
     }
   }

A ``local`` block for a functional with no second-order term is refused.

How accurate it is
------------------

What the approximations cost against canonical RI-MP2 with the same fitting
set, in cc-pVDZ with a frozen core. The errors add up with the size of the
molecule, so the percentage of the correlation energy is the number to carry
over to another one:

.. list-table::
   :header-rows: 1

   * - Molecule
     - ``loose``
     - ``normal``
     - ``tight``
   * - Methanol
     - 0.16 mE\ :sub:`h` (0.05%)
     - 0.04 mE\ :sub:`h` (0.01%)
     - 0.02 mE\ :sub:`h` (0.005%)
   * - (H\ :sub:`2`\ O)\ :sub:`16`
     - 2.31 mE\ :sub:`h` (0.07%)
     - 0.80 mE\ :sub:`h` (0.02%)
     - 0.47 mE\ :sub:`h` (0.01%)
   * - C\ :sub:`16`\ H\ :sub:`34`
     - 6.05 mE\ :sub:`h` (0.26%)
     - 1.56 mE\ :sub:`h` (0.07%)
     - 0.46 mE\ :sub:`h` (0.02%)

Nearly all of it is one sign, too little correlation, so it largely cancels
between similar molecules and does not between very different ones. Psi4 1.11's
DLPNO-MP2 on the same methanol misses by 0.15, 0.03 and 0.01 mE\ :sub:`h` at
its own three settings.

At ``exact`` the two agree to 1e-10 hartree or better, which the test suite
holds for Boys and intrinsic bond orbitals, with and without a frozen core, and
over exact, fitted and chain-of-spheres references.

How fast it is
--------------

Seconds in the correlation step alone, after the reference, on four cores in
cc-pVDZ with ``normal`` thresholds, each the mean of at least two runs. Memory
is the largest the process held during that step:

.. list-table::
   :header-rows: 1

   * - Molecule
     - ``ri-mp2``
     - ``dlpno-mp2``
     - ``ri-mp2`` memory
     - ``dlpno-mp2`` memory
   * - C\ :sub:`8`\ H\ :sub:`18`
     - 0.4
     - 1.8
     - 
     - 
   * - C\ :sub:`16`\ H\ :sub:`34`
     - 4.7
     - 8.7
     - 0.48 GB
     - 0.37 GB
   * - C\ :sub:`24`\ H\ :sub:`50`
     - 22
     - 21
     - 1.3 GB
     - 0.6 GB
   * - C\ :sub:`32`\ H\ :sub:`66`
     - 78
     - 28
     - 2.8 GB
     - 0.8 GB
   * - C\ :sub:`40`\ H\ :sub:`82`
     - 215
     - 41
     - 5.3 GB
     - 1.1 GB
   * - (H\ :sub:`2`\ O)\ :sub:`8`
     - 0.3
     - 1.3
     - 
     - 
   * - (H\ :sub:`2`\ O)\ :sub:`16`
     - 4.8
     - 8.2
     - 
     - 
   * - (H\ :sub:`2`\ O)\ :sub:`27`
     - 56
     - 35
     - 
     - 
   * - (H\ :sub:`2`\ O)\ :sub:`40`
     - 313
     - 81
     - 
     - 

The canonical step grows as the power 4.4 of the length over the last three
alkanes and the local one as the power 1.3. Compact clusters are harder than
chains, because every orbital has more neighbours: from 27 to 40 waters the
powers are 4.4 and 2.1.

**Below about twenty heavy atoms canonical RI-MP2 is faster**, by a factor of
four on the smallest here. Use this method above that, or where the canonical
fitted tensor does not fit in memory. In cc-pVTZ the crossover is in the same
place: 39 s against 54 s for C\ :sub:`16`\ H\ :sub:`34`, and 99 s against 80 s for
C\ :sub:`20`\ H\ :sub:`42`.

The reference is usually the larger cost, and none of this changes it: for
C\ :sub:`40`\ H\ :sub:`82` over RIJCOSX it is about 200 s and 5.5 GB, which
is then the peak of the whole run whichever correlation follows.

What it does not do
-------------------

Each of these is refused by name rather than run some other way:

* gradients, Hessians, optimisations, and what is built on a relaxed density:
  natural orbitals and ``properties.density: "relaxed"``;
* open shells;
* fragments: MBE, GMBE, FMO and EFMO. Each fragment would choose its own
  domains, and those choices do not cancel between a fragment and the terms it
  is subtracted from;
* the continuum (``keywords.pcm``) and Fukui functions;
* effective core potentials, which have not been validated;
* the cuEST and terco backends;
* a local coupled cluster. There is none.

Threads share the pairs and MPI ranks do not, so one molecule on more than one
rank is refused too.

References
----------

.. [Pinski2015] P. Pinski, C. Riplinger, E. F. Valeev and F. Neese,
   *J. Chem. Phys.* **143**, 034108 (2015),
   doi:`10.1063/1.4926879 <https://doi.org/10.1063/1.4926879>`_.
