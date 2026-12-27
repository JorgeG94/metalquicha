Composite energies
==================

A composite method, in the family of G3 and ccCA, adds up several affordable
calculations to approach one that is not: coupled cluster with every electron
correlated, at the basis set limit. ``"driver": "Composite"`` runs such a
recipe from one deck, using only RI-MP2 and RI-CCSD(T) for the correlation:

1. optimize the geometry with RI-MP2;
2. take harmonic frequencies there, for the zero-point and thermal corrections;
3. compute the single points below at that geometry, and add them up.

.. code-block:: json

   {
     "schema": {"name": "mqc-frag", "version": "1.0"},
     "model": {"method": "ri-mp2", "basis": "cc-pvtz"},
     "driver": "Composite",
     "molecules": [{"xyz": "water.xyz",
                    "molecular_charge": 0, "molecular_multiplicity": 1}],
     "keywords": {
       "composite": {"symmetry_number": 2}
     }
   }

``model`` is the level of steps 1 and 2. Its method has to be ``ri-mp2``; the
basis defaults to ``cc-pvtz``. Step 1 needs a build with the optimizer
(``-DMQC_ENABLE_DLFIND=ON``, see :doc:`geometry_optimization`), or
``"optimize": false`` and a geometry that is already the minimum at that level.

Run it on one MPI rank and give it threads (``OMP_NUM_THREADS``). The molecule is
taken whole and its Hessian is analytic, so there is nothing to share between
ranks, and more than one is refused.

The energy
----------

.. math::

   E = E_\mathrm{HF}^\infty + E_\mathrm{RI\text{-}MP2}^\infty
     + \left[ E_\mathrm{RI\text{-}CCSD(T)} - E_\mathrm{RI\text{-}MP2} \right]_\mathrm{small}
     + \left[ E_\mathrm{RI\text{-}MP2}^\mathrm{all} -
              E_\mathrm{RI\text{-}MP2}^\mathrm{frozen\ core} \right]_\mathrm{core\text{-}valence}

The correlation terms are correlation energies, with the core frozen except
where it says otherwise. Each uses the ``-rifit`` set that belongs to its
orbital basis, over an exact Hartree-Fock reference.

The two limits are extrapolated from the pair ``cbs_basis``, whose cardinal
numbers are :math:`L`:

.. math::

   E_\mathrm{HF}(L) &= E_\mathrm{HF}^\infty + A\,(L+1)\,e^{-9\sqrt{L}} \\
   E_\mathrm{corr}(L) &= E_\mathrm{corr}^\infty + B\,L^{-3}

the first from Karton and Martin [KartonMartin2006]_, the second from Halkier
and co-workers [Halkier1998]_.

This is not G3, and not ccCA either. It has G3's shape, without
G3's basis sets and without its *higher level correction*, a term fitted to
experiment. Nothing here is fitted, so no published error bar for G3 or
ccCA applies. There is also no relativistic term and no spin-orbit term, which
ccCA has.

Keywords
--------

``keywords.composite``, every key optional:

.. list-table::
   :header-rows: 1
   :widths: 28 30 42

   * - Key
     - Default
     - Meaning
   * - ``optimize``
     - ``true``
     - Optimize the geometry first. ``keywords.optimization`` applies
   * - ``frequencies``
     - ``true``
     - Compute the zero-point and thermal corrections. ``keywords.hessian``
       gives the temperature and the pressure
   * - ``frequency_scale``
     - ``1.0``
     - Multiplies every harmonic frequency before the corrections are taken
   * - ``symmetry_number``
     - ``1``
     - Rotational symmetry number, for the entropy. It is not detected
   * - ``cbs_basis``
     - ``["aug-cc-pvtz", "aug-cc-pvqz"]``
     - The pair to extrapolate, smaller first: two consecutive members of
       cc-pVXZ or of aug-cc-pVXZ
   * - ``cc_basis``
     - ``"cc-pvtz"``
     - Where RI-CCSD(T) is compared with RI-MP2
   * - ``core_valence``
     - ``true``
     - Include the core-valence term
   * - ``core_valence_basis``
     - ``"aug-cc-pwcvtz"``
     - Basis of the core-valence term. Hydrogen and helium, which these sets
       leave out, take the aug-cc-pVTZ functions

**Set the frequency scale.** Harmonic RI-MP2 zero-point energies are too large
by a few percent. The program ships no factor of its own: the default of 1.0
leaves the frequencies as they are, and the report warns about it. Take one
from a published table for MP2 in the basis of ``model``.

The basis sets have to cover the molecule, orbital and fitting set both, and
this is checked before the first step. The aug-cc-pwCVTZ set as shipped has no
lithium, beryllium, sodium or magnesium; ``"core_valence": false`` or another
``core_valence_basis`` is the way round that. Lithium and sodium have no
aug-cc-pVXZ fitting set either, so they are refused with the default pair.

What is refused
---------------

- **Open shells.** There is no unrestricted RI-CCSD(T) here. Most atoms are
  open shells, so an atomization energy or a heat of formation from one
  cannot be had yet; reaction energies between closed-shell molecules can.
- Fragmented and periodic systems, continuum solvent, effective core
  potentials, relativistic Hamiltonians and quantum nuclei.
- A fitted or COSX Hartree-Fock reference, spin-scaled or local MP2.
- ``properties``. Several wave functions are computed, and none of them is that
  of the composite energy.

Output
------

``total_energy`` in ``output_<name>.json`` is the composite *electronic* energy.
Everything else is under ``composite``: each term with the energies it came
from, the geometry used, and with frequencies the zero-point energy,
``energy_0k``, ``energy``, ``enthalpy`` and ``gibbs_energy``, all absolute, in
Hartree. The frequencies listed are the unscaled ones.

.. [KartonMartin2006] A. Karton and J. M. L. Martin, *Theor. Chem. Acc.* **115**,
   330 (2006).
.. [Halkier1998] A. Halkier, T. Helgaker, P. Jorgensen, W. Klopper, H. Koch,
   J. Olsen and A. K. Wilson, *Chem. Phys. Lett.* **286**, 243 (1998).
