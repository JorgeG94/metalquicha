=========================
Electric field gradients
=========================

A nucleus with a spin of one or more is not spherical: it has an electric
quadrupole moment, which couples to the gradient of the electric field the
electrons and the other nuclei make at it. The coupling constant is what a
spectrum of :sup:`2`\ H, :sup:`14`\ N or :sup:`17`\ O measures, in the solid
directly and in solution through the relaxation it drives. Ask for it with

.. code-block:: json

   "model": {"method": "dft", "functional": "b3lyp", "basis": "cc-pVTZ"},
   "driver": "Energy",
   "properties": {"electric_field_gradient": {}}

``properties.electric_field_gradient`` is a request by its presence and takes
no settings. The driver is ``Energy`` or ``Gradient``.

What is computed
----------------

The second derivative of the electrostatic potential at each nucleus,

.. math::

   V_{ab}(A) = \sum_{B \ne A} Z_B\, \frac{3 R_a R_b - \delta_{ab} R^2}{R^5}
             - \int \rho(\mathbf{r})\, \frac{3 r_a r_b - \delta_{ab} r^2}{r^5}\, d\mathbf{r}

with :math:`\mathbf{R}` and :math:`\mathbf{r}` measured from the nucleus. It
is an expectation value of the density: nothing is solved, and it costs one
integral per nucleus. The tensor is symmetric and traceless.

From it, for each nucleus:

- the **principal values** :math:`V_{xx}`, :math:`V_{yy}`, :math:`V_{zz}`,
  ordered :math:`|V_{zz}| \ge |V_{yy}| \ge |V_{xx}|`;
- the **asymmetry** :math:`\eta = (V_{xx} - V_{yy})/V_{zz}`, between zero for
  an axial gradient and one;
- the **quadrupole coupling constant** :math:`C_Q = e Q V_{zz}/h` in MHz, for
  the element's quadrupolar isotope: 234.9647 MHz for one atomic unit of
  gradient at a nucleus of one barn.

It runs for closed-shell Hartree-Fock and Kohn-Sham, with or without density
fitting. An open shell, a correlated method, a double hybrid, an effective
core potential, the X2C Hamiltonian and capped or ghosted fragments are
refused by name, and so are a fragmented run, a driver other than ``Energy``
or ``Gradient``, and the terco backend. cuEST warns and skips it.

**In a continuum solvent the tensor is the solute's own**: its nuclei and its
density as the solvent polarised it. The gradient the surface charges
themselves make at a nucleus is not added. For water in water that term is
0.005 atomic units, a third of a per cent of :math:`V_{zz}` and about a
seventh of the whole change on solvation.

What is written
---------------

.. code-block:: text

     ==== electric field gradient at the nuclei, atomic units ====

        atom            Vxx           Vyy           Vzz     asymmetry   isotope      C_Q (MHz)
       O 1           0.174935      1.799419     -1.974354      0.822792   17O            11.8667
       H 2          -0.236195     -0.299009      0.535204      0.117364   2H              0.3594
       H 3          -0.236195     -0.299009      0.535204      0.117364   2H              0.3594

That is water at Hartree-Fock/6-31G; the measured constants are 10.2 MHz for
oxygen-17 and 0.31 MHz for the deuteron. At the ``verbose`` logger level the
tensors follow. The output file carries ``electric_field_gradient``: for each
atom its number ``atom`` (from one) and ``element``, ``principal`` as
``[Vxx, Vyy, Vzz]``, ``asymmetry``, the ``tensor`` as three rows in atomic
units, and where the element has a quadrupolar isotope its ``isotope``,
``quadrupole_moment_barn`` and ``quadrupole_coupling_mhz``.

**The constant belongs to an isotope.** It is quoted for the one with a
quadrupole moment that an experiment observes:

.. list-table::
   :header-rows: 1
   :widths: 20 20 20 20 20

   * - Isotope
     - Q (mb)
     -
     - Isotope
     - Q (mb)
   * - :sup:`2`\ H
     - 2.858
     -
     - :sup:`21`\ Ne
     - 101.55
   * - :sup:`7`\ Li
     - -40.0
     -
     - :sup:`23`\ Na
     - 104.0
   * - :sup:`9`\ Be
     - 52.88
     -
     - :sup:`25`\ Mg
     - 199.4
   * - :sup:`11`\ B
     - 40.59
     -
     - :sup:`27`\ Al
     - 146.6
   * - :sup:`14`\ N
     - 20.44
     -
     - :sup:`33`\ S
     - -69.4
   * - :sup:`17`\ O
     - -25.58
     -
     - :sup:`35`\ Cl
     - -81.12

Hydrogen's is the deuteron and nitrogen's :sup:`14`\ N, not the spin-half
isotopes the shieldings and couplings are read for. Carbon, fluorine, silicon
and phosphorus have no stable quadrupolar isotope and an element heavier than
chlorine is not in the table: those atoms have their tensor, principal values
and asymmetry and no constant. For another isotope, scale by the ratio of
moments; the moment used is in the output.

Validation
----------

The reference is ``pyscf.prop.efg``, fed this repository's basis sets.
``test_mqc_czt_efg`` pins all nine elements of the three tensors of water in
6-31G to it at Hartree-Fock and at B3LYP
(``tools/cpu_validation/efg_reference.py`` prints the table), with oxygen's
principal values and asymmetry, and checks that each tensor is symmetric and
traceless and moves with the molecule. Hartree-Fock agrees to
:math:`6\times10^{-9}` atomic units and B3LYP to :math:`4\times10^{-6}`, the
two programs' quadratures. A validation case holds the principal values
through the whole program to PySCF's.

The coupling constants are not compared with PySCF's: its table of moments has
every one positive, which those of :sup:`7`\ Li, :sup:`17`\ O, :sup:`33`\ S
and :sup:`35`\ Cl are not.

Practical notes
---------------

- **The gradient is made near the nucleus.** It weights the density by
  :math:`1/r^3`, so it is sensitive to the polarisation of the core and of the
  inner valence shell and converges slowly with the basis: a set with tight
  and polarisation functions (``pcJ-1``, ``pcSseg-2``, cc-pCVTZ) does better
  than a valence set of the same size.
- **Use a functional.** Hartree-Fock overestimates the constant of a nucleus
  with lone pairs.
- **A constant is a property of one geometry**, and a measured one is averaged
  over vibration and, in a liquid, over the hydrogen bonds that come and go.
