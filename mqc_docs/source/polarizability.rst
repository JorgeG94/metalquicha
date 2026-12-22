=====================
Static polarizability
=====================

The dipole polarizability is how far a uniform electric field moves the
electrons: the induced dipole per unit field. Ask for it with

.. code-block:: json

   "model": {"method": "dft", "functional": "b3lyp", "basis": "aug-cc-pVDZ"},
   "driver": "Energy",
   "properties": {"polarizability": {}}

``properties.polarizability`` is a request by its presence and takes no
settings.

What is computed
----------------

The static (zero-frequency) tensor
:math:`\alpha_{kl} = \partial\mu_k/\partial F_l`, from the coupled-perturbed
response of the converged reference to the three components of a uniform
field. Three linear solves, one per direction, each about as costly as a few
SCF iterations. For a Kohn-Sham reference the exchange-correlation kernel is in
the response, so this is the coupled value and not the sum over orbital pairs.

The origin does not enter. Moving it adds a multiple of the overlap to each
dipole matrix, and the occupied-virtual block of the overlap is zero.

What is written
---------------

The log prints the tensor and its isotropic value. The output file gains a
``polarizability`` section:

.. code-block:: json

   "polarizability": {
     "tensor_bohr3": [[3.0375, 0.0, 0.0], [0.0, 7.0169, 0.0], [0.0, 0.0, 4.9773]],
     "isotropic_bohr3": 5.0105,
     "anisotropy_bohr3": 3.4466
   }

- ``tensor_bohr3``: the tensor in atomic units, Bohr\ :sup:`3`. Rows are the
  dipole component and columns the field's. Multiply by 0.148185 for
  Å\ :sup:`3`.
- ``isotropic_bohr3``: a third of the trace.
- ``anisotropy_bohr3``:
  :math:`\sqrt{\tfrac12[(\alpha_{xx}-\alpha_{yy})^2+(\alpha_{yy}-\alpha_{zz})^2+(\alpha_{zz}-\alpha_{xx})^2]+3(\alpha_{xy}^2+\alpha_{yz}^2+\alpha_{zx}^2)}`.

A Hessian run that asks for Raman activities computes the same tensor on the
way and writes this section too.

The basis set matters
---------------------

A polarizability is carried by the outer part of the density, and a basis
without diffuse functions underestimates it badly: at Hartree-Fock, water
gives an isotropic value of 5.01 Bohr\ :sup:`3` in cc-pVDZ and 8.16 in
aug-cc-pVDZ. Use an augmented basis for a number meant to be compared with
anything.

What it runs with, and what is refused
--------------------------------------

Closed-shell Hartree-Fock and Kohn-Sham with exact integrals, in the gas
phase, on the CPU backend. Every class of functional the program has: LDA,
GGA, meta-GGA, global and range-separated hybrids, and VV10 non-local
correlation.

Refused by name on the CPU backend, with the reason:

- an open shell (``model.unrestricted``, ``model.restricted_open``): the
  spin-resolved response is not built here;
- MP2 and coupled cluster: a correlated polarizability needs that method's own
  response, and the reference's would be reported under the wrong name;
- density fitting: the response operator is not built from the fitted tensor
  the reference was converged with;
- a continuum solvent: the surface charges respond to the field, and that
  response is not in the operator;
- an effective core potential: not validated;
- any fragmented run: the terms' tensors are not summed. Run it unfragmented.

On cuEST the request is not forwarded: the run finishes with a warning and no
``polarizability`` section.

On terco
~~~~~~~~

``"backend": "terco"`` runs it on the device, for Hartree-Fock and for
closed-shell LDA, GGA and global-hybrid Kohn-Sham, and writes the same section.
An open shell runs too, over unrestricted Hartree-Fock only.

**Its response takes Cartesian d shells only**, so the Dunning and Karlsruhe
sets are refused as they stand; 6-31G* and the other sets whose file declares
Cartesian d shells run, and so does anything with no shell above p.
``"cartesian": true`` in ``model`` reads a spherical set the other way, which
is a slightly larger basis and gives another energy and another tensor.

Also refused by name there, before the SCF: range-separated, meta-GGA, VV10
and double-hybrid functionals, unrestricted Kohn-Sham, f functions, density
fitting, a continuum and any correlated method.

Not implemented: the frequency-dependent polarizability at real frequencies,
hyperpolarizabilities, and the polarizability of a correlated method.

How it is checked
-----------------

Against PySCF by a route that shares no formula with the response solve: the
dipole of an SCF in a uniform field of 0.001 and 0.002 a.u., central
differences, extrapolated to zero field, on this repository's basis files.
Water in cc-pVDZ:

.. list-table::
   :header-rows: 1

   * - Reference
     - Largest difference, Bohr\ :sup:`3`
   * - Hartree-Fock
     - 6e-7
   * - PBE
     - 3e-7
   * - B3LYP
     - 1e-7
   * - wB97X
     - 7e-7
   * - TPSS
     - 5e-7
   * - wB97X-V
     - 1.1e-6

Those differences are the size of the finite-field reference's own error. The
Hartree-Fock and B3LYP cases are in the validation suite with the reference
tensors pinned.

terco's tensor is the CPU backend's to 3e-8 bohr\ :sup:`3` on water and
formaldehyde, over Hartree-Fock, SVWN, PBE, B3LYP and PBE0, measured on a host
build of terco. Its open-shell tensor, which the CPU backend does not have, is
held to PySCF's finite field on the water cation.
