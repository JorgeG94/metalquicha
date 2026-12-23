===============
Excited States
===============

Linear-response excitation energies out of a converged self-consistent field:
the Tamm-Dancoff approximation and the full Casida problem, singlets and
triplets, restricted and unrestricted, Hartree-Fock and Kohn-Sham. The
spectrum is asked for with ``keywords.excited_states`` on an ordinary
``"driver": "Energy"`` deck -- an excitation is not a derivative order, so it
does not change the driver.

What is computed
================

For each root: the excitation energy in Hartree and in eV, its spin, the
excited state's own total energy, the transition dipole in both the length and
the velocity gauge, the oscillator strength in both, and the leading natural
transition orbital weight. All of it lands in the JSON output under
``excited_states.states``, one object per root, and in an info-level table
while the run is going.

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Reference
     - Supported?
     - Notes
   * - Restricted Hartree-Fock
     - yes
     - TDHF; ``tda`` is CIS
   * - Restricted Kohn-Sham
     - yes
     - LDA, GGA, hybrid GGA, range-separated hybrid
   * - Unrestricted Hartree-Fock
     - yes
     - roots are not spin eigenstates; see below
   * - Unrestricted Kohn-Sham
     - yes
     - same functional coverage as the restricted path
   * - meta-GGA
     - **no**
     - refused; the kernel exists, no validated reference does
   * - VV10 non-local correlation
     - **no**
     - refused; both reference codes exclude it from the kernel
   * - Density-fitted reference
     - **no**
     - refused; the fitted build assumes an idempotent density. terco has it,
       see `On the GPU, through terco`_
   * - Continuum solvation
     - **no**
     - refused; the solvent's response to a transition density is a
       term that does not exist here
   * - Hydrogen-capped fragment
     - **no**
     - refused; a cap's response has nowhere to be redistributed to
   * - MP2 or coupled-cluster reference
     - **no**
     - refused; that would be an equation-of-motion treatment
   * - MCSCF reference
     - **no**
     - *silently ignored*, see below; it too would be an
       equation-of-motion treatment
   * - cuEST (GPU) backend
     - **no**
     - refused; the solver is on the CPU backend
   * - terco (GPU) backend
     - partly
     - singlets, triplets, unrestricted roots and spin-flip TDA, over LDA,
       GGA and global hybrids; the rest is refused. See `On the GPU, through
       terco`_

Every "no" above is a refusal by name, not an approximation, **except the one
marked silently ignored**. The reason for refusing is the same in every case
and is worth stating once: a response operator missing a term still converges,
and the spectrum it produces still looks like a spectrum. Nothing in an
excitation energy says which terms went into it.

The exception is a defect rather than a decision, and a fix is in
flight. An MCSCF deck carries
``keywords.excited_states`` all the way through the reader, the schema and the
settings object, and then reaches a driver that does not look at it: the run
produces its ground state, reports no spectrum, and says nothing about the
block it was handed. Until that lands, do not read a missing
``excited_states`` section in its JSON output as "there were no roots".

Two methods
===========

``method: "tda"`` solves the Hermitian problem over the **A** block alone.
``method: "rpa"`` solves the full paired problem including the de-excitation
block **B**, through the Stratmann-Scuseria-Frisch reduction: the subspace
matrices ``b^T (A+B) b`` and ``b^T (A-B) b`` are formed, the second is
diagonalised and its square root taken, and the eigenvalues of
``S (A+B) S`` are :math:`\omega^2`. All the dense linear algebra is on the
subspace dimension, never on the full occupied-virtual space.

They are different approximations, not two routes to one answer -- RPA
energies sit a few millihartree below their Tamm-Dancoff partners -- so a
misspelled ``method`` is refused rather than resolved to whichever is nearer.

A negative eigenvalue of the projected ``(A-B)`` means the reference is not a
minimum along that rotation, and the solver stops and says so instead of
handing back a square root of a negative number. Triplet instabilities of a
closed-shell reference are the usual cause.

Singlets, triplets, and neither
===============================

Out of a **closed shell** the two spins are separate eigenproblems over the
same orbitals. ``spin: "singlet"`` and ``spin: "triplet"`` each solve one;
``spin: "both"`` solves both over one operator and one filled kernel cache and
**interleaves the results by energy**, so a ``both`` run with ``n_states: 3``
reports up to six roots and the ``spin`` field of each says which manifold it
came from. ``n_states`` counts roots per manifold, not in total.

The triplet two-electron part carries no Coulomb term -- it is exchange-only
-- and its exchange-correlation kernel is the spin-polarised functional
evaluated at :math:`\rho_\alpha = \rho_\beta = \rho/2`, giving
:math:`(f_{\alpha\alpha} - f_{\alpha\beta})/2`. A triplet transition moment is
written as an exact zero rather than computed: the spatial integral is
multiplied by an overlap of orthogonal spin functions.

Out of an **unrestricted** reference there is no such choice. The reference is
not a spin eigenfunction, so neither are its excitations; every root is
labelled ``"unrestricted"``, and a deck that names ``triplet`` or ``both``
over an unrestricted reference is refused rather than given the one spectrum
it has under a label it does not deserve. ``keywords.excited_states.spin`` is
simply not read there.

A doublet's response operator contains the rotation of its own half-filled
shell. In the paired problem that sits at :math:`\omega^2 = 0` and is dropped;
in the Tamm-Dancoff problem **A** alone is not singular along it, so it
survives as a small but nonzero root -- 6.7 millihartree on the OH radical.
Neither is a fault in the solver, and roots below 1e-3 Hartree are filtered as
rotations rather than reported as excitations.

Amplitude normalisation
=======================

Two conventions, one per route, and every consumer of an amplitude has to know
which it was handed.

* **Restricted:** :math:`\sum X^2 - \sum Y^2 = 1/2`, on all three of
  ``tda``, ``rpa`` and the Casida cross-check. A closed-shell excitation is two
  spin-orbital excitations of equal weight and the spatial amplitude carries
  both, so a pure single excitation prints a dominant amplitude of 0.707
  rather than 1.0.
* **Unrestricted:** :math:`\sum_\sigma (\sum X^2 - \sum Y^2) = 1`, on both
  routes. There is no closed-shell factor to place anywhere, so there is
  nothing for the two routes to disagree about.

The factor in a transition moment moves with the normalisation and not
separately. Restricted:

.. math::

   \mu = 2 \sum_{ia} \langle i | \mathbf{r} - \mathbf{R}_0 | a \rangle (X+Y)_{ia}

Unrestricted, where the spin sum the factor two stood for is written out and
**there is no factor two**:

.. math::

   \mu = \sum_{\sigma} \sum_{ia} \langle i_\sigma | \mathbf{r} - \mathbf{R}_0
         | a_\sigma \rangle (X+Y)^{\sigma}_{ia}

Halving one convention without the other leaves every excitation energy
exactly right and every oscillator strength wrong by a factor of four.

The transition-dipole origin
============================

:math:`\mathbf{R}_0` is the nuclear charge centroid,
:math:`\sum_A Z_A \mathbf{R}_A / \sum_A Z_A`, with each :math:`Z_A` the charge
the atom presents -- reduced where an effective core potential is in use.

The origin does not actually matter. A transition density carries no charge,
because :math:`\langle i | a \rangle` vanishes by orthogonality, so
:math:`\mu` is origin-independent to round-off. The centroid is a convention
rather than a choice, and it is PySCF's, which is what makes a cross-code
comparison a comparison of the same number.

Both gauges
===========

The **length** gauge is the expression above, with
:math:`f = \tfrac{2}{3}\,\omega\,|\mu|^2`.

The **velocity** gauge contracts :math:`\nabla` against :math:`X-Y` instead,
with :math:`f = \tfrac{2}{3}\,|v|^2 / \omega`. The sign is the one thing here
that is not obvious: ``int1e_ipovlp`` is
:math:`(\nabla \mu | \nu)`, the gradient on the *bra*, which is
:math:`-\langle \mu | \nabla | \nu \rangle`; the operator is anti-Hermitian
over real functions and integration by parts moves it across at the cost of a
sign. What is reported is the imaginary part of :math:`\langle 0 | p | n
\rangle`, component by component comparable with PySCF's.

The two agree only in a complete basis. On the lowest root of water in
cc-pVDZ they differ by a factor of three, which is a statement about the basis
and not about either implementation. Both are written out because the gap
between them is the diagnostic.

Natural transition orbitals
===========================

The singular value decomposition of the excitation amplitude ``X``,
renormalised to a unit vector, with ``Y`` dropped -- Martin's definition, and
PySCF's. The weights are the squared singular values and sum to one, so the
leading one says how nearly the root is a single orbital pair. Column phases
are fixed by making each column's largest-magnitude component positive.

An unrestricted root is decomposed per spin block, since the two blocks are
rectangles of different shapes over different orbitals. Each is divided by the
norm of the whole two-spin amplitude, so the two weight lists sum to one
between them rather than to one each; they are merged into one descending
column, and the reported leading weight is the largest of them, whichever
block it came from.

Which B3LYP
===========

``b3lyp`` resolves to libxc functional 402, the **VWN-RPA** flavour, which is
what PySCF and Psi4 both resolve the same name to. The VWN5 variant is a
different functional and gives different excitation energies. If a spectrum
from another program disagrees in the third decimal of an eV and nothing else
is different, this is the first thing to check.

The electronvolt printed beside each Hartree uses 27.211386245988. PySCF uses
27.21138602, which differs in the eighth decimal; every cross-code comparison
in the test suite and the validation manifest is done in Hartree for that
reason.

Convergence
===========

``tolerance`` is the residual at which a root is accepted, and it is **refused
below 1e-8** rather than clamped. On any grid a production run uses, the
exchange-correlation quadrature carries more error than that, so a tighter
request buys iterations and not accuracy; refusing rather than clamping means
a deck is never told it converged to a threshold it did not ask for.

The Davidson subspace is seeded with unit vectors on the lowest orbital-energy
gaps, degeneracy-aware: every pair within 1e-3 Hartree of the last one asked
for is included, so a degenerate manifold is not half-converged. New trial
vectors are handed to the operator as a block, which is one pass over the
integrals per iteration rather than one per vector.

Density screening is not simply disabled during the solve. A trial vector the
solver drives towards zero would make a density-keyed screen change the linear
map between one application and the next, which is not a linear operator at
all; the vector is rescaled instead, so the screen sees a density of ordinary
magnitude throughout.

Example
=======

.. code-block:: json

   {
     "schema": {"name": "water", "version": "1.0"},
     "molecules": [{"xyz": "water.xyz", "molecular_charge": 0,
                    "molecular_multiplicity": 1}],
     "model": {"method": "dft", "basis": "cc-pvdz", "functional": "b3lyp"},
     "driver": "Energy",
     "keywords": {
       "scf": {"tolerance": 1e-13, "gradient_tolerance": 1e-9},
       "dft": {"grid_level": 5},
       "excited_states": {
         "n_states": 5,
         "method": "rpa",
         "spin": "both",
         "tolerance": 1e-8
       }
     }
   }

See :doc:`input_files` for the full keyword list and
:doc:`developer_json_output` for the shape of what comes back.

On the GPU, through terco
=========================

``"backend": "terco"`` runs the same block on the device (:doc:`installation`
says how to build it in), over Hartree-Fock or an LDA, GGA or global-hybrid
functional:

- the TDA and RPA **singlets, triplets or both** of a closed shell, with
  exact integrals or over a **density-fitted reference**
  (``keywords.scf.density_fitting``), which the CPU backend does not have.
  Under a fit the response is that of the fitted energy; the
  exchange-correlation kernel is on the grid as before;
- the TDA and RPA roots of an **unrestricted reference**, labelled
  ``unrestricted`` as on the CPU, with exact integrals;
- **spin-flip TDA** (``"method": "sf-tda"``) out of a high-spin reference,
  each root with its :math:`\langle S^2\rangle` and no transition moment.

``n_states``, ``method``, ``spin``, ``tolerance`` and ``max_iter`` mean what
they do on the CPU, ``spin: "both"`` included: ``n_states`` roots of each
manifold in one list ordered by energy. The output has the same keys. What
terco does not compute is left out of it, not written as zero:

- the velocity gauge (``oscillator_strength_velocity``,
  ``transition_velocity``);
- the natural transition orbitals (``nto_leading_weight``). The log names each
  root's leading orbital pair and its share of the root instead.

``dipole_origin_bohr`` is the coordinate origin there and the charge centroid
here. The numbers are the same, for the reason given above; the overall sign
of a root's dipole is arbitrary on either.

``max_subspace`` and ``batch`` size the CPU solver and are not forwarded.
terco is told to go on iterating any candidate root its guesses may have
missed, for up to 24 cycles, and the run warns if some are still open at the
end.

Refused by name, before the SCF: ``spin_orbit``, a ``spin`` named over an
unrestricted reference or beside ``sf-tda``, ``sf-tda`` out of anything below
a triplet, a range-separated, meta-GGA, VV10 or double-hybrid functional, a
continuum, a capped fragment, a correlated method, and a basis with f
functions, whose transition dipoles terco does not have. A reference that
lost functions to linear dependence is refused after the SCF, the only place
that is known.

Against the CPU backend, on water, ethane and formaldehyde in 6-31G* to
def2-SVP with every threshold tight, over Hartree-Fock, SVWN, PBE, B3LYP and
PBE0: excitation energies within 2e-9 hartree and oscillator strengths within
2e-8. The fitted roots of water are PySCF's to 5e-9 hartree. The triplets,
the unrestricted TDA roots of its cation and the spin-flip roots of its
triplet are the CPU backend's within 3e-10 hartree, and the cation's
unrestricted RPA roots are PySCF's within 5e-9. These were measured on a host
build of terco, not on a device.

Spin-flip states
================

Diradicals, breaking bonds and the crossing between a ground state and its
first excited singlet are all cases where the closed-shell reference is the
wrong place to start from, and ordinary linear response inherits its faults.
The **triplet** is usually well described by one determinant even there.
Spin-flip TDA starts from it and applies excitations that move one alpha
electron into a beta orbital, so the :math:`M_S = 0` states come out as
"excitations" of the triplet. The closed-shell configuration, the open-shell
ones and the doubly excited one are each a single flip away, and are treated
alike.

.. code-block:: json

   {
     "molecules": [{"xyz": "ch2.xyz", "molecular_charge": 0,
                    "molecular_multiplicity": 3}],
     "model": {"method": "dft", "basis": "cc-pvdz", "functional": "bhhlyp"},
     "driver": "Energy",
     "keywords": {"excited_states": {"n_states": 6, "method": "sf-tda"}}
   }

``"method": "sf-tda"`` asks for it, and the **reference multiplicity is the
high-spin one**: 3 to reach singlets and the triplet's own :math:`M_S = 0`
partner. The reference is unrestricted.

What the operator is
--------------------

Over alpha-occupied (:math:`i, j`) to beta-virtual (:math:`a, b`) pairs,

.. math::

   A_{ia,jb} = \delta_{ij}\delta_{ab}(\epsilon^\beta_a - \epsilon^\alpha_i)
               - c_x\,(ij|ab)

This is the **collinear** form of Shao, Head-Gordon and Krylov. There is no
Coulomb term, since the transition density carries no charge, and no
exchange-correlation kernel: what couples the flips is exact exchange alone,
at the fraction :math:`c_x` the functional has. Two consequences:

- **Use a functional with about half exact exchange.** ``bhhlyp`` is the
  standard choice. A pure functional has :math:`c_x = 0`, nothing couples the
  flips, and the roots are bare orbital-energy differences; the run says so in
  a warning and gives them.
- Every functional the program has works mechanically, range-separated
  hybrids and meta-GGAs included, because none contributes a kernel.

Reading the output
------------------

Energies are **relative to the triplet reference**, and each state comes with
its :math:`\langle S^2\rangle`:

.. code-block:: text

   Spin-flip TDA states, relative to the high-spin reference
   state       E (Hartree)     rel (eV)    <S^2>   leading flip (alpha -> beta), weight
       1    -78.4103606891       0.7935   2.0122      8 ->   8   0.4775
       2    -78.4099126789       0.8057   0.0125      9 ->   9   0.4672
       3    -78.3173537923       3.3243   0.0743      9 ->   8   0.4769
       4    -78.3150950449       3.3858   0.0743      8 ->   9   0.4871
       5    -78.1776205225       7.1267   1.0102      8 ->  10   0.6145

That is ethylene twisted to 90 degrees, BHHLYP in cc-pVDZ. Read
:math:`\langle S^2\rangle` before anything else:

- **near 0**: a singlet. States 2 to 4 are the diradical singlet and the two
  zwitterionic ones.
- **near 2**: the :math:`M_S = 0` component of the triplet (state 1). It is
  the same state as the reference, and its distance from zero measures what
  the collinear approximation costs: 0.8 eV here, 0.2 eV at Hartree-Fock on
  methylene, 1.3 eV with BHHLYP on methylene.
- **near 1**: a mixture of singlet and triplet that describes no physical
  state (state 5). A single flip does not reach every determinant a spin
  eigenfunction needs, so some roots come out like this. Discard them.

Because of the second point, **take energy differences between spin-flip
states**, not between a state and the reference: the singlet-triplet gap is
state 2 minus state 1, not state 2's ``rel``.

In the output file each state carries ``"spin": "spin-flip"``, its
``excitation_energy_hartree`` (relative to the reference, and negative when
the state lies below it), its ``total_energy_hartree`` and ``spin_square``.

What it does not do
-------------------

- **No transition moments.** Between the reference and a state one unit of
  :math:`M_S` below it the dipole vanishes by spin, and the moments between
  two spin-flip states are not built. No oscillator strengths are written.
- No gradients, no full (non-Tamm-Dancoff) spin-flip response, no
  noncollinear kernel, and no spin-adapted or mixed-reference variant, so the
  contaminated roots are reported and not repaired.
- A restricted open-shell reference, density fitting, a continuum solvent, a
  correlated method and ``spin`` in the same block are refused by name.

How it is checked
-----------------

The operator never forms :math:`A`. A unit test assembles it from four-index
integrals and requires the operator applied to every unit vector to reproduce
it (4e-16). Roots and :math:`\langle S^2\rangle` are held to a dense
diagonalisation made with PySCF's integrals
(``tools/cpu_validation/sf_tda_reference.py``), which the ``sftda`` module of
pyscf-forge reproduces to 1e-14 hartree. Through the program, on triplet
methylene: 7e-10 hartree or better for Hartree-Fock, BHHLYP, CAM-B3LYP, wB97X,
TPSSh and PBE. The :math:`\langle S^2\rangle` formula was checked against the
state written out over Slater determinants.

Spin-orbit coupling
===================

``"spin_orbit"`` in the block couples the ground state and the roots through
the Breit-Pauli spin-orbit operator, and diagonalises the spin-free energies
together with the coupling:

.. code-block:: json

   "excited_states": {"n_states": 3, "method": "tda", "spin": "both",
                      "spin_orbit": "somf"}

It needs ``"method": "tda"`` and ``"spin": "both"`` over a closed-shell
reference, Hartree-Fock or Kohn-Sham, and works over the sf-X2C-1e
Hamiltonian (``model.relativistic``), which is what a heavy atom wants
underneath it. Anything else is refused before the SCF.

The operator
------------

``somf`` (the one to use)
   The spin-orbit mean field (Hess et al.; Neese 2005): the one-electron
   Breit-Pauli term plus the two-electron spin-same-orbit and
   spin-other-orbit terms averaged over the reference density,
   :math:`J - \tfrac{3}{2}(K + K')` of the :math:`(\mathbf{p}\times V\mathbf{p}|\,)`
   integrals. Costs one pass over those integrals, :math:`N^4/2` of them,
   unscreened.

``one_electron``
   The bare one-electron term,
   :math:`\frac{\alpha^2}{2}\sum_A Z_A\,\mathbf{l}_A\cdot\mathbf{s}/r_A^3`.
   Nothing screens the nuclei, so it overestimates: by 24% on H\ :sub:`2`\ S.

``koseki``
   The one-electron term over Koseki's fitted effective nuclear charges,
   which stand in for the screening. Fitted for hydrogen to argon, and
   refused above it.

An effective core potential is refused with all three: its own spin-orbit
term is not implemented. Over X2C the operator is the non-relativistic one,
not transformed to the X2C picture, as in most programs that do this.

The states and what is reported
-------------------------------

Each TDA root is written as the singly excited configurations it is made of:
a singlet, and the three components :math:`M_S = +1, 0, -1` of a triplet,
all sharing the root's spatial amplitudes. The operator's matrix over the
ground state and those states is exact for that one-body operator between
those configurations; the closed formula the program evaluates is checked
against the same states written out over Slater determinants.

The output gains ``excited_states.spin_orbit``:

- ``singlet_states`` and ``triplet_states``: the numbers, in ``states``, of
  the roots of each spin.
- ``ground_triplet_cm1`` and ``singlet_triplet_cm1`` (one row per singlet):
  the couplings :math:`\sqrt{\sum_M |\langle S|H_{SO}|T,M\rangle|^2}`, in
  cm\ :sup:`-1`. Summed over the triplet's components because that is the
  part that does not depend on the phase a program gives each state.
- ``levels``: the eigenstates of the spin-free energies plus the coupling,
  ascending, :math:`1 + n_S + 3 n_T` of them. ``energy_hartree`` is measured
  from the spin-free ground state, so the first is the ground state's own
  (negative) shift; ``excitation_energy_ev`` is from the lowest level;
  ``singlet_weight`` is how much of the level is the ground state and the
  singlets; ``oscillator_strength`` is the level's, length gauge, from the
  lowest level -- the spin-orbit-corrected absorption spectrum, in which a
  triplet level borrows intensity from the singlets it mixes with.
- ``phosphorescence``: the lowest triplet, ``lowest_triplet`` (its number in
  ``states``), and the levels its components went to, ``sublevels``, each with
  ``triplet_weight``, ``oscillator_strength``, its Einstein coefficient in
  vacuum ``radiative_rate_s1`` and, where that is not zero,
  ``radiative_lifetime_s``. There are three, or :math:`3g` for a lowest
  triplet of spatial degeneracy :math:`g` -- the six of a :math:`^3\Pi`,
  whose two partners spin-orbit mixes, so they are counted as one manifold
  (roots within :math:`10^{-8}` hartree). ``average_rate_s1`` is the mean of
  them all, and
  ``average_lifetime_s`` its inverse: the lifetime with the sublevels equally
  populated, the limit when they thermalise faster than they emit and lie
  closer together than :math:`k_B T`.

The transition moment of a level is the dipole, spin-free, between it and
the lowest level, both written over the basis above:

.. math::

   f_K = \tfrac{2}{3}\,\Delta E_K\,|\langle 1|\boldsymbol{\mu}|K\rangle|^2,
   \qquad
   A_K = \tfrac{4}{3}\,\alpha^3\,\Delta E_K^3\,|\langle 1|\boldsymbol{\mu}|K\rangle|^2

in atomic units, converted to s\ :sup:`-1`. The dipole is the
non-relativistic one also over sf-X2C-1e, with no picture change, as for the
spin-free strengths. The rates are radiative only and in vacuum: no
refractive index, no non-radiative decay, no vibronic (Herzberg-Teller)
intensity, and the geometry is the ground state's, so a lifetime is the
vertical, Franck-Condon one and the measured one is usually shorter.

**Degenerate roots.** A coupling to one member of a degenerate pair -- a
:math:`\Pi` state of a linear molecule, an :math:`E` state of a symmetric
top -- depends on how the solver happened to orient the pair, and so do
the weights within it; only the sum over the pair, and the levels, are
determined. Weights, strengths and rates are averaged over each set of
levels degenerate to 1e-10 hartree, which makes them determined too. HBr's levels agree with the reference to 5e-9 hartree while one
singlet-triplet coupling differs by 7 cm\ :sup:`-1`, for this reason.

Only the roots that were asked for take part, so a level is as converged in
the number of roots as the spectrum is: ask for a few more than the states
of interest.

How it is checked
-----------------

``tools/cpu_validation/soc_tda_reference.py`` builds the same quantities
from PySCF's integrals and a dense TDA diagonalisation, and checks its own
formula against the brute-force sum over determinants (2e-19). Its
one-electron operator gives the Li\ :sup:`2+` 2p fine-structure splitting
as 29.58350 cm\ :sup:`-1` against :math:`\alpha^2 Z^4/32 = 29.58353`. The
program matches it to 2.3e-6 cm\ :sup:`-1` in the couplings and 3e-10
hartree in the levels, for all three operators on H\ :sub:`2`\ S, B3LYP, and
TeH\ :sub:`2` over sf-X2C-1e.

The reference's dipole matrix is checked against the determinants in the same
way (2e-15), and with the coupling switched off its singlet levels' strengths
are PySCF's own ``oscillator_strength`` to 1e-15, which ties the assembly to an
independent code path. The program matches it to 3e-10 in the levels'
strengths for Hartree-Fock and 6e-9 for B3LYP, and to 1.4e-8 relative in the
sublevel rates and the lifetime: about 1.9 ms for H\ :sub:`2`\ S in cc-pVDZ
and 23 microseconds for TeH\ :sub:`2`.

What is not here
================

**Excited-state gradients.** There is no ``"driver": "Gradient"`` on top of a
spectrum, analytic or numerical: the reader refuses any driver but ``Energy``
together with ``keywords.excited_states``. The Z-vector machinery it would need mostly
exists -- the coupled-perturbed solver, the second kernel derivative, the
non-symmetric Fock builds -- but the assembly does not.

**Spin-orbit coupling beyond TDA state interaction.** No RPA roots, no open
shell, no spin-orbit ECPs, and no variational two-component reference.
Transition moments are from the lowest level only, so no excited-state
absorption between spin-orbit levels, and no zero-field splitting of a triplet
ground state.

**Magnetic dipoles, two-photon quantities, and state averaging.** None of
these are implemented and no keyword accepts them.

References
==========

Stratmann, Scuseria and Frisch, *J. Chem. Phys.* **109**, 8218 (1998), for the
subspace reduction the paired solver uses and for the stability test on
``(A-B)``.

Martin, *J. Chem. Phys.* **118**, 4775 (2003), for the natural transition
orbitals.

Casida, in *Recent Advances in Density Functional Methods*, Part I (1995), for
the response eigenproblem itself.

Hess, Marian, Wahlgren and Gropen, *Chem. Phys. Lett.* **251**, 365 (1996),
for the spin-orbit mean field; Neese, *J. Chem. Phys.* **122**, 034107 (2005),
for the form used here.

Koseki, Schmidt and Gordon, *J. Phys. Chem.* **96**, 10768 (1992), for the
effective nuclear charges.
