===================
Spin-spin couplings
===================

The splitting of an NMR line into a multiplet is the indirect coupling of two
nuclear moments through the electrons: one nucleus polarises the electrons
around it and the other feels the polarisation. Ask for the coupling constants
with

.. code-block:: json

   "model": {"method": "dft", "functional": "b3lyp", "basis": "cc-pVTZ"},
   "driver": "Energy",
   "properties": {"spin_spin_coupling": {}}

``properties.spin_spin_coupling`` is a request by its presence. It is separate
from ``properties.nmr``, the shieldings, and either can be asked for without
the other. Its one setting chooses which contributions to compute:

.. code-block:: json

   "properties": {"spin_spin_coupling": {"terms": ["fermi_contact", "spin_dipole"]}}

Without ``terms`` all four are computed.

What is computed
----------------

All four of Ramsey's contributions to a coupling, each on its own and their
sum:

.. list-table::
   :header-rows: 1
   :widths: 30 10 60

   * - ``terms``
     - Short
     - What it is
   * - ``fermi_contact``
     - ``fc``
     - A nuclear moment against the electron spin density at the nucleus.
       Most of a coupling between hydrogens and between a hydrogen and a
       carbon
   * - ``spin_dipole``
     - ``sd``
     - The same through the electron spins around the nucleus, not at it.
       Usually the smallest of the four
   * - ``paramagnetic_spin_orbit``
     - ``pso``
     - The orbital current one moment drives, felt by the other. Large where
       there are lone pairs or multiple bonds: fluorine, oxygen, carbon to
       carbon
   * - ``diamagnetic_spin_orbit``
     - ``dso``
     - Both moments against the unperturbed density. Nothing to solve

What is reported for each is the isotropic part of its tensor, a third of its
trace, which is what a spectrum in solution shows. The contact and dipolar
terms mix in the tensor and not in its trace, so the two are separate numbers.

The contact operator of a nucleus acts on the two electron spins with opposite
signs, so the response to it is a triplet one. The coupled-perturbed equations
are solved against the triplet operator, once per nucleus, and

.. math::

   K^\text{FC}_{AB} = 4\alpha^4 \sum_{ai} h^A_{ai}\, U^B_{ai},
   \qquad h^A_{ai} = \frac{4\pi}{3}\,\phi_a(\mathbf{R}_A)\,\phi_i(\mathbf{R}_A)

The dipolar term is the same response to the rest of one operator, the
symmetric tensor :math:`\nabla\nabla(1/r_A) + 4\pi\delta(\mathbf{r}_A)`, whose
trace is the contact term: six triplet solves per nucleus give both. The
paramagnetic term is the response to :math:`(\mathbf{r}_A \times
\mathbf{p})/r_A^3`, an imaginary operator that drives a current and changes no
density, so its equations have exact exchange alone and no kernel of a
functional: three solves per nucleus, the equations a shielding solves for the
field. The diamagnetic term is an expectation value,

.. math::

   K^\text{DSO}_{AB} = \frac{2\alpha^4}{3} \int \rho(\mathbf{r})\,
       \frac{\mathbf{r}_A \cdot \mathbf{r}_B}{r_A^3\, r_B^3}\, d\mathbf{r}

taken on a molecular grid, since two centres with an inverse cube each have no
closed form over Gaussians.

**The terms do not cost the same.** The contact term alone is one response
solve per nucleus; with the dipolar term it is six, and the paramagnetic term
adds three. For ethanol at B3LYP/6-31G* the four together take 23 seconds
where the contact term took 14, shieldings included. Between two hydrogens the
two orbital terms are each a few hertz and nearly cancel; the paramagnetic one
alone is 11 Hz of the 87 between oxygen and hydrogen in water.

It runs for closed-shell Hartree-Fock and Kohn-Sham with exact integrals, in
the gas phase or in a continuum solvent. An open shell, a correlated method,
density fitting, an effective core potential and capped or ghosted fragments
are refused by name. The paramagnetic term is built for Hartree-Fock, LDA, GGA
and global hybrids; with a meta-GGA or a range-separated functional the
couplings are not computed and the log names ``terms`` without it as the way
to the other three.

In a continuum the couplings are those of the solvated orbitals and nothing
else changes: the nuclear moments polarise the electrons' spin and drive
currents, and leave their charge density alone, so the surface charges do not
respond.

``"backend": "terco"`` runs **the Fermi-contact term alone** on the device,
for closed-shell Hartree-Fock and LDA, GGA and global-hybrid Kohn-Sham with
exact integrals in the gas phase, and refuses the rest by name before the
SCF. The output is the same section with that one name under ``terms`` and no
``contributions``, and the log warns that the other three are not in the
numbers unless ``terms`` asked for the contact term only. A ``terms`` without
it is refused there.

``"backend": "terco"`` runs the same term on the device, for closed-shell
Hartree-Fock and LDA, GGA and global-hybrid Kohn-Sham with exact integrals in
the gas phase, and refuses the rest by name before the SCF. It is the contact
term there too, and the output is the same section.

Three things decide whether the numbers are worth having:

- **Use a functional, not Hartree-Fock.** Hartree-Fock overestimates couplings
  badly and is often unstable towards a spin-polarised solution, in which case
  the triplet response has no solution and the run says so rather than
  returning one. A hybrid functional is the usual choice.
- **The basis has to describe the density at the nucleus.** The contact term
  reads the orbitals at a single point, where an ordinary contracted basis is
  at its worst. Basis sets made for this change a coupling by tens of per
  cent against an energy basis of the same size: **use** ``pcJ-1`` **or**
  ``pcJ-2``, Jensen's sets for couplings, which are shipped with ``pcJ-0``
  for hydrogen to argon. Water's hydrogen-hydrogen coupling at B3LYP is
  -5.2 Hz in pcJ-1 against about -7 Hz measured; a 6-31G run should be read
  for the pattern of a multiplet and not for its width.
- **A coupling is a property of one geometry.** Three-bond couplings depend
  strongly on the dihedral angle, and what a spectrum shows is their average
  over the conformations the molecule visits.

What is written
---------------

The log lists every pair with its coupling in hertz. The output file carries
``spin_spin_coupling``:

.. code-block:: json

   "spin_spin_coupling": {
     "terms": ["fermi_contact", "spin_dipole", "paramagnetic_spin_orbit",
               "diamagnetic_spin_orbit"],
     "atoms": [
       {"atom": 1, "element": "O", "isotope": "17O", "g_factor": -0.757516},
       {"atom": 2, "element": "H", "isotope": "1H", "g_factor": 5.5856946893}
     ],
     "j_hz": [[0.0, -87.40], [-87.40, 0.0]],
     "reduced_1e19_T2_per_J": [[0.0, 53.65], [53.65, 0.0]],
     "contributions": {
       "fermi_contact": {"j_hz": [[0.0, -76.86], [-76.86, 0.0]],
                         "reduced_1e19_T2_per_J": [[0.0, 47.18], [47.18, 0.0]]},
       "paramagnetic_spin_orbit": {"j_hz": [[0.0, -10.84], [-10.84, 0.0]],
                                   "reduced_1e19_T2_per_J": [[0.0, 6.65], [6.65, 0.0]]}
     }
   }

``terms`` lists the contributions ``j_hz`` and ``reduced_1e19_T2_per_J`` are
the sum of, and ``contributions`` has the same two matrices for each of them.
A backend that has the contact term alone writes that one name and no
``contributions``.

**A coupling in hertz belongs to a pair of isotopes.** ``j_hz`` is quoted for
the isotope an experiment observes -- :sup:`1`\ H, :sup:`13`\ C, :sup:`15`\ N,
:sup:`17`\ O, :sup:`19`\ F, :sup:`29`\ Si, :sup:`31`\ P and so on through
chlorine -- and ``atoms`` says which, with its g factor. Carbon is
:sup:`13`\ C, not the abundant and spinless :sup:`12`\ C. For another isotope,
scale by the ratio of g factors. ``reduced_1e19_T2_per_J`` is the reduced
coupling :math:`K`, which no isotope enters. An element heavier than chlorine
has no isotope in the table: its row of ``j_hz`` is zero and its ``isotope``
blank, and its reduced couplings are still there.

Both matrices are symmetric with a zero diagonal, a row per atom in the order
of ``atoms``.

:doc:`spectra` reads these with the shieldings and draws the multiplets.

Validation
----------

The reference is ``pyscf.prop.ssc``, fed this repository's basis sets, term by
term: ``make_fc``, ``make_fcsd`` less it, ``make_pso`` and ``make_dso``.
``test_mqc_czt_spin_coupling`` pins the three reduced couplings of water in
6-31G to it at Hartree-Fock and at B3LYP, and
``tools/cpu_validation/spin_spin_reference.py`` prints the table it holds.
Relative to each term's largest element they agree to :math:`8\times10^{-8}`
on the contact term, :math:`8\times10^{-6}` on the dipolar one, which either
program has as a difference of two numbers a hundred times its size,
:math:`10^{-8}` on the paramagnetic one and :math:`2\times10^{-7}` on the
diamagnetic one, where the two programs take different quadratures. PBE was
checked by hand for the contact term.
