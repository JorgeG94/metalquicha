================
Plotting spectra
================

A calculation writes *sticks*: a position and a strength for each vibration or
excited state. ``mqc.spectra`` turns the sticks in an output file into a curve
that can be laid over a measured spectrum -- infrared, Raman, UV-vis or NMR --
with the strength converted to what an instrument reports.

It runs no calculation and changes nothing in the Fortran. It reads the JSON a
run wrote, imports nothing from the rest of the package and needs only the
Python standard library, so it works on a laptop with no build of the program.
Only ``plot`` needs matplotlib; ``to_csv`` writes the same curve for any other
plotting program. The NMR experiments that are simulated spin by spin need
numpy and say so when it is missing.

.. code-block:: python

   from mqc import spectra

   ir = spectra.ir("output_water.json", fwhm=20.0, scale=0.96)
   ir.to_csv("water_ir.csv")
   ir.plot("water_ir.png")

   raman = spectra.raman("output_water.json", laser_nm=532.0)
   uv = spectra.uvvis("output_benzene.json", fwhm_ev=0.4, unit="nm")
   h1 = spectra.nmr("output_ethanol.json", "H", reference="output_tms.json")
   cosy = spectra.cosy("output_ethanol.json", "H", reference="output_tms.json",
                       couplings="output_ethanol_j.json")

Each function takes the path of an output file, the dictionary read from one,
or the ``Result`` of a run made in the same session.

The same from a shell, with no Python written:

.. code-block:: bash

   python3 python/mqc/spectra.py ir output_water.json --csv water_ir.csv --plot water_ir.png
   python3 python/mqc/spectra.py raman output_water.json --laser-nm 785 --csv water_raman.csv
   python3 python/mqc/spectra.py uvvis output_benzene.json --unit ev --fwhm 0.3 --csv uv.csv
   python3 python/mqc/spectra.py nmr output_ethanol.json --nucleus H \
       --reference output_tms.json --group 5,6,7 --group 8,9 \
       --couplings output_ethanol_j.json --frequency-mhz 400 --plot ethanol_1h.png
   python3 python/mqc/spectra.py cosy output_ethanol.json --reference output_tms.json \
       --group 5,6,7 --group 8,9 --couplings output_ethanol_j.json --plot ethanol_cosy.png

The command prints the sticks, or the peaks of a two-dimensional spectrum, and
writes the curve or the peaks where ``--csv`` says.
``python/examples/spectra.py`` runs a Hessian and an excited-state deck on water
and makes both spectra from them.

What each spectrum needs
------------------------

.. list-table::
   :header-rows: 1
   :widths: 12 44 44

   * - Spectrum
     - The run
     - Keys read
   * - ``ir``
     - ``"driver": "Hessian"``
     - ``frequencies_cm1``, ``ir_intensities_km_mol``
   * - ``raman``
     - the same, with ``"properties": {"raman": {}}``; see
       :doc:`vibrational_analysis`
     - ``frequencies_cm1``, ``raman_activities_A4_amu``
   * - ``uvvis``
     - ``"driver": "Energy"`` with ``keywords.excited_states``; see
       :doc:`excited_states`
     - ``excitation_energy_ev``, ``oscillator_strength``
   * - ``nmr``
     - ``"properties": {"nmr": {}}``, for the molecule and for the reference
       compound; see :doc:`nmr_shielding`. For multiplets, also
       ``"properties": {"spin_spin_coupling": {}}``
     - ``isotropic`` and ``element`` of each atom; ``j_hz``
   * - ``cosy``, ``tocsy``, ``hsqc``, ``hmbc``
     - both of the above: shieldings and couplings
     - the same
   * - ``dept``
     - shieldings and couplings
     - the same
   * - ``noesy``, ``roesy``
     - the shieldings, and the geometry as an xyz file
     - ``isotropic`` and ``element`` of each atom

An output without the section a spectrum needs is refused with the name of
what to ask for.

What comes back
---------------

Each function returns a ``Spectrum``:

- ``x``, ``y``: the curve.
- ``sticks``: ``(position, strength)`` per line, on the same axis as ``x``.
  These are the calculation's own numbers after any scaling, and what to quote.
- ``x_label``, ``y_label``, ``stick_label``: the units, as text.
- ``warnings``: anything left out or assumed, such as an imaginary mode.
- ``peaks()``: the maxima of the curve, tallest first.
- ``to_csv(path, sticks_path=None)`` and ``plot(path=None, ax=None)``.

``plot`` draws the curve with the sticks on a second axis, and a vibrational
spectrum with the wavenumber falling to the right, as the instruments draw it.
**An infrared spectrum is drawn with its bands hanging from the top**, the way
a transmittance spectrum shows them; what is plotted is still the
absorptivity, on an inverted axis. ``peaks_down=False`` (``--peaks-up`` on the
command line) draws it the other way, and ``peaks_down=True`` inverts any
other spectrum.
Pass ``ax`` to draw into a figure of your own, for instance to overlay an
experiment.

Infrared
--------

.. code-block:: python

   spectra.ir(source, fwhm=20.0, scale=1.0, lineshape="lorentzian",
              xmin=None, xmax=None, step=1.0, min_frequency=10.0)

The curve is the molar absorptivity in L mol\ :sup:`-1` cm\ :sup:`-1` against
wavenumber. An intensity :math:`A` in km/mol is the area of its band,

.. math::

   \varepsilon(\tilde\nu) = \frac{100}{\ln 10}\,\sum_i A_i\, g(\tilde\nu - \tilde\nu_i)

with :math:`g` a line shape of unit area, so a Lorentzian band of width
:math:`w` peaks at :math:`27.65\,A/w`.

``scale`` multiplies every frequency and leaves the intensities alone. Harmonic
frequencies are systematically too high -- by about ten per cent at
Hartree-Fock and three to five at a hybrid functional -- and a single factor
per method and basis is the usual correction.

The output lists all :math:`3N` modes. The six near zero are the translations
and rotations and are left out, as is anything below ``min_frequency``. **An
imaginary mode is left out too and reported in** ``warnings``: the geometry is
then not a minimum, and the spectrum is of a structure that is not one.

Raman
-----

.. code-block:: python

   spectra.raman(source, laser_nm=532.0, temperature=298.15, fwhm=20.0,
                 scale=1.0, lineshape="lorentzian", activities=False, ...)

**An activity is not an intensity.** What the run writes,
:math:`S_i = 45 a_i'^2 + 7\gamma_i'^2`, is a property of the molecule alone.
What a spectrometer records also depends on the laser and on how many
molecules are in each vibrational level, and for light scattered at a right
angle to a polarized beam it is the differential cross section

.. math::

   \frac{d\sigma_i}{d\Omega} = \frac{(2\pi)^4}{45}\,
      (\tilde\nu_0 - \tilde\nu_i)^4\,
      \frac{h}{8\pi^2 c\,\tilde\nu_i}\,
      \frac{S_i}{1 - e^{-hc\tilde\nu_i/kT}}

The curve is that, in cm\ :sup:`2` sr\ :sup:`-1` per cm\ :sup:`-1`, against
the Stokes shift. The :math:`1/\tilde\nu_i` and the thermal factor both lift
the low-frequency lines against the stretches, so a plot of the activities
themselves -- which ``activities=True`` gives, and which is what many
published "calculated Raman spectra" are -- overstates the C-H and O-H region.

**The spectrum is an off-resonance one whatever the laser.** The activities
come from the static polarizability, and the laser wavelength enters through
the fourth-power factor only. Near an electronic absorption the real spectrum
is a resonance Raman one and looks nothing like this.

UV-vis
------

.. code-block:: python

   spectra.uvvis(source, fwhm_ev=0.4, lineshape="gaussian", unit="nm",
                 gauge="length", shift_ev=0.0, xmin=None, xmax=None, points=2000)

The curve is the molar absorptivity against wavelength, energy
(``unit="ev"``) or wavenumber (``unit="cm-1"``). An oscillator strength is the
area of its band over wavenumber,

.. math::

   f = 4.32\times10^{-9} \int \varepsilon(\tilde\nu)\, d\tilde\nu

**The broadening is done in energy whatever the axis**: a band of constant
width in eV is not one of constant width in nm, and broadening in wavelength
makes the short-wavelength bands too narrow. A Gaussian is the default because
the width of an electronic band is mostly unresolved vibrational structure,
which a Lorentzian's long tails misrepresent.

Three things to keep in mind when reading the result:

- **It ends where the states end.** Only the states asked for are there, and
  ``warnings`` says where the highest one is; absorption above it is missing,
  not absent. Ask for more states than the region of interest needs.
- **Dark states are left out.** A triplet out of a closed shell has no
  oscillator strength in the output and contributes nothing.
- ``gauge="velocity"`` uses the velocity-gauge strengths. The two gauges agree
  in a complete basis, so the difference between the curves is a measure of
  the basis set.

``shift_ev`` adds a constant to every excitation energy, for the rigid shift a
method's systematic error is often corrected by.

NMR
---

.. code-block:: python

   spectra.nmr(source, nucleus="H", reference=None, groups=None,
               couplings=None, frequency_mhz=400.0, hetero=None, method="exact",
               fwhm=0.02, fwhm_hz=None, lineshape="lorentzian", ...)

A calculation gives shieldings and a spectrum is drawn in shifts,

.. math::

   \delta = \sigma_\text{ref} - \sigma

so ``reference`` is required: either the reference compound's shielding in
ppm, or the output of an NMR run on the reference compound, whose ``nucleus``
shieldings are then averaged. For H, C and Si that compound is
tetramethylsilane. **Run the reference at the same method and basis as the
molecule.** A shielding's error is tens of ppm and mostly the same for every
nucleus of an element, so it cancels in the difference, and only when both
numbers carry it.

The curve is in nuclei per ppm against the shift, so the area under a line is
the number of nuclei in it, and the axis runs downfield to the left.

``groups`` averages nuclei that exchange. The calculation is of one frozen
geometry, in which the three hydrogens of a methyl group are in three
different places and have three shifts; the experiment sees one line at their
average, because the group rotates. List the atom numbers of each such set,
counted from one as the output counts them:

.. code-block:: python

   spectra.nmr("output_ethanol.json", "H", reference="output_tms.json",
               groups=[[5, 6, 7], [8, 9]])

Atoms in no group stand alone, and nuclei whose shifts coincide are reported as
one line with their count.

For ethanol at Hartree-Fock/cc-pVDZ against tetramethylsilane at the same
level this gives hydrogen lines at 1.24 ppm (three nuclei), 3.17 (two) and
0.25 (the hydroxyl, gas phase), and carbon lines at 17.5 and 54.1 ppm. The
measured values in solution are 1.2 and 3.7, and 18 and 58.

Without ``couplings`` every line is a singlet: the positions and the areas are
a spectrum's and its multiplets are not.

Multiplets
~~~~~~~~~~

``couplings`` is the output of a run with ``properties.spin_spin_coupling``
(see :doc:`spin_spin_coupling`) on the same molecule with the same atom order.
It can be the same file as the shieldings or another one, which is the usual
case: the couplings want a functional, and the shieldings here are
Hartree-Fock.

.. code-block:: python

   spectra.nmr("output_ethanol_shieldings.json", "H",
               reference="output_tms.json",
               groups=[[5, 6, 7], [8, 9]],
               couplings="output_ethanol_couplings.json",
               frequency_mhz=400.0)

A splitting is in hertz and a shift in ppm, so the picture depends on the
spectrometer. ``frequency_mhz`` is the frequency of the *observed* nucleus:
400 for hydrogen on a "400 MHz" instrument, 100.6 for carbon on the same one.
The line width is then ``fwhm_hz``, one hertz unless given.

``method="exact"`` diagonalises the spin Hamiltonian of the observed nuclei,

.. math::

   H = \sum_i \nu_i I_{z,i} + \sum_{i<j} J_{ij}\,\mathbf{I}_i\cdot\mathbf{I}_j

one total projection at a time, and takes the lines from the transitions
between neighbouring projections. That gives the leaning of two multiplets
towards each other and every other second-order effect. It needs numpy and is
limited to twelve nuclei, since the number of spin states doubles with each.

``method="first_order"`` splits each line by its neighbours' counts -- two
neighbours a 1:2:1 triplet, three a 1:3:3:1 quartet. It needs nothing and has
no size limit, and is right only where the shifts are far apart compared with
the couplings; where they are not, ``warnings`` says so.

Either way a set in ``groups`` is treated as equivalent nuclei: one shift, and
to each nucleus outside the set one coupling, the average over the set. The
couplings inside the set then leave no trace, which is why the large geminal
coupling of a methyl group never shows. For a methyl this averaging is also
what the rotation does to its three different vicinal couplings.

``hetero`` lists other elements whose nuclei split the lines too, such as
``hetero=["F"]``. Only hydrogen, fluorine and phosphorus qualify: spin one
half, and the whole of their element. **Couplings to carbon are left out**, as
they are from an ordinary spectrum, because :sup:`13`\ C is one carbon in
ninety; a carbon spectrum drawn this way is the proton-decoupled one unless
``hetero=["H"]`` is given.

For ethanol, with shieldings at Hartree-Fock/cc-pVDZ and couplings at
B3LYP/cc-pVTZ, the methyl line becomes a triplet and the methylene line a
quartet with a spacing of 6.6 Hz, against 7.0 measured. Each is split once
more, by 1.6 and 0.6 Hz, by the hydroxyl hydrogen; in most measured spectra
that hydrogen exchanges between molecules too fast for the splitting to
survive, and leaving atom 4 out of the molecule's couplings is not something
this module does for you.

What to keep in mind:

- **Couplings want a basis made for them.** In an energy basis the pattern
  of a multiplet is reliable and its width good to ten or twenty per cent;
  ``pcJ-1`` or ``pcJ-2`` does better (:doc:`spin_spin_coupling`). All four
  terms of a coupling are in ``j_hz`` unless the run was told to leave some
  out or ran on terco, which has the Fermi-contact term alone; ``terms`` in
  the output says which.
- **The shieldings are closed-shell Hartree-Fock or Kohn-Sham**, which is
  all ``properties.nmr`` computes. A hydroxyl or amine hydrogen is also moved
  by ppm by hydrogen bonding in solution, which a gas-phase molecule knows
  nothing about.
- **A coupling belongs to one geometry.** A vicinal coupling depends on the
  dihedral angle, and a flexible molecule shows the average over its
  conformers, which one calculation does not give.

Two-dimensional NMR
-------------------

Six experiments are drawn from what the two NMR properties already wrote. None
is a new calculation, and each reads its shifts as ``nmr`` does, from
``source`` with a ``reference`` and optional ``groups``. The four between
nuclei of one element take the ``nucleus`` and a ``frequency_mhz``; ``hsqc``
and ``hmbc`` have an axis in ppm for each of two elements and take a
reference for each.

.. list-table::
   :header-rows: 1
   :widths: 14 40 46

   * - Function
     - A cross peak joins
     - Besides the shieldings it needs
   * - ``cosy``
     - two nuclei that are coupled
     - ``couplings``
   * - ``tocsy``
     - two nuclei of one coupled network, whether or not they are coupled to
       each other
     - ``couplings``, and a mixing time
   * - ``noesy``, ``roesy``
     - two nuclei close in space
     - ``geometry``, a tumbling time and a mixing time
   * - ``hsqc``
     - a hydrogen and the carbon it is bonded to
     - ``couplings``, and a reference for each element
   * - ``hmbc``
     - a hydrogen and a carbon two or three bonds away
     - the same

Each returns a ``Spectrum2D``:

- ``x``, ``y``: the directly detected and the indirect shift, in ppm.
- ``z``: the surface, ``z[k][l]`` at ``(x[l], y[k])``.
- ``peaks``: one ``Peak2D`` per correlation, strongest first, with ``x``,
  ``y``, ``strength`` and the atoms at each shift, ``atoms_x`` and
  ``atoms_y``. ``cross_peaks()`` leaves the diagonal out and
  ``strength(a, b)`` looks one pair of atoms up.
- ``peak_label`` says what a strength measures, which differs between
  experiments; ``warnings`` lists what was dropped or assumed.

``to_csv(path, surface_path=None)`` writes the table of peaks and optionally
the surface. ``plot(path=None, ax=None, levels=10, floor=0.03)`` draws
contours spaced by a constant ratio from ``floor`` times the tallest point,
both shifts falling to the right and to the top, negative contours dashed in
another colour.

COSY and TOCSY
~~~~~~~~~~~~~~

.. code-block:: python

   cosy = spectra.cosy("output_ethanol.json", "H", reference="output_tms.json",
                       groups=[[5, 6, 7], [8, 9]],
                       couplings="output_ethanol_couplings.json")
   cosy.plot("ethanol_cosy.png")
   for peak in cosy.cross_peaks():
       print(peak.atoms_x, peak.atoms_y, peak.strength)

   tocsy = spectra.tocsy(..., mixing_ms=80.0)

``method="exact"``, the default, simulates the experiment on the spin
Hamiltonian the one-dimensional spectrum diagonalises: a pulse, the first
evolution, the mixing, the second evolution. For ``cosy`` the mixing is a
second pulse of ``mixing_deg`` degrees, 90 unless given and 45 for the
experiment that thins the diagonal. For ``tocsy`` it is ``mixing_ms``
milliseconds under the couplings alone, as a spin lock leaves them, which
hands magnetisation along a chain: the two ends of ``A-M-X`` correlate though
they are not coupled. What is drawn is the magnitude spectrum, with the line
shape put on as an instrument puts it on, in the time domain.

Every cross peak therefore has its fine structure. In a COSY it is antiphase
in the coupling that made it, in both directions, so **a coupling small
against the line width gives a weak cross peak**: its halves cancel, and what
is left goes as the coupling squared. A peak's ``strength`` is its height in
the magnitude spectrum at the line width ``fwhm_hz`` (2 Hz unless given), the
tallest set to one, read with no other peak's tail under it from the shapes
of its own lines, so it does not move with ``points``. The surface is another
matter: a grid whose step is more than half the line width draws the lines
wider, which the spectrum's warnings say, and the strengths stay as they are.

Nuclei whose shifts are closer than a twentieth of the line width are one
place in the spectrum and share their peaks, as the two hydrogens of a
symmetric molecule do when they were not named in ``groups``.

The simulation needs numpy and holds at most eight nuclei in one coupled
network, since the work grows sixteenfold with each. A calculation gives a
coupling between every two nuclei, however small, so a larger molecule is one
network until ``min_coupling_hz`` sets the couplings below it to zero. That
is not a loss where it is set below the line width: those are the couplings
whose cross peaks cancel. Eight chained nuclei take a few seconds.

``method="map"`` needs nothing and has no limit: a mark at every pair with a
coupling of at least ``min_coupling_hz`` (for ``tocsy``, every pair in one
network), all at one height, the strength of a cross peak being the coupling
in hertz.

Pulses are ideal, nothing relaxes, the TOCSY mixing does not depend on how
far a nucleus is from the lock's frequency, and couplings to other elements
are left out.

NOESY and ROESY
~~~~~~~~~~~~~~~

.. code-block:: python

   noesy = spectra.noesy("output_ethanol.json", "ethanol.xyz", "H",
                         reference="output_tms.json", groups=[[5, 6, 7], [8, 9]],
                         frequency_mhz=400.0, mixing_ms=500.0, correlation_ns=0.05)

A cross peak here comes from two nuclei relaxing each other through space, at
a rate that falls as the sixth power of their distance. ``geometry`` gives the
distances: an xyz file in angstrom or a list of ``(element, x, y, z)``, in the
output's atom order. The peaks are the solution of the relaxation equations
for all the nuclei at once,

.. math::

   \mathbf{A}(t) = e^{-\mathbf{R} t}, \qquad
   R_{ij} = \frac{b_{ij}^2}{10}\left[6 J(2\omega) - J(0)\right], \qquad
   R_{ii} = \sum_{j \ne i} \frac{b_{ij}^2}{10}\left[J(0) + 3 J(\omega) + 6 J(2\omega)\right]

with :math:`b_{ij} = \mu_0 \gamma^2 \hbar / (4\pi r_{ij}^3)` and
:math:`J(\omega) = \tau_c / (1 + \omega^2 \tau_c^2)`, so magnetisation
relayed through a third nucleus is in them. A volume is in nuclei: the
diagonal peak of one nucleus starts at one.

**Two inputs are not computed and decide the answer.** ``correlation_ns`` is
the time the molecule takes to tumble: tens of picoseconds for a small
molecule in a thin solvent, nanoseconds for a protein. Cross peaks are
opposite in sign to the diagonal when it is short and the same sign when it
is long, and they vanish where :math:`\omega\tau_c = \sqrt{5}/2`.
``mixing_ms`` is the mixing time of the experiment. ``leakage_per_s`` adds a
rate at which every nucleus relaxes by other routes.

``roesy`` is the same with the rates of the rotating frame, whose cross peaks
are opposite in sign to the diagonal at every tumbling time.

A list of geometries is an ensemble of conformers, with ``weights`` their
populations; the rates are averaged, which is right for conformers that
interconvert slowly against the tumbling and fast against the mixing.

Every peak is a single line, the molecule tumbles as a rigid sphere with one
correlation time, a methyl group does not rotate, and nothing exchanges.
Hydrogen, fluorine and phosphorus only. Needs numpy.

HSQC and HMBC
~~~~~~~~~~~~~

.. code-block:: python

   hsqc = spectra.hsqc("output_ethanol.json", reference="output_tms.json",
                       indirect_reference="output_tms.json",
                       couplings="output_ethanol_couplings.json",
                       groups=[[5, 6, 7], [8, 9]], edited=True)

The x axis is ``nucleus``, hydrogen unless given, against ``reference``; the y
axis is ``indirect``, carbon unless given, against ``indirect_reference``.
Unlike the one-dimensional spectrum these do use the couplings to carbon: the
experiment detects only the hydrogens on a :sup:`13`\ C.

Magnetisation goes to the carbon and back through delays set for one coupling,
``j_hz``, so a pair with coupling :math:`J` keeps a share of it:

.. math::

   \text{HSQC: } \sin^2\frac{\pi J}{2 J_0}, \qquad
   \text{HMBC: } \left|\sin\frac{\pi J}{2 J_0}\,\cos\frac{\pi J}{2 J_1}\right|

with :math:`J_0` 145 Hz for ``hsqc`` and 8 Hz for ``hmbc``, whose filter
against bonded pairs is set for :math:`J_1`, ``one_bond_hz``, 145 Hz. A peak's
strength is that share times the number of hydrogens, and pairs that keep
less than ``floor`` of theirs are left out. The filter is exact only at
``one_bond_hz``, so a bonded pair some way from it leaks into the HMBC, as it
does on an instrument.

``edited=True`` gives a CH\ :sub:`2` the opposite sign to a CH and a
CH\ :sub:`3`, counting the hydrogens on a carbon as those coupled to it by at
least half of ``j_hz``.

**A coupling across two or three bonds is a few hertz and a sum of terms of
either sign**, so read an HMBC as which carbons a hydrogen can see.

DEPT
~~~~

.. code-block:: python

   spectra.dept("output_ethanol.json", reference="output_tms.json",
                couplings="output_ethanol_couplings.json", angle_deg=135.0)

A one-dimensional carbon spectrum, a ``Spectrum`` like ``nmr``'s, in which
each carbon is weighted by what the last pulse leaves of one with :math:`n`
hydrogens, :math:`n \sin\theta \cos^{n-1}\theta`. At 135 degrees a CH and
a CH\ :sub:`3` point up and a CH\ :sub:`2` down, at 90 only a CH is left, at 45
all three point up, and a carbon with no hydrogen gives no line at any angle.
The hydrogens on a carbon are counted as those coupled to it by at least half
of ``j_hz``, 145 Hz unless given. Nothing is weighted by how far a coupling
is from that.

Conformers
~~~~~~~~~~

.. code-block:: python

   mixed = spectra.ensemble(["output_gauche.json", "output_anti.json"],
                            temperature=298.15)
   spectra.nmr(mixed, "H", reference="output_tms.json", couplings=mixed)

``ensemble`` averages the shieldings and the couplings of several outputs of
one molecule into a document every function here reads. A flexible molecule
shows that average, and a vicinal coupling in particular changes with the
dihedral angle it spans. ``weights`` are the populations; without them they
are Boltzmann factors of each output's ``total_energy`` at ``temperature``,
which is an electronic energy and not a free energy. The outputs have to
describe the same atoms in the same order.

The line width
--------------

Nothing here computes a line width. It stands for everything the calculation
left out -- the lifetime, the solvent, the temperature, the vibrational
structure of an electronic band -- and the defaults, 20 cm\ :sup:`-1` for a
vibration, 0.4 eV for an electronic band and 0.02 ppm for a nucleus, are
conventions. The area under
each band does not depend on it; the peak height does, inversely.

What is not here
----------------

- **Chemical exchange in NMR.** A hydrogen that hops between molecules, and
  the peaks exchange puts in a NOESY, are absent. Conformers are averaged
  only when their outputs are given to ``ensemble``, and nuclei only when
  named in ``groups``.
- **The rest of two-dimensional NMR.** No double-quantum filter, no
  phase-sensitive line shapes, no heteronuclear multiplets, and no relaxation
  during a COSY or a TOCSY.
- **Anharmonicity.** Overtones, combination bands and Fermi resonances are
  absent; the frequencies are harmonic and ``scale`` is the only correction.
- **Vibronic structure** of electronic bands, emission, and circular dichroism.
- **Fragmented runs.** The vibrational analysis of an unfragmented calculation
  is what is read.
