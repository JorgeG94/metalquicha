"""Plottable infrared, Raman, UV-vis and NMR spectra from an output file.

    from mqc import spectra

    ir = spectra.ir("output_water.json", fwhm=20.0, scale=0.96)
    ir.to_csv("water_ir.csv")
    ir.plot("water_ir.png")                # needs matplotlib

    raman = spectra.raman("output_water.json", laser_nm=532.0)
    uv = spectra.uvvis("output_benzene.json", fwhm_ev=0.4, unit="nm")
    h1 = spectra.nmr("output_ethanol.json", "H", reference="output_tms.json")
    cosy = spectra.cosy("output_ethanol.json", "H", reference="output_tms.json",
                        couplings="output_ethanol_j.json")
    cosy.plot("ethanol_cosy.png")

or, with no Python written at all,

    python3 python/mqc/spectra.py ir output_water.json --csv water_ir.csv

A calculation writes *sticks*: a position and a strength per vibration or per
excited state. A spectrum is those sticks each given a line shape and added up,
with the strength converted to what an instrument reports. This module does
that and nothing else. It runs no calculation, imports nothing from the rest of
the package and needs only the standard library, so it works on a machine with
no build. Two things ask for more, and say so when it is missing: `plot` needs
matplotlib, and the exact simulation of NMR multiplets needs numpy, as do the
two-dimensional experiments that are simulated and not merely marked.

What is read, from the JSON a run writes:

  ========  ==========================================  ======================
  spectrum  keys                                        from
  ========  ==========================================  ======================
  ir        ``frequencies_cm1``,                        ``driver: "Hessian"``
            ``ir_intensities_km_mol``
  raman     ``frequencies_cm1``,                        the same, with
            ``raman_activities_A4_amu``                 ``properties.raman``
  uvvis     ``excitation_energy_ev``,                   ``keywords.excited_states``
            ``oscillator_strength``
  nmr       ``isotropic`` and ``element`` per atom      ``properties.nmr``
  ========  ==========================================  ======================

Units of what comes back:

  * **ir**: molar absorptivity, L mol^-1 cm^-1, against cm^-1. The area under
    a band is its intensity: ``epsilon = 100 A / ln 10`` times a line shape of
    unit area, with ``A`` in km/mol.
  * **raman**: differential cross section per unit shift,
    cm^2 sr^-1 per cm^-1, against the Stokes shift in cm^-1. An *activity* is
    not an intensity: the cross section carries the laser frequency to the
    fourth power and the thermal population of the mode, see `raman`.
  * **uvvis**: molar absorptivity, L mol^-1 cm^-1, against eV, nm or cm^-1.
    The area under a band over wavenumber is ``f / 4.32e-9``.
  * **nmr**: nuclei per ppm against the chemical shift in ppm, so the area
    under a line is the number of nuclei in it. Shifts are against a
    reference shielding that has to be supplied, and with the couplings of a
    `properties.spin_spin_coupling` run the lines are split into their
    multiplets; see `nmr`.

  * **cosy, tocsy, noesy, roesy, hsqc, hmbc**: a `Spectrum2D`, a surface over
    two shifts and the table of correlations in it. They are built from the
    same shieldings and couplings, and the Overhauser pair from a geometry
    besides; see each function for what it idealises.

The line width is not computed by anything here. It is a parameter standing for
everything the calculation left out -- lifetime, solvent, temperature, the
vibrational structure of an electronic band -- and the defaults (20 cm^-1 for a
vibration, 0.4 eV for an electronic band, 0.02 ppm for a nucleus) are
conventions, not predictions.
"""

import collections
import json
import math
import sys

__all__ = [
    "Spectrum",
    "Spectrum2D",
    "Peak2D",
    "SpectrumError",
    "ir",
    "raman",
    "uvvis",
    "nmr",
    "cosy",
    "tocsy",
    "noesy",
    "roesy",
    "hsqc",
    "hmbc",
    "dept",
    "ensemble",
    "load",
]


# -- constants --------------------------------------------------------------
#
# CODATA 2018, SI. Used for the Raman cross section and the oscillator-strength
# conversion, both of which are easier to get right in SI and convert once.

_H = 6.62607015e-34  #: J s
_KB = 1.380649e-23  #: J/K
_C = 299792458.0  #: m/s
_NA = 6.02214076e23  #: 1/mol
_E = 1.602176634e-19  #: C
_ME = 9.1093837015e-31  #: kg
_EPS0 = 8.8541878128e-12  #: F/m
_AMU_KG = 1.66053906660e-27

EV_TO_CM1 = _E / (_H * _C * 100.0)  #: 8065.54...
CM1_TO_KELVIN = _H * _C * 100.0 / _KB  #: hc/k, K per cm^-1

#: epsilon [L mol^-1 cm^-1] = IR_KM_MOL_TO_EPSILON * A [km/mol] * shape [1/cm^-1]
IR_KM_MOL_TO_EPSILON = 100.0 / math.log(10.0)

#: f = F_PER_AREA * integral of epsilon [L mol^-1 cm^-1] over wavenumber [cm^-1].
#: In SI the factor is 4 eps0 m_e c^2 ln10 / (N_A e^2), for epsilon in m^2/mol
#: over m^-1; one L mol^-1 cm^-1 cm^-1 is 10 m/mol.
F_PER_AREA = 4.0 * _EPS0 * _ME * _C**2 * math.log(10.0) / (_NA * _E**2) * 10.0

LINESHAPES = ("lorentzian", "gaussian")


class SpectrumError(ValueError):
    """The output file does not hold what the spectrum asked for needs."""


# ---------------------------------------------------------------------------
#  Line shapes
# ---------------------------------------------------------------------------


def lorentzian(x, centre, fwhm):
    """A Lorentzian of unit area and full width `fwhm` at half maximum."""
    half = 0.5 * fwhm
    return half / (math.pi * ((x - centre) ** 2 + half * half))


def gaussian(x, centre, fwhm):
    """A Gaussian of unit area and full width `fwhm` at half maximum."""
    sigma = fwhm / (2.0 * math.sqrt(2.0 * math.log(2.0)))
    arg = (x - centre) / sigma
    return math.exp(-0.5 * arg * arg) / (sigma * math.sqrt(2.0 * math.pi))


def _shape(name):
    if name == "lorentzian":
        return lorentzian
    if name == "gaussian":
        return gaussian
    raise SpectrumError(
        "lineshape is %r; accepted: %s" % (name, ", ".join(LINESHAPES))
    )


def _grid(lo, hi, step):
    if not step > 0.0:
        raise SpectrumError("step must be positive, got %r" % (step,))
    if not hi > lo:
        raise SpectrumError("the range is empty: %r to %r" % (lo, hi))
    count = int(math.floor((hi - lo) / step + 1.0e-9)) + 1
    return [lo + k * step for k in range(count)]


def _broaden(positions, heights, grid, fwhm, lineshape):
    """Sum over sticks of height times a unit-area line at each grid point."""
    if not fwhm > 0.0:
        raise SpectrumError("the line width must be positive, got %r" % (fwhm,))
    shape = _shape(lineshape)
    return [
        sum(h * shape(x, p, fwhm) for p, h in zip(positions, heights)) for x in grid
    ]


# ---------------------------------------------------------------------------
#  The result
# ---------------------------------------------------------------------------


class Spectrum:
    """A broadened spectrum and the sticks it was made from.

    `x` and `y` are the curve. `sticks` is a list of ``(position, strength)``
    in the units of `stick_label`, positions on the same axis as `x`: these
    are the calculation's own numbers after any scaling, and what to quote.
    `warnings` lists anything dropped or assumed on the way.
    """

    def __init__(self, kind, x, y, sticks, x_label, y_label, stick_label, warnings):
        self.kind = kind
        self.x = x
        self.y = y
        self.sticks = sticks
        self.x_label = x_label
        self.y_label = y_label
        self.stick_label = stick_label
        self.warnings = warnings

    def __repr__(self):
        return "Spectrum(%s, %d sticks, %d points, %g to %g)" % (
            self.kind,
            len(self.sticks),
            len(self.x),
            self.x[0],
            self.x[-1],
        )

    def peaks(self):
        """Local maxima of the curve, as ``(x, y)``, tallest first."""
        found = []
        for k in range(1, len(self.y) - 1):
            if self.y[k] > self.y[k - 1] and self.y[k] >= self.y[k + 1]:
                found.append((self.x[k], self.y[k]))
        return sorted(found, key=lambda point: -point[1])

    def to_csv(self, path, sticks_path=None):
        """Write the curve as two columns, and optionally the sticks beside it."""
        with open(path, "w") as handle:
            handle.write("# %s\n" % self.kind)
            handle.write("%s,%s\n" % (_csv(self.x_label), _csv(self.y_label)))
            for x, y in zip(self.x, self.y):
                handle.write("%.6f,%.8e\n" % (x, y))
        if sticks_path is not None:
            with open(sticks_path, "w") as handle:
                handle.write("# %s, sticks\n" % self.kind)
                handle.write("%s,%s\n" % (_csv(self.x_label), _csv(self.stick_label)))
                for x, y in self.sticks:
                    handle.write("%.6f,%.8e\n" % (x, y))

    def plot(self, path=None, ax=None, sticks=True, peaks_down=None, **line_kwargs):
        """Draw the curve with matplotlib, with the sticks on a second axis.

        Returns the axes. `path` saves the figure; `ax` draws into axes of
        the caller's. A vibrational spectrum is drawn with the wavenumber
        falling to the right and an NMR one with the shift falling to the
        right, as the instruments draw them, and an infrared
        one with its bands hanging from the top, as a transmittance spectrum
        shows them. `peaks_down` overrides that either way; the quantity
        plotted is the absorptivity whichever way up it is drawn.
        """
        try:
            import matplotlib

            if ax is None and path is not None:
                matplotlib.use("Agg")
            import matplotlib.pyplot as plt
        except ImportError:
            raise SpectrumError(
                "plot needs matplotlib, which is not installed. to_csv writes the "
                "same curve for any other plotting program."
            )
        if peaks_down is None:
            peaks_down = self.kind == "ir"
        figure = None
        if ax is None:
            figure, ax = plt.subplots(figsize=(7.0, 4.0))
        ax.plot(self.x, self.y, **line_kwargs)
        ax.set_xlabel(self.x_label)
        ax.set_ylabel(self.y_label)
        signed = min(self.y) < 0.0  # an edited spectrum has lines pointing down
        if not signed:
            ax.set_ylim(bottom=0.0)
        if sticks and self.sticks:
            twin = ax.twinx()
            twin.vlines(
                [s[0] for s in self.sticks],
                0.0,
                [s[1] for s in self.sticks],
                colors="0.6",
                linewidth=1.0,
            )
            twin.set_ylabel(self.stick_label)
            if signed:
                # Zero at the same height on both axes.
                low, high = ax.get_ylim()
                tallest = max(abs(s[1]) for s in self.sticks)
                scale = 1.05 * tallest / max(high, -low)
                twin.set_ylim(low * scale, high * scale)
            else:
                twin.set_ylim(bottom=0.0)
            if peaks_down:
                twin.invert_yaxis()
            ax.set_zorder(twin.get_zorder() + 1)
            ax.patch.set_visible(False)
        ax.set_xlim(self.x[0], self.x[-1])
        if self.kind in ("ir", "raman", "nmr"):
            ax.invert_xaxis()
        if peaks_down:
            ax.invert_yaxis()
        if figure is not None:
            figure.tight_layout()
            if path is not None:
                figure.savefig(path, dpi=200)
                plt.close(figure)
        return ax


def _csv(label):
    return label.replace(",", ";")


# ---------------------------------------------------------------------------
#  Reading the output
# ---------------------------------------------------------------------------


def load(source):
    """The output as a dict: from a path, a dict already loaded, or a `Result`.

    A `Result` is recognised by what it offers rather than by its type, since
    this module imports nothing from the package: anything with an
    ``_output_document`` method is asked for the document it wrote.
    """
    if isinstance(source, dict):
        return source
    document = getattr(source, "_output_document", None)
    if callable(document):
        loaded = document()
        if not loaded:
            raise ValueError("this result wrote no output document to read a spectrum from")
        return loaded
    with open(source) as handle:
        return json.load(handle)


def _find(node, key):
    """The first object named `key` anywhere in the output, depth first.

    An unfragmented run holds its sections one level down, under the deck's
    name; looking for the key rather than assuming the path keeps this
    working when that nesting is something else.
    """
    if isinstance(node, dict):
        if key in node and isinstance(node[key], dict):
            return node[key]
        for value in node.values():
            found = _find(value, key)
            if found is not None:
                return found
    elif isinstance(node, list):
        for value in node:
            found = _find(value, key)
            if found is not None:
                return found
    return None


def _vibrations(source, strength_key, what, hint, scale, min_frequency):
    """Scaled frequencies and strengths of the real vibrations, and warnings."""
    block = _find(load(source), "vibrational_analysis")
    if block is None:
        raise SpectrumError(
            'the output has no "vibrational_analysis" section. %s spectra need a '
            'run with "driver": "Hessian".' % what
        )
    if strength_key not in block:
        raise SpectrumError(
            'the vibrational analysis has no "%s". %s' % (strength_key, hint)
        )
    frequencies = block["frequencies_cm1"]
    strengths = block[strength_key]
    if len(frequencies) != len(strengths):
        raise SpectrumError(
            '"frequencies_cm1" and "%s" differ in length' % strength_key
        )
    if not scale > 0.0:
        raise SpectrumError("the frequency scale must be positive, got %r" % (scale,))

    # The list holds all 3N modes: the translations and rotations near zero,
    # and any imaginary mode as a negative number. Neither is a line.
    warnings = []
    imaginary = [f for f in frequencies if f < -min_frequency]
    if imaginary:
        warnings.append(
            "%d imaginary mode(s) left out (%s cm^-1): the geometry is not a "
            "minimum, and the spectrum is of a structure that is not one."
            % (len(imaginary), ", ".join("%.0fi" % -f for f in imaginary))
        )
    kept = [
        (f * scale, s) for f, s in zip(frequencies, strengths) if f >= min_frequency
    ]
    if not kept:
        raise SpectrumError(
            "no vibration above %g cm^-1 in the output" % min_frequency
        )
    return [k[0] for k in kept], [k[1] for k in kept], warnings


def _vibrational_grid(positions, xmin, xmax, step, fwhm):
    lo = 0.0 if xmin is None else xmin
    hi = max(positions) + 10.0 * fwhm + 100.0 if xmax is None else xmax
    if xmax is None:
        hi = math.ceil(hi / 100.0) * 100.0
    return _grid(lo, hi, step)


# ---------------------------------------------------------------------------
#  The three spectra
# ---------------------------------------------------------------------------


def ir(
    source,
    fwhm=20.0,
    scale=1.0,
    lineshape="lorentzian",
    xmin=None,
    xmax=None,
    step=1.0,
    min_frequency=10.0,
):
    """The infrared absorption spectrum of a Hessian run.

    `fwhm` is the full width at half maximum in cm^-1. `scale` multiplies
    every harmonic frequency, which is how the systematic overestimate of a
    method is usually taken out; the intensities are left alone. Modes below
    `min_frequency` -- the six near zero, and imaginary ones -- are left out.
    """
    positions, intensities, warnings = _vibrations(
        source,
        "ir_intensities_km_mol",
        "Infrared",
        "The method's Hessian path did not produce dipole derivatives.",
        scale,
        min_frequency,
    )
    grid = _vibrational_grid(positions, xmin, xmax, step, fwhm)
    heights = [IR_KM_MOL_TO_EPSILON * a for a in intensities]
    curve = _broaden(positions, heights, grid, fwhm, lineshape)
    return Spectrum(
        "ir",
        grid,
        curve,
        list(zip(positions, intensities)),
        "wavenumber / cm^-1",
        "molar absorptivity / L mol^-1 cm^-1",
        "intensity / km mol^-1",
        warnings,
    )


def raman_cross_section(frequency, activity, laser_cm1, temperature):
    """The Stokes differential cross section of one mode, in cm^2 sr^-1.

    For the usual arrangement -- light scattered at a right angle to a
    linearly polarized beam and to its polarization, both polarizations of
    the scattered light collected -- which is what the activity
    ``45 a'^2 + 7 gamma'^2`` is the invariant of:

        d sigma / d Omega = (2 pi)^4 / 45 * (nu0 - nu)^4
                            * h / (8 pi^2 c nu) * S / (1 - exp(-h c nu / k T))

    with the wavenumbers in cm^-1 and `activity` in A^4/amu. The fourth power
    is of the *scattered* frequency, and the last factor is the thermal
    population of the mode, which lifts the low-frequency lines.
    `temperature` zero or negative leaves the population factor out.
    """
    if not laser_cm1 > frequency:
        raise SpectrumError(
            "the laser at %.0f cm^-1 is below the mode at %.0f cm^-1: there is "
            "no Stokes line" % (laser_cm1, frequency)
        )
    # CGS, where the formula is usually written: the polarizability is a
    # volume, so the activity is cm^4/g.
    activity_cgs = activity * 1.0e-32 / (_AMU_KG * 1.0e3)
    h_cgs = _H * 1.0e7
    c_cgs = _C * 1.0e2
    amplitude = h_cgs / (8.0 * math.pi**2 * c_cgs * frequency)
    population = 1.0
    if temperature > 0.0:
        population = 1.0 / (1.0 - math.exp(-CM1_TO_KELVIN * frequency / temperature))
    return (
        (2.0 * math.pi) ** 4
        / 45.0
        * (laser_cm1 - frequency) ** 4
        * amplitude
        * activity_cgs
        * population
    )


def raman(
    source,
    laser_nm=532.0,
    temperature=298.15,
    fwhm=20.0,
    scale=1.0,
    lineshape="lorentzian",
    xmin=None,
    xmax=None,
    step=1.0,
    min_frequency=10.0,
    activities=False,
):
    """The Stokes Raman spectrum of a Hessian run that asked for `properties.raman`.

    The activities in the output are converted to cross sections at the laser
    wavelength `laser_nm` and the `temperature` in kelvin by
    `raman_cross_section`, then broadened. With ``activities=True`` that
    conversion is skipped and the activities themselves are broadened, which
    is what many published "calculated Raman spectra" are and is not what a
    spectrometer records: it overstates the high-frequency stretches against
    everything below them.

    The polarizability behind the activities is the static one, so the
    spectrum is an off-resonance one whatever `laser_nm` says: the laser
    enters through the fourth-power factor alone.
    """
    positions, activity, warnings = _vibrations(
        source,
        "raman_activities_A4_amu",
        "Raman",
        'Ask for them with "properties": {"raman": {}} on the Hessian run.',
        scale,
        min_frequency,
    )
    if not laser_nm > 0.0:
        raise SpectrumError("laser_nm must be positive, got %r" % (laser_nm,))
    grid = _vibrational_grid(positions, xmin, xmax, step, fwhm)
    if activities:
        heights = list(activity)
        y_label = "Raman activity / A^4 amu^-1 per cm^-1"
        stick_label = "activity / A^4 amu^-1"
    else:
        laser_cm1 = 1.0e7 / laser_nm
        heights = [
            raman_cross_section(f, s, laser_cm1, temperature)
            for f, s in zip(positions, activity)
        ]
        y_label = "cross section / cm^2 sr^-1 per cm^-1"
        stick_label = "cross section / cm^2 sr^-1"
    curve = _broaden(positions, heights, grid, fwhm, lineshape)
    return Spectrum(
        "raman",
        grid,
        curve,
        list(zip(positions, heights)),
        "Raman shift / cm^-1",
        y_label,
        stick_label,
        warnings,
    )


UVVIS_UNITS = ("ev", "nm", "cm-1")


def uvvis(
    source,
    fwhm_ev=0.4,
    lineshape="gaussian",
    unit="nm",
    gauge="length",
    shift_ev=0.0,
    xmin=None,
    xmax=None,
    points=2000,
):
    """The electronic absorption spectrum of a run with `keywords.excited_states`.

    Each state is broadened in *energy*, with full width `fwhm_ev`, whatever
    `unit` the axis is reported in: a band of constant width in eV is not one
    of constant width in nm. `unit` is ``"nm"``, ``"ev"`` or ``"cm-1"``, and
    `xmin`/`xmax` are in it. `gauge` picks the oscillator strength:
    ``"length"`` or ``"velocity"``. `shift_ev` is added to every excitation
    energy, for the rigid shift a method's systematic error is often
    corrected by.

    States with no oscillator strength in the output -- triplets out of a
    closed shell -- carry none here either and are left out.
    """
    if unit not in UVVIS_UNITS:
        raise SpectrumError(
            "unit is %r; accepted: %s" % (unit, ", ".join(UVVIS_UNITS))
        )
    if gauge not in ("length", "velocity"):
        raise SpectrumError("gauge is %r; accepted: length, velocity" % (gauge,))
    if points < 2:
        raise SpectrumError("points must be at least 2, got %r" % (points,))
    block = _find(load(source), "excited_states")
    if block is None or "states" not in block:
        raise SpectrumError(
            'the output has no "excited_states" section. A UV-vis spectrum needs '
            '"keywords": {"excited_states": {...}} on an energy run.'
        )
    key = "oscillator_strength" if gauge == "length" else "oscillator_strength_velocity"
    warnings = []
    energies, strengths = [], []
    dark = 0
    for state in block["states"]:
        if key not in state:
            dark += 1
            continue
        energies.append(state["excitation_energy_ev"] + shift_ev)
        strengths.append(state[key])
    if dark:
        warnings.append(
            "%d state(s) carry no oscillator strength in the output and are left "
            "out (spin-forbidden from this reference)." % dark
        )
    if not energies:
        raise SpectrumError(
            'no state in the output has "%s": nothing absorbs' % key
        )
    if min(energies) <= 0.0:
        raise SpectrumError("an excitation energy is not positive after the shift")
    warnings.append(
        "%d state(s) were computed, the highest at %.2f eV: absorption above that "
        "is missing, not absent." % (len(energies), max(energies))
    )

    # The grid is uniform in the unit asked for; the broadening is in energy.
    pad = 3.0 * fwhm_ev
    lo_ev = max(min(energies) - pad, 0.05)
    hi_ev = max(energies) + pad
    if unit == "ev":
        lo = lo_ev if xmin is None else xmin
        hi = hi_ev if xmax is None else xmax
    elif unit == "cm-1":
        lo = lo_ev * EV_TO_CM1 if xmin is None else xmin
        hi = hi_ev * EV_TO_CM1 if xmax is None else xmax
    else:
        lo = _ev_to_nm(hi_ev) if xmin is None else xmin
        hi = _ev_to_nm(lo_ev) if xmax is None else xmax
    if not hi > lo or not lo > 0.0:
        raise SpectrumError("the range is empty or not positive: %r to %r" % (lo, hi))
    grid = [lo + k * (hi - lo) / (points - 1) for k in range(points)]
    if unit == "ev":
        grid_ev = grid
    elif unit == "cm-1":
        grid_ev = [x / EV_TO_CM1 for x in grid]
    else:
        grid_ev = [_ev_to_nm(x) for x in grid]

    # The area under a band over wavenumber is f / F_PER_AREA, so a line of
    # unit area in eV is divided by the eV-to-wavenumber factor.
    heights = [f / F_PER_AREA / EV_TO_CM1 for f in strengths]
    curve = _broaden(energies, heights, grid_ev, fwhm_ev, lineshape)

    if unit == "ev":
        positions = energies
        x_label = "energy / eV"
    elif unit == "cm-1":
        positions = [e * EV_TO_CM1 for e in energies]
        x_label = "wavenumber / cm^-1"
    else:
        positions = [_ev_to_nm(e) for e in energies]
        x_label = "wavelength / nm"
    return Spectrum(
        "uvvis",
        grid,
        curve,
        list(zip(positions, strengths)),
        x_label,
        "molar absorptivity / L mol^-1 cm^-1",
        "oscillator strength",
        warnings,
    )


def _ev_to_nm(value):
    """eV to nm, which is its own inverse."""
    return 1.0e7 / (value * EV_TO_CM1)


def _shieldings(source, nucleus):
    """`(atom, isotropic shielding)` for every atom of element `nucleus`."""
    block = _find(load(source), "nmr_shielding")
    if block is None or "atoms" not in block:
        raise SpectrumError(
            'the output has no "nmr_shielding" section. An NMR spectrum needs '
            '"properties": {"nmr": {}} on the run.'
        )
    atoms = block["atoms"]
    if atoms and "element" not in atoms[0]:
        raise SpectrumError(
            "the shieldings in this output carry no element, so the nuclei "
            "cannot be picked out. Rerun with a current build."
        )
    wanted = nucleus.strip().lower()
    return [
        (entry.get("atom", index + 1), entry["isotropic"])
        for index, entry in enumerate(atoms)
        if entry["element"].strip().lower() == wanted
    ]


def _shifts(source, nucleus, reference, groups, warnings):
    """Chemical shifts of one element: `(atoms, {atom: ppm}, {atom: set})`.

    `groups` are averaged first; `group_of` gives each atom the index of the
    set it was averaged with, a set of its own for an atom in no group.
    """
    if reference is None:
        raise SpectrumError(
            "nmr needs a reference: the reference compound's shielding in ppm, "
            "or the output of an NMR run on it at the same method and basis."
        )
    shieldings = _shieldings(source, nucleus)
    if not shieldings:
        raise SpectrumError("the output has no %s nucleus" % nucleus)
    if isinstance(reference, (int, float)):
        sigma_ref = float(reference)
    else:
        in_reference = _shieldings(reference, nucleus)
        if not in_reference:
            raise SpectrumError("the reference output has no %s nucleus" % nucleus)
        values = [value for _, value in in_reference]
        sigma_ref = sum(values) / len(values)
        spread = max(values) - min(values)
        if spread > 0.05:
            warnings.append(
                "the %d %s shieldings of the reference differ by %.2f ppm and "
                "were averaged to %.3f ppm." % (len(values), nucleus, spread, sigma_ref)
            )

    by_atom = dict(shieldings)
    group_of = {}  # atom -> index of the set it is averaged with
    grouped = set()
    for index, group in enumerate(groups or []):
        missing = [atom for atom in group if atom not in by_atom]
        if missing or not group:
            raise SpectrumError(
                "group %r names atoms that are not %s nuclei of this output: %r"
                % (list(group), nucleus, missing)
            )
        if grouped.intersection(group):
            raise SpectrumError("an atom is in more than one group: %r" % (list(group),))
        grouped.update(group)
        mean = sum(by_atom[atom] for atom in group) / len(group)
        for atom in group:
            by_atom[atom] = mean
            group_of[atom] = index
    for atom, _ in shieldings:
        group_of.setdefault(atom, len(group_of) + len(groups or []) + atom)
    atoms = [atom for atom, _ in shieldings]
    shifts = {atom: sigma_ref - by_atom[atom] for atom in atoms}
    return atoms, shifts, group_of


def nmr(
    source,
    nucleus="H",
    reference=None,
    groups=None,
    couplings=None,
    frequency_mhz=400.0,
    hetero=None,
    method="exact",
    fwhm=0.02,
    fwhm_hz=None,
    lineshape="lorentzian",
    xmin=None,
    xmax=None,
    points=None,
):
    """The NMR spectrum of one element: shifts, and multiplets when given couplings.

    A calculation gives shieldings; a spectrum is drawn in shifts,

        delta = sigma_reference - sigma

    so `reference` is required. It is either the reference compound's
    shielding in ppm, or the output of an NMR run on the reference compound
    -- tetramethylsilane for H, C and Si -- in which case the shieldings of
    its `nucleus` atoms are averaged. **The reference has to come from the
    same method and basis**: the errors of a shielding largely cancel in the
    difference, and only then.

    `groups` is a list of lists of atom numbers, counted from one as the
    output counts them, whose shieldings are averaged before anything else.
    That is how the three hydrogens of a rotating methyl group become one
    line: the calculation is of one frozen geometry and gives them three
    shifts, the experiment sees their average. Atoms in no group stand alone.

    Without `couplings` every line is a singlet: the positions and the
    areas are a spectrum's, its multiplets are not. `fwhm` is in ppm.

    `couplings` is the output of a run with `properties.spin_spin_coupling`
    on the same molecule with the same atom order -- it may be the same file
    as `source`, or one from another method, which is usual since couplings
    want a functional. The lines are then split. A splitting is in hertz and
    a shift in ppm, so the picture depends on the spectrometer:
    `frequency_mhz` is the frequency of the observed nucleus, 400 for
    hydrogen on a "400 MHz" instrument and 100.6 for carbon on the same one.
    The line width becomes `fwhm_hz`, one hertz unless given.

    `method="exact"` diagonalises the spin Hamiltonian of the observed
    nuclei, which gives the leaning of multiplets towards each other and
    every other second-order effect, needs numpy, and is limited to
    `MAX_EXACT_SPINS` nuclei. `method="first_order"` splits each line by its
    neighbours' counts, needs nothing, and is right only where shifts are far
    apart compared with the couplings. Either way a set in `groups` is
    treated as equivalent nuclei: one shift, and one coupling, the average,
    to each nucleus outside it.

    `hetero` lists other elements whose nuclei also split the lines, such as
    ``["F"]``. Only hydrogen, fluorine and phosphorus qualify: spin one half
    and the whole of their element. Couplings to carbon are left out, as 13C
    is one carbon in ninety.
    """
    warnings = []
    atoms, shifts, group_of = _shifts(source, nucleus, reference, groups, warnings)

    if couplings is None:
        lines = [(shifts[atom], 1.0) for atom in atoms]
        if fwhm_hz is not None:
            fwhm = fwhm_hz / _positive(frequency_mhz, "frequency_mhz")
        warnings.append(
            "no spin-spin couplings: every line is a singlet, and nuclei that "
            "exchange are separate lines unless grouped."
        )
        x_label = "%s chemical shift / ppm" % nucleus
    else:
        _positive(frequency_mhz, "frequency_mhz")
        if fwhm_hz is None:
            fwhm_hz = 1.0
        fwhm = fwhm_hz / frequency_mhz
        lines = _coupled_lines(
            atoms, shifts, group_of, couplings, nucleus, hetero, frequency_mhz, method, warnings
        )
        x_label = "%s chemical shift / ppm, at %g MHz" % (nucleus, frequency_mhz)

    # Lines that agree to well inside a line width are one line, so the
    # sticks read as the spectrum does.
    lines.sort()
    merged = []
    for shift, count in lines:
        if merged and abs(shift - merged[-1][0]) < 0.02 * fwhm:
            total = merged[-1][1] + count
            merged[-1] = ((merged[-1][0] * merged[-1][1] + shift * count) / total, total)
        else:
            merged.append((shift, count))
    positions = [line[0] for line in merged]
    counts = [line[1] for line in merged]

    pad = max(25.0 * fwhm, 0.1 * (max(positions) - min(positions)))
    lo = min(positions) - pad if xmin is None else xmin
    hi = max(positions) + pad if xmax is None else xmax
    if not hi > lo:
        raise SpectrumError("the range is empty: %r to %r" % (lo, hi))
    if points is None:
        # Enough to draw the narrowest line: eight points across its width.
        points = min(max(4000, int(8.0 * (hi - lo) / fwhm) + 1), 400000)
    if points < 2:
        raise SpectrumError("points must be at least 2, got %r" % (points,))
    grid = [lo + k * (hi - lo) / (points - 1) for k in range(points)]
    curve = _broaden(positions, counts, grid, fwhm, lineshape)
    return Spectrum(
        "nmr",
        grid,
        curve,
        list(zip(positions, counts)),
        x_label,
        "nuclei per ppm",
        "nuclei",
        warnings,
    )


def _positive(value, name):
    if not value > 0.0:
        raise SpectrumError("%s must be positive, got %r" % (name, value))
    return value


#: Elements whose observed isotope has spin one half and is all, or nearly
#: all, of the element: the ones that split a neighbour's line in an ordinary
#: spectrum. Carbon is absent because 13C is one nucleus in ninety.
SPIN_HALF_ABUNDANT = ("H", "F", "P")
MAX_EXACT_SPINS = 12
MAX_HETERO_PARTNERS = 8


def _coupling_matrix(couplings):
    """`{(atom, atom): J in Hz}` and `{atom: element}` from an output."""
    block = _find(load(couplings), "spin_spin_coupling")
    if block is None or "j_hz" not in block:
        raise SpectrumError(
            'the couplings output has no "spin_spin_coupling" section. Ask for it '
            'with "properties": {"spin_spin_coupling": {}} on the run.'
        )
    numbers = [entry["atom"] for entry in block["atoms"]]
    elements = {entry["atom"]: entry["element"].strip() for entry in block["atoms"]}
    table = {}
    for a, row in zip(numbers, block["j_hz"]):
        for b, value in zip(numbers, row):
            table[(a, b)] = value
    return table, elements


def _mean_coupling(table, set_a, set_b):
    return sum(table[(a, b)] for a in set_a for b in set_b) / (len(set_a) * len(set_b))


def _spin_sets(atoms, shifts, group_of, table):
    """The sets of equivalent nuclei: their atoms, shifts in ppm, couplings in Hz.

    Nuclei averaged together are magnetically equivalent by assumption: one
    shift, and one coupling to each nucleus outside the set. The couplings
    inside the set then do not show and are left out.
    """
    members = {}
    for atom in atoms:
        members.setdefault(group_of[atom], []).append(atom)
    sets = list(members.values())
    j_sets = [
        [0.0 if i == k else _mean_coupling(table, sets[i], sets[k]) for k in range(len(sets))]
        for i in range(len(sets))
    ]
    shift_sets = [shifts[group[0]] for group in sets]
    return sets, shift_sets, j_sets


def _coupled_lines(atoms, shifts, group_of, couplings, nucleus, hetero, frequency, method, warnings):
    """`(shift in ppm, intensity)` of the coupled spectrum of `atoms`."""
    table, elements = _coupling_matrix(couplings)
    missing = [atom for atom in atoms if atom not in elements]
    if missing or any(elements[a].lower() != nucleus.strip().lower() for a in atoms):
        raise SpectrumError(
            "the couplings output does not describe the same molecule: its atoms "
            "and their elements differ from the shieldings'."
        )
    if method not in ("exact", "first_order"):
        raise SpectrumError("method is %r; accepted: exact, first_order" % (method,))

    sets, shift_sets, j_sets = _spin_sets(atoms, shifts, group_of, table)

    def mean_j(set_a, set_b):
        return _mean_coupling(table, set_a, set_b)

    # Nuclei of another element that are all spin one half. Their own
    # frequencies are megahertz away, so each only adds or subtracts half its
    # coupling to a nucleus's frequency, with equal odds.
    partners = []
    for element in hetero or []:
        name = element.strip().capitalize()
        if name.lower() == nucleus.strip().lower():
            continue
        if name not in SPIN_HALF_ABUNDANT:
            raise SpectrumError(
                "hetero element %r: only spin-one-half nuclei that make up their "
                "element are handled (%s)." % (element, ", ".join(SPIN_HALF_ABUNDANT))
            )
        partners += [atom for atom, e in elements.items() if e.capitalize() == name]
    j_hetero = [[mean_j(group, [partner]) for partner in partners] for group in sets]

    lines = []
    if method == "exact":
        if len(atoms) > MAX_EXACT_SPINS:
            raise SpectrumError(
                "%d coupled %s nuclei is %d spin states, too many to diagonalise "
                'here (the limit is %d nuclei). Use method="first_order".'
                % (len(atoms), nucleus, 2 ** len(atoms), MAX_EXACT_SPINS)
            )
        if len(partners) > MAX_HETERO_PARTNERS:
            raise SpectrumError(
                "%d coupled nuclei of other elements is %d simulations, too many "
                'here (the limit is %d). Use method="first_order".'
                % (len(partners), 2 ** len(partners), MAX_HETERO_PARTNERS)
            )
        spin_set = [index for index, group in enumerate(sets) for _ in group]
        n = len(spin_set)
        j_spins = [[j_sets[spin_set[a]][spin_set[b]] for b in range(n)] for a in range(n)]
        for state in range(2 ** len(partners)):
            offsets = [
                sum(
                    j_hetero[index][k] * (0.5 if state >> k & 1 else -0.5)
                    for k in range(len(partners))
                )
                for index in range(len(sets))
            ]
            larmor = [shift_sets[q] * frequency + offsets[q] for q in spin_set]
            for freq, weight in _exact_lines(larmor, j_spins):
                lines.append((freq / frequency, weight / 2 ** len(partners)))
    else:
        for index, group in enumerate(sets):
            pattern = [(shift_sets[index] * frequency, float(len(group)))]
            for other, partner in enumerate(sets):
                if other != index:
                    pattern = _split(pattern, j_sets[index][other], len(partner))
            for k in range(len(partners)):
                pattern = _split(pattern, j_hetero[index][k], 1)
            lines += [(freq / frequency, weight) for freq, weight in pattern]
        close = [
            (a, b)
            for a in range(len(sets))
            for b in range(a)
            if abs(j_sets[a][b]) > 0.1
            and abs(shift_sets[a] - shift_sets[b]) * frequency < 10.0 * abs(j_sets[a][b])
        ]
        if close:
            warnings.append(
                "first-order splitting was used where %d pair(s) of shifts are "
                "within ten couplings of each other: the real multiplets lean "
                'towards each other there, which method="exact" shows.' % len(close)
            )
    warnings.append(
        "couplings to 13C and other dilute or quadrupolar nuclei are left out, "
        "as they are from an ordinary spectrum."
    )
    return lines


def _split(lines, coupling, partners):
    """Each line split by `partners` equivalent spin-one-half nuclei."""
    if partners == 0 or coupling == 0.0:
        return lines
    out = []
    for freq, weight in lines:
        for up in range(partners + 1):
            share = math.comb(partners, up) / 2.0**partners
            out.append((freq + coupling * (up - 0.5 * partners), weight * share))
    return out


def _numpy(what):
    try:
        import numpy
    except ImportError:
        raise SpectrumError("%s needs numpy, which is not installed." % what)
    return numpy


def _hamiltonian_blocks(np, frequencies, couplings):
    """``sum_i nu_i Iz_i + sum_{i<j} J_ij I_i . I_j`` one total projection at a time.

    `{nuclei up: (states, matrix)}`, a state being the integer whose bit `i`
    is set when nucleus `i` is up. Hertz in, hertz out.
    """
    n = len(frequencies)
    blocks = {}
    for state in range(2**n):
        blocks.setdefault(bin(state).count("1"), []).append(state)

    def m(state, i):
        return 0.5 if state >> i & 1 else -0.5

    built = {}
    for up, states in blocks.items():
        index = {state: k for k, state in enumerate(states)}
        ham = np.zeros((len(states), len(states)))
        for state, k in index.items():
            energy = sum(frequencies[i] * m(state, i) for i in range(n))
            for i in range(n):
                for j in range(i):
                    energy += couplings[i][j] * m(state, i) * m(state, j)
                    if (state >> i & 1) != (state >> j & 1):
                        flipped = state ^ (1 << i) ^ (1 << j)
                        ham[index[flipped], k] += 0.5 * couplings[i][j]
            ham[k, k] = energy
        built[up] = (states, ham)
    return built


def _exact_lines(frequencies, couplings):
    """Transitions of coupled spin-one-half nuclei, as `(Hz, intensity)`.

    The Hamiltonian ``sum_i nu_i Iz_i + sum_{i<j} J_ij I_i . I_j`` conserves
    the total projection, so it is diagonalised one projection at a time and
    the lines are the transitions between neighbouring projections, each as
    strong as the square of the lowering operator's element between its two
    states. Normalised so that the intensities sum to the number of nuclei.
    """
    try:
        import numpy as np
    except ImportError:
        raise SpectrumError(
            "the exact spin simulation needs numpy, which is not installed. "
            'method="first_order" needs nothing.'
        )
    n = len(frequencies)
    solved = {}
    for up, (states, ham) in _hamiltonian_blocks(np, frequencies, couplings).items():
        index = {state: k for k, state in enumerate(states)}
        solved[up] = (index,) + tuple(np.linalg.eigh(ham))

    lines = []
    for up in range(1, n + 1):
        upper_index, upper_e, upper_v = solved[up]
        lower_index, lower_e, lower_v = solved[up - 1]
        lowering = np.zeros((len(lower_index), len(upper_index)))
        for state, k in upper_index.items():
            for i in range(n):
                if state >> i & 1:
                    lowering[lower_index[state ^ (1 << i)], k] = 1.0
        strength = (lower_v.T @ lowering @ upper_v) ** 2
        for a in range(len(lower_e)):
            for b in range(len(upper_e)):
                if strength[a, b] > 1.0e-9:
                    lines.append((float(upper_e[b] - lower_e[a]), float(strength[a, b])))
    total = sum(weight for _, weight in lines)
    # Combination lines, where several nuclei flip at once, are allowed and
    # for coupled nuclei far apart in shift are a part in a billion: dropped.
    return [
        (freq, weight * n / total) for freq, weight in lines if weight * n / total > 1.0e-6
    ]


# ---------------------------------------------------------------------------
#  Two-dimensional NMR
# ---------------------------------------------------------------------------
#
# Every experiment here is built from numbers a run already wrote: shieldings,
# Fermi-contact couplings, and for the Overhauser experiments a geometry. None
# of them is a new calculation, and each says in its docstring what it
# idealises about the pulse sequence.

Peak2D = collections.namedtuple("Peak2D", "x y strength atoms_x atoms_y")
Peak2D.__doc__ = """One correlation: where it sits, how strong, and between which atoms.

`x` is the shift on the directly detected axis and `y` on the indirect one,
both in ppm. `atoms_x` and `atoms_y` are the atoms, counted from one as the
output counts them, whose nuclei are at those shifts; they are the same
atoms on a diagonal peak. What `strength` measures is the spectrum's
`peak_label`.
"""

#: The most nuclei one coupled network may hold in an exact two-dimensional
#: simulation. The work grows sixteenfold with each one added.
MAX_2D_SPINS = 8

#: Line width of an exact two-dimensional simulation when none is asked for, Hz.
DEFAULT_2D_FWHM_HZ = 2.0

#: Shifts closer than this share of the line width are one place in a
#: two-dimensional spectrum: their peaks cannot be told apart.
SAME_SHIFT = 0.05

#: Spacing of the points a peak's height is read from, as a share of the line
#: width.
FINE_STEP = 0.125

#: Detected transitions held before their lines are summed into a spectrum.
LINES_HELD = 512

#: Nuclear g factors of the isotopes the Overhauser experiments handle: spin
#: one half and all of their element.
_G_FACTORS = {"H": 5.5856946893, "F": 5.257736, "P": 2.26320}
_MU_N = 5.0507837461e-27  #: nuclear magneton, J/T
_HBAR = _H / (2.0 * math.pi)
_MU0_OVER_4PI = 1.0e-7  #: T m/A, to the nine digits that matter here
_HARTREE_J = 4.3597447222071e-18


class Spectrum2D:
    """A two-dimensional spectrum: a surface, and the correlations in it.

    `x` is the directly detected axis and `y` the indirect one, both in ppm.
    `z[k][l]` is the surface at ``(x[l], y[k])``, a list of rows, or a numpy
    array where numpy built it. `peaks` is a list of `Peak2D`, strongest
    first: what to quote, and what a table of correlations is made from.
    `warnings` lists anything dropped or assumed on the way.
    """

    def __init__(self, kind, x, y, z, peaks, x_label, y_label, z_label, peak_label, warnings):
        self.kind = kind
        self.x = x
        self.y = y
        self.z = z
        self.peaks = peaks
        self.x_label = x_label
        self.y_label = y_label
        self.z_label = z_label
        self.peak_label = peak_label
        self.warnings = warnings

    def __repr__(self):
        return "Spectrum2D(%s, %d peaks, %d of them off the diagonal, %d by %d points)" % (
            self.kind,
            len(self.peaks),
            len(self.cross_peaks()),
            len(self.x),
            len(self.y),
        )

    def cross_peaks(self):
        """The peaks between different nuclei, strongest first."""
        return [peak for peak in self.peaks if peak.atoms_x != peak.atoms_y]

    def strength(self, atom_x, atom_y):
        """The strength of the peak between two atoms, zero when there is none."""
        for peak in self.peaks:
            if atom_x in peak.atoms_x and atom_y in peak.atoms_y:
                return peak.strength
        return 0.0

    def to_csv(self, path, surface_path=None):
        """Write the table of peaks, and optionally the surface as x, y, z rows."""
        with open(path, "w") as handle:
            handle.write("# %s, peaks\n" % self.kind)
            handle.write(
                "%s,%s,%s,atoms on x,atoms on y\n"
                % (_csv(self.x_label), _csv(self.y_label), _csv(self.peak_label))
            )
            for peak in self.peaks:
                handle.write(
                    "%.6f,%.6f,%.8e,%s,%s\n"
                    % (
                        peak.x,
                        peak.y,
                        peak.strength,
                        " ".join(str(atom) for atom in peak.atoms_x),
                        " ".join(str(atom) for atom in peak.atoms_y),
                    )
                )
        if surface_path is not None:
            with open(surface_path, "w") as handle:
                handle.write("# %s, surface\n" % self.kind)
                handle.write(
                    "%s,%s,%s\n" % (_csv(self.x_label), _csv(self.y_label), _csv(self.z_label))
                )
                for y, row in zip(self.y, self.z):
                    for x, z in zip(self.x, row):
                        handle.write("%.6f,%.6f,%.8e\n" % (x, y, z))

    def plot(self, path=None, ax=None, levels=10, floor=0.03, **contour_kwargs):
        """Draw the surface as contours with matplotlib.

        Returns the axes. `path` saves the figure; `ax` draws into axes of
        the caller's. Both shifts fall towards the right and the top, as the
        instruments draw them. The contours are `levels` heights spaced by a
        constant ratio from `floor` times the tallest point up to it;
        negative ones, which an Overhauser spectrum of a small molecule and
        an edited HSQC have, are drawn dashed in another colour.
        """
        try:
            import matplotlib

            if ax is None and path is not None:
                matplotlib.use("Agg")
            import matplotlib.pyplot as plt
        except ImportError:
            raise SpectrumError(
                "plot needs matplotlib, which is not installed. to_csv writes the "
                "peaks and the surface for any other plotting program."
            )
        if levels < 1 or not 0.0 < floor < 1.0:
            raise SpectrumError("plot needs at least one level and a floor between 0 and 1")
        top = max(max(abs(value) for value in row) for row in self.z)
        if not top > 0.0:
            raise SpectrumError("the surface is zero everywhere: there is nothing to draw")
        heights = [top * floor ** (1.0 - k / float(levels)) for k in range(levels)]
        figure = None
        if ax is None:
            figure, ax = plt.subplots(figsize=(6.0, 5.6))
        contour_kwargs.setdefault("linewidths", 0.7)
        ax.contour(self.x, self.y, self.z, levels=heights, colors="C0", **contour_kwargs)
        if min(min(row) for row in self.z) < -heights[0]:
            ax.contour(
                self.x,
                self.y,
                self.z,
                levels=[-height for height in reversed(heights)],
                colors="C3",
                linestyles="dashed",
                **contour_kwargs
            )
        if self.x_label == self.y_label:
            lo = max(min(self.x), min(self.y))
            hi = min(max(self.x), max(self.y))
            ax.plot([lo, hi], [lo, hi], color="0.75", linewidth=0.6, zorder=0)
        ax.set_xlabel(self.x_label)
        ax.set_ylabel(self.y_label)
        ax.set_xlim(max(self.x), min(self.x))
        ax.set_ylim(max(self.y), min(self.y))
        if figure is not None:
            figure.tight_layout()
            if path is not None:
                figure.savefig(path, dpi=200)
                plt.close(figure)
        return ax


def ensemble(sources, weights=None, temperature=298.15):
    """Several conformers' outputs as one: shieldings and couplings averaged.

    What comes back is a document any NMR function here takes as `source`,
    `reference` or `couplings`. A flexible molecule shows the average over
    the conformers it visits, of each shielding and of each coupling, and a
    vicinal coupling in particular changes with the dihedral angle it spans.

    `weights` are the populations, in any units. Without them they are
    Boltzmann factors at `temperature`, in kelvin, of the ``total_energy``
    each output reports, which is an electronic energy and not a free energy.
    Every output has to describe the same atoms in the same order. A section
    is averaged when every output has it and refused when only some do.
    """
    if isinstance(sources, (str, dict)):
        raise SpectrumError("ensemble takes a list of outputs, one per conformer")
    documents = [load(source) for source in sources]
    if not documents:
        raise SpectrumError("ensemble needs at least one output")
    if weights is None:
        energies = [_find_number(document, "total_energy") for document in documents]
        if any(energy is None for energy in energies):
            raise SpectrumError(
                "an output reports no total_energy to weight it by; give weights"
            )
        _positive(temperature, "temperature")
        lowest = min(energies)
        weights = [
            math.exp(-(energy - lowest) * _HARTREE_J / (_KB * temperature))
            for energy in energies
        ]
    weights = [float(weight) for weight in weights]
    if len(weights) != len(documents) or min(weights) < 0.0 or not sum(weights) > 0.0:
        raise SpectrumError(
            "ensemble needs one weight for each output, none negative and not all zero"
        )
    total = sum(weights)
    weights = [weight / total for weight in weights]

    def averaged(key, same):
        blocks = [_find(document, key) for document in documents]
        if all(block is None for block in blocks):
            return None
        if any(block is None for block in blocks):
            raise SpectrumError(
                'only some of the outputs have a "%s" section; every conformer '
                "needs the same properties." % key
            )
        first = same(blocks[0])
        if any(same(block) != first for block in blocks):
            raise SpectrumError(
                'the "%s" sections do not describe the same atoms in the same order, '
                "or the same terms of a coupling" % key
            )
        return blocks

    merged = {"weights": weights}
    blocks = averaged(
        "nmr_shielding",
        lambda block: [(a.get("atom"), a.get("element", "").strip()) for a in block["atoms"]],
    )
    if blocks is not None:
        atoms = []
        for index, entry in enumerate(blocks[0]["atoms"]):
            mean = sum(
                weight * block["atoms"][index]["isotropic"]
                for weight, block in zip(weights, blocks)
            )
            atoms.append(dict(entry, isotropic=mean))
        merged["nmr_shielding"] = {"atoms": atoms}
    # The terms as well as the atoms: a matrix of four terms averaged with
    # one of the contact term alone would be neither.
    blocks = averaged(
        "spin_spin_coupling",
        lambda block: (
            [(a.get("atom"), a.get("element", "").strip()) for a in block["atoms"]],
            sorted(block.get("terms", [])),
        ),
    )
    if blocks is not None:
        size = len(blocks[0]["atoms"])
        j_hz = [
            [
                sum(weight * block["j_hz"][a][b] for weight, block in zip(weights, blocks))
                for b in range(size)
            ]
            for a in range(size)
        ]
        merged["spin_spin_coupling"] = {
            "terms": blocks[0].get("terms", []),
            "atoms": blocks[0]["atoms"],
            "j_hz": j_hz,
        }
    if len(merged) == 1:
        raise SpectrumError(
            'the outputs have neither an "nmr_shielding" nor a "spin_spin_coupling" section'
        )
    return {"ensemble": merged}


def _find_number(node, key):
    """The first number named `key` anywhere in the output, depth first."""
    if isinstance(node, dict):
        value = node.get(key)
        if isinstance(value, (int, float)) and not isinstance(value, bool):
            return float(value)
        for value in node.values():
            found = _find_number(value, key)
            if found is not None:
                return found
    elif isinstance(node, list):
        for value in node:
            found = _find_number(value, key)
            if found is not None:
                return found
    return None


def _axis(shifts, lo, hi, pad, points):
    """`points` shifts from `lo` to `hi`, either defaulting to `pad` past the lines."""
    lo = min(shifts) - pad if lo is None else lo
    hi = max(shifts) + pad if hi is None else hi
    if not hi > lo:
        raise SpectrumError("the range is empty: %r to %r" % (lo, hi))
    if points < 2:
        raise SpectrumError("points must be at least 2, got %r" % (points,))
    return [lo + k * (hi - lo) / (points - 1) for k in range(points)]


def _surface(peaks, x, y, fwhm_x, fwhm_y):
    """Each peak as its strength times a Lorentzian of unit height in each direction."""
    try:
        import numpy as np
    except ImportError:
        np = None
    if np is not None:
        gx = np.asarray(x)
        gy = np.asarray(y)
        z = np.zeros((len(y), len(x)))
        for peak in peaks:
            along_x = 1.0 / (1.0 + ((gx - peak.x) / (0.5 * fwhm_x)) ** 2)
            along_y = 1.0 / (1.0 + ((gy - peak.y) / (0.5 * fwhm_y)) ** 2)
            z += peak.strength * along_y[:, None] * along_x[None, :]
        return z
    z = [[0.0] * len(x) for _ in y]
    for peak in peaks:
        along_x = [1.0 / (1.0 + ((value - peak.x) / (0.5 * fwhm_x)) ** 2) for value in x]
        along_y = [1.0 / (1.0 + ((value - peak.y) / (0.5 * fwhm_y)) ** 2) for value in y]
        for row, height in zip(z, along_y):
            scaled = peak.strength * height
            for k, value in enumerate(along_x):
                row[k] += scaled * value
    return z


def _coupled_sets(source, nucleus, reference, couplings, groups, warnings):
    """The sets of equivalent `nucleus` atoms with their shifts and couplings."""
    atoms, shifts, group_of = _shifts(source, nucleus, reference, groups, warnings)
    if couplings is None:
        raise SpectrumError(
            "this experiment correlates nuclei through their couplings: give the "
            'output of a run with "properties": {"spin_spin_coupling": {}} as couplings.'
        )
    table, elements = _coupling_matrix(couplings)
    missing = [atom for atom in atoms if atom not in elements]
    if missing or any(elements[a].lower() != nucleus.strip().lower() for a in atoms):
        raise SpectrumError(
            "the couplings output does not describe the same molecule: its atoms "
            "and their elements differ from the shieldings'."
        )
    return _spin_sets(atoms, shifts, group_of, table)


def _networks(j_sets):
    """The sets of nuclei joined by a coupling, directly or through others."""
    unseen = set(range(len(j_sets)))
    networks = []
    while unseen:
        reached = [unseen.pop()]
        for index in reached:
            for other in sorted(unseen):
                if j_sets[index][other] != 0.0:
                    unseen.discard(other)
                    reached.append(other)
        networks.append(sorted(reached))
    return sorted(networks)


def _eigen_system(np, frequencies, couplings):
    """The spin Hamiltonian diagonalised: energies in hertz, and its eigenvectors.

    Rows of the eigenvectors are spin states as `_hamiltonian_blocks` numbers
    them, columns the eigenstates, ordered by how many nuclei are up. The
    third item is that count for each eigenstate.
    """
    dim = 2 ** len(frequencies)
    energies = np.zeros(dim)
    vectors = np.zeros((dim, dim))
    ups = np.zeros(dim, dtype=int)
    column = 0
    for up, (states, ham) in sorted(_hamiltonian_blocks(np, frequencies, couplings).items()):
        values, block = np.linalg.eigh(ham)
        last = column + len(states)
        energies[column:last] = values
        vectors[np.ix_(states, range(column, last))] = block
        ups[column:last] = up
        column = last
    return energies, vectors, ups


def _pulse(np, n, degrees):
    """A pulse of the given flip angle about x on all `n` nuclei, in the spin states."""
    half = 0.5 * math.radians(degrees)
    one = np.array(
        [[math.cos(half), -1j * math.sin(half)], [-1j * math.sin(half), math.cos(half)]]
    )
    pulse = np.ones((1, 1), dtype=complex)
    for _ in range(n):
        pulse = np.kron(one, pulse)
    return pulse


def _isotropic_mixing(np, couplings, seconds):
    """Evolution under the couplings alone for `seconds`, in the spin states."""
    n = len(couplings)
    mixing = np.zeros((2**n, 2**n), dtype=complex)
    for states, ham in _hamiltonian_blocks(np, [0.0] * n, couplings).values():
        values, block = np.linalg.eigh(ham)
        phases = np.exp(-2j * math.pi * values * seconds)
        mixing[np.ix_(states, states)] = (block * phases) @ block.T
    return mixing


def _coherence_transfer(np, frequencies, couplings, mixer):
    """Every peak of ``90 - t1 - mixer - t2``, one detected transition at a time.

    Yields `(nu2, nu1, amplitude)`: the frequency in hertz of a transition
    detected in t2, the frequencies of every transition that evolved in t1,
    and the complex amplitude each of those passes to it. `mixer` is the
    propagator of whatever stands between the two evolutions, in the spin
    states.

    After the first pulse the density matrix is the transverse magnetisation
    of every nucleus. The half of it kept is the lowering operator, which is
    the choice a phase cycle or a gradient pair makes and what gives one
    peak, not a pair mirrored about zero, per pair of transitions. Each
    element ``(a, b)`` of it turns at ``E_b - E_a`` through t1, the mixer
    spreads it over the others, and the raising operator picks out of the
    result the elements ``(c, d)`` that give signal, at ``E_d - E_c``:

        amplitude = F+[d, c] M[c, a] F-[a, b] conj(M[d, b])

    in the eigenstates of the Hamiltonian. No relaxation, and pulses that
    turn every nucleus by the same angle.
    """
    n = len(frequencies)
    energies, vectors, ups = _eigen_system(np, frequencies, couplings)
    raising = np.zeros((2**n, 2**n))
    for state in range(2**n):
        for i in range(n):
            if not state >> i & 1:
                raising[state | (1 << i), state] = 1.0
    raising = vectors.T @ raising @ vectors
    mixed = vectors.T @ mixer @ vectors
    keep = 1.0e-10 * n

    lower_a, upper_b = np.nonzero(np.abs(raising.T) > keep)
    start = raising.T[lower_a, upper_b]
    nu1 = energies[upper_b] - energies[lower_a]
    conj_mixed = np.conj(mixed)
    upper_d, lower_c = np.nonzero(np.abs(raising) > keep)
    for d, c in zip(upper_d, lower_c):
        amplitude = raising[d, c] * mixed[c, lower_a] * start * conj_mixed[d, upper_b]
        yield energies[d] - energies[c], nu1, amplitude


def _lorentzian_lines(np, offsets, fwhm_hz):
    """The complex line of unit height `fwhm_hz` wide, at `offsets` hertz from its centre."""
    return 1.0 / (1.0 - 2j * offsets / fwhm_hz)


def _tallest_point(np, spectrum):
    """The height of a magnitude spectrum sampled finer than its lines are wide.

    The tallest sample, raised by what a parabola through its neighbours along
    each axis says lies between the samples.
    """
    magnitude = np.abs(spectrum)
    k, l = np.unravel_index(int(np.argmax(magnitude)), magnitude.shape)
    height = float(magnitude[k, l])
    for line, at in ((magnitude[:, l], k), (magnitude[k, :], l)):
        if 0 < at < len(line) - 1:
            before, here, after = float(line[at - 1]), float(line[at]), float(line[at + 1])
            bend = before - 2.0 * here + after
            if bend < 0.0:
                height -= (before - after) ** 2 / (8.0 * bend)
    return height


def _correlation(
    kind,
    source,
    nucleus,
    reference,
    couplings,
    groups,
    frequency_mhz,
    method,
    mixer,
    min_coupling_hz,
    fwhm_hz,
    points,
    xmin,
    xmax,
):
    """A homonuclear spectrum whose peaks come through the couplings.

    `mixer(np, couplings)` gives the propagator between the two evolution
    times for one network of nuclei.
    """
    _positive(frequency_mhz, "frequency_mhz")
    if method not in ("exact", "map"):
        raise SpectrumError("method is %r; accepted: exact, map" % (method,))
    if min_coupling_hz < 0.0:
        raise SpectrumError("min_coupling_hz must not be negative, got %r" % (min_coupling_hz,))
    warnings = []
    sets, shift_sets, j_sets = _coupled_sets(
        source, nucleus, reference, couplings, groups, warnings
    )
    dropped = 0
    for a in range(len(sets)):
        for b in range(len(sets)):
            if a != b and abs(j_sets[a][b]) < min_coupling_hz:
                dropped += a < b and j_sets[a][b] != 0.0
                j_sets[a][b] = 0.0
    if dropped:
        warnings.append(
            "%d coupling(s) below %g Hz were set to zero." % (dropped, min_coupling_hz)
        )
    warnings.append(
        "couplings to other elements are left out: every multiplet is as it "
        "would be with those nuclei decoupled."
    )
    label = "%s chemical shift / ppm, at %g MHz" % (nucleus, frequency_mhz)

    if method == "map":
        peaks = [
            Peak2D(
                shift_sets[a], shift_sets[a], float(len(sets[a])), tuple(sets[a]), tuple(sets[a])
            )
            for a in range(len(sets))
        ]
        if kind == "cosy":
            joined = [
                (a, b)
                for a in range(len(sets))
                for b in range(len(sets))
                if a != b and j_sets[a][b] != 0.0
            ]
        else:
            joined = [
                (a, b) for network in _networks(j_sets) for a in network for b in network if a != b
            ]
        for a, b in joined:
            peaks.append(
                Peak2D(
                    shift_sets[a], shift_sets[b], abs(j_sets[a][b]), tuple(sets[a]), tuple(sets[b])
                )
            )
        if fwhm_hz is None:
            fwhm_hz = 4.0
        fwhm = fwhm_hz / frequency_mhz
        pad = max(25.0 * fwhm, 0.1 * (max(shift_sets) - min(shift_sets)))
        grid = _axis(shift_sets, xmin, xmax, pad, points)
        marks = [peak._replace(strength=1.0) for peak in peaks]
        warnings.append(
            "a map shows which nuclei are correlated and nothing about how "
            "strongly: every peak is drawn at one height, and the strength of a "
            'cross peak is the coupling behind it. method="exact" simulates the '
            "experiment."
        )
        peaks.sort(key=lambda peak: (peak.atoms_x != peak.atoms_y, -peak.strength))
        return Spectrum2D(
            kind, grid, list(grid), _surface(marks, grid, grid, fwhm, fwhm), peaks,
            label, label, "correlation", "nuclei on the diagonal, |J| / Hz off it", warnings,
        )

    np = _numpy("the simulation of a two-dimensional spectrum")
    networks = _networks(j_sets)
    largest = max(sum(len(sets[index]) for index in network) for network in networks)
    if largest > MAX_2D_SPINS:
        raise SpectrumError(
            "%d %s nuclei are coupled into one network, and %d is the most this "
            "simulates. Raise min_coupling_hz, which cuts the couplings too small "
            'to give a cross peak, or ask for method="map".' % (largest, nucleus, MAX_2D_SPINS)
        )

    # Peaks land on a periodic grid of frequencies, which is what a Fourier
    # transform of sampled signal gives; the line shape is then put on in the
    # time domain, as an instrument's is.
    span = max(shift_sets) - min(shift_sets)
    pad = max(0.1 * span, 40.0 / frequency_mhz)
    lo = min(shift_sets) - pad if xmin is None else xmin
    hi = max(shift_sets) + pad if xmax is None else xmax
    if not hi > lo:
        raise SpectrumError("the range is empty: %r to %r" % (lo, hi))
    if points < 16:
        raise SpectrumError("points must be at least 16, got %r" % (points,))
    step = (hi - lo) * frequency_mhz / points  # Hz
    if fwhm_hz is None:
        fwhm_hz = DEFAULT_2D_FWHM_HZ
    _positive(fwhm_hz, "fwhm_hz")
    # A line narrower than two steps of the grid cannot be drawn. The surface
    # is then drawn wider; the strengths in the table are not read off it and
    # stay at the width asked for.
    drawn_hz = max(fwhm_hz, 2.0 * step)
    if drawn_hz > fwhm_hz:
        warnings.append(
            "the grid's step is %.2f Hz, so the surface is drawn with lines %.2f Hz "
            "wide and not %.2f Hz; the strengths in the peak table are at %.2f Hz. "
            "Raise points or narrow the range to draw them as narrow."
            % (step, drawn_hz, fwhm_hz, fwhm_hz)
        )
    binned = np.zeros((points, points), dtype=complex)  # [detected, evolved]

    def shaped(lines, spacing):
        """Lines on a periodic grid `spacing` hertz apart, given the shape an instrument gives."""
        size = lines.shape[0]
        decay = np.exp(-math.pi * drawn_hz * np.arange(size) / (size * spacing))
        decay[0] *= 0.5  # the first point of a sampled decay counts for half
        return np.fft.fft2(np.fft.ifft2(lines) * decay[:, None] * decay[None, :])

    def spread(index, share, amplitude, size):
        """`amplitude` put on points `index` and `index + 1`, `share` of it on the second."""
        point = np.concatenate([index, index + 1])
        weights = np.concatenate([amplitude * (1.0 - share), amplitude * share])
        keep = (point >= 0) & (point < size)
        return np.bincount(
            point[keep], weights=weights.real[keep], minlength=size
        ) + 1j * np.bincount(point[keep], weights=weights.imag[keep], minlength=size)

    set_hz = np.asarray(shift_sets) * frequency_mhz
    origin = lo * frequency_mhz
    max_j = max(max(abs(value) for value in row) for row in j_sets)
    heights = {}
    members = {}
    lost = largest_line = 0.0
    for network in networks:
        spin_set = [index for index in network for _ in sets[index]]
        n = len(spin_set)
        larmor = [shift_sets[q] * frequency_mhz for q in spin_set]
        j_spins = [[j_sets[spin_set[a]][spin_set[b]] for b in range(n)] for a in range(n)]

        # A line belongs to the nuclei whose shift it is nearest. Sets whose
        # shifts cannot be told apart at this line width share their peaks:
        # given to one of them, the other would have none.
        places = []
        for q in sorted(network, key=lambda index: set_hz[index]):
            if places and set_hz[q] - set_hz[places[-1][-1]] < SAME_SHIFT * fwhm_hz:
                places[-1].append(q)
            else:
                places.append([q])
        place_hz = np.array([np.mean(set_hz[place]) for place in places])
        # Each pair of places also gets a spectrum of its own, so that a
        # peak's height can be read with no other peak's tail under it: every
        # line's own shape, summed where the multiplet can stand, as wide as
        # its couplings add up to. No line is moved to a grid point for it.
        offsets = []
        for place in places:
            reach = max(
                0.5 * sum(abs(j_sets[q][other]) * len(sets[other]) for other in network) + max_j
                for q in place
            ) + 4.0 * fwhm_hz
            count = int(math.ceil(reach / (FINE_STEP * fwhm_hz)))
            offsets.append(FINE_STEP * fwhm_hz * np.arange(-count, count + 1))
        own = {}
        rows = [[] for _ in places]
        columns = [[[] for _ in places] for _ in places]

        def gather(d):
            """Add the lines held for detected place `d` to its spectra."""
            if not rows[d]:
                return
            across = np.array(rows[d]).T
            for e in range(len(places)):
                own[(d, e)] = own.get((d, e), 0.0) + across @ np.array(columns[d][e])
                columns[d][e] = []
            rows[d] = []

        evolving = None
        for nu2, nu1, amplitude in _coherence_transfer(np, larmor, j_spins, mixer(np, j_spins)):
            # On the surface a line between two points of the grid is shared
            # between them in proportion, so that two lines of opposite sign
            # closer than a step leave what an instrument would see and not
            # nothing.
            place = (nu1 - origin) / step
            column = np.floor(place).astype(int)
            share = place - column
            row = int(math.floor((nu2 - origin) / step))
            row_share = (nu2 - origin) / step - row
            size = np.abs(amplitude)
            largest_line = max(largest_line, float(size.max()))
            outside = ~((column >= 0) & (column + 1 < points))
            if outside.any():
                lost = max(lost, float(size[outside].max()))
            across = spread(column, share, amplitude, points)
            for target, part in ((row, 1.0 - row_share), (row + 1, row_share)):
                if 0 <= target < points:
                    binned[target] += part * across
                else:
                    lost = max(lost, float(size.max()))

            if evolving is None:
                # The transitions that evolve are the same for every detected
                # one; only their amplitudes differ.
                nearest = np.argmin(np.abs(nu1[:, None] - place_hz[None, :]), axis=1)
                evolving = []
                for e in range(len(places)):
                    mine = nearest == e
                    shapes = _lorentzian_lines(
                        np, offsets[e][None, :] + place_hz[e] - nu1[mine, None], fwhm_hz
                    )
                    evolving.append((mine, shapes))
            d = int(np.argmin(np.abs(nu2 - place_hz)))
            rows[d].append(_lorentzian_lines(np, offsets[d] + place_hz[d] - nu2, fwhm_hz))
            for e, (mine, shapes) in enumerate(evolving):
                columns[d][e].append(amplitude[mine] @ shapes)
            if len(rows[d]) >= LINES_HELD:
                gather(d)
        for d in range(len(places)):
            gather(d)
        for (d, e), spectrum in own.items():
            height = _tallest_point(np, spectrum)
            if height > 0.0:
                key = (tuple(places[d]), tuple(places[e]))
                heights[key] = height
                members[key[0]] = members[key[1]] = None
    for place in members:
        if len(place) > 1:
            warnings.append(
                "nuclei %s have shifts closer than %g of the line width and no "
                "coupling that tells them apart here: they share their peaks. "
                "Name them in groups if they are equivalent."
                % (" and ".join(str(sets[q]) for q in place), SAME_SHIFT)
            )
    if lost > 1.0e-3 * largest_line:
        warnings.append("some lines fall outside the range drawn and are left out of the surface.")

    surface = np.abs(shaped(binned, step))
    if not heights or not surface.max() > 0.0:
        raise SpectrumError(
            "no line falls in the range drawn, %g to %g ppm: widen xmin and xmax." % (lo, hi)
        )
    surface /= surface.max()
    grid = [lo + k * step / frequency_mhz for k in range(points)]

    def atoms_of(place):
        return tuple(atom for q in place for atom in sets[q])

    def shift_of(place):
        return sum(shift_sets[q] for q in place) / len(place)

    tallest = max(heights.values())
    peaks = [
        Peak2D(shift_of(a), shift_of(b), height / tallest, atoms_of(a), atoms_of(b))
        for (a, b), height in heights.items()
        if height > 1.0e-4 * tallest
    ]
    peaks.sort(key=lambda peak: -peak.strength)
    warnings.append(
        "a peak's strength is its height in the magnitude spectrum at this line "
        "width, the tallest set to one, as it would stand with no other peak "
        "near it. Each line is given to the set of nuclei whose shift it is "
        "nearest, which is a convention where multiplets overlap."
    )
    # `surface` is [detected, evolved]; a Spectrum2D holds rows of constant y,
    # the evolved shift.
    return Spectrum2D(
        kind, grid, list(grid), surface.T.copy(), peaks, label, label,
        "magnitude, tallest point 1", "height, tallest peak 1", warnings,
    )


def cosy(
    source,
    nucleus="H",
    reference=None,
    couplings=None,
    groups=None,
    frequency_mhz=400.0,
    method="exact",
    mixing_deg=90.0,
    min_coupling_hz=0.0,
    fwhm_hz=None,
    points=512,
    xmin=None,
    xmax=None,
):
    """A COSY spectrum: a cross peak between every two nuclei that are coupled.

    `source`, `nucleus`, `reference`, `groups` and `frequency_mhz` are `nmr`'s
    and give the shifts; `couplings` is required here, since the couplings
    are what the experiment shows. Both axes are the shift of `nucleus`.

    `method="exact"` simulates ``90 - t1 - pulse - t2`` on the spin
    Hamiltonian `nmr` diagonalises, and draws the magnitude spectrum. Every
    cross peak then has its fine structure, antiphase in the coupling that
    made it, so two nuclei whose coupling is small against the line width
    give a weak cross peak, as they do on an instrument: the two halves
    cancel. `mixing_deg` is the flip angle of the second pulse, 90 for the
    ordinary experiment and 45 for the one that thins the diagonal. Pulses
    are ideal and nothing relaxes. It needs numpy, and no network of coupled
    nuclei may hold more than `MAX_2D_SPINS`; `min_coupling_hz` sets smaller
    couplings to zero, which is what breaks a molecule into networks.

    `method="map"` needs nothing and has no size limit: a mark at every pair
    with a coupling of at least `min_coupling_hz`, its strength the coupling
    in hertz, all drawn at one height.

    `fwhm_hz` is the line width in both directions, 2 Hz unless given, and
    the width the strengths are at; `points` is the grid along each axis. A
    grid too coarse for that width draws the surface wider and says so, and
    the strengths do not change.
    """
    return _correlation(
        "cosy", source, nucleus, reference, couplings, groups, frequency_mhz, method,
        lambda np, j_spins: _pulse(np, len(j_spins), mixing_deg),
        min_coupling_hz, fwhm_hz, points, xmin, xmax,
    )


def tocsy(
    source,
    nucleus="H",
    reference=None,
    couplings=None,
    groups=None,
    frequency_mhz=400.0,
    mixing_ms=80.0,
    method="exact",
    min_coupling_hz=0.0,
    fwhm_hz=None,
    points=512,
    xmin=None,
    xmax=None,
):
    """A TOCSY spectrum: a cross peak between nuclei of one coupled network.

    As `cosy`, with the second pulse replaced by `mixing_ms` milliseconds in
    which the nuclei evolve under their couplings alone, as a spin lock makes
    them. Magnetisation is then handed along a chain of couplings, so two
    nuclei that are not coupled to each other still correlate when a third
    is coupled to both. A short mixing time shows the direct neighbours and
    a long one the whole network.

    The mixing is ideal: the couplings with no shifts, no relaxation and no
    dependence on how far a nucleus is from the lock's frequency. The
    spectrum is drawn in magnitude.

    `method="map"` marks every pair in one network, whatever the mixing
    time; the strength of a pair that is not directly coupled is zero.
    """
    if mixing_ms < 0.0:
        raise SpectrumError("mixing_ms must not be negative, got %r" % (mixing_ms,))
    return _correlation(
        "tocsy", source, nucleus, reference, couplings, groups, frequency_mhz, method,
        lambda np, j_spins: _isotropic_mixing(np, j_spins, 1.0e-3 * mixing_ms),
        min_coupling_hz, fwhm_hz, points, xmin, xmax,
    )


def dept(
    source,
    reference=None,
    couplings=None,
    nucleus="C",
    attached="H",
    angle_deg=135.0,
    groups=None,
    j_hz=145.0,
    fwhm=0.5,
    lineshape="lorentzian",
    xmin=None,
    xmax=None,
    points=4000,
):
    """A DEPT spectrum: the carbons that carry hydrogens, signed by how many.

    The lines are the shifts of `nucleus`, as `nmr` gives them without
    couplings, each weighted by what the last pulse of the experiment, of
    `angle_deg` degrees, leaves of a carbon with ``n`` hydrogens:

        n sin(angle) cos(angle)^(n - 1)

    At 135 degrees a CH and a CH3 point up and a CH2 down; at 90 only a CH is
    left; at 45 all three point up. A carbon with no hydrogen gives no line
    at any angle. The hydrogens on a carbon are counted as the `attached`
    nuclei coupled to it by at least half of `j_hz`, so `couplings` is
    required. The delays are taken as set for every coupling at once: there
    is no weighting by how far a coupling is from `j_hz`.

    `groups` may name sets of either element; `fwhm` is in ppm.
    """
    _positive(j_hz, "j_hz")
    if couplings is None:
        raise SpectrumError(
            "dept counts the hydrogens on each carbon from the couplings: give the "
            'output of a run with "properties": {"spin_spin_coupling": {}} as couplings.'
        )
    warnings = []
    elements_of = {
        entry.get("atom", index + 1): entry["element"].strip().lower()
        for index, entry in enumerate(
            (_find(load(source), "nmr_shielding") or {"atoms": []})["atoms"]
        )
    }
    if any(not group for group in groups or []):
        raise SpectrumError("a group is empty: each names the atoms of one set of nuclei")
    own = [g for g in groups or [] if elements_of.get(g[0]) == nucleus.strip().lower()]
    atoms, shifts, group_of = _shifts(source, nucleus, reference, own, warnings)
    table, elements = _coupling_matrix(couplings)
    if any(elements.get(atom, "").lower() != elements_of[atom] for atom in atoms):
        raise SpectrumError(
            "the couplings output does not describe the same molecule: its atoms "
            "and their elements differ from the shieldings'."
        )
    partners = [a for a, e in elements.items() if e.lower() == attached.strip().lower()]
    theta = math.radians(angle_deg)
    members = {}
    for atom in atoms:
        members.setdefault(group_of[atom], []).append(atom)
    lines = []
    for group in members.values():
        count = int(
            round(
                sum(abs(table[(a, b)]) >= 0.5 * j_hz for a in group for b in partners)
                / float(len(group))
            )
        )
        weight = count * math.sin(theta) * math.cos(theta) ** max(count - 1, 0)
        if abs(weight) > 1.0e-12:
            lines.append((shifts[group[0]], len(group) * weight))
    if not lines:
        raise SpectrumError(
            "no %s nucleus carries a %s that this angle leaves a line for."
            % (nucleus, attached)
        )
    lines.sort()
    positions = [line[0] for line in lines]
    pad = max(25.0 * fwhm, 0.1 * (max(positions) - min(positions)))
    grid = _axis(positions, xmin, xmax, pad, points)
    curve = _broaden(positions, [line[1] for line in lines], grid, fwhm, lineshape)
    warnings.append(
        "every line is a singlet, and its sign and size are the editing's alone: "
        "nothing is weighted by a coupling or by relaxation."
    )
    return Spectrum(
        "nmr",
        grid,
        curve,
        lines,
        "%s chemical shift / ppm" % nucleus,
        "edited nuclei per ppm",
        "nuclei, signed by the editing",
        warnings,
    )


def _geometries(geometry):
    """A list of conformers, each a list of `(element, x, y, z)` in angstrom."""

    def one(item):
        if isinstance(item, str):
            with open(item) as handle:
                lines = handle.read().splitlines()
            try:
                count = int(lines[0].split()[0])
                atoms = []
                for line in lines[2 : 2 + count]:
                    fields = line.split()
                    atoms.append((fields[0], float(fields[1]), float(fields[2]), float(fields[3])))
            except (IndexError, ValueError):
                raise SpectrumError("%s is not an xyz file" % item)
            if len(atoms) != count:
                raise SpectrumError("%s holds fewer atoms than its first line says" % item)
            return atoms
        return [(str(a[0]), float(a[1]), float(a[2]), float(a[3])) for a in item]

    if isinstance(geometry, str):
        return [one(geometry)]
    items = list(geometry)
    if not items:
        raise SpectrumError("the geometry is empty: give an xyz file, or a list of conformers")
    if items and not isinstance(items[0], str) and isinstance(items[0][0], str):
        return [one(items)]
    return [one(item) for item in items]


def _overhauser(
    kind,
    source,
    geometry,
    nucleus,
    reference,
    groups,
    frequency_mhz,
    mixing_ms,
    correlation_ns,
    weights,
    leakage_per_s,
    fwhm,
    points,
    xmin,
    xmax,
):
    """A spectrum whose cross peaks come from dipolar cross-relaxation."""
    np = _numpy("the relaxation matrix of an Overhauser spectrum")
    name = nucleus.strip().capitalize()
    if name not in _G_FACTORS:
        raise SpectrumError(
            "an Overhauser spectrum of %r: only spin-one-half nuclei that make up "
            "their element are handled (%s)." % (nucleus, ", ".join(sorted(_G_FACTORS)))
        )
    _positive(frequency_mhz, "frequency_mhz")
    _positive(correlation_ns, "correlation_ns")
    if mixing_ms < 0.0 or leakage_per_s < 0.0:
        raise SpectrumError("mixing_ms and leakage_per_s must not be negative")
    warnings = []
    atoms, shifts, group_of = _shifts(source, nucleus, reference, groups, warnings)
    members = {}
    for atom in atoms:
        members.setdefault(group_of[atom], []).append(atom)
    sets = list(members.values())

    conformers = _geometries(geometry)
    if weights is None:
        weights = [1.0] * len(conformers)
    weights = [float(weight) for weight in weights]
    if len(weights) != len(conformers) or min(weights) < 0.0 or not sum(weights) > 0.0:
        raise SpectrumError(
            "an Overhauser spectrum needs one weight for each geometry, none "
            "negative and not all zero"
        )
    in_output = {
        entry.get("atom", index + 1): entry["element"].strip().lower()
        for index, entry in enumerate(_find(load(source), "nmr_shielding")["atoms"])
    }
    for conformer in conformers:
        if len(conformer) != len(in_output) or any(
            conformer[number - 1][0].strip().lower() != element
            for number, element in in_output.items()
        ):
            raise SpectrumError(
                "a geometry does not describe the molecule of the shieldings: its "
                "atoms and their elements differ."
            )

    # The dipolar coupling of two nuclei one angstrom apart, rad/s, and the
    # spectral density of a sphere tumbling with one correlation time.
    gamma = _G_FACTORS[name] * _MU_N / _HBAR
    dipolar = _MU0_OVER_4PI * gamma**2 * _HBAR * 1.0e30
    omega = 2.0 * math.pi * frequency_mhz * 1.0e6
    tau = 1.0e-9 * correlation_ns

    def density(multiple):
        return tau / (1.0 + (multiple * omega * tau) ** 2)

    if kind == "noesy":
        cross = 0.1 * (6.0 * density(2) - density(0))
        auto = 0.1 * (density(0) + 3.0 * density(1) + 6.0 * density(2))
    else:
        cross = 0.1 * (2.0 * density(0) + 3.0 * density(1))
        auto = 0.05 * (5.0 * density(0) + 9.0 * density(1) + 6.0 * density(2))

    # Rates are averaged over the conformers: they interconvert slowly
    # against the tumbling and fast against the mixing.
    inverse_sixth = np.zeros((len(atoms), len(atoms)))
    for weight, conformer in zip(weights, conformers):
        xyz = np.array([conformer[atom - 1][1:] for atom in atoms])
        distance = np.sqrt(((xyz[:, None, :] - xyz[None, :, :]) ** 2).sum(axis=2))
        np.fill_diagonal(distance, 1.0)
        if distance.min() < 0.3:
            raise SpectrumError("two %s nuclei are less than 0.3 angstrom apart" % nucleus)
        term = distance**-6.0
        np.fill_diagonal(term, 0.0)
        inverse_sixth += weight / sum(weights) * term
    rates = dipolar**2 * cross * inverse_sixth
    np.fill_diagonal(rates, dipolar**2 * auto * inverse_sixth.sum(axis=1) + leakage_per_s)
    values, vectors = np.linalg.eigh(rates)
    transfer = (vectors * np.exp(-values * 1.0e-3 * mixing_ms)) @ vectors.T

    position = {atom: k for k, atom in enumerate(atoms)}
    peaks = []
    for group_x in sets:
        for group_y in sets:
            volume = sum(
                transfer[position[a], position[b]] for a in group_x for b in group_y
            )
            if abs(volume) > 1.0e-9:
                peaks.append(
                    Peak2D(shifts[group_x[0]], shifts[group_y[0]], float(volume),
                           tuple(group_x), tuple(group_y))
                )
    peaks.sort(key=lambda peak: -abs(peak.strength))
    all_shifts = [shifts[group[0]] for group in sets]
    pad = max(25.0 * fwhm, 0.1 * (max(all_shifts) - min(all_shifts)))
    grid = _axis(all_shifts, xmin, xmax, pad, points)
    warnings.append(
        "every peak is a single line: the couplings do not split it here. The "
        "molecule tumbles as a rigid sphere with one correlation time, and "
        "nuclei in a group are not averaged by any internal rotation."
    )
    label = "%s chemical shift / ppm" % nucleus
    return Spectrum2D(
        kind, grid, list(grid), _surface(peaks, grid, grid, fwhm, fwhm), peaks, label, label,
        "volume per unit height", "volume, in nuclei", warnings,
    )


def noesy(
    source,
    geometry,
    nucleus="H",
    reference=None,
    groups=None,
    frequency_mhz=400.0,
    mixing_ms=500.0,
    correlation_ns=0.05,
    weights=None,
    leakage_per_s=0.0,
    fwhm=0.03,
    points=400,
    xmin=None,
    xmax=None,
):
    """A NOESY spectrum: a cross peak between nuclei that are close in space.

    `source`, `nucleus`, `reference` and `groups` are `nmr`'s and give the
    shifts. `geometry` gives the distances: an xyz file in angstrom, or a
    list of ``(element, x, y, z)``, with the atoms in the output's order. A
    list of either is an ensemble of conformers, with `weights` their
    populations and equal ones unless given.

    The peaks are the solution of the relaxation equations at the mixing
    time, ``exp(-R t)``, with ``R`` built from every pair of nuclei at once,
    so magnetisation relayed through a third nucleus is in it. A volume is in
    nuclei: the diagonal peak of one nucleus starts at one and what it loses
    appears off the diagonal. Each rate goes as the inverse sixth power of a
    distance, averaged over the conformers.

    **Two things are not computed and decide the answer.** `correlation_ns`
    is the time the molecule takes to tumble, in nanoseconds: tens of
    picoseconds for a small molecule in a thin solvent, nanoseconds for a
    protein. Cross peaks are opposite in sign to the diagonal when it is
    short, the same sign when it is long, and vanish where it times the
    spectrometer's angular frequency is 1.12. `mixing_ms` is the mixing time
    the experiment was run with. `leakage_per_s` adds a rate at which every
    nucleus relaxes by other routes.

    Needs numpy. Hydrogen, fluorine and phosphorus only.
    """
    return _overhauser(
        "noesy", source, geometry, nucleus, reference, groups, frequency_mhz, mixing_ms,
        correlation_ns, weights, leakage_per_s, fwhm, points, xmin, xmax,
    )


def roesy(
    source,
    geometry,
    nucleus="H",
    reference=None,
    groups=None,
    frequency_mhz=400.0,
    mixing_ms=200.0,
    correlation_ns=0.05,
    weights=None,
    leakage_per_s=0.0,
    fwhm=0.03,
    points=400,
    xmin=None,
    xmax=None,
):
    """A ROESY spectrum: `noesy` with the relaxation of the rotating frame.

    Its cross peaks are opposite in sign to the diagonal at every tumbling
    time, which is why it is run on molecules of the size at which a NOESY
    cross peak vanishes. Everything else is `noesy`'s, with the spin lock
    taken as ideal: no dependence on how far a nucleus is from the lock's
    frequency, and no transfer through the couplings.
    """
    return _overhauser(
        "roesy", source, geometry, nucleus, reference, groups, frequency_mhz, mixing_ms,
        correlation_ns, weights, leakage_per_s, fwhm, points, xmin, xmax,
    )


def _heteronuclear(
    kind,
    source,
    nucleus,
    indirect,
    reference,
    indirect_reference,
    couplings,
    groups,
    efficiency,
    edited,
    one_bond_hz,
    floor,
    fwhm,
    indirect_fwhm,
    points,
):
    """Peaks between the nuclei of two elements, weighted by a transfer through J."""
    if nucleus.strip().lower() == indirect.strip().lower():
        raise SpectrumError("the two axes need different elements; both are %r" % (nucleus,))
    if couplings is None:
        raise SpectrumError(
            "this experiment correlates nuclei through their couplings: give the "
            'output of a run with "properties": {"spin_spin_coupling": {}} as couplings.'
        )
    if not 0.0 <= floor < 1.0:
        raise SpectrumError("floor must be at least 0 and below 1, got %r" % (floor,))
    warnings = []
    wanted = {nucleus.strip().lower(), indirect.strip().lower()}
    elements_of = {
        entry.get("atom", index + 1): entry["element"].strip().lower()
        for index, entry in enumerate(
            (_find(load(source), "nmr_shielding") or {"atoms": []})["atoms"]
        )
    }
    for group in groups or []:
        kinds = {elements_of.get(atom) for atom in group}
        if not group or len(kinds) != 1 or not kinds <= wanted:
            raise SpectrumError(
                "group %r has to be nuclei of one element, %s or %s"
                % (list(group), nucleus, indirect)
            )

    def side(element, its_reference):
        own = [g for g in groups or [] if elements_of.get(g[0]) == element.strip().lower()]
        atoms, shifts, group_of = _shifts(source, element, its_reference, own, warnings)
        members = {}
        for atom in atoms:
            members.setdefault(group_of[atom], []).append(atom)
        return list(members.values()), shifts

    direct_sets, direct_shifts = side(nucleus, reference)
    indirect_sets, indirect_shifts = side(indirect, indirect_reference)
    table, elements = _coupling_matrix(couplings)
    for atom, element in elements_of.items():
        if element in wanted and elements.get(atom, "").lower() != element:
            raise SpectrumError(
                "the couplings output does not describe the same molecule: its atoms "
                "and their elements differ from the shieldings'."
            )

    # One molecule in a hundred has a given carbon as 13C, and then that
    # one alone: a peak is the sum over the heavy nuclei of a set of what
    # each takes from the nuclei coupled to it, with that nucleus's own
    # couplings and its own count of attached ones. A coupling averaged over
    # a set of them first would be none of theirs.
    peaks = []
    every_direct = [atom for group in direct_sets for atom in group]
    for heavy in indirect_sets:
        signs = {}
        for one in heavy:
            attached = sum(abs(table[(atom, one)]) >= 0.5 * one_bond_hz for atom in every_direct)
            signs[one] = -1.0 if edited and attached and attached % 2 == 0 else 1.0
        for group in direct_sets:
            strength = sum(
                signs[one] * efficiency(abs(table[(atom, one)])) for one in heavy for atom in group
            )
            if abs(strength) > floor * len(group):
                peaks.append(
                    Peak2D(direct_shifts[group[0]], indirect_shifts[heavy[0]], strength,
                           tuple(group), tuple(heavy))
                )
    if not peaks:
        raise SpectrumError(
            "no %s-%s pair has a coupling this experiment would show." % (nucleus, indirect)
        )
    peaks.sort(key=lambda peak: -abs(peak.strength))
    xs = [direct_shifts[group[0]] for group in direct_sets]
    ys = [indirect_shifts[group[0]] for group in indirect_sets]
    x = _axis(xs, None, None, max(25.0 * fwhm, 0.1 * (max(xs) - min(xs))), points)
    y = _axis(ys, None, None, max(25.0 * indirect_fwhm, 0.1 * (max(ys) - min(ys))), points)
    warnings.append(
        "every peak is a single line, and its strength is the number of %s nuclei "
        "times the share of their magnetisation the delays pass on at that "
        "coupling; nothing relaxes." % nucleus
    )
    return Spectrum2D(
        kind, x, y, _surface(peaks, x, y, fwhm, indirect_fwhm), peaks,
        "%s chemical shift / ppm" % nucleus, "%s chemical shift / ppm" % indirect,
        "strength per unit height", "nuclei passed on", warnings,
    )


def hsqc(
    source,
    reference=None,
    indirect_reference=None,
    couplings=None,
    nucleus="H",
    indirect="C",
    groups=None,
    j_hz=145.0,
    edited=False,
    floor=0.05,
    fwhm=0.03,
    indirect_fwhm=0.6,
    points=400,
):
    """An HSQC spectrum: each hydrogen against the carbon it is bonded to.

    The shifts of both elements come from `source`, each against its own
    reference: `reference` for `nucleus`, on the x axis, and
    `indirect_reference` for `indirect`, on the y axis. `groups` may name
    sets of either element. `couplings` is required.

    Magnetisation goes to the other nucleus and back through delays set for
    a coupling of `j_hz`, so a pair with coupling J keeps
    ``sin^2(pi J / (2 j_hz))`` of it: all of it at `j_hz`, and almost none
    for a coupling across two or three bonds. A peak's strength is that
    share times the number of nuclei, and pairs that keep less than `floor`
    of theirs are left out. Unlike `nmr`, this does use the couplings to
    carbon: the experiment detects only the hydrogens on a 13C.

    `edited` gives the peak of a CH2 the opposite sign to those of a CH and
    a CH3, as the multiplicity-edited experiment does. The hydrogens on a
    carbon are counted as those coupled to it by at least half of `j_hz`.
    """
    _positive(j_hz, "j_hz")
    return _heteronuclear(
        "hsqc", source, nucleus, indirect, reference, indirect_reference, couplings, groups,
        lambda j: math.sin(0.5 * math.pi * j / j_hz) ** 2,
        edited, j_hz, floor, fwhm, indirect_fwhm, points,
    )


def hmbc(
    source,
    reference=None,
    indirect_reference=None,
    couplings=None,
    nucleus="H",
    indirect="C",
    groups=None,
    j_hz=8.0,
    one_bond_hz=145.0,
    floor=0.05,
    fwhm=0.03,
    indirect_fwhm=0.6,
    points=400,
):
    """An HMBC spectrum: each hydrogen against carbons two and three bonds away.

    As `hsqc`, with the delay set for a small coupling, `j_hz`, and a filter
    that removes the pairs bonded to each other, set for `one_bond_hz`. A
    pair with coupling J keeps

        |sin(pi J / (2 j_hz))| |cos(pi J / (2 one_bond_hz))|

    of its magnetisation. The filter is exact only at `one_bond_hz`, so a
    bonded pair whose coupling is some way from it leaks through, as it does
    on an instrument.

    **A coupling across two or three bonds is a few hertz**, a sum of terms
    of either sign. Read the peaks as which carbons a hydrogen can see.
    """
    _positive(j_hz, "j_hz")
    _positive(one_bond_hz, "one_bond_hz")
    return _heteronuclear(
        "hmbc", source, nucleus, indirect, reference, indirect_reference, couplings, groups,
        lambda j: abs(
            math.sin(0.5 * math.pi * j / j_hz) * math.cos(0.5 * math.pi * j / one_bond_hz)
        ),
        False, one_bond_hz, floor, fwhm, indirect_fwhm, points,
    )


# ---------------------------------------------------------------------------
#  Command line
# ---------------------------------------------------------------------------


TWO_DIMENSIONAL = ("cosy", "tocsy", "noesy", "roesy", "hsqc", "hmbc")


def _two_dimensional(args, reference, indirect_reference, groups):
    """The two-dimensional spectrum the command line asked for."""
    extra = {}
    if args.points is not None:
        extra["points"] = args.points
    if args.kind in ("cosy", "tocsy"):
        if args.fwhm is not None:
            extra["fwhm_hz"] = args.fwhm
        if args.kind == "tocsy" and args.mixing_ms is not None:
            extra["mixing_ms"] = args.mixing_ms
        return globals()[args.kind](
            args.output,
            args.nucleus,
            reference=reference,
            couplings=args.couplings,
            groups=groups,
            frequency_mhz=args.frequency_mhz,
            method="map" if args.map else "exact",
            min_coupling_hz=args.min_coupling,
            xmin=args.xmin,
            xmax=args.xmax,
            **extra
        )
    if args.fwhm is not None:
        extra["fwhm"] = args.fwhm
    if args.kind in ("noesy", "roesy"):
        if not args.geometry:
            raise SpectrumError("%s needs --geometry, an xyz file of the molecule" % args.kind)
        if args.mixing_ms is not None:
            extra["mixing_ms"] = args.mixing_ms
        if args.correlation_ns is not None:
            extra["correlation_ns"] = args.correlation_ns
        return globals()[args.kind](
            args.output,
            args.geometry if len(args.geometry) > 1 else args.geometry[0],
            args.nucleus,
            reference=reference,
            groups=groups,
            frequency_mhz=args.frequency_mhz,
            xmin=args.xmin,
            xmax=args.xmax,
            **extra
        )
    if args.xmin is not None or args.xmax is not None:
        raise SpectrumError(
            "--xmin and --xmax are not taken by %s, whose two axes are different "
            "nuclei: it draws every peak." % args.kind
        )
    if args.kind == "hsqc":
        extra["edited"] = args.edited
    return globals()[args.kind](
        args.output,
        reference=reference,
        indirect_reference=indirect_reference,
        couplings=args.couplings,
        nucleus=args.nucleus,
        indirect=args.indirect,
        groups=groups,
        **extra
    )


def main(argv=None):
    import argparse

    parser = argparse.ArgumentParser(
        prog="spectra.py",
        description="Broaden the lines in a metalquicha output into a spectrum.",
    )
    parser.add_argument("kind", choices=("ir", "raman", "uvvis", "nmr", "dept") + TWO_DIMENSIONAL)
    parser.add_argument("output", help="the output_<name>.json of the run")
    parser.add_argument("--csv", help="write the curve here, or a 2D spectrum's peaks")
    parser.add_argument("--sticks", help="write the sticks here (needs --csv)")
    parser.add_argument("--surface", help="2D: write the surface here (needs --csv)")
    parser.add_argument("--plot", help="write a figure here (needs matplotlib)")
    parser.add_argument(
        "--peaks-up", action="store_true", help="draw infrared bands upwards"
    )
    parser.add_argument(
        "--fwhm",
        type=float,
        help="cm^-1 for ir/raman, eV for uvvis, ppm for nmr (Hz with --couplings, cosy and tocsy)",
    )
    parser.add_argument("--nucleus", default="H", help="element of an nmr spectrum")
    parser.add_argument(
        "--reference",
        help="nmr: the reference shielding in ppm, or the reference's output file",
    )
    parser.add_argument(
        "--couplings", help="nmr: output with spin_spin_coupling; splits the lines"
    )
    parser.add_argument(
        "--frequency-mhz", type=float, default=400.0, help="nmr: of the observed nucleus"
    )
    parser.add_argument("--first-order", action="store_true", help="nmr: no numpy needed")
    parser.add_argument(
        "--hetero", action="append", default=[], help="nmr: another coupled element"
    )
    parser.add_argument(
        "--group",
        action="append",
        default=[],
        help="nmr: atoms averaged into one line, e.g. 3,4,5 (repeatable)",
    )
    parser.add_argument(
        "--geometry",
        action="append",
        default=[],
        help="noesy, roesy: an xyz file in the output's atom order (repeatable: conformers)",
    )
    parser.add_argument("--mixing-ms", type=float, help="tocsy, noesy, roesy: the mixing time")
    parser.add_argument(
        "--correlation-ns", type=float, help="noesy, roesy: the tumbling time of the molecule"
    )
    parser.add_argument(
        "--min-coupling", type=float, default=0.0, help="cosy, tocsy: Hz below which a J is cut"
    )
    parser.add_argument("--map", action="store_true", help="cosy, tocsy: marks only, no numpy")
    parser.add_argument("--indirect", default="C", help="hsqc, hmbc: element of the y axis")
    parser.add_argument(
        "--indirect-reference", help="hsqc, hmbc: its reference shielding in ppm, or output file"
    )
    parser.add_argument("--edited", action="store_true", help="hsqc: CH2 peaks of opposite sign")
    parser.add_argument("--angle", type=float, default=135.0, help="dept: the last pulse, degrees")
    parser.add_argument("--points", type=int, help="2D: points along each axis")
    parser.add_argument("--lineshape", choices=LINESHAPES)
    parser.add_argument("--scale", type=float, default=1.0, help="frequency scale")
    parser.add_argument("--laser-nm", type=float, default=532.0)
    parser.add_argument("--temperature", type=float, default=298.15)
    parser.add_argument("--activities", action="store_true")
    parser.add_argument("--unit", choices=UVVIS_UNITS, default="nm")
    parser.add_argument("--gauge", choices=("length", "velocity"), default="length")
    parser.add_argument("--shift-ev", type=float, default=0.0)
    parser.add_argument("--xmin", type=float)
    parser.add_argument("--xmax", type=float)
    args = parser.parse_args(argv)

    common = {"xmin": args.xmin, "xmax": args.xmax}
    if args.lineshape:
        common["lineshape"] = args.lineshape

    def shielding(text):
        """A reference given on the command line: a number of ppm, or a file."""
        try:
            return float(text)
        except (TypeError, ValueError):
            return text

    try:
        reference = shielding(args.reference)
        groups = [[int(atom) for atom in group.split(",")] for group in args.group]
        if args.kind in TWO_DIMENSIONAL:
            result = _two_dimensional(args, reference, shielding(args.indirect_reference), groups)
            if args.csv:
                result.to_csv(args.csv, surface_path=args.surface)
            if args.plot:
                result.plot(args.plot)
            for warning in result.warnings:
                sys.stderr.write("note: %s\n" % warning)
            print("%-10s %-10s %-14s %s" % ("x / ppm", "y / ppm", "strength", "atoms"))
            for peak in result.peaks:
                print(
                    "%-10.3f %-10.3f %-14.6g %s - %s"
                    % (
                        peak.x,
                        peak.y,
                        peak.strength,
                        ",".join(str(atom) for atom in peak.atoms_x),
                        ",".join(str(atom) for atom in peak.atoms_y),
                    )
                )
            return 0
        if args.kind == "dept":
            if args.fwhm:
                common["fwhm"] = args.fwhm
            result = dept(
                args.output,
                reference=reference,
                couplings=args.couplings,
                nucleus="C" if args.nucleus == "H" else args.nucleus,
                angle_deg=args.angle,
                groups=groups,
                **common
            )
        elif args.kind == "nmr":
            if args.fwhm:
                common["fwhm_hz" if args.couplings else "fwhm"] = args.fwhm
            result = nmr(
                args.output,
                args.nucleus,
                reference=reference,
                groups=groups,
                couplings=args.couplings,
                frequency_mhz=args.frequency_mhz,
                hetero=args.hetero,
                method="first_order" if args.first_order else "exact",
                **common
            )
        elif args.kind == "uvvis":
            if args.fwhm:
                common["fwhm_ev"] = args.fwhm
            result = uvvis(
                args.output,
                unit=args.unit,
                gauge=args.gauge,
                shift_ev=args.shift_ev,
                **common
            )
        else:
            if args.fwhm:
                common["fwhm"] = args.fwhm
            if args.kind == "ir":
                result = ir(args.output, scale=args.scale, **common)
            else:
                result = raman(
                    args.output,
                    scale=args.scale,
                    laser_nm=args.laser_nm,
                    temperature=args.temperature,
                    activities=args.activities,
                    **common
                )
        if args.csv:
            result.to_csv(args.csv, sticks_path=args.sticks)
        if args.plot:
            result.plot(args.plot, peaks_down=False if args.peaks_up else None)
    except (SpectrumError, OSError) as problem:
        sys.stderr.write("spectra: %s\n" % problem)
        return 1

    for warning in result.warnings:
        sys.stderr.write("note: %s\n" % warning)
    print("%-28s %s" % (result.x_label, result.stick_label))
    for position, strength in result.sticks:
        print("%-28.2f %.6g" % (position, strength))
    return 0


if __name__ == "__main__":
    sys.exit(main())
