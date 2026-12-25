"""Tests for the spectrum broadening, which needs neither the library nor a build.

    python3 python/tests/test_spectra.py

Exits non-zero on the first failure; also collected by pytest if that is to hand.
`mqc/spectra.py` imports nothing from the package, so it is loaded by path, as
the arithmetic modules of `test_pka.py` and `test_bde.py` are.

Every number checked here is one that can be derived by hand: a line shape's
area, the integral of a broadened band against the strength it was made from,
a published conversion factor, a cross section worked out on paper. What it
cannot test is that a real run writes the keys read here; the keys are the ones
`mqc_json_writer.f90` writes, and `python/examples/spectra.py` reads a real
output.
"""

import importlib.util
import json
import math
import os
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
PKG = os.path.join(HERE, "..", "mqc")


def _load(name, filename):
    spec = importlib.util.spec_from_file_location(name, os.path.join(PKG, filename))
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


spectra = _load("mqc_spectra_under_test", "spectra.py")


def close(a, b, rel=1.0e-9, abs_tol=0.0):
    return math.isclose(a, b, rel_tol=rel, abs_tol=abs_tol)


def area(x, y):
    """Trapezoid rule on a grid that need not be uniform."""
    return sum(
        0.5 * (y[k] + y[k + 1]) * (x[k + 1] - x[k]) for k in range(len(x) - 1)
    )


def vibrational_output(with_raman=True):
    """What a Hessian run on a bent triatomic writes, with invented numbers.

    All 3N = 9 modes are in the lists, as the Fortran writes them: six near
    zero for the translations and rotations, then the three vibrations.
    """
    block = {
        "n_modes": 9,
        "frequencies_cm1": [-0.03, -0.01, 0.0, 0.01, 0.02, 0.04, 1600.0, 3700.0, 3800.0],
        "ir_intensities_km_mol": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 70.0, 5.0, 50.0],
    }
    if with_raman:
        block["raman_activities_A4_amu"] = [0.3, 0.2, 0.1, 0.1, 0.2, 0.3, 4.0, 90.0, 40.0]
    return {"water": {"total_energy": -76.0, "vibrational_analysis": block}}


def excited_output():
    return {
        "benzene": {
            "excited_states": {
                "n_states": 3,
                "states": [
                    {"state": 1, "excitation_energy_ev": 4.0},
                    {
                        "state": 2,
                        "excitation_energy_ev": 5.0,
                        "oscillator_strength": 0.10,
                        "oscillator_strength_velocity": 0.08,
                    },
                    {
                        "state": 3,
                        "excitation_energy_ev": 6.2,
                        "oscillator_strength": 0.60,
                        "oscillator_strength_velocity": 0.55,
                    },
                ],
            }
        }
    }


# -- line shapes ------------------------------------------------------------


def test_lineshapes_have_unit_area_and_the_stated_width():
    grid = [k * 0.01 for k in range(-200000, 200001)]
    gauss = [spectra.gaussian(x, 0.0, 10.0) for x in grid]
    assert close(area(grid, gauss), 1.0, rel=1.0e-9)
    # A Lorentzian's tails are long: 2000 either side of a width of 10 still
    # leaves 2 * 5 / (pi * 2000) outside.
    lorentz = [spectra.lorentzian(x, 0.0, 10.0) for x in grid]
    assert close(area(grid, lorentz), 1.0 - 10.0 / (math.pi * 2000.0), rel=1.0e-6)
    for shape in (spectra.gaussian, spectra.lorentzian):
        assert close(shape(5.0, 0.0, 10.0), 0.5 * shape(0.0, 0.0, 10.0), rel=1.0e-12)
        assert close(shape(-5.0, 0.0, 10.0), 0.5 * shape(0.0, 0.0, 10.0), rel=1.0e-12)


# -- constants --------------------------------------------------------------


def test_conversion_factors_are_the_published_ones():
    assert close(spectra.EV_TO_CM1, 8065.543937, rel=1.0e-9)
    # A Lorentzian band of A km/mol and width w peaks at 27.648 A / w.
    peak = spectra.IR_KM_MOL_TO_EPSILON * 2.0 / math.pi
    assert close(peak, 27.648, rel=1.0e-4)
    # f = 4.32e-9 times the integrated molar absorptivity over wavenumber.
    assert close(spectra.F_PER_AREA, 4.319e-9, rel=1.0e-3)


# -- infrared ---------------------------------------------------------------


def test_ir_keeps_the_vibrations_and_conserves_each_band():
    result = spectra.ir(vibrational_output(), fwhm=10.0, lineshape="gaussian", step=0.5)
    assert [s[0] for s in result.sticks] == [1600.0, 3700.0, 3800.0]
    assert [s[1] for s in result.sticks] == [70.0, 5.0, 50.0]
    assert result.x[0] == 0.0 and result.x[-1] >= 3800.0 + 100.0
    # The area is ln10/100 of the intensity summed, by the definition of km/mol.
    total = area(result.x, result.y) * math.log(10.0) / 100.0
    assert close(total, 125.0, rel=1.0e-6), total
    tallest = result.peaks()[0]
    assert close(tallest[0], 1600.0, abs_tol=0.5)
    assert not result.warnings


def test_ir_scale_moves_the_lines_and_not_their_strengths():
    result = spectra.ir(vibrational_output(), scale=0.95)
    assert close(result.sticks[0][0], 1520.0)
    assert result.sticks[0][1] == 70.0


def test_imaginary_modes_are_left_out_and_reported():
    output = vibrational_output()
    output["water"]["vibrational_analysis"]["frequencies_cm1"][0] = -450.0
    result = spectra.ir(output)
    assert len(result.sticks) == 3
    assert len(result.warnings) == 1 and "450i" in result.warnings[0]


def test_missing_sections_are_refused_with_what_to_ask_for():
    for call, needle in (
        (lambda: spectra.ir({"x": {"total_energy": 1.0}}), "Hessian"),
        (lambda: spectra.raman(vibrational_output(with_raman=False)), "properties"),
        (lambda: spectra.uvvis(vibrational_output()), "excited_states"),
        (lambda: spectra.ir(vibrational_output(), lineshape="voigt"), "lorentzian"),
        (lambda: spectra.ir(vibrational_output(), fwhm=0.0), "positive"),
    ):
        try:
            call()
        except spectra.SpectrumError as problem:
            assert needle in str(problem), problem
        else:
            raise AssertionError("accepted what it should have refused: " + needle)


# -- Raman ------------------------------------------------------------------


def test_a_result_is_read_like_the_file_it_wrote():
    """`spectra.ir(result)` is `spectra.ir(path)`.

    The module imports nothing from the package, so it cannot ask whether it
    was handed a `Result`; it asks whether the object can hand over its output
    document. A stand-in with that one method is therefore the whole contract,
    and a result that wrote nothing has to say so rather than fall through to
    `open()` on an object.
    """

    class Wrote:
        def _output_document(self):
            return vibrational_output()

    class WroteNothing:
        def _output_document(self):
            return None

    from_result = spectra.ir(Wrote())
    from_dict = spectra.ir(vibrational_output())
    assert from_result.y == from_dict.y and from_result.x == from_dict.x
    try:
        spectra.ir(WroteNothing())
    except ValueError as error:
        assert "no output document" in str(error)
    else:
        raise AssertionError("a result with no output was not refused")


def test_raman_cross_section_matches_a_hand_calculation():
    # Nitrogen-like: 2331 cm^-1, 20 A^4/amu, the 488 nm argon line, no
    # population factor. Each factor in CGS, multiplied out by hand:
    #   (2 pi)^4 / 45                     = 34.6347
    #   (20491.80 - 2331)^4               = 1.08779e17 cm^-4
    #   h / (8 pi^2 c nu)                 = 1.20090e-42 g cm^2
    #   S = 20e-32 / 1.66054e-24          = 1.20443e-7 cm^4/g
    value = spectra.raman_cross_section(2331.0, 20.0, 1.0e7 / 488.0, 0.0)
    assert close(value, 34.6347 * 1.08779e17 * 1.20090e-42 * 1.20443e-7, rel=2.0e-4)
    # Nitrogen at 488 nm is measured at about 5e-31 cm^2/sr.
    assert 1.0e-31 < value < 1.0e-30

    # The population factor is 1 / (1 - exp(-h c nu / k T)): negligible for a
    # stretch at room temperature, a factor of several for a soft mode.
    cold = spectra.raman_cross_section(100.0, 1.0, 1.0e7 / 532.0, 0.0)
    warm = spectra.raman_cross_section(100.0, 1.0, 1.0e7 / 532.0, 298.15)
    expected = 1.0 / (1.0 - math.exp(-1.4387768775 * 100.0 / 298.15))
    assert close(warm / cold, expected, rel=1.0e-8)
    assert expected > 2.5


def test_raman_weights_low_modes_up_against_the_activities():
    output = vibrational_output()
    by_activity = spectra.raman(output, activities=True)
    by_section = spectra.raman(output, laser_nm=532.0)
    assert [s[1] for s in by_activity.sticks] == [4.0, 90.0, 40.0]
    assert "activity" in by_activity.y_label and "cross section" in by_section.y_label
    # The bend's share of the stretch is larger as a cross section than as an
    # activity: 1/nu and a smaller Stokes shift both favour it.
    share_activity = by_activity.sticks[0][1] / by_activity.sticks[1][1]
    share_section = by_section.sticks[0][1] / by_section.sticks[1][1]
    assert share_section > 2.0 * share_activity
    # And the broadened curve integrates to the sum of the cross sections.
    total = area(by_section.x, by_section.y)
    assert close(total, sum(s[1] for s in by_section.sticks), rel=2.0e-2)


def test_raman_refuses_a_laser_below_the_mode():
    try:
        spectra.raman(vibrational_output(), laser_nm=5000.0)
    except spectra.SpectrumError as problem:
        assert "Stokes" in str(problem)
    else:
        raise AssertionError("a 2000 cm^-1 laser gave a line at 3800 cm^-1")


# -- UV-vis -----------------------------------------------------------------


def test_uvvis_band_area_gives_back_the_oscillator_strength():
    result = spectra.uvvis(excited_output(), fwhm_ev=0.3, unit="cm-1", points=20000)
    # The dark state is dropped and said to be; the bright ones are kept.
    assert [s[1] for s in result.sticks] == [0.10, 0.60]
    assert any("1 state(s) carry no oscillator strength" in w for w in result.warnings)
    total = area(result.x, result.y) * spectra.F_PER_AREA
    assert close(total, 0.70, rel=1.0e-4), total

    velocity = spectra.uvvis(excited_output(), gauge="velocity", unit="ev")
    assert [s[1] for s in velocity.sticks] == [0.08, 0.55]


def test_uvvis_axis_units_agree_with_one_another():
    in_ev = spectra.uvvis(excited_output(), unit="ev", points=4001)
    in_nm = spectra.uvvis(excited_output(), unit="nm", points=4001)
    assert close(in_nm.sticks[1][0], 1239.841984 / 6.2, rel=1.0e-8)
    assert in_nm.x[0] < in_nm.x[-1]
    # The same curve on either axis: its maximum is one height, at one energy.
    top_ev = max(zip(in_ev.y, in_ev.x))
    top_nm = max(zip(in_nm.y, in_nm.x))
    assert close(top_ev[0], top_nm[0], rel=1.0e-4)
    assert close(1239.841984 / top_nm[1], top_ev[1], rel=1.0e-3)
    # The band at 6.2 eV dominates, so that is where the maximum is.
    assert close(top_ev[1], 6.2, abs_tol=0.01)

    shifted = spectra.uvvis(excited_output(), unit="ev", shift_ev=-0.5)
    assert close(shifted.sticks[0][0], 4.5)


# -- NMR --------------------------------------------------------------------


def nmr_output(shieldings):
    atoms = [
        {"atom": k + 1, "element": element, "isotropic": value, "anisotropy": 0.0}
        for k, (element, value) in enumerate(shieldings)
    ]
    return {"x": {"nmr_shielding": {"units": "ppm", "gauge": "giao", "atoms": atoms}}}


def ethanol_like():
    """Two carbons, a methyl whose three hydrogens differ, a CH2 and an OH."""
    return nmr_output(
        [
            ("C", 180.0),
            ("C", 150.0),
            ("O", 300.0),
            ("H", 31.0),
            ("H", 31.2),
            ("H", 31.4),
            ("H", 28.5),
            ("H", 28.5),
            ("H", 31.9),
        ]
    )


def test_nmr_shifts_are_reference_minus_shielding():
    reference = nmr_output([("Si", 450.0), ("C", 200.0), ("H", 32.0), ("H", 32.0)])
    carbon = spectra.nmr(ethanol_like(), "C", reference=reference)
    assert [round(s[0], 9) for s in carbon.sticks] == [20.0, 50.0]
    assert [s[1] for s in carbon.sticks] == [1.0, 1.0]
    # A number is the same reference without the file.
    same = spectra.nmr(ethanol_like(), "C", reference=200.0)
    assert same.sticks == carbon.sticks
    # The two equal CH2 shieldings are one line of two nuclei; the rest stand alone.
    proton = spectra.nmr(ethanol_like(), "H", reference=reference)
    assert [(round(p, 9), n) for p, n in proton.sticks] == [
        (0.1, 1.0),
        (0.6, 1.0),
        (0.8, 1.0),
        (1.0, 1.0),
        (3.5, 2.0),
    ]


def test_nmr_groups_average_a_methyl_and_areas_count_nuclei():
    result = spectra.nmr(
        ethanol_like(), "H", reference=32.0, groups=[[4, 5, 6]], fwhm=0.01, points=40000
    )
    assert [(round(p, 9), n) for p, n in result.sticks] == [
        (0.1, 1.0),
        (0.8, 3.0),
        (3.5, 2.0),
    ]
    # Six hydrogens in all; the Lorentzian tails outside the window are the rest.
    total = area(result.x, result.y)
    assert 5.8 < total < 6.0, total
    tallest = result.peaks()[0]
    assert close(tallest[0], 0.8, abs_tol=1.0e-3)
    assert any("singlet" in w for w in result.warnings)


def test_nmr_reference_spread_is_reported_and_bad_input_refused():
    uneven = nmr_output([("H", 32.0), ("H", 32.2)])
    result = spectra.nmr(ethanol_like(), "H", reference=uneven)
    assert any("averaged to 32.100" in w for w in result.warnings), result.warnings
    for call, needle in (
        (lambda: spectra.nmr(ethanol_like(), "H"), "reference"),
        (lambda: spectra.nmr(ethanol_like(), "N", reference=1.0), "no N nucleus"),
        (lambda: spectra.nmr(ethanol_like(), "H", reference=1.0, groups=[[1, 4]]), "group"),
        (
            lambda: spectra.nmr(ethanol_like(), "H", reference=1.0, groups=[[4, 5], [5, 6]]),
            "more than one group",
        ),
        (lambda: spectra.nmr(vibrational_output(), "H", reference=1.0), "properties"),
        (
            lambda: spectra.nmr(
                {"x": {"nmr_shielding": {"atoms": [{"isotropic": 1.0}]}}}, "H", reference=1.0
            ),
            "no element",
        ),
    ):
        try:
            call()
        except spectra.SpectrumError as problem:
            assert needle in str(problem), problem
        else:
            raise AssertionError("accepted what it should have refused: " + needle)


# -- NMR multiplets ---------------------------------------------------------


def coupling_output(elements, pairs):
    """A `spin_spin_coupling` section with the given J in Hz; atoms from one."""
    n = len(elements)
    j = [[0.0] * n for _ in range(n)]
    for (a, b), value in pairs.items():
        j[a - 1][b - 1] = j[b - 1][a - 1] = value
    atoms = [{"atom": k + 1, "element": e, "isotope": "", "g_factor": 1.0} for k, e in enumerate(elements)]
    return {"x": {"spin_spin_coupling": {"terms": ["fermi_contact"], "atoms": atoms, "j_hz": j}}}


def has_numpy():
    try:
        import numpy  # noqa: F401
    except ImportError:
        return False
    return True


def test_two_spins_follow_the_ab_formula():
    """Two coupled nuclei have a closed form at any separation.

    With shifts d apart in hertz and coupling J, C = sqrt(d^2 + J^2): the
    four lines sit at centre +- (C +- J)/2, the inner pair with intensity
    1 + J/C and the outer with 1 - J/C, for two nuclei in all. Far apart that
    is two doublets; close together the inner lines grow at the outer ones'
    expense, which first-order splitting cannot show.
    """
    if not has_numpy():
        print("    (numpy missing: the exact simulation is not tested)")
        return
    shieldings = nmr_output([("H", 30.0), ("H", 29.95)])  # 0.05 ppm apart
    couplings = coupling_output(["H", "H"], {(1, 2): 10.0})
    frequency = 100.0  # so 0.05 ppm is 5 Hz, half the coupling: strongly coupled
    result = spectra.nmr(
        shieldings, "H", reference=32.0, couplings=couplings, frequency_mhz=frequency
    )
    d, j = 5.0, 10.0
    c = math.sqrt(d * d + j * j)
    centre = 0.5 * (2.0 + 2.05) * frequency
    expected = sorted(
        [
            (centre - 0.5 * (c + j), 0.5 * (1.0 - j / c)),
            (centre - 0.5 * (c - j), 0.5 * (1.0 + j / c)),
            (centre + 0.5 * (c - j), 0.5 * (1.0 + j / c)),
            (centre + 0.5 * (c + j), 0.5 * (1.0 - j / c)),
        ]
    )
    got = sorted((p * frequency, w) for p, w in result.sticks)
    assert len(got) == 4, got
    for (f_got, w_got), (f_want, w_want) in zip(got, expected):
        assert close(f_got, f_want, abs_tol=1.0e-9), (f_got, f_want)
        assert close(w_got, w_want, rel=1.0e-9), (w_got, w_want)
    assert close(sum(w for _, w in got), 2.0, rel=1.0e-12)
    assert "400" not in result.x_label and "100 MHz" in result.x_label

    # First order misses it and says so.
    plain = spectra.nmr(
        shieldings, "H", reference=32.0, couplings=couplings, frequency_mhz=frequency,
        method="first_order",
    )
    assert [round(w, 12) for _, w in plain.sticks] == [0.5, 0.5, 0.5, 0.5]
    assert any("lean" in w for w in plain.warnings)


def ethyl():
    """CH3 at 1 ppm, CH2 at 4 ppm, every vicinal coupling 7 Hz, geminal ones large."""
    shieldings = nmr_output([("C", 0.0), ("H", 31.0), ("H", 31.0), ("H", 31.0), ("H", 28.0), ("H", 28.0)])
    pairs = {(a, b): 7.0 for a in (2, 3, 4) for b in (5, 6)}
    pairs.update({(2, 3): -12.0, (2, 4): -12.0, (3, 4): -12.0, (5, 6): -11.0})
    return shieldings, coupling_output(["C", "H", "H", "H", "H", "H"], pairs)


def test_an_ethyl_group_is_a_triplet_and_a_quartet():
    shieldings, couplings = ethyl()
    kw = dict(reference=32.0, groups=[[2, 3, 4], [5, 6]], couplings=couplings, frequency_mhz=400.0)
    plain = spectra.nmr(shieldings, "H", method="first_order", **kw)
    methyl = [(p * 400.0, w) for p, w in plain.sticks if p < 2.0]
    methylene = [(p * 400.0, w) for p, w in plain.sticks if p > 2.0]
    # Three hydrogens split by two: 1:2:1, 7 Hz apart, three nuclei in all.
    assert [round(f - 400.0, 9) for f, _ in methyl] == [-7.0, 0.0, 7.0]
    assert [round(w, 12) for _, w in methyl] == [0.75, 1.5, 0.75]
    # Two hydrogens split by three: 1:3:3:1.
    assert [round(f - 1600.0, 9) for f, _ in methylene] == [-10.5, -3.5, 3.5, 10.5]
    assert [round(w, 12) for _, w in methylene] == [0.25, 0.75, 0.75, 0.25]
    assert not any("lean" in w for w in plain.warnings)
    assert any("13C" in w for w in plain.warnings)

    if not has_numpy():
        return
    # 1200 Hz apart against 7 Hz: the exact spectrum is the same picture, the
    # geminal couplings inside each set leaving no trace, with the inner
    # lines a per cent or so taller.
    exact = spectra.nmr(shieldings, "H", fwhm_hz=1.0, **kw)
    assert close(area(exact.x, exact.y), 5.0, rel=2.0e-2)
    tops = sorted(exact.peaks()[:7])
    wanted = sorted([f for f, _ in methyl] + [f for f, _ in methylene])
    for (position, _), frequency in zip(tops, wanted):
        assert close(position * 400.0, frequency, abs_tol=0.1), (position * 400.0, frequency)
    heights = {round(p * 400.0): h for p, h in exact.peaks()[:7]}
    assert heights[400] > heights[407] > heights[393] > 0.0  # leaning towards the CH2
    assert close(heights[400] / (heights[407] + heights[393]), 1.0, rel=2.0e-2)


def test_equivalent_nuclei_do_not_split_each_other():
    shieldings = nmr_output([("H", 30.0), ("H", 30.0)])
    couplings = coupling_output(["H", "H"], {(1, 2): 280.0})
    for method in ("first_order",) + (("exact",) if has_numpy() else ()):
        result = spectra.nmr(
            shieldings, "H", reference=32.0, groups=[[1, 2]], couplings=couplings, method=method
        )
        assert len(result.sticks) == 1, (method, result.sticks)
        assert close(result.sticks[0][0], 2.0) and close(result.sticks[0][1], 2.0)


def test_another_element_splits_to_first_order_and_carbon_does_not():
    shieldings = nmr_output([("C", 100.0), ("F", 200.0), ("H", 30.0)])
    couplings = coupling_output(["C", "F", "H"], {(2, 3): 50.0, (1, 3): 140.0})
    alone = spectra.nmr(shieldings, "H", reference=32.0, couplings=couplings, method="first_order")
    assert len(alone.sticks) == 1  # neither carbon nor an element not asked for
    for method in ("first_order",) + (("exact",) if has_numpy() else ()):
        split = spectra.nmr(
            shieldings, "H", reference=32.0, couplings=couplings, hetero=["F"], method=method
        )
        assert [round(p * 400.0 - 800.0, 6) for p, _ in split.sticks] == [-25.0, 25.0], method
        assert [round(w, 9) for _, w in split.sticks] == [0.5, 0.5]
    try:
        spectra.nmr(shieldings, "H", reference=32.0, couplings=couplings, hetero=["C"])
    except spectra.SpectrumError as problem:
        assert "spin-one-half" in str(problem)
    else:
        raise AssertionError("13C was accepted as a nucleus that splits every line")


def test_couplings_must_belong_to_the_molecule():
    shieldings = nmr_output([("H", 30.0), ("H", 29.0)])
    for couplings, needle in (
        (vibrational_output(), "spin_spin_coupling"),
        (coupling_output(["C", "H"], {}), "same molecule"),
    ):
        try:
            spectra.nmr(shieldings, "H", reference=32.0, couplings=couplings)
        except spectra.SpectrumError as problem:
            assert needle in str(problem), problem
        else:
            raise AssertionError("accepted couplings it should have refused: " + needle)
    many = nmr_output([("H", 30.0 - 0.1 * k) for k in range(13)])
    try:
        spectra.nmr(many, "H", reference=32.0, couplings=coupling_output(["H"] * 13, {}))
    except spectra.SpectrumError as problem:
        assert "first_order" in str(problem)
    else:
        raise AssertionError("thirteen spins were diagonalised")


# -- two-dimensional NMR ----------------------------------------------------


def chain():
    """Three hydrogens at 1, 3 and 5 ppm against 31, the middle one coupled to both ends."""
    shieldings = nmr_output([("H", 30.0), ("H", 28.0), ("H", 26.0)])
    couplings = coupling_output(["H", "H", "H"], {(1, 2): 7.0, (2, 3): 5.0})
    return shieldings, couplings


def test_cosy_lines_are_in_phase_on_the_diagonal_and_antiphase_off_it():
    """Two nuclei far apart in shift, by product operators.

    After ``90 - t1 - 90`` the magnetisation that stays on a nucleus is in
    phase in the coupling in both dimensions and what crosses to the other is
    antiphase in both: four lines of one sign in each diagonal multiplet,
    and in each cross peak a square of alternating signs, all sixteen of one
    size. Nothing here is broadened, so this is the simulation itself.
    """
    if not has_numpy():
        print("    (numpy missing: the two-dimensional simulation is not tested)")
        return
    import numpy as np

    centres, j = (100.0, 4100.0), 8.0
    lines = []
    transfer = spectra._coherence_transfer(
        np, list(centres), [[0.0, j], [j, 0.0]], spectra._pulse(np, 2, 90.0)
    )
    for nu2, nu1, amplitude in transfer:
        lines += [
            (float(a), float(nu2), complex(b)) for a, b in zip(nu1, amplitude) if abs(b) > 1e-9
        ]
    assert len(lines) == 16
    for nu1, nu2, amplitude in lines:
        assert abs(amplitude.imag) < 1e-12
        # Sixteen lines of one size, up to the second-order terms J / distance.
        assert close(abs(amplitude), 0.25, rel=0.01)
        evolved = min(range(2), key=lambda k: abs(nu1 - centres[k]))
        detected = min(range(2), key=lambda k: abs(nu2 - centres[k]))
        half_1 = (nu1 - centres[evolved]) / (0.5 * j)
        half_2 = (nu2 - centres[detected]) / (0.5 * j)
        assert close(abs(half_1), 1.0, abs_tol=0.01) and close(abs(half_2), 1.0, abs_tol=0.01)
        if evolved == detected:
            assert amplitude.real > 0.0
        else:
            assert amplitude.real * half_1 * half_2 < 0.0

    # A second pulse that turns nothing transfers nothing: each transition
    # only correlates with itself.
    still = []
    transfer = spectra._coherence_transfer(
        np, list(centres), [[0.0, j], [j, 0.0]], spectra._pulse(np, 2, 0.0)
    )
    for nu2, nu1, amplitude in transfer:
        still += [(float(a), float(nu2)) for a, b in zip(nu1, amplitude) if abs(b) > 1e-9]
    assert len(still) == 4 and all(close(nu1, nu2) for nu1, nu2 in still)


def test_cosy_joins_coupled_nuclei_and_tocsy_the_whole_network():
    """The two ends of a chain are not coupled: COSY keeps them apart, TOCSY does not."""
    if not has_numpy():
        return
    shieldings, couplings = chain()
    cosy = spectra.cosy(shieldings, "H", reference=31.0, couplings=couplings)
    assert cosy.kind == "cosy" and len(cosy.x) == len(cosy.y) == 512
    pairs = sorted((peak.atoms_x, peak.atoms_y) for peak in cosy.cross_peaks())
    assert pairs == [((1,), (2,)), ((2,), (1,)), ((2,), (3,)), ((3,), (2,))]
    assert cosy.strength(1, 3) == 0.0
    # The peaks sit at the shifts, and the tallest of them is the unit.
    assert close(max(peak.strength for peak in cosy.peaks), 1.0)
    assert sorted({peak.x for peak in cosy.peaks}) == [1.0, 3.0, 5.0]
    # The surface is the same seen from either axis.
    assert float(abs(cosy.z - cosy.z.T).max()) < 1e-12

    tocsy = spectra.tocsy(shieldings, "H", reference=31.0, couplings=couplings, mixing_ms=80.0)
    assert tocsy.strength(1, 3) > 0.5
    assert close(tocsy.strength(1, 3), tocsy.strength(3, 1))
    # With no mixing nothing has moved.
    unmixed = spectra.tocsy(shieldings, "H", reference=31.0, couplings=couplings, mixing_ms=0.0)
    assert unmixed.cross_peaks() == []


def test_a_cross_peak_fades_as_its_coupling_falls_below_the_line_width():
    """Antiphase lines closer than their width cancel, and resolved ones do not.

    Resolved, every line of a two-spin COSY is the same height, so the cross
    peak stands as tall as the diagonal. Unresolved, a cross peak is
    antiphase in both dimensions and what is left of two weakly coupled
    spins' is the square of the coupling over the line width: in the limit
    the diagonal is one in-phase Lorentzian pair and the cross peak its
    second difference along each axis. The heights are summed from the lines'
    own shapes, so they do not move with `points`, with a line width given
    or without.
    """
    if not has_numpy():
        return
    shieldings = nmr_output([("H", 30.0), ("H", 25.0)])

    def ratio(j, fwhm_hz, points):
        result = spectra.cosy(
            shieldings, "H", reference=31.0, fwhm_hz=fwhm_hz, points=points,
            couplings=coupling_output(["H", "H"], {(1, 2): j}),
        )
        return result.strength(1, 2) / result.strength(1, 1)

    assert close(ratio(20.0, 1.0, 4096), 1.0, rel=0.05)
    small, smaller = ratio(0.2, 4.0, 2048), ratio(0.1, 4.0, 2048)
    assert close(small, (0.2 / 4.0) ** 2, rel=1e-4)
    assert close(smaller, (0.1 / 4.0) ** 2, rel=1e-4)
    assert close(ratio(0.2, 4.0, 4096), small, rel=1e-6)
    # A grid too coarse to draw the line asked for changes the surface and
    # says so; the strengths are the same numbers.
    coarse = spectra.cosy(
        shieldings, "H", reference=31.0, fwhm_hz=2.0, points=64,
        couplings=coupling_output(["H", "H"], {(1, 2): 7.0}),
    )
    fine = spectra.cosy(
        shieldings, "H", reference=31.0, fwhm_hz=2.0, points=4096,
        couplings=coupling_output(["H", "H"], {(1, 2): 7.0}),
    )
    assert close(coarse.strength(1, 2), fine.strength(1, 2), rel=1e-9)
    assert any("drawn with lines" in warning for warning in coarse.warnings)
    assert not any("drawn with lines" in warning for warning in fine.warnings)
    # With no line width given it is 2 Hz whatever the grid.
    default = [
        spectra.cosy(
            shieldings, "H", reference=31.0, points=points,
            couplings=coupling_output(["H", "H"], {(1, 2): 3.0}),
        ).strength(1, 2)
        for points in (256, 2048)
    ]
    assert close(default[0], default[1], rel=1e-9)
    assert close(default[0], ratio(3.0, 2.0, 1024), rel=1e-9)


def test_nuclei_at_one_shift_share_their_peaks():
    """Two nuclei with the same shift, not named as a group, both keep their peaks.

    A symmetric molecule's two hydrogens have the same shielding and the user
    sees no need to group them. Their lines cannot be told apart, so the
    cross peak to a third nucleus is theirs together: given to the first of
    them, the second would be missing from the table. The spectrum says that
    it did this.
    """
    if not has_numpy():
        return
    shieldings = nmr_output([("H", 30.0), ("H", 30.0), ("H", 25.0)])
    couplings = coupling_output(["H", "H", "H"], {(1, 3): 7.0, (2, 3): 7.0})
    result = spectra.cosy(shieldings, "H", reference=31.0, couplings=couplings)
    assert result.strength(1, 3) > 0.1
    assert result.strength(2, 3) == result.strength(1, 3)
    assert result.strength(2, 2) == result.strength(1, 1) > 0.0
    assert any("share their peaks" in warning for warning in result.warnings)
    # Named as a group they are one set, and no such note is needed.
    grouped = spectra.cosy(
        shieldings, "H", reference=31.0, couplings=couplings, groups=[[1, 2]]
    )
    assert not any("share their peaks" in warning for warning in grouped.warnings)
    assert grouped.strength(2, 3) > 0.1


def test_a_range_with_no_line_is_refused_and_small_lines_outside_are_not_news():
    """An empty range is an error, not a surface of NaN; a combination line is not a warning.

    Three coupled nuclei always have lines at sums and differences of their
    frequencies, a millionth of the others' size, far outside any range
    drawn. Those are not worth a warning, which is for a peak cut off.
    """
    if not has_numpy():
        return
    shieldings = nmr_output([("H", 30.0), ("H", 28.0), ("H", 22.0)])
    couplings = coupling_output(["H", "H", "H"], {(1, 2): 7.0, (2, 3): 7.0})
    whole = spectra.cosy(shieldings, "H", reference=31.0, couplings=couplings)
    assert not any("outside the range" in warning for warning in whole.warnings)
    cut = spectra.cosy(shieldings, "H", reference=31.0, couplings=couplings, xmin=0.0, xmax=5.0)
    assert any("outside the range" in warning for warning in cut.warnings)
    try:
        spectra.cosy(shieldings, "H", reference=31.0, couplings=couplings, xmin=20.0, xmax=22.0)
    except spectra.SpectrumError as error:
        assert "no line falls in the range" in str(error)
    else:
        raise AssertionError("an empty range was drawn")


def test_tocsy_hands_two_spins_everything_at_half_a_period():
    """Two nuclei under their coupling alone swap magnetisation as sin^2(pi J t)."""
    if not has_numpy():
        return
    shieldings = nmr_output([("H", 30.0), ("H", 25.0)])
    couplings = coupling_output(["H", "H"], {(1, 2): 10.0})

    def at(mixing_ms):
        return spectra.tocsy(
            shieldings, "H", reference=31.0, couplings=couplings, mixing_ms=mixing_ms,
            fwhm_hz=3.0, points=1024,
        )

    half = at(50.0)  # 1 / (2 J)
    assert half.strength(1, 2) > 0.99 and half.strength(1, 1) < 0.02
    back = at(100.0)  # 1 / J
    assert back.strength(1, 1) > 0.99 and back.strength(1, 2) < 0.02


def test_a_map_needs_no_simulation_and_a_large_network_asks_for_a_cut():
    shieldings, couplings = chain()
    marks = spectra.cosy(shieldings, "H", reference=31.0, couplings=couplings, method="map")
    assert [(p.atoms_x, p.atoms_y, p.strength) for p in marks.cross_peaks()][:2] == [
        ((1,), (2,), 7.0),
        ((2,), (1,), 7.0),
    ]
    assert marks.strength(1, 3) == 0.0 and marks.strength(2, 2) == 1.0
    relayed = spectra.tocsy(shieldings, "H", reference=31.0, couplings=couplings, method="map")
    assert ((1,), (3,)) in [(p.atoms_x, p.atoms_y) for p in relayed.cross_peaks()]
    # A cut below the smaller coupling takes its peak out of the map.
    cut = spectra.cosy(
        shieldings, "H", reference=31.0, couplings=couplings, method="map", min_coupling_hz=6.0
    )
    assert sorted((p.atoms_x, p.atoms_y) for p in cut.cross_peaks()) == [((1,), (2,)), ((2,), (1,))]
    assert any("below 6 Hz" in warning for warning in cut.warnings)

    for bad in (
        lambda: spectra.cosy(shieldings, "H", reference=31.0),
        lambda: spectra.cosy(shieldings, "H", reference=31.0, couplings=couplings, method="guess"),
        lambda: spectra.tocsy(shieldings, "H", reference=31.0, couplings=couplings, mixing_ms=-1.0),
    ):
        try:
            bad()
        except spectra.SpectrumError:
            continue
        raise AssertionError("a request that cannot be answered was answered")

    if not has_numpy():
        return
    # Ten nuclei in a row, the two halves joined by a coupling too small to
    # show: refused whole, simulated as two networks of five once it is cut.
    ten = nmr_output([("H", 30.0 - 0.5 * k) for k in range(10)])
    pairs = {(k, k + 1): 7.0 for k in range(1, 10)}
    pairs[(5, 6)] = 0.3
    joined = coupling_output(["H"] * 10, pairs)
    try:
        spectra.cosy(ten, "H", reference=31.0, couplings=joined)
    except spectra.SpectrumError as problem:
        assert "min_coupling_hz" in str(problem)
    else:
        raise AssertionError("ten coupled spins were simulated")
    halves = spectra.cosy(ten, "H", reference=31.0, couplings=joined, min_coupling_hz=0.5)
    assert halves.strength(5, 6) == 0.0 and halves.strength(4, 5) > 0.05


# -- Overhauser spectra -----------------------------------------------------

GAMMA_H = 2.6752218744e8  # rad s^-1 T^-1, CODATA 2018
HBAR = 1.054571817e-34


def two_protons(distance):
    return [("H", 0.0, 0.0, 0.0), ("H", distance, 0.0, 0.0)]


def test_noesy_of_two_spins_follows_the_solomon_equations():
    """Two protons have a closed form at any tumbling time.

    With the dipolar coupling ``b = mu0 gamma^2 hbar / (4 pi r^3)`` and
    ``J(w) = tau / (1 + w^2 tau^2)``, the cross-relaxation rate is
    ``(b^2 / 10) (6 J(2w) - J(0))`` and each nucleus's own rate
    ``(b^2 / 10) (J(0) + 3 J(w) + 6 J(2w))``; after a mixing time ``t`` the
    diagonal peak is ``exp(-rho t) cosh(sigma t)`` and the cross peak
    ``-exp(-rho t) sinh(sigma t)``. The constants are written out again here
    so that the module's own are checked and not repeated: it takes the
    gyromagnetic ratio from the g factor and this takes it as tabulated, and
    the two agree to parts in a billion.
    """
    if not has_numpy():
        print("    (numpy missing: the Overhauser spectra are not tested)")
        return
    shieldings = nmr_output([("H", 30.0), ("H", 28.0)])
    distance, mixing = 2.5, 0.5
    b = 1.0e-7 * GAMMA_H**2 * HBAR / (distance * 1.0e-10) ** 3
    # Two protons an angstrom apart are coupled by 120.12 kHz.
    assert close(b * distance**3 / (2.0 * math.pi), 120120.0, rel=1e-5)
    omega = 2.0 * math.pi * 400.0e6
    signs = []
    for tau_ns in (0.01, 5.0):
        tau = tau_ns * 1.0e-9

        def density(multiple):
            return tau / (1.0 + (multiple * omega * tau) ** 2)

        sigma = 0.1 * b * b * (6.0 * density(2) - density(0))
        rho = 0.1 * b * b * (density(0) + 3.0 * density(1) + 6.0 * density(2))
        result = spectra.noesy(
            shieldings, two_protons(distance), reference=31.0, mixing_ms=1000.0 * mixing,
            correlation_ns=tau_ns,
        )
        kept = math.exp(-rho * mixing)
        assert close(result.strength(1, 1), kept * math.cosh(sigma * mixing), rel=1e-6)
        assert close(result.strength(1, 2), -kept * math.sinh(sigma * mixing), rel=1e-6)
        assert close(result.strength(1, 2), result.strength(2, 1))
        signs.append(result.strength(1, 2) > 0.0)

        # In the rotating frame the cross peak is negative whatever the tumbling.
        sigma = 0.1 * b * b * (2.0 * density(0) + 3.0 * density(1))
        rho = 0.05 * b * b * (5.0 * density(0) + 9.0 * density(1) + 6.0 * density(2))
        locked = spectra.roesy(
            shieldings, two_protons(distance), reference=31.0, mixing_ms=200.0,
            correlation_ns=tau_ns,
        )
        expected = -math.exp(-0.2 * rho) * math.sinh(0.2 * sigma)
        assert close(locked.strength(1, 2), expected, rel=1e-6)
        assert locked.strength(1, 2) < 0.0
    # Opposite to the diagonal for a small molecule, the same sign for a large one,
    assert signs == [False, True]
    # and nothing where the tumbling time times the angular frequency is sqrt(5)/2.
    crossing = spectra.noesy(
        shieldings, two_protons(distance), reference=31.0, mixing_ms=500.0,
        correlation_ns=1.0e9 * math.sqrt(5.0) / 2.0 / omega,
    )
    assert abs(crossing.strength(1, 2)) < 1e-12


def test_noesy_rates_go_as_the_inverse_sixth_power_and_average_over_conformers():
    if not has_numpy():
        return
    shieldings = nmr_output([("H", 30.0), ("H", 28.0)])

    def cross(geometry, **more):
        # Ten microseconds: the peak is still the rate times the time.
        return spectra.noesy(
            shieldings, geometry, reference=31.0, mixing_ms=0.01, correlation_ns=5.0, **more
        ).strength(1, 2)

    near, far = cross(two_protons(2.0)), cross(two_protons(3.0))
    assert close(near / far, 1.5**6, rel=1e-3)
    both = cross([two_protons(2.0), two_protons(3.0)])
    assert close(both, 0.5 * (near + far), rel=1e-3)
    weighted = cross([two_protons(2.0), two_protons(3.0)], weights=[3.0, 1.0])
    assert close(weighted, 0.75 * near + 0.25 * far, rel=1e-3)

    # In the limit of slow tumbling a molecule only passes magnetisation
    # round, what it loses falling as one over the tumbling time: with no
    # leak the volumes still add up to the nuclei, and a methyl counts three.
    four = nmr_output([("H", 30.0), ("H", 30.1), ("H", 30.2), ("H", 27.0), ("C", 150.0)])
    geometry = [
        ("H", 0.0, 0.0, 0.0), ("H", 1.8, 0.0, 0.0), ("H", 0.9, 1.5, 0.0), ("H", 0.9, 0.5, 2.4),
        ("C", 0.9, 0.5, -0.4),
    ]
    slow = spectra.noesy(
        four, geometry, reference=31.0, groups=[[1, 2, 3]], mixing_ms=300.0, correlation_ns=1.0e5
    )
    assert close(sum(peak.strength for peak in slow.peaks), 4.0, rel=1e-3)
    assert slow.strength(1, 4) > 0.0 and close(slow.strength(1, 4), slow.strength(4, 2))
    leaking = spectra.noesy(
        four, geometry, reference=31.0, groups=[[1, 2, 3]], mixing_ms=300.0, correlation_ns=1.0e5,
        leakage_per_s=1.0,
    )
    assert close(sum(p.strength for p in leaking.peaks), 4.0 * math.exp(-0.3), rel=1e-3)


def test_overhauser_spectra_refuse_what_they_cannot_place():
    if not has_numpy():
        return
    shieldings = nmr_output([("H", 30.0), ("H", 28.0), ("C", 150.0)])
    good = two_protons(2.0) + [("C", 1.0, 1.0, 0.0)]
    for bad in (
        lambda: spectra.noesy(shieldings, two_protons(2.0), reference=31.0),  # an atom short
        lambda: spectra.noesy(  # the same atoms in another order
            shieldings, [("H", 0, 0, 0), ("C", 2, 0, 0), ("H", 1, 1, 0)], reference=31.0
        ),
        lambda: spectra.noesy(shieldings, good, "C", reference=180.0),
        lambda: spectra.noesy(shieldings, good, reference=31.0, correlation_ns=0.0),
        lambda: spectra.noesy(shieldings, [good, good], reference=31.0, weights=[1.0]),
        lambda: spectra.noesy(shieldings, good),  # no reference
    ):
        try:
            bad()
        except spectra.SpectrumError:
            continue
        raise AssertionError("a request that cannot be answered was answered")


# -- heteronuclear correlations ---------------------------------------------


def ethyl_with_carbons():
    """CH3-CH2: carbons 1 and 2, the methyl hydrogens 3 to 5, the methylene ones 6 and 7."""
    shieldings = nmr_output(
        [("C", 170.0), ("C", 130.0)] + [("H", 30.0)] * 3 + [("H", 27.5)] * 2
    )
    pairs = {(1, h): 125.0 for h in (3, 4, 5)}
    pairs.update({(2, h): 140.0 for h in (6, 7)})
    pairs.update({(1, h): -4.0 for h in (6, 7)})
    pairs.update({(2, h): 5.0 for h in (3, 4, 5)})
    return shieldings, coupling_output(["C", "C"] + ["H"] * 5, pairs)


def test_hsqc_keeps_bonded_pairs_and_hmbc_the_ones_further_off():
    shieldings, couplings = ethyl_with_carbons()
    groups = [[3, 4, 5], [6, 7]]
    hsqc = spectra.hsqc(
        shieldings, reference=31.0, indirect_reference=190.0, couplings=couplings, groups=groups
    )
    assert [(p.atoms_x, p.atoms_y) for p in hsqc.peaks] == [((3, 4, 5), (1,)), ((6, 7), (2,))]
    # Hydrogen along x, carbon along y, each against its own reference.
    assert (hsqc.peaks[0].x, hsqc.peaks[0].y) == (1.0, 20.0)
    assert (hsqc.peaks[1].x, hsqc.peaks[1].y) == (3.5, 60.0)
    # The delays are set for 145 Hz: sin^2(pi J / 290) of each nucleus comes back.
    assert close(hsqc.peaks[0].strength, 3.0 * math.sin(math.pi * 125.0 / 290.0) ** 2)
    assert close(hsqc.peaks[1].strength, 2.0 * math.sin(math.pi * 140.0 / 290.0) ** 2)
    edited = spectra.hsqc(
        shieldings, reference=31.0, indirect_reference=190.0, couplings=couplings, groups=groups,
        edited=True,
    )
    assert edited.strength(3, 1) > 0.0 and edited.strength(6, 2) < 0.0

    hmbc = spectra.hmbc(
        shieldings, reference=31.0, indirect_reference=190.0, couplings=couplings, groups=groups
    )
    across = {(p.atoms_x, p.atoms_y): p.strength for p in hmbc.peaks}
    expected = 3.0 * abs(math.sin(math.pi * 5.0 / 16.0) * math.cos(math.pi * 5.0 / 290.0))
    assert close(across[((3, 4, 5), (2,))], expected)
    # The filter is set for 145 Hz and the methylene pair is at 140: nearly gone.
    assert ((6, 7), (2,)) not in across
    # A filter set where the pair is removes it altogether.
    exact = spectra.hmbc(
        shieldings, reference=31.0, indirect_reference=190.0, couplings=couplings, groups=groups,
        one_bond_hz=125.0, floor=0.0,
    )
    assert abs(exact.strength(3, 1)) < 1e-12

    for bad in (
        lambda: spectra.hsqc(shieldings, reference=31.0, indirect_reference=190.0),
        lambda: spectra.hsqc(shieldings, reference=31.0, couplings=couplings),
        lambda: spectra.hsqc(shieldings, 31.0, 31.0, couplings, indirect="H"),
        lambda: spectra.hsqc(shieldings, 31.0, 190.0, couplings, groups=[[1, 3]]),
    ):
        try:
            bad()
        except spectra.SpectrumError:
            continue
        raise AssertionError("a request that cannot be answered was answered")


def test_a_set_of_carbons_is_summed_carbon_by_carbon():
    """Grouping equivalent carbons adds their peaks and changes none of them.

    A molecule has one carbon-13, so each carbon passes magnetisation on
    through its own couplings and is signed by its own hydrogens. Two
    equivalent methylenes, each hydrogen 140 Hz from its own carbon and 3 Hz
    from the other: named as one set of carbons and one of hydrogens, the
    peak is the two ungrouped peaks added, and an edited spectrum points it
    down as it does each methylene and as DEPT-135 does. A coupling averaged
    over both carbons first would be 71.5 Hz, which is neither carbon's, and
    would count four hydrogens for two carbons.

    Then two equivalent methines whose hydrogens alone are grouped: each
    carbon has one hydrogen and stays up, where the mean of 160 and 7 Hz
    counted both hydrogens on each.
    """
    shieldings = nmr_output(
        [("C", 150.0), ("C", 150.0), ("H", 28.0), ("H", 28.0), ("H", 28.0), ("H", 28.0)]
    )
    pairs = {}
    for carbon, own, other in ((1, (3, 4), (5, 6)), (2, (5, 6), (3, 4))):
        for hydrogen in own:
            pairs[(carbon, hydrogen)] = 140.0
        for hydrogen in other:
            pairs[(carbon, hydrogen)] = 3.0
    couplings = coupling_output(["C", "C", "H", "H", "H", "H"], pairs)
    near = math.sin(math.pi * 140.0 / 290.0) ** 2
    far = math.sin(math.pi * 3.0 / 290.0) ** 2

    def ask(groups, **more):
        return spectra.hsqc(
            shieldings, reference=31.0, indirect_reference=190.0, couplings=couplings,
            groups=groups, **more
        )

    apart = ask([[3, 4], [5, 6]])
    assert close(apart.strength(3, 1), 2.0 * near)
    together = ask([[1, 2], [3, 4, 5, 6]])
    assert close(together.strength(3, 1), 4.0 * near + 4.0 * far)
    every = ask([[3, 4], [5, 6]], floor=0.0)
    assert close(together.strength(3, 1), 2.0 * (every.strength(3, 1) + every.strength(5, 1)))
    assert close(ask([[1, 2], [3, 4, 5, 6]], edited=True).strength(3, 1), -together.strength(3, 1))
    assert ask([[3, 4], [5, 6]], edited=True).strength(3, 1) < 0.0
    down = spectra.dept(shieldings, 190.0, couplings, groups=[[1, 2], [3, 4, 5, 6]])
    assert len(down.sticks) == 1 and down.sticks[0][1] < 0.0

    methines = nmr_output([("C", 60.0), ("C", 60.0), ("H", 24.0), ("H", 24.0)])
    aromatic = coupling_output(
        ["C", "C", "H", "H"], {(1, 3): 160.0, (2, 4): 160.0, (1, 4): 7.0, (2, 3): 7.0}
    )
    edited = spectra.hsqc(
        methines, reference=31.0, indirect_reference=190.0, couplings=aromatic,
        groups=[[3, 4]], edited=True,
    )
    one_bond = math.sin(math.pi * 160.0 / 290.0) ** 2
    long_range = math.sin(math.pi * 7.0 / 290.0) ** 2
    assert close(edited.strength(3, 1), one_bond + long_range)
    assert close(edited.strength(3, 2), one_bond + long_range)
    # The long-range filter removes most of the one-bond pair from each
    # carbon's peak, and what stays is the 7 Hz pair's.
    hmbc = spectra.hmbc(
        methines, reference=31.0, indirect_reference=190.0, couplings=aromatic, groups=[[3, 4]],
        one_bond_hz=160.0, floor=0.0,
    )
    assert close(
        abs(hmbc.strength(3, 1)), abs(math.sin(math.pi * 7.0 / 16.0) * math.cos(math.pi * 7.0 / 320.0))
    )

    # An empty group names nothing, for any of these.
    for bad in (
        lambda: ask([[]]),
        lambda: spectra.dept(shieldings, 190.0, couplings, groups=[[]]),
        lambda: spectra.ensemble("one.json"),
        lambda: spectra.noesy(shieldings, [], "H", reference=31.0),
    ):
        try:
            bad()
        except spectra.SpectrumError:
            continue
        raise AssertionError("a request that cannot be answered was answered")


def test_dept_signs_each_carbon_by_its_hydrogens():
    """n sin(a) cos(a)^(n-1): CH3 and CH up and CH2 down at 135, CH alone at 90."""
    shieldings, couplings = ethyl_with_carbons()
    # A third carbon with one hydrogen and a fourth with none.
    atoms = shieldings["x"]["nmr_shielding"]["atoms"]
    atoms += [
        {"atom": 8, "element": "C", "isotropic": 100.0},
        {"atom": 9, "element": "H", "isotropic": 24.0},
        {"atom": 10, "element": "C", "isotropic": 60.0},
    ]
    pairs = {(1, h): 125.0 for h in (3, 4, 5)}
    pairs.update({(2, h): 140.0 for h in (6, 7)})
    pairs.update({(8, 9): 160.0, (10, 9): 6.0})
    couplings = coupling_output(["C", "C"] + ["H"] * 5 + ["C", "H", "C"], pairs)

    def lines(angle):
        result = spectra.dept(shieldings, reference=190.0, couplings=couplings, angle_deg=angle)
        return dict((round(shift, 6), weight) for shift, weight in result.sticks)

    root_half = math.sqrt(0.5)
    at_135 = lines(135.0)
    assert sorted(at_135) == [20.0, 60.0, 90.0]  # the carbon with no hydrogen is absent
    assert close(at_135[20.0], 3.0 * root_half * 0.5)  # CH3
    assert close(at_135[60.0], -2.0 * root_half * root_half)  # CH2
    assert close(at_135[90.0], root_half)  # CH
    at_90 = lines(90.0)
    assert list(at_90) == [90.0] and close(at_90[90.0], 1.0)
    assert all(weight > 0.0 for weight in lines(45.0).values())
    # The curve points the way the lines do.
    curve = spectra.dept(shieldings, reference=190.0, couplings=couplings)
    assert min(curve.y) < 0.0 < max(curve.y)
    try:
        spectra.dept(shieldings, reference=190.0)
    except spectra.SpectrumError:
        pass
    else:
        raise AssertionError("a DEPT spectrum was drawn with no couplings to count hydrogens by")


# -- conformers -------------------------------------------------------------


def test_an_ensemble_averages_shieldings_and_couplings_by_population():
    def conformer(shielding, coupling, energy):
        document = nmr_output([("H", shielding), ("H", 28.0)])
        document["x"].update(coupling_output(["H", "H"], {(1, 2): coupling})["x"])
        document["x"]["total_energy"] = energy
        return document

    mixed = spectra.ensemble(
        [conformer(30.0, 12.0, -1.0), conformer(32.0, 4.0, -1.0)], weights=[3.0, 1.0]
    )
    assert spectra._shieldings(mixed, "H") == [(1, 30.5), (2, 28.0)]
    table, _ = spectra._coupling_matrix(mixed)
    assert close(table[(1, 2)], 10.0) and close(table[(2, 1)], 10.0)
    # It is read like any other output.
    assert close(spectra.nmr(mixed, "H", reference=31.0).sticks[0][0], 0.5)

    # Without weights, Boltzmann factors of the energies: kT ln 3 apart is three to one.
    kelvin = 298.15
    gap = math.log(3.0) * 1.380649e-23 * kelvin / 4.3597447222071e-18
    boltzmann = spectra.ensemble(
        [conformer(30.0, 12.0, -1.0), conformer(32.0, 4.0, -1.0 + gap)], temperature=kelvin
    )
    assert close(spectra._shieldings(boltzmann, "H")[0][1], 30.5, rel=1e-9)

    other = nmr_output([("H", 30.0), ("C", 28.0)])
    bare = nmr_output([("H", 30.0), ("H", 28.0)])
    for bad in (
        lambda: spectra.ensemble([]),
        lambda: spectra.ensemble([bare, other], weights=[1.0, 1.0]),  # not the same atoms
        lambda: spectra.ensemble([bare, bare]),  # no energies to weight by
        lambda: spectra.ensemble([bare, conformer(30.0, 1.0, 0.0)], weights=[1.0, 1.0]),
        lambda: spectra.ensemble([bare, bare], weights=[1.0]),
    ):
        try:
            bad()
        except spectra.SpectrumError:
            continue
        raise AssertionError("an ensemble that cannot be averaged was averaged")


def test_two_dimensional_spectra_write_their_peaks_and_run_from_the_command_line():
    folder = tempfile.mkdtemp()
    shieldings, couplings = chain()
    paths = {}
    for name, document in (("shieldings", shieldings), ("couplings", couplings)):
        paths[name] = os.path.join(folder, name + ".json")
        with open(paths[name], "w") as handle:
            json.dump(document, handle)
    marks = spectra.cosy(
        paths["shieldings"], "H", reference=31.0, couplings=paths["couplings"], method="map",
        points=32,
    )
    table = os.path.join(folder, "cosy.csv")
    surface = os.path.join(folder, "surface.csv")
    marks.to_csv(table, surface_path=surface)
    with open(table) as handle:
        lines = handle.read().splitlines()
    assert lines[0] == "# cosy, peaks" and len(lines) == 2 + len(marks.peaks)
    assert lines[2].split(",")[3:] == ["1", "1"]
    with open(surface) as handle:
        assert len(handle.read().splitlines()) == 2 + 32 * 32

    arguments = [paths["shieldings"], "--reference", "31", "--couplings", paths["couplings"]]
    assert spectra.main(["cosy"] + arguments + ["--map", "--csv", table]) == 0
    assert spectra.main(["noesy", paths["shieldings"], "--reference", "31"]) == 1  # no geometry
    if has_numpy():
        geometry = os.path.join(folder, "chain.xyz")
        with open(geometry, "w") as handle:
            handle.write("3\nchain\nH 0.0 0.0 0.0\nH 2.2 0.0 0.0\nH 4.4 0.0 0.0\n")
        assert spectra.main(["tocsy"] + arguments + ["--mixing-ms", "60", "--points", "64"]) == 0
        assert spectra.main(
            ["noesy", paths["shieldings"], "--reference", "31", "--geometry", geometry,
             "--correlation-ns", "2", "--mixing-ms", "300"]
        ) == 0
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        return
    picture = os.path.join(folder, "cosy.png")
    marks.plot(picture)
    assert os.path.getsize(picture) > 0


# -- files ------------------------------------------------------------------


def test_reads_a_file_and_writes_csv():
    folder = tempfile.mkdtemp()
    source = os.path.join(folder, "output_water.json")
    with open(source, "w") as handle:
        json.dump(vibrational_output(), handle)
    result = spectra.ir(source, xmin=1000.0, xmax=2000.0, step=10.0)
    curve = os.path.join(folder, "ir.csv")
    sticks = os.path.join(folder, "sticks.csv")
    result.to_csv(curve, sticks_path=sticks)
    with open(curve) as handle:
        lines = handle.read().splitlines()
    assert lines[0] == "# ir"
    assert lines[1] == "wavenumber / cm^-1,molar absorptivity / L mol^-1 cm^-1"
    assert len(lines) == 2 + 101
    first = lines[2].split(",")
    assert close(float(first[0]), 1000.0) and close(float(first[1]), result.y[0], rel=1e-7)
    with open(sticks) as handle:
        assert len(handle.read().splitlines()) == 2 + 3

    # The command line is the same thing with the arguments spelled out.
    code = spectra.main(["raman", source, "--csv", os.path.join(folder, "r.csv")])
    assert code == 0
    assert spectra.main(["uvvis", source]) == 1


def main():
    tests = [value for name, value in sorted(globals().items()) if name.startswith("test_")]
    for test in tests:
        test()
        print("ok  %s" % test.__name__)
    print("%d passed" % len(tests))


if __name__ == "__main__":
    main()
