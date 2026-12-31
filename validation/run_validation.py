#!/usr/bin/env python3
"""
Physics validation test runner for metalquicha
Runs calculations and validates total energies against expected values
"""

import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional


class Colors:
    """ANSI color codes for terminal output"""
    GREEN = '\033[92m'
    RED = '\033[91m'
    YELLOW = '\033[93m'
    BLUE = '\033[94m'
    RESET = '\033[0m'
    BOLD = '\033[1m'


DEFAULT_TIMEOUT = 300
"""Seconds a deck may run before it is killed, unless its manifest entry says
otherwise with a "timeout" key. A deck that needs more says so where it is
declared, and says why in its reference_note; the default does not move."""


def run_calculation(input_file: str, exe_path: str = "./build/mqc", verbose: bool = False,
                   use_mpi: bool = False, nprocs: int = 4, test_type: str = "unfragmented",
                   timeout: int = DEFAULT_TIMEOUT) -> str:
    """Run a metalquicha calculation and cache stdout/stderr

    Returns "ok", "failed" or "timeout", so a deck that ran out of time is not
    reported as one that crashed.
    """
    import os

    # Set environment for reproducible calculations
    env = os.environ.copy()
    env['OMP_NUM_THREADS'] = '1'

    # Determine log filename from input file
    input_path = Path(input_file)
    log_file = f"validation_logs/{input_path.stem}.log"

    # Create logs directory if needed
    Path("validation_logs").mkdir(exist_ok=True)

    # Build command based on MPI settings
    if use_mpi:
        # Use 1 process for unfragmented, nprocs for fragmented
        np = 1 if test_type == "unfragmented" else nprocs
        cmd = ["mpirun", "-np", str(np), exe_path, input_file]
    else:
        cmd = [exe_path, input_file]

    try:
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            timeout=timeout,
            env=env
        )

        # Save stdout and stderr to log file
        with open(log_file, 'w') as f:
            f.write("=" * 80 + "\n")
            f.write(f"Calculation: {input_file}\n")
            f.write(f"Command: {' '.join(cmd)}\n")
            f.write("=" * 80 + "\n\n")
            f.write("STDOUT:\n")
            f.write("-" * 80 + "\n")
            f.write(result.stdout)
            f.write("\n" + "-" * 80 + "\n\n")
            f.write("STDERR:\n")
            f.write("-" * 80 + "\n")
            f.write(result.stderr)
            f.write("\n" + "-" * 80 + "\n\n")
            f.write(f"Return code: {result.returncode}\n")

        if verbose:
            print(f"  Log saved to: {log_file}")

        return "ok" if result.returncode == 0 else "failed"
    except subprocess.TimeoutExpired:
        print(f"  {Colors.RED}✗ Timeout running {input_file}{Colors.RESET}")
        # Save timeout info to log
        with open(log_file, 'w') as f:
            f.write(f"TIMEOUT after {timeout} seconds\n")
            f.write(f"Calculation: {input_file}\n")
        return "timeout"
    except Exception as e:
        print(f"  {Colors.RED}✗ Error running {input_file}: {e}{Colors.RESET}")
        # Save error info to log
        with open(log_file, 'w') as f:
            f.write(f"ERROR: {e}\n")
            f.write(f"Calculation: {input_file}\n")
        return "failed"


def get_output_filename(input_file: str) -> str:
    """Get the output JSON filename from the input filename"""
    basename = Path(input_file).stem  # Remove the .json extension
    return f"output_{basename}.json"


def extract_top_level_energy(json_data: Dict, test_type: str) -> Optional[float]:
    """Extract the top-level total_energy from JSON output"""

    # The structure is: { "basename": { "total_energy": value, ... } }
    # or for multi-molecule: { "basename": { "mol1": {...}, "mol2": {...} } }

    # Get the first (and usually only) top-level key
    if not json_data:
        return None

    top_key = list(json_data.keys())[0]
    data = json_data[top_key]

    # For unfragmented or fragmented (not multi-molecule), energy is directly under top key
    if "total_energy" in data:
        return float(data["total_energy"])

    return None


def extract_interaction_energy(json_data: Dict) -> Optional[float]:
    """The `interaction_energy.total` of a `driver: "InteractionEnergy"` run

    Such a run writes no `total_energy` at all -- its term list was reduced to
    what one fragment's interactions need, and the sum over it is not the
    system's energy -- so a case pinning one names `expected_interaction_energy`
    instead of `expected_energy`, and this is what it is compared against.
    """
    if not json_data:
        return None
    data = json_data[list(json_data.keys())[0]]
    block = data.get("interaction_energy")
    if not isinstance(block, dict) or "total" not in block:
        return None
    return float(block["total"])


def extract_nmr_isotropic(json_data: Dict) -> Optional[List[float]]:
    """The isotropic shielding of every atom, in ppm, from `nmr_shielding`

    None when the output has no such section. A case that names
    `expected_nmr_isotropic` fails on None: for a run that was asked for
    shieldings, a file without them is the failure, not a skipped check --
    the energy is the same number whether they were assembled or not.
    """
    if not json_data:
        return None
    data = json_data[list(json_data.keys())[0]]
    block = data.get("nmr_shielding")
    if not isinstance(block, dict) or "atoms" not in block:
        return None
    return [float(atom["isotropic"]) for atom in block["atoms"]]


def extract_raman_activities(json_data: Dict) -> Optional[List[float]]:
    """Raman activities of every mode, in A^4/amu, from `vibrational_analysis`

    None when the output carries none. A case naming
    `expected_raman_activities` fails on None, for the reason the shieldings
    do: the energy and the Hessian are the same numbers whether the
    activities were computed or not.
    """
    if not json_data:
        return None
    data = json_data[list(json_data.keys())[0]]
    block = data.get("vibrational_analysis")
    if not isinstance(block, dict) or "raman_activities_A4_amu" not in block:
        return None
    return [float(a) for a in block["raman_activities_A4_amu"]]


def resolve_output_path(data, path: str):
    """Follow a dotted path into the output, `[*]` mapping over a list

    `atomic_charges.atoms[*].charge` is every atom's charge, in order;
    `stability.lowest_curvature` is one number. Raises KeyError where the
    output has no such entry, which the caller reports as a failure: a
    property the deck asked for and the file does not hold is the thing
    these checks exist to catch.
    """
    def walk(node, parts):
        if not parts:
            return node
        head, rest = parts[0], parts[1:]
        spread = head.endswith("[*]")
        key = head[:-3] if spread else head
        if not isinstance(node, dict) or key not in node:
            raise KeyError(key)
        child = node[key]
        if spread:
            if not isinstance(child, list):
                raise KeyError(head)
            return [walk(item, rest) for item in child]
        return walk(child, rest)
    return walk(data, path.split("."))


def flatten_values(value) -> List:
    """A scalar, a list or a nested list as one flat list"""
    if isinstance(value, list):
        flat = []
        for item in value:
            flat.extend(flatten_values(item))
        return flat
    return [value]


def list_shape(value) -> Optional[tuple]:
    """The extents of a nested list, () for a scalar, None when it is ragged"""
    if not isinstance(value, list):
        return ()
    inner = {list_shape(item) for item in value}
    if len(inner) > 1 or None in inner:
        return None
    return (len(value),) + (inner.pop() if inner else ())


# Every key a manifest entry may carry. An entry is checked against this
# before anything runs, because a key the runner does not read is a check that
# silently never happens: `expected_outputs` for `expected_output` would pass
# on the energy alone.
MANIFEST_KEYS = {
    "name", "input", "type", "requires", "timeout", "reference_note",
    "tolerance", "expect_converged",
    "expected_energy", "expected_energies", "expected_interaction_energy",
    "expected_gradient", "expected_gradient_norm", "gradient_tolerance",
    "expected_hessian", "expected_hessian_frobenius_norm", "hessian_tolerance",
    "expected_frequencies", "expected_zpe", "expected_gibbs_correction",
    "expected_ir_intensities", "ir_tolerance",
    "expected_raman_activities", "raman_tolerance",
    "expected_nmr_isotropic", "nmr_tolerance",
    "expected_excitation_energies", "excitation_tolerance",
    "expected_oscillator_strengths", "oscillator_tolerance",
    "expected_state_spins",
    "expected_distances", "distance_tolerance",
    "check_translation", "translation_tolerance",
    "expected_output", "output_tolerance",
}

# What a multi_molecule entry may carry: its branch compares the energies and
# nothing else, so any other pin on one would be accepted and never looked at.
MULTI_MOLECULE_KEYS = {
    "name", "input", "type", "requires", "timeout", "reference_note",
    "tolerance", "expected_energies",
}


def is_number(value) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def manifest_problems(tests: List[Dict]) -> List[str]:
    """What is wrong with the manifest's entries, one line each; empty when nothing is"""
    problems = []
    for test in tests:
        label = test.get("input", test.get("name", "an entry with no input"))
        allowed = MULTI_MOLECULE_KEYS if test.get("type") == "multi_molecule" else MANIFEST_KEYS
        for key in sorted(set(test) - allowed):
            if key in MANIFEST_KEYS:
                problems.append(f"{label}: '{key}' is not compared for a multi_molecule case")
            else:
                problems.append(f"{label}: unknown key '{key}'")
        if "output_tolerance" in test and not is_number(test["output_tolerance"]):
            problems.append(f"{label}: output_tolerance is not a number")
        pins = test.get("expected_output", {})
        if not isinstance(pins, dict):
            problems.append(f"{label}: expected_output is not an object")
            continue
        for path, spec in pins.items():
            want = spec
            if isinstance(spec, dict):
                if set(spec) - {"value", "tolerance"} or "value" not in spec:
                    problems.append(f"{label}: {path}: an object here is "
                                    "{\"value\": ..., \"tolerance\": ...}")
                    continue
                if "tolerance" in spec and not is_number(spec["tolerance"]):
                    problems.append(f"{label}: {path}: tolerance is not a number")
                want = spec["value"]
            if any(not (is_number(v) or isinstance(v, (bool, str))) for v in flatten_values(want)):
                problems.append(f"{label}: {path}: a pinned value is a number, a boolean or a string")
    return problems


def compare_output_value(calculated, expected, tol: float) -> Optional[str]:
    """None when the two agree, else what is wrong

    Numbers within `tol`; booleans and strings exactly. A boolean is tested
    before a number because Python counts it as one, and for the same reason
    a number in the output is not accepted where a boolean was expected. A
    value that is not finite never agrees: every comparison with a NaN is
    false, so a test for "greater than the tolerance" alone would pass one.
    The nesting has to agree as well as the count, or a transposed-and-
    flattened table would pass as the matrix.
    """
    if list_shape(calculated) != list_shape(expected):
        return f"shape {list_shape(calculated)} where {list_shape(expected)} was expected"
    calc, exp = flatten_values(calculated), flatten_values(expected)
    if len(calc) != len(exp):
        return f"{len(calc)} values where {len(exp)} were expected"
    worst = 0.0
    for c, e in zip(calc, exp):
        if isinstance(e, bool) or isinstance(e, str):
            if type(c) is not type(e) or c != e:
                return f"{c!r} where {e!r} was expected"
        else:
            if isinstance(c, bool) or not isinstance(c, (int, float)):
                return f"{c!r} where a number was expected"
            if not math.isfinite(float(c)):
                return f"{c!r} is not a finite number"
            worst = max(worst, abs(float(c) - float(e)))
    if not worst <= tol:
        return f"largest difference {worst:.2e} (tolerance {tol:.2e})"
    return None


def extract_gradient_norm(json_data: Dict) -> Optional[float]:
    """Extract gradient_norm from JSON output"""
    if not json_data:
        return None

    top_key = list(json_data.keys())[0]
    data = json_data[top_key]

    if "gradient_norm" in data:
        return float(data["gradient_norm"])

    return None


def extract_gradient(json_data: Dict) -> Optional[List[List[float]]]:
    """Extract the gradient components (Hartree/Bohr, one [x, y, z] per atom)"""
    if not json_data:
        return None

    top_key = list(json_data.keys())[0]
    data = json_data[top_key]

    if "gradient" not in data:
        return None

    return [[float(c) for c in atom] for atom in data["gradient"]]


def compare_gradients(calculated: List[List[float]],
                      expected: List[List[float]],
                      tolerance: float) -> tuple:
    """Compare two gradients element by element

    Returns (ok, max_diff, worst) where `worst` lists the offending
    (atom, component, expected, calculated, diff) tuples, largest first. A norm
    cannot distinguish a sign error or a swapped pair of atoms from a correct
    gradient, which is the whole reason this compares components.
    """
    axes = ("x", "y", "z")
    offenders = []
    max_diff = 0.0

    for iatom, (calc_atom, exp_atom) in enumerate(zip(calculated, expected), start=1):
        for icomp, (calc, exp) in enumerate(zip(calc_atom, exp_atom)):
            diff = abs(calc - exp)
            max_diff = max(max_diff, diff)
            if diff >= tolerance:
                offenders.append((iatom, axes[icomp], exp, calc, diff))

    offenders.sort(key=lambda row: row[4], reverse=True)
    return (not offenders, max_diff, offenders)


def translational_residual(gradient: List[List[float]]) -> float:
    """Largest |sum over atoms of dE/dR| component; zero for an exact gradient

    Free, and needs no reference value. But it is structurally blind to
    exchange-correlation terms -- a rigid translation leaves the Becke
    partition unchanged -- so it has passed at 2e-15 over an XC weight
    derivative wrong by 0.77 Hartree/Bohr. A smoke test, never a pass criterion
    on its own.
    """
    return max(abs(sum(atom[icomp] for atom in gradient)) for icomp in range(3))


def extract_hessian_norm(json_data: Dict) -> Optional[float]:
    """Extract hessian_frobenius_norm from JSON output"""
    if not json_data:
        return None

    top_key = list(json_data.keys())[0]
    data = json_data[top_key]

    if "hessian_frobenius_norm" in data:
        return float(data["hessian_frobenius_norm"])

    return None


def extract_hessian(json_data: Dict) -> Optional[List[List[float]]]:
    """Extract the Hessian matrix (Hartree/Bohr^2), one list per row

    Rows are the `(3N, 3N)` order the vibrational analysis reads: atom-major,
    with x, y, z inside each atom.
    """
    if not json_data:
        return None

    top_key = list(json_data.keys())[0]
    data = json_data[top_key]

    if "hessian" not in data:
        return None

    return [[float(c) for c in row] for row in data["hessian"]]


def compare_hessians(calculated: List[List[float]],
                     expected: List[List[float]],
                     tolerance: float) -> tuple:
    """Compare two Hessians element by element

    Returns (ok, max_diff, worst) where `worst` lists the offending
    (row, column, expected, calculated, diff) tuples, largest first.

    The Frobenius norm is checked separately and is not a substitute for this.
    It is one number out of 9N^2 and invariant under any orthogonal mixing, so
    a transposed block, a swapped pair of atoms and a sign flip in an
    off-diagonal element all leave it exactly where it was -- and all three are
    real ways to get this matrix wrong, since it is assembled as
    `(3, 3, natm, natm)` and collapsed.
    """
    offenders = []
    max_diff = 0.0

    for i, (calc_row, exp_row) in enumerate(zip(calculated, expected)):
        for j, (calc, exp) in enumerate(zip(calc_row, exp_row)):
            diff = abs(calc - exp)
            max_diff = max(max_diff, diff)
            if diff >= tolerance:
                offenders.append((i, j, exp, calc, diff))

    offenders.sort(key=lambda row: row[4], reverse=True)
    return (not offenders, max_diff, offenders)


def extract_frequencies(json_data: Dict) -> Optional[List[float]]:
    """Extract vibrational frequencies from JSON output"""
    if not json_data:
        return None

    top_key = list(json_data.keys())[0]
    data = json_data[top_key]

    if "vibrational_analysis" in data:
        vib_data = data["vibrational_analysis"]
        if "frequencies_cm1" in vib_data:
            return [float(f) for f in vib_data["frequencies_cm1"]]

    return None


def extract_excited_states(json_data: Dict) -> Optional[List[Dict]]:
    """The per-root objects of the linear-response spectrum, in solver order

    `excited_states.states` is an array of objects rather than four parallel
    arrays, so this returns them whole and the three extractors below pick a
    field out of each. Ascending in excitation energy, which is the order the
    solver converged them in and the order the references are written in.
    """
    if not json_data:
        return None

    top_key = list(json_data.keys())[0]
    data = json_data[top_key]

    excited = data.get("excited_states")
    if not excited or "states" not in excited:
        return None
    return list(excited["states"])


def extract_excitation_energies(json_data: Dict) -> Optional[List[float]]:
    """Excitation energies in Hartree above the reference

    Hartree rather than the eV written beside them: the eV is a courtesy for a
    reader and carries the conversion factor, which the two codes spell to a
    different number of digits. A reference compared in eV would be comparing
    that constant as well.
    """
    states = extract_excited_states(json_data)
    if states is None:
        return None
    return [float(s["excitation_energy_hartree"]) for s in states
            if "excitation_energy_hartree" in s]


def extract_oscillator_strengths(json_data: Dict) -> Optional[List[float]]:
    """Length-gauge oscillator strengths, one per root

    The length gauge, because that is the column both reference codes print
    and the one the plan's tables carry. The velocity gauge is written beside
    it in the JSON and is not compared here: the two agree only in a complete
    basis, so a bound tight enough to be worth having on one is meaningless on
    the other.
    """
    states = extract_excited_states(json_data)
    if states is None:
        return None
    return [float(s["oscillator_strength"]) for s in states
            if "oscillator_strength" in s]


def extract_state_spins(json_data: Dict) -> Optional[List[str]]:
    """The spin label of each root -- "singlet", "triplet" or "unrestricted"

    Compared as labels rather than as numbers because that is what the writer
    emits and what a reader of the output sees. It matters for a `spin: both`
    deck, where two manifolds are interleaved by energy and the label is the
    only thing that says which root came from which: a run that solved the
    right energies and mislabelled them would otherwise pass.
    """
    states = extract_excited_states(json_data)
    if states is None:
        return None
    return [str(s.get("spin", "unknown")) for s in states]


def extract_ir_intensities(json_data: Dict) -> Optional[List[float]]:
    """Extract infrared intensities (km/mol) from JSON output"""
    if not json_data:
        return None

    top_key = list(json_data.keys())[0]
    data = json_data[top_key]

    if "vibrational_analysis" in data:
        vib_data = data["vibrational_analysis"]
        if "ir_intensities_km_mol" in vib_data:
            return [float(f) for f in vib_data["ir_intensities_km_mol"]]

    return None


def extract_zpe(json_data: Dict) -> Optional[float]:
    """Extract zero-point energy in Hartree from JSON output"""
    if not json_data:
        return None

    top_key = list(json_data.keys())[0]
    data = json_data[top_key]

    if "thermochemistry" in data:
        thermo = data["thermochemistry"]
        if "zero_point_energy_hartree" in thermo:
            return float(thermo["zero_point_energy_hartree"])

    return None


def extract_gibbs_correction(json_data: Dict) -> Optional[float]:
    """Extract thermal correction to Gibbs free energy from JSON output"""
    if not json_data:
        return None

    top_key = list(json_data.keys())[0]
    data = json_data[top_key]

    if "thermochemistry" in data:
        thermo = data["thermochemistry"]
        if "thermal_corrections_hartree" in thermo:
            corrections = thermo["thermal_corrections_hartree"]
            if "to_gibbs" in corrections:
                return float(corrections["to_gibbs"])

    return None


def extract_multi_molecule_energies(json_data: Dict) -> Dict[str, float]:
    """Extract energies from multi-molecule calculation"""
    energies = {}

    if not json_data:
        return energies

    top_key = list(json_data.keys())[0]
    molecules = json_data[top_key]

    # Iterate through each molecule
    for mol_name, mol_data in molecules.items():
        if isinstance(mol_data, dict) and "total_energy" in mol_data:
            energies[mol_name] = float(mol_data["total_energy"])

    return energies


def validate_energy(calculated: float, expected: float, tolerance: float) -> bool:
    """Check if calculated energy matches expected within tolerance"""
    return abs(calculated - expected) < tolerance


def cleanup_output_files(verbose: bool = False) -> None:
    """Remove any existing output files to ensure clean test runs

    Not only the JSON. A `driver: "Optimize"` case also leaves a trajectory and
    an optimized geometry beside it, and a stale one of those is worse than a
    stale energy: `validate_structure` reads the optimization record, so a
    leftover from a previous run would be checked as though this run had
    produced it.
    """
    output_files = sorted(set(Path(".").glob("output_*.json"))
                          | set(Path(".").glob("output_*.xyz"))
                          | set(Path(".").glob("output_*.csv")))

    if not output_files:
        if verbose:
            print("No output files to clean up.\n")
        return

    print(f"{Colors.BOLD}Cleaning up {len(output_files)} existing output file(s)...{Colors.RESET}")

    for output_file in output_files:
        try:
            output_file.unlink()
            if verbose:
                print(f"  Removed: {output_file}")
        except Exception as e:
            print(f"  {Colors.YELLOW}Warning: Could not remove {output_file}: {e}{Colors.RESET}")

    print()



def binary_features(exe_path: str) -> Dict[str, bool]:
    """Which optional backends this binary was built with.

    Asked of the binary rather than inferred from the build directory, because
    the same checkout is configured several ways and a validation run has no
    way to know which one it is pointed at. `mqc --version` prints a line
    "features: libcint=yes dlfind=no"; anything older prints no such line and
    every feature reads as absent, which skips the gated cases rather than
    failing them.
    """
    try:
        result = subprocess.run([exe_path, "--version"], capture_output=True,
                                text=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return {}

    features: Dict[str, bool] = {}
    for line in result.stdout.splitlines():
        if "features:" not in line:
            continue
        for token in line.split("features:", 1)[1].split():
            if "=" in token:
                name, _, value = token.partition("=")
                features[name.strip()] = value.strip() == "yes"
    return features


def sorted_distances(coords: List[float]) -> List[float]:
    """Every interatomic distance, sorted.

    The invariant a converged structure should be checked against. Raw
    coordinates are not comparable between runs: nothing fixes the molecule's
    position or orientation, so two identical structures differ by a rigid
    motion and comparing them elementwise fails on a correct answer. The
    sorted distance list is unchanged by translation and rotation and still
    detects the failures worth detecting -- a broken bond, a dissociated
    fragment, the wrong isomer.
    """
    n = len(coords) // 3
    out = []
    for a in range(n):
        for b in range(a + 1, n):
            out.append(math.dist(coords[3 * a:3 * a + 3], coords[3 * b:3 * b + 3]))
    return sorted(out)


def validate_structure(input_file: str, test: Dict) -> Optional[str]:
    """Check the optimized structure. Returns a message on failure, else None."""
    record_path = Path(get_output_filename(input_file)).with_suffix("")
    record_path = record_path.parent / (record_path.name + "_optimization.json")
    if not record_path.exists():
        return f"no optimization record at {record_path}"

    with open(record_path) as handle:
        record = json.load(handle).get("optimization", {})

    if test.get("expect_converged", True) and not record.get("converged", False):
        return (f"did not converge (largest gradient component "
                f"{record.get('final_gradient_max', float('nan')):.2e})")

    expected = test.get("expected_distances")
    if not expected:
        return None

    coords = record.get("final_geometry", {}).get("coordinates")
    if not coords:
        return "the optimization record carries no final geometry"

    got = sorted_distances(coords)
    if len(got) != len(expected):
        return f"expected {len(expected)} interatomic distances, got {len(got)}"

    tol = test.get("distance_tolerance", 5.0e-3)
    worst = max(abs(g - e) for g, e in zip(got, expected))
    if worst > tol:
        return f"structure differs by {worst:.2e} A (tolerance {tol:.2e})"
    return None


def run_validation_tests(manifest_file: str = "validation_tests.json",
                        exe_path: str = "./build/mqc",
                        verbose: bool = False,
                        use_mpi: bool = False,
                        nprocs: int = 4,
                        test_filter: Optional[str] = None) -> tuple:
    """Run all validation tests and return (passed, failed) counts"""

    # Load validation manifest
    with open(manifest_file, 'r') as f:
        manifest = json.load(f)

    # The suite default. A single case may carry its own `tolerance` when its
    # reference has a known approximation in it -- a density-fitted external number,
    # say -- which is better than loosening the bound for all 180 of them.
    tolerance = manifest.get("tolerance", 1.0e-9)
    tests = manifest.get("tests", [])

    # The whole manifest, before the filter: a malformed entry is wrong
    # whether or not this run would have reached it.
    problems = manifest_problems(tests)
    if problems:
        for problem in problems:
            print(f"{Colors.RED}{manifest_file}: {problem}{Colors.RESET}")
        return 0, len(problems), [(manifest_file, problem) for problem in problems]

    # Filter tests if requested
    if test_filter:
        tests = [t for t in tests if test_filter.lower() in t["name"].lower() or
                 test_filter.lower() in t["input"].lower()]
        if not tests:
            print(f"{Colors.YELLOW}No tests matching '{test_filter}'{Colors.RESET}")
            return 0, 0, []

    # Cases that name a backend this binary does not have are skipped, not run.
    # Optional backends are off by default -- the geometry optimizer among them
    # -- so without this a default build fails every gated case and the real
    # failures are lost in the noise.
    features = binary_features(exe_path)
    # Partitioned in one pass rather than by filtering with `not in`: two cases
    # that happen to be identical dictionaries compare equal, so a membership
    # test would drop both when only one was gated.
    runnable, skipped_tests = [], []
    for t in tests:
        # One name or several: a DL-FIND optimization of an xTB molecule needs
        # both backends, and gating it on either one alone runs it on a build
        # that cannot finish it. Written as a list in the manifest and read as
        # one here, with a bare string still meaning what it always did.
        needs = t.get("requires")
        needed = [needs] if isinstance(needs, str) else list(needs or [])
        if any(not features.get(name, False) for name in needed):
            skipped_tests.append(t)
        else:
            runnable.append(t)
    tests = runnable

    passed = 0
    failed = 0
    errors = []

    for test in skipped_tests:
        needs = test["requires"]
        names = needs if isinstance(needs, str) else ", ".join(needs)
        print(f"{Colors.YELLOW}skipped{Colors.RESET}: {test['name']} "
              f"(needs {names}, this build does not have it)")
    if skipped_tests:
        print()

    print(f"\n{Colors.BOLD}Running {len(tests)} validation tests...{Colors.RESET}")
    print(f"Tolerance: {tolerance}")
    if use_mpi:
        print(f"MPI mode: enabled (nprocs={nprocs} for fragmented, np=1 for unfragmented)")
    print()

    def run_case(i: int, test: Dict) -> None:
        """Run one case and compare what it wrote."""
        nonlocal passed, failed
        test_name = test["name"]
        input_file = test["input"]
        test_type = test.get("type", "unfragmented")

        print(f"{i}/{len(tests)}: {Colors.BLUE}{test_name}{Colors.RESET} [{test_type}]")

        # Run calculation
        if verbose:
            if use_mpi:
                np = 1 if test_type == "unfragmented" else nprocs
                print(f"  Running: mpirun -np {np} {exe_path} {input_file}")
            else:
                print(f"  Running: {exe_path} {input_file}")

        timeout = int(test.get("timeout", DEFAULT_TIMEOUT))
        status = run_calculation(input_file, exe_path, verbose=verbose,
                                 use_mpi=use_mpi, nprocs=nprocs, test_type=test_type,
                                 timeout=timeout)
        if status != "ok":
            print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Calculation error")
            print(f"  See validation_logs/{Path(input_file).stem}.log for details\n")
            failed += 1
            if status == "timeout":
                errors.append((test_name, f"Timed out after {timeout} s"))
            else:
                errors.append((test_name, "Calculation failed"))
            return

        # Read output JSON
        output_file = get_output_filename(input_file)
        try:
            with open(output_file, 'r') as f:
                output_data = json.load(f)
        except FileNotFoundError:
            print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Output file not found: {output_file}\n")
            failed += 1
            errors.append((test_name, f"Output file not found: {output_file}"))
            return
        except json.JSONDecodeError as e:
            print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Invalid JSON: {e}\n")
            failed += 1
            errors.append((test_name, f"Invalid JSON: {e}"))
            return

        # Validate energy
        if test_type == "multi_molecule":
            # Handle multi-molecule separately
            expected_energies = test["expected_energies"]
            calculated_energies = extract_multi_molecule_energies(output_data)

            all_match = True
            for mol_name, expected in expected_energies.items():
                if mol_name not in calculated_energies:
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Missing molecule: {mol_name}\n")
                    all_match = False
                    break

                calculated = calculated_energies[mol_name]
                diff = abs(calculated - expected)

                case_tol = test.get("tolerance", tolerance)
                if not validate_energy(calculated, expected, case_tol):
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - {mol_name}")
                    print(f"    Expected:   {expected:.12f}")
                    print(f"    Calculated: {calculated:.12f}")
                    print(f"    Difference: {diff:.2e} (tolerance: {case_tol:.2e})\n")
                    all_match = False
                    break
                elif verbose:
                    print(f"    {mol_name}: {calculated:.12f} (diff: {diff:.2e})")

            if all_match:
                print(f"  {Colors.GREEN}✓ PASSED{Colors.RESET}\n")
                passed += 1
            else:
                failed += 1
                errors.append((test_name, "Energy mismatch"))

        else:
            # Single molecule (unfragmented or fragmented). An interaction-energy
            # case has no total to compare, and says so by naming the number it
            # does pin; the rest of this branch is the same comparison either way.
            if "expected_interaction_energy" in test:
                expected = test["expected_interaction_energy"]
                calculated = extract_interaction_energy(output_data)
            else:
                expected = test["expected_energy"]
                calculated = extract_top_level_energy(output_data, test_type)

            if calculated is None:
                print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Could not extract energy from JSON\n")
                failed += 1
                errors.append((test_name, "Could not extract energy"))
                return

            diff = abs(calculated - expected)
            test_passed = True
            failure_reasons = []

            # Validate energy
            if not validate_energy(calculated, expected, test.get("tolerance", tolerance)):
                print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Energy mismatch")
                print(f"    Expected:   {expected:.12f}")
                print(f"    Calculated: {calculated:.12f}")
                print(f"    Difference: {diff:.2e} (tolerance: {tolerance:.2e})")
                test_passed = False
                failure_reasons.append(f"Energy mismatch (diff: {diff:.2e})")

            # Validate the optimized structure, for a `driver: "Optimize"` case
            #
            # Checked in addition to the energy, not instead of it: an
            # optimization that stopped somewhere else on the surface can still
            # land within the energy tolerance -- floppy clusters have minima
            # separated by microhartrees -- while the structure is plainly not
            # the one the reference describes.
            if test.get("requires") == "dlfind" or "expected_distances" in test:
                structure_problem = validate_structure(input_file, test)
                if structure_problem:
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - {structure_problem}")
                    test_passed = False
                    failure_reasons.append(structure_problem)

            # Validate the shieldings, for a case that pins them
            #
            # In addition to the energy, which asking for shieldings does not
            # move: without this a run that assembled none, or wrote none,
            # passes on the energy alone.
            if "expected_nmr_isotropic" in test:
                expected_iso = test["expected_nmr_isotropic"]
                nmr_tol = test.get("nmr_tolerance", 1.0e-4)
                calculated_iso = extract_nmr_isotropic(output_data)
                if calculated_iso is None:
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - No nmr_shielding section in output")
                    test_passed = False
                    failure_reasons.append("No nmr_shielding section in output")
                elif len(calculated_iso) != len(expected_iso):
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Shielding count mismatch")
                    test_passed = False
                    failure_reasons.append(
                        f"Shielding count mismatch ({len(calculated_iso)} vs {len(expected_iso)} atoms)")
                else:
                    worst = max(abs(c - e) for c, e in zip(calculated_iso, expected_iso))
                    if worst > nmr_tol:
                        print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Shielding mismatch")
                        print(f"    Largest isotropic difference: {worst:.2e} ppm "
                              f"(tolerance: {nmr_tol:.2e})")
                        test_passed = False
                        failure_reasons.append(f"Shielding mismatch (diff: {worst:.2e} ppm)")
                    else:
                        print(f"    Shieldings: {len(expected_iso)} atoms within "
                              f"{worst:.2e} ppm")

            # Validate the Raman activities, for a case that pins them
            #
            # The vibrations' only: the list is compared against the last
            # modes of the output, which is where they sit, since the
            # translations and rotations ahead of them carry activities that
            # are noise divided by a frequency near zero.
            if "expected_raman_activities" in test:
                expected_act = test["expected_raman_activities"]
                raman_tol = test.get("raman_tolerance", 1.0e-3)
                calculated_act = extract_raman_activities(output_data)
                if calculated_act is None:
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - No Raman activities in output")
                    test_passed = False
                    failure_reasons.append("No Raman activities in output")
                elif len(calculated_act) < len(expected_act):
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Fewer modes than expected activities")
                    test_passed = False
                    failure_reasons.append(
                        f"Raman mode count mismatch ({len(calculated_act)} < {len(expected_act)})")
                else:
                    tail = calculated_act[len(calculated_act) - len(expected_act):]
                    worst = max(abs(c - e) for c, e in zip(tail, expected_act))
                    if worst > raman_tol:
                        print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Raman activity mismatch")
                        print(f"    Largest difference: {worst:.2e} A^4/amu "
                              f"(tolerance: {raman_tol:.2e})")
                        test_passed = False
                        failure_reasons.append(f"Raman activity mismatch (diff: {worst:.2e})")
                    else:
                        print(f"    Raman activities: {len(expected_act)} modes within "
                              f"{worst:.2e} A^4/amu")

            # Validate named entries of the output, for a case that pins some
            #
            # What a `properties` request produces -- charges, bond orders,
            # Fukui indices, a stability verdict -- changes no energy, so a
            # case that pins the energy alone passes whether the property is
            # right, wrong or absent. `expected_output` maps a path into the
            # output to the value there, or to {"value": ..., "tolerance": ...}.
            if "expected_output" in test:
                top = output_data[list(output_data.keys())[0]] if output_data else {}
                default_tol = test.get("output_tolerance", 1.0e-6)
                for path, spec in test["expected_output"].items():
                    if isinstance(spec, dict) and "value" in spec:
                        want, path_tol = spec["value"], spec.get("tolerance", default_tol)
                    else:
                        want, path_tol = spec, default_tol
                    try:
                        problem = compare_output_value(resolve_output_path(top, path), want, path_tol)
                    except KeyError as missing:
                        problem = f"no {missing} in the output"
                    if problem:
                        print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - {path}: {problem}")
                        test_passed = False
                        failure_reasons.append(f"{path}: {problem}")
                    else:
                        print(f"    {path}: matches")

            # Validate gradient norm if present
            if "expected_gradient_norm" in test:
                expected_grad = test["expected_gradient_norm"]
                calculated_grad = extract_gradient_norm(output_data)

                if calculated_grad is None:
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Could not extract gradient_norm from JSON")
                    test_passed = False
                    failure_reasons.append("Missing gradient_norm")
                else:
                    grad_diff = abs(calculated_grad - expected_grad)
                    if not validate_energy(calculated_grad, expected_grad, tolerance):
                        print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Gradient norm mismatch")
                        print(f"    Expected:   {expected_grad:.12f}")
                        print(f"    Calculated: {calculated_grad:.12f}")
                        print(f"    Difference: {grad_diff:.2e} (tolerance: {tolerance:.2e})")
                        test_passed = False
                        failure_reasons.append(f"Gradient mismatch (diff: {grad_diff:.2e})")
                    elif verbose:
                        print(f"    Gradient norm: {calculated_grad:.12f} (diff: {grad_diff:.2e})")

            # Validate the gradient element by element if a reference is given
            if "expected_gradient" in test:
                expected_components = test["expected_gradient"]
                calc_components = extract_gradient(output_data)

                # Gradients are looser than energies by construction: the
                # reference is usually an external code, and a converged energy
                # agreeing to ten digits says nothing about the derivative.
                grad_tol = test.get("gradient_tolerance", 1.0e-7)

                if calc_components is None:
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - No gradient components in JSON")
                    test_passed = False
                    failure_reasons.append("Missing gradient components")
                elif len(calc_components) != len(expected_components):
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Gradient atom count mismatch")
                    print(f"    Expected:   {len(expected_components)} atoms")
                    print(f"    Calculated: {len(calc_components)} atoms")
                    test_passed = False
                    failure_reasons.append(
                        f"Gradient size mismatch ({len(calc_components)} vs {len(expected_components)} atoms)")
                else:
                    ok, max_diff, offenders = compare_gradients(
                        calc_components, expected_components, grad_tol)
                    if not ok:
                        print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Gradient mismatch "
                              f"({len(offenders)} component(s), tolerance: {grad_tol:.2e})")
                        for iatom, axis, exp_c, calc_c, diff in offenders[:10]:
                            print(f"    atom {iatom:>4} {axis}: expected {exp_c: .12f}  "
                                  f"calculated {calc_c: .12f}  diff {diff:.2e}")
                        if len(offenders) > 10:
                            print(f"    ... and {len(offenders) - 10} more")
                        test_passed = False
                        failure_reasons.append(f"Gradient mismatch (max diff: {max_diff:.2e})")
                    elif verbose:
                        print(f"    Gradient: {len(expected_components)} atoms "
                              f"(max component diff: {max_diff:.2e})")

            # Translational invariance, whenever components are available.
            # Reported always because it is free; fails the case only where the
            # deck asks for it, since it is blind to XC terms and a fragmented
            # gradient carries cap-redistribution residue.
            calc_components = extract_gradient(output_data)
            if calc_components:
                residual = translational_residual(calc_components)
                trans_tol = test.get("translation_tolerance", 1.0e-8)
                if residual >= trans_tol:
                    if test.get("check_translation", False):
                        print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Translational invariance")
                        print(f"    |sum over atoms|: {residual:.2e} (tolerance: {trans_tol:.2e})")
                        test_passed = False
                        failure_reasons.append(f"Translation residual {residual:.2e}")
                    else:
                        print(f"  {Colors.YELLOW}! translational residual "
                              f"{residual:.2e}{Colors.RESET}")
                elif verbose:
                    print(f"    Translational residual: {residual:.2e}")

            # Validate Hessian Frobenius norm if present
            if "expected_hessian_frobenius_norm" in test:
                expected_hess = test["expected_hessian_frobenius_norm"]
                calculated_hess = extract_hessian_norm(output_data)

                if calculated_hess is None:
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Could not extract hessian_frobenius_norm from JSON")
                    test_passed = False
                    failure_reasons.append("Missing hessian_frobenius_norm")
                else:
                    hess_diff = abs(calculated_hess - expected_hess)
                    if not validate_energy(calculated_hess, expected_hess, tolerance):
                        print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Hessian norm mismatch")
                        print(f"    Expected:   {expected_hess:.12f}")
                        print(f"    Calculated: {calculated_hess:.12f}")
                        print(f"    Difference: {hess_diff:.2e} (tolerance: {tolerance:.2e})")
                        test_passed = False
                        failure_reasons.append(f"Hessian mismatch (diff: {hess_diff:.2e})")
                    elif verbose:
                        print(f"    Hessian norm: {calculated_hess:.12f} (diff: {hess_diff:.2e})")

            # Validate the Hessian element by element if a reference is given
            if "expected_hessian" in test:
                expected_matrix = test["expected_hessian"]
                calc_matrix = extract_hessian(output_data)
                # Analytic second derivatives are held tighter than the
                # semi-numerical path could be. A case that falls back to
                # finite differences carries its own, looser value here.
                hess_tol = test.get("hessian_tolerance", 1.0e-7)

                if calc_matrix is None:
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - No Hessian in JSON")
                    test_passed = False
                    failure_reasons.append("Missing Hessian")
                elif len(calc_matrix) != len(expected_matrix) or \
                        any(len(r) != len(e) for r, e in zip(calc_matrix, expected_matrix)):
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Hessian shape mismatch")
                    print(f"    Expected:   {len(expected_matrix)} rows")
                    print(f"    Calculated: {len(calc_matrix)} rows")
                    test_passed = False
                    failure_reasons.append(
                        f"Hessian shape mismatch ({len(calc_matrix)} vs {len(expected_matrix)} rows)")
                else:
                    ok, max_diff, offenders = compare_hessians(
                        calc_matrix, expected_matrix, hess_tol)
                    if not ok:
                        print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Hessian mismatch "
                              f"({len(offenders)} elements)")
                        for i, j, exp_v, calc_v, diff in offenders[:3]:
                            print(f"    ({i}, {j}): expected {exp_v:.12f}, "
                                  f"got {calc_v:.12f} (diff: {diff:.2e})")
                        if len(offenders) > 3:
                            print(f"    ... and {len(offenders) - 3} more")
                        print(f"    Tolerance: {hess_tol:.2e}")
                        test_passed = False
                        failure_reasons.append(
                            f"Hessian mismatch ({len(offenders)} elements, "
                            f"worst {max_diff:.2e})")
                    elif verbose:
                        print(f"    Hessian: {len(expected_matrix)} rows "
                              f"(worst element {max_diff:.2e})")

            # Validate infrared intensities if present
            #
            # Only the modes the case names, not all 3N. The six near-zero ones
            # are translations and rotations in an arbitrary mixture, and their
            # intensities are a property of that mixture rather than of the
            # molecule -- pinning them would be pinning the diagonaliser.
            if "expected_ir_intensities" in test:
                expected_ir = test["expected_ir_intensities"]
                calculated_ir = extract_ir_intensities(output_data)
                ir_tol = test.get("ir_tolerance", 1.0e-3)

                if calculated_ir is None:
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Could not extract IR intensities from JSON")
                    test_passed = False
                    failure_reasons.append("Missing IR intensities")
                elif len(calculated_ir) < len(expected_ir):
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - IR intensity count mismatch")
                    print(f"    Expected at least: {len(expected_ir)}")
                    print(f"    Calculated:        {len(calculated_ir)}")
                    test_passed = False
                    failure_reasons.append("IR intensity count mismatch")
                else:
                    # Compared against the trailing modes, which are the real
                    # vibrations: the six that are not are at the front.
                    tail = calculated_ir[len(calculated_ir) - len(expected_ir):]
                    ir_errors = [(i, c, e) for i, (c, e) in enumerate(zip(tail, expected_ir))
                                 if abs(c - e) > ir_tol]
                    if ir_errors:
                        print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - IR intensity mismatch "
                              f"({len(ir_errors)} modes)")
                        for i, c, e in ir_errors[:3]:
                            print(f"    mode {i}: expected {e:.6f}, got {c:.6f} "
                                  f"(diff: {abs(c - e):.2e})")
                        test_passed = False
                        failure_reasons.append(f"IR intensity mismatch ({len(ir_errors)} modes)")
                    elif verbose:
                        worst = max(abs(c - e) for c, e in zip(tail, expected_ir))
                        print(f"    IR intensities: {len(expected_ir)} modes "
                              f"(worst {worst:.2e} km/mol)")

            # Validate the linear-response spectrum if present
            if "expected_excitation_energies" in test:
                expected_omegas = test["expected_excitation_energies"]
                calculated_omegas = extract_excitation_energies(output_data)
                # Required rather than defaulted, and that is the one place
                # in this file where a bound is. The manifest's own
                # `tolerance` is 1e-9 and is for total energies; an excitation
                # energy carries the exchange-correlation kernel on a grid
                # that is not the reference code's, and an oscillator strength
                # is linear in the amplitude where an eigenvalue is quadratic
                # in it. Both bounds are therefore per case -- a grid-free
                # Hartree-Fock deck is held two orders tighter than a
                # Kohn-Sham one -- so a default here would be a second, looser
                # copy of a number that lives in
                # `tools/cpu_validation/gen_cpu_validation.py`, and an entry
                # that lost the key would silently be checked against it.
                omega_tol = test.get("excitation_tolerance")
                f_tol = test.get("oscillator_tolerance")

                # The strength bound is owed only by an entry that pins
                # strengths: a spin-flip spectrum has none to pin, its states
                # lying one unit of M_S below the reference.
                needed = ["excitation_tolerance"]
                if "expected_oscillator_strengths" in test:
                    needed.append("oscillator_tolerance")
                if any(test.get(k) is None for k in needed):
                    missing = [k for k in needed if test.get(k) is None]
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - manifest entry "
                          f"carries excitation energies but no {', '.join(missing)}")
                    test_passed = False
                    failure_reasons.append(
                        f"manifest entry is missing {', '.join(missing)}")
                elif calculated_omegas is None:
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Could not extract excitation energies from JSON")
                    test_passed = False
                    failure_reasons.append("Missing excitation energies")
                elif len(calculated_omegas) != len(expected_omegas):
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Excited state count mismatch")
                    print(f"    Expected:   {len(expected_omegas)} roots")
                    print(f"    Calculated: {len(calculated_omegas)} roots")
                    test_passed = False
                    failure_reasons.append(
                        f"Excited state count mismatch ({len(calculated_omegas)} vs {len(expected_omegas)})")
                else:
                    omega_errors = [(i, c, e, abs(c - e))
                                    for i, (c, e) in enumerate(zip(calculated_omegas, expected_omegas))
                                    if abs(c - e) >= omega_tol]
                    if omega_errors:
                        print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Excitation energy mismatch "
                              f"({len(omega_errors)} roots)")
                        for i, c, e, d in omega_errors[:3]:
                            print(f"    State {i + 1}: expected {e:.12f}, got {c:.12f} "
                                  f"(diff: {d:.2e}, tolerance: {omega_tol:.2e})")
                        if len(omega_errors) > 3:
                            print(f"    ... and {len(omega_errors) - 3} more")
                        test_passed = False
                        failure_reasons.append(f"Excitation energy mismatch ({len(omega_errors)} roots)")
                    elif verbose:
                        worst = max(abs(c - e) for c, e in zip(calculated_omegas, expected_omegas))
                        print(f"    Excitation energies: {len(expected_omegas)} roots "
                              f"(worst {worst:.2e} Hartree)")

                    # The strengths and the spins are only meaningful against
                    # the roots they belong to, so they are checked inside the
                    # branch where the count already agreed.
                    if "expected_oscillator_strengths" in test:
                        expected_f = test["expected_oscillator_strengths"]
                        calculated_f = extract_oscillator_strengths(output_data)
                        if calculated_f is None or len(calculated_f) != len(expected_f):
                            print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Could not extract "
                                  f"oscillator strengths from JSON")
                            test_passed = False
                            failure_reasons.append("Missing oscillator strengths")
                        else:
                            f_errors = [(i, c, e, abs(c - e))
                                        for i, (c, e) in enumerate(zip(calculated_f, expected_f))
                                        if abs(c - e) >= f_tol]
                            if f_errors:
                                print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Oscillator strength "
                                      f"mismatch ({len(f_errors)} roots)")
                                for i, c, e, d in f_errors[:3]:
                                    print(f"    State {i + 1}: expected {e:.9f}, got {c:.9f} "
                                          f"(diff: {d:.2e}, tolerance: {f_tol:.2e})")
                                test_passed = False
                                failure_reasons.append(f"Oscillator strength mismatch ({len(f_errors)} roots)")
                            elif verbose:
                                worst = max(abs(c - e) for c, e in zip(calculated_f, expected_f))
                                print(f"    Oscillator strengths: worst {worst:.2e}")

                    if "expected_state_spins" in test:
                        expected_spins = test["expected_state_spins"]
                        calculated_spins = extract_state_spins(output_data)
                        if calculated_spins is None or len(calculated_spins) != len(expected_spins):
                            print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Could not extract "
                                  f"state spins from JSON")
                            test_passed = False
                            failure_reasons.append("Missing state spins")
                        elif calculated_spins != expected_spins:
                            wrong = [(i, c, e) for i, (c, e) in
                                     enumerate(zip(calculated_spins, expected_spins)) if c != e]
                            print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - State spin mismatch "
                                  f"({len(wrong)} roots)")
                            for i, c, e in wrong[:3]:
                                print(f"    State {i + 1}: expected {e}, got {c}")
                            test_passed = False
                            failure_reasons.append(f"State spin mismatch ({len(wrong)} roots)")
                        elif verbose:
                            print(f"    State spins: {', '.join(expected_spins)}")

            # Validate frequencies if present
            if "expected_frequencies" in test:
                expected_freqs = test["expected_frequencies"]
                calculated_freqs = extract_frequencies(output_data)

                if calculated_freqs is None:
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Could not extract frequencies from JSON")
                    test_passed = False
                    failure_reasons.append("Missing frequencies")
                elif len(calculated_freqs) != len(expected_freqs):
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Frequency count mismatch")
                    print(f"    Expected:   {len(expected_freqs)} frequencies")
                    print(f"    Calculated: {len(calculated_freqs)} frequencies")
                    test_passed = False
                    failure_reasons.append(f"Frequency count mismatch ({len(calculated_freqs)} vs {len(expected_freqs)})")
                else:
                    freq_errors = []
                    # Use looser tolerance for near-zero frequencies (trans/rot modes)
                    # These are numerically noisy and vary between machines
                    near_zero_threshold = 10.0  # cm^-1
                    near_zero_tolerance = 1.0   # cm^-1 tolerance for near-zero modes
                    for idx, (calc_f, exp_f) in enumerate(zip(calculated_freqs, expected_freqs)):
                        freq_diff = abs(calc_f - exp_f)
                        # Use looser tolerance if both values are near zero
                        if abs(exp_f) < near_zero_threshold and abs(calc_f) < near_zero_threshold:
                            effective_tolerance = near_zero_tolerance
                        else:
                            effective_tolerance = tolerance
                        if freq_diff >= effective_tolerance:
                            freq_errors.append((idx, calc_f, exp_f, freq_diff))

                    if freq_errors:
                        print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Frequency mismatch ({len(freq_errors)} modes)")
                        for idx, calc_f, exp_f, freq_diff in freq_errors[:3]:  # Show first 3
                            print(f"    Mode {idx}: expected {exp_f:.4f}, got {calc_f:.4f} (diff: {freq_diff:.2e})")
                        if len(freq_errors) > 3:
                            print(f"    ... and {len(freq_errors) - 3} more")
                        test_passed = False
                        failure_reasons.append(f"Frequency mismatch ({len(freq_errors)} modes)")
                    elif verbose:
                        print(f"    Frequencies: {len(calculated_freqs)} modes validated")

            # Validate ZPE if present
            if "expected_zpe" in test:
                expected_zpe = test["expected_zpe"]
                calculated_zpe = extract_zpe(output_data)

                if calculated_zpe is None:
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Could not extract ZPE from JSON")
                    test_passed = False
                    failure_reasons.append("Missing ZPE")
                else:
                    zpe_diff = abs(calculated_zpe - expected_zpe)
                    if not validate_energy(calculated_zpe, expected_zpe, tolerance):
                        print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - ZPE mismatch")
                        print(f"    Expected:   {expected_zpe:.12f}")
                        print(f"    Calculated: {calculated_zpe:.12f}")
                        print(f"    Difference: {zpe_diff:.2e} (tolerance: {tolerance:.2e})")
                        test_passed = False
                        failure_reasons.append(f"ZPE mismatch (diff: {zpe_diff:.2e})")
                    elif verbose:
                        print(f"    ZPE: {calculated_zpe:.12f} (diff: {zpe_diff:.2e})")

            # Validate Gibbs correction if present
            if "expected_gibbs_correction" in test:
                expected_gibbs = test["expected_gibbs_correction"]
                calculated_gibbs = extract_gibbs_correction(output_data)

                if calculated_gibbs is None:
                    print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Could not extract Gibbs correction from JSON")
                    test_passed = False
                    failure_reasons.append("Missing Gibbs correction")
                else:
                    gibbs_diff = abs(calculated_gibbs - expected_gibbs)
                    if not validate_energy(calculated_gibbs, expected_gibbs, tolerance):
                        print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - Gibbs correction mismatch")
                        print(f"    Expected:   {expected_gibbs:.12f}")
                        print(f"    Calculated: {calculated_gibbs:.12f}")
                        print(f"    Difference: {gibbs_diff:.2e} (tolerance: {tolerance:.2e})")
                        test_passed = False
                        failure_reasons.append(f"Gibbs mismatch (diff: {gibbs_diff:.2e})")
                    elif verbose:
                        print(f"    Gibbs correction: {calculated_gibbs:.12f} (diff: {gibbs_diff:.2e})")

            # Report final test status
            if test_passed:
                print(f"  {Colors.GREEN}✓ PASSED{Colors.RESET}")
                if verbose:
                    print(f"    Energy: {calculated:.12f} (diff: {diff:.2e})")
                print()
                passed += 1
            else:
                print()
                failed += 1
                errors.append((test_name, "; ".join(failure_reasons)))

    for i, test in enumerate(tests, 1):
        # One case is not to take the others with it. A run that is killed, or
        # finds no memory for part of its work, can leave an output that is cut
        # short or lacks what every other output has.
        try:
            run_case(i, test)
        except Exception as e:
            reason = f"Could not be compared: {type(e).__name__}: {e}"
            print(f"  {Colors.RED}✗ FAILED{Colors.RESET} - {reason}")
            print(f"  See validation_logs/{Path(test['input']).stem}.log for details\n")
            failed += 1
            errors.append((test["name"], reason))

    return passed, failed, errors


def main():
    """Main entry point"""
    import argparse

    parser = argparse.ArgumentParser(description="Run metalquicha validation tests")
    parser.add_argument("--manifest", default="validation_tests.json",
                       help="Path to validation manifest JSON")
    parser.add_argument("--exe", default="../build/mqc",
                       help="Path to metalquicha executable")
    parser.add_argument("--validation-dir", default=".",
                       help="Path to validation directory containing inputs/")
    parser.add_argument("--mpi", action="store_true",
                       help="Run tests using mpirun (fragmented: -np N, unfragmented: -np 1)")
    parser.add_argument("--np", type=int, default=4,
                       help="Number of MPI processes for fragmented calculations (default: 4)")
    parser.add_argument("-v", "--verbose", action="store_true",
                       help="Verbose output")
    parser.add_argument("-t", "--test", type=str, default=None,
                       help="Run only tests matching this name (substring match)")

    args = parser.parse_args()

    # Clean up any existing output files to ensure fresh test runs
    cleanup_output_files(verbose=args.verbose)

    # Run tests
    passed, failed, errors = run_validation_tests(
        manifest_file=args.manifest,
        exe_path=args.exe,
        verbose=args.verbose,
        use_mpi=args.mpi,
        nprocs=args.np,
        test_filter=args.test
    )

    # Summary
    total = passed + failed
    print(f"{Colors.BOLD}{'='*60}{Colors.RESET}")
    print(f"{Colors.BOLD}Validation Summary{Colors.RESET}")
    print(f"{'='*60}")
    print(f"Total tests: {total}")
    print(f"{Colors.GREEN}Passed:      {passed}{Colors.RESET}")
    print(f"{Colors.RED}Failed:      {failed}{Colors.RESET}")

    if failed > 0:
        print(f"\n{Colors.BOLD}Failed tests:{Colors.RESET}")
        for test_name, reason in errors:
            print(f"  • {test_name}: {reason}")

    print(f"{'='*60}\n")

    # Exit with appropriate code for CI
    sys.exit(0 if failed == 0 else 1)


if __name__ == "__main__":
    main()
