#!/usr/bin/env python3
"""Resolve the energy of formation along a bond coordinate.

Two rigid fragments are moved apart along the line joining two named atoms, one
deck is written per distance, metalquicha runs on each, and the
``bonding_formation`` section of every output goes into one CSV and one JSON.

A point that fails is recorded with the program's own message and the scan goes
on. A point already done with the same deck is not run again, so an interrupted
scan is restarted by repeating the command, and a scan is refined by repeating
it with more distances and the same output directory.

Energies are hartree and distances Angstrom. See README.md beside this file.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

ROWS = (
    "configurational_promotion",
    "orbital_modification",
    "antisymmetry_exclusion",
    "coulombic_interaction",
    "sharing_intra_atomic",
    "sharing_coulombic",
    "interference",
)
STEPS = ROWS[:3]
TOTALS = {"no_sharing": "no_sharing", "sharing": "sharing",
          "formation": "energy_of_formation"}
PARTS = {"E": "energy", "T": "kinetic", "V": "potential"}

# The program refuses its own table above 1e-8 hartree, so nothing it prints
# should be further out than that.
SUM_TOLERANCE = 1.0e-8

# Worth a reader's attention in a log: warnings carry no prefix there, so they
# are recognised by their wording.
NOTICE = re.compile(
    r"warn|not converge|NOT converged|did not|could not|cannot|refus|"
    r"stopped after|reached its|falling back|failed|unstable", re.IGNORECASE)


# --------------------------------------------------------------------------
# Decks
# --------------------------------------------------------------------------

def read_template(path: Path) -> tuple[dict, list[str], np.ndarray]:
    """The deck, its symbols, and its geometry as an (n, 3) array in Angstrom."""
    deck = json.loads(path.read_text())
    molecules = deck.get("molecules", [])
    if len(molecules) != 1:
        sys.exit(f"{path}: a scan needs exactly one molecule, found {len(molecules)}")
    molecule = molecules[0]
    if "xyz" in molecule:
        lines = (path.parent / molecule.pop("xyz")).read_text().splitlines()
        atoms = [line.split() for line in lines[2:2 + int(lines[0])]]
        symbols = [atom[0] for atom in atoms]
        coords = np.array([[float(x) for x in atom[1:4]] for atom in atoms])
    else:
        symbols = list(molecule["symbols"])
        coords = np.array(molecule["geometry"], dtype=float).reshape(-1, 3)
    if len(symbols) != len(coords):
        sys.exit(f"{path}: {len(symbols)} symbols and {len(coords)} positions")
    bonding = deck.get("properties", {}).get("bonding_analysis", {})
    if not bonding.get("adaptation_split", False):
        sys.exit(f"{path}: properties.bonding_analysis.adaptation_split is not on, "
                 "so there would be no energy of formation to collect")
    return deck, symbols, coords


def displaced(coords: np.ndarray, fixed: int, moving: int, group: list[int],
              distance: float) -> np.ndarray:
    """Translate ``group`` so that ``moving`` sits ``distance`` from ``fixed``."""
    axis = coords[moving] - coords[fixed]
    length = np.linalg.norm(axis)
    if length < 1.0e-6:
        sys.exit("the two atoms of the coordinate coincide in the template")
    out = coords.copy()
    out[group] += axis / length * (distance - length)
    return out


def point_deck(template: dict, symbols: list[str], coords: np.ndarray) -> str:
    deck = json.loads(json.dumps(template))
    deck["molecules"][0]["symbols"] = symbols
    deck["molecules"][0]["geometry"] = [round(float(x), 10) for x in coords.ravel()]
    return json.dumps(deck, indent=2) + "\n"


# --------------------------------------------------------------------------
# Running
# --------------------------------------------------------------------------

def run_point(directory: Path, deck: str, distance: float, args) -> dict:
    """Run one point, or return its record if this deck has been run already."""
    digest = hashlib.sha256(deck.encode()).hexdigest()
    record_path = directory / "point.json"
    if record_path.exists():
        record = json.loads(record_path.read_text())
        if record["deck_sha256"] == digest:
            if record["returncode"] == 0 or not args.retry_failed:
                record["reused"] = True
                return record

    directory.mkdir(parents=True, exist_ok=True)
    for stale in (record_path, directory / "output_point_deck.json"):
        stale.unlink(missing_ok=True)
    (directory / "point_deck.json").write_text(deck)

    environment = dict(os.environ)
    environment["OMP_NUM_THREADS"] = str(args.threads)
    environment["OPENBLAS_NUM_THREADS"] = str(args.blas_threads)
    started = time.monotonic()
    with open(directory / "run.log", "w") as log, open(directory / "run.err", "w") as err:
        try:
            code = subprocess.run([str(args.mqc), "point_deck.json"], cwd=directory,
                                  env=environment, stdout=log, stderr=err,
                                  timeout=args.timeout, check=False).returncode
        except subprocess.TimeoutExpired:
            code = "timeout"
    record = {"distance": distance, "deck_sha256": digest, "returncode": code,
              "wall_seconds": round(time.monotonic() - started, 3),
              "threads": args.threads}
    # Written last and in one move: a scan killed here repeats the point.
    partial = directory / "point.json.partial"
    partial.write_text(json.dumps(record, indent=2) + "\n")
    partial.replace(record_path)
    return record


# --------------------------------------------------------------------------
# Collecting
# --------------------------------------------------------------------------

def last_float(pattern: str, text: str) -> float | None:
    found = re.findall(pattern, text)
    return float(found[-1]) if found else None


def read_log(directory: Path) -> dict:
    """What the log says that the output file does not, for tracing a kink."""
    log = (directory / "run.log").read_text(errors="replace")
    body = [line.strip() for line in log.splitlines()]
    diagnostics = {
        # The first block of energy components is the reference SCF's.
        "scf_energy": None,
        "scf_iterations": last_float(r"converged in\s+(\d+)\s+iterations", log),
        "vv_smallest_kept": last_float(r"smallest kept\s+([\d.Ee+-]+)", log),
        # Printed only when the CASSCF is not the singlet the analysis wants, in
        # which case the analysis solves for one over that state's orbitals.
        "casscf_other_s2": last_float(r"not a singlet, <S\^2> =\s+([\d.]+)", log),
        "vv_largest_rejected": last_float(r"largest rejected\s+([\d.Ee+-]+)", log),
    }
    components = re.search(r"energy components.*?\n\s+total\s+(-?[\d.]+)", log, re.DOTALL)
    if components:
        diagnostics["scf_energy"] = float(components.group(1))
    # iteration, energy, change, largest orbital gradient, trust, curvature
    number = r"\s+(-?\d+\.\d+(?:E[+-]\d+)?)"
    macro = re.findall(rf"^\s+(\d+){number * 5}\s*$",
                       log.partition("complete active space SCF")[2], re.MULTILINE)
    diagnostics["casscf_iterations"] = float(macro[-1][0]) if macro else None
    diagnostics["casscf_gradient"] = float(macro[-1][3]) if macro else None
    diagnostics["casscf_curvature"] = float(macro[-1][5]) if macro else None
    notices = [line for line in body if NOTICE.search(line)]
    errors = [line for line in body if " failed: " in line]
    return {"diagnostics": diagnostics, "notices": notices, "errors": errors}


def check_sums(point: dict) -> list[str]:
    """Every sum the table has to satisfy, as a message per one it does not."""
    values = point["values"]
    problems = []

    def expect(label: str, got: float, wanted: float) -> None:
        if not abs(got - wanted) <= SUM_TOLERANCE:
            problems.append(f"{label}: {got:.10f} against {wanted:.10f} hartree")

    for part in PARTS:
        expect(f"sum of the rows' {part} and the energy of formation",
               sum(values[f"{row}_{part}"] for row in ROWS), values[f"formation_{part}"])
    for name in (*ROWS, *TOTALS):
        expect(f"{name}: T + V and E",
               values[f"{name}_T"] + values[f"{name}_V"], values[f"{name}_E"])
    expect("energy less the free atoms and the energy of formation",
           values["energy"] - values["free_atoms"], values["formation_E"])
    return problems


def collect_point(directory: Path) -> dict:
    record = json.loads((directory / "point.json").read_text())
    point = {"distance": record["distance"], "status": "ok", "error": "",
             "wall_seconds": record["wall_seconds"], "threads": record["threads"],
             "returncode": record["returncode"], **read_log(directory), "values": {}}
    errors = point.pop("errors")

    section = None
    output = directory / "output_point_deck.json"
    if record["returncode"] == 0 and output.exists():
        result = next(iter(json.loads(output.read_text()).values()))
        section = result.get("bonding_formation")
        point["total_energy"] = result.get("total_energy")
    if section is None:
        point["status"] = "failed"
        if record["returncode"] == "timeout":
            point["error"] = f"stopped at the time limit after {record['wall_seconds']} s"
        elif errors:
            point["error"] = errors[-1]
        elif record["returncode"] == 0:
            # The energy stands and the analysis was dropped with a warning.
            point["error"] = ("no bonding_formation in the output: "
                              + " | ".join(point["notices"] or ["no message in the log"]))
        else:
            tail = (directory / "run.err").read_text(errors="replace").strip().splitlines()
            point["error"] = (f"exit code {record['returncode']}: "
                              + (tail[0] if tail else "nothing on stderr"))
        return point

    values = point["values"]
    values["energy"] = section["energy"]
    for key in ("energy_no_sharing", "neutral_weight", "s2",
                "adapted_overlap", "free_atom_overlap"):
        values[key] = section.get(key)
    values["free_atoms"] = sum(atom["free_atom"] for atom in section["atoms"])
    found = {row["name"]: row for row in section["rows"]}
    if set(found) != set(ROWS):
        sys.exit(f"{output}: the rows are {sorted(found)}, not the seven this tool knows")
    for part, key in PARTS.items():
        for row in ROWS:
            values[f"{row}_{part}"] = found[row][key]
        for name, total in TOTALS.items():
            values[f"{name}_{part}"] = section[total][key]
    for atom in section["atoms"]:
        prefix = f"atom{atom['index']}"
        values[f"{prefix}_free_atom"] = atom["free_atom"]
        values[f"{prefix}_quasi_atom"] = atom["quasi_atom"]
        for step in STEPS:
            values[f"{prefix}_{step}_E"] = atom[step]["energy"]
            values[f"{prefix}_{step}_T"] = atom[step]["kinetic"]
    point["atoms"] = section["atoms"]
    point["failed_checks"] = check_sums(point)
    if point["failed_checks"]:
        point["status"] = "inconsistent"
    return point


def find_kinks(points: list[dict], threshold: float) -> list[dict]:
    """Points a cubic through their four neighbours misses by far more than usual.

    A pointer to where to look, not a verdict. A grid too coarse for a steep
    wall misses as well, but all to one side, where a jump makes neighbouring
    points miss to opposite sides; and a miss is held against the misses around
    it, each scaled to this point's spacing (a cubic misses by a fourth
    derivative times the four distances to its neighbours).
    """
    good = [p for p in points if p["status"] != "failed"]
    if len(good) < 7:
        return []
    r = np.array([p["distance"] for p in good])
    kinks = []
    columns = ["energy"] + [f"{name}_{part}" for name in (*ROWS, "formation") for part in "ET"]
    for column in columns:
        y = np.array([p["values"][column] for p in good])
        miss = np.zeros(len(r))
        spacing = np.ones(len(r))
        for k in range(2, len(r) - 2):
            near = [k - 2, k - 1, k + 1, k + 2]
            weights = [np.prod([(r[k] - r[m]) / (r[n] - r[m]) for m in near if m != n])
                       for n in near]
            miss[k] = y[k] - np.dot(weights, y[near])
            spacing[k] = np.prod(np.abs(r[k] - r[near]))
        for k in range(2, len(r) - 2):
            around = [abs(miss[m]) / spacing[m] for m in range(max(2, k - 5), min(len(r) - 2, k + 6))
                      if abs(m - k) > 2]
            usual = np.median(around) * spacing[k] if around else 0.0
            opposed = max(-miss[k - 1] * np.sign(miss[k]), -miss[k + 1] * np.sign(miss[k]))
            if abs(miss[k]) > max(threshold, 5.0 * usual) and opposed > 0.2 * abs(miss[k]):
                kinks.append({"distance": float(r[k]), "column": column,
                              "miss": float(miss[k]), "usual": float(usual)})
    return kinks


def crossings(r: np.ndarray, y: np.ndarray) -> list[float]:
    """Distances at which ``y`` changes sign, by linear interpolation."""
    return [float(r[k] - y[k] * (r[k + 1] - r[k]) / (y[k + 1] - y[k]))
            for k in range(len(r) - 1) if y[k] * y[k + 1] < 0.0]


def summarise(points: list[dict]) -> dict:
    good = [p for p in points if p["status"] != "failed"]
    summary = {"points": len(points), "failed": len(points) - len(good),
               "inconsistent": sum(p["status"] == "inconsistent" for p in points)}
    if len(good) < 2:
        return summary
    r = np.array([p["distance"] for p in good])
    column = {name: np.array([p["values"][name] for p in good])
              for name in good[0]["values"] if good[0]["values"][name] is not None}
    lowest = int(np.argmin(column["energy"]))
    summary["lowest_point"] = float(r[lowest])
    summary["zero_crossings"] = {
        name: crossings(r, column[name])
        for name in ("interference_E", "interference_T", "interference_V",
                     "formation_E", "formation_T", "formation_V")}
    return summary


def collect(directory: Path, name: str, kink_threshold: float) -> dict:
    points = [collect_point(path.parent) for path in directory.glob("R_*/point.json")]
    if not points:
        sys.exit(f"{directory}: no finished points")
    points.sort(key=lambda p: p["distance"])
    scan = {"name": name, "units": {"energy": "hartree", "distance": "angstrom"},
            "summary": summarise(points), "kinks": find_kinks(points, kink_threshold),
            "points": points}
    coordinate = directory / "coordinate.json"
    if coordinate.exists():
        scan["coordinate"] = json.loads(coordinate.read_text())
    (directory / f"{name}.json").write_text(json.dumps(scan, indent=1) + "\n")

    keys: list[str] = []
    for point in points:
        keys += [key for key in point["values"] if key not in keys]
    diagnostics = list(points[0]["diagnostics"])
    with open(directory / f"{name}.csv", "w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["distance", "status", *keys, *diagnostics, "wall_seconds",
                         "threads", "failed_checks", "error"])
        for p in points:
            # Past the tenth decimal a hartree is rounding, and differs run to run.
            numbers = [None if p["values"].get(key) is None else round(p["values"][key], 10)
                       for key in keys]
            numbers += [p["diagnostics"][key] for key in diagnostics]
            writer.writerow([p["distance"], p["status"],
                             *("" if x is None else f"{x:.12g}" for x in numbers),
                             p["wall_seconds"], p["threads"],
                             " | ".join(p.get("failed_checks", [])), p["error"]])
    return scan


def report(scan: dict, directory: Path) -> None:
    summary = scan["summary"]
    print(f"{scan['name']}: {summary['points']} points, {summary['failed']} failed, "
          f"{summary['inconsistent']} with sums that do not close")
    for p in scan["points"]:
        if p["status"] == "failed":
            print(f"  {p['distance']:8.4f}  failed: {p['error']}")
        for problem in p.get("failed_checks", []):
            print(f"  {p['distance']:8.4f}  CHECK FAILED  {problem}")
    if "lowest_point" in summary:
        print(f"  lowest energy at {summary['lowest_point']:.4f} Angstrom")
        for name, found in summary["zero_crossings"].items():
            places = ", ".join(f"{x:.3f}" for x in found) or "none"
            print(f"  {name} changes sign at: {places}")
    by_distance: dict[float, list[dict]] = {}
    for kink in scan["kinks"]:
        by_distance.setdefault(kink["distance"], []).append(kink)
    for distance, kinks in sorted(by_distance.items()):
        worst = max(kinks, key=lambda kink: abs(kink["miss"]))
        print(f"  possible kink at {distance:.4f} in {len(kinks)} columns, most in "
              f"{worst['column']}: off its neighbours' cubic by "
              f"{1000 * worst['miss']:.3f} millihartree, usually {1000 * worst['usual']:.3f}")
    print(f"  wrote {directory / scan['name']}.csv and .json")


# --------------------------------------------------------------------------
# Command line
# --------------------------------------------------------------------------

def distances_from(args) -> list[float]:
    values = list(args.distances or [])
    for start, stop, step in args.range or []:
        if step <= 0.0 or stop < start:
            sys.exit("--range takes START STOP STEP, going up")
        count = int(round((stop - start) / step + 1.0e-9))
        values += [start + k * step for k in range(count + 1)]
    values = sorted({round(value, 4) for value in values})
    if not values:
        sys.exit("give the distances with --distances or --range")
    if values[0] <= 0.0:
        sys.exit("a distance has to be positive")
    return values


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)

    run = commands.add_parser("run", help="run the points that are missing, then collect")
    run.add_argument("template", type=Path, help="deck with the geometry to displace")
    run.add_argument("--atoms", type=int, nargs=2, required=True, metavar=("FIXED", "MOVING"),
                     help="the two atoms whose distance is the coordinate, from 0")
    run.add_argument("--move", type=int, nargs="+", metavar="ATOM",
                     help="the rigid fragment that moves, from 0 (default: MOVING alone)")
    run.add_argument("--distances", type=float, nargs="+", metavar="R", help="Angstrom")
    run.add_argument("--range", type=float, nargs=3, action="append",
                     metavar=("START", "STOP", "STEP"),
                     help="Angstrom, both ends included; may be repeated")
    run.add_argument("--mqc", type=Path, default=Path("build/mqc"), help="the program")
    run.add_argument("--threads", type=int, default=1, help="OMP_NUM_THREADS")
    run.add_argument("--blas-threads", type=int, default=1, help="OPENBLAS_NUM_THREADS")
    run.add_argument("--timeout", type=float, help="seconds a point may take")
    run.add_argument("--retry-failed", action="store_true",
                     help="run again the points that failed with this same deck")

    gather = commands.add_parser("collect", help="collect a directory without running")
    for command in (run, gather):
        command.add_argument("--out", type=Path, required=True, help="directory of the scan")
        command.add_argument("--name", help="stem of the CSV and JSON (default: of --out)")
        command.add_argument("--kink", type=float, default=0.5, metavar="MILLIHARTREE",
                             help="smallest departure reported as a possible kink")
    args = parser.parse_args()
    name = args.name or args.out.resolve().name

    if args.command == "run":
        args.mqc = args.mqc.resolve()
        if not os.access(args.mqc, os.X_OK):
            sys.exit(f"{args.mqc}: no such program; give it with --mqc")
        template, symbols, coords = read_template(args.template)
        fixed, moving = args.atoms
        group = sorted(set(args.move or [moving]))
        if not all(0 <= atom < len(symbols) for atom in (fixed, moving, *group)):
            sys.exit(f"atom indices run from 0 to {len(symbols) - 1}")
        if moving not in group or fixed in group:
            sys.exit("--move has to hold the moving atom and not the fixed one")
        distances = distances_from(args)
        args.out.mkdir(parents=True, exist_ok=True)
        (args.out / "coordinate.json").write_text(json.dumps(
            {"fixed": fixed, "moving": moving, "group": group, "symbols": symbols,
             "model": template["model"]}, indent=1) + "\n")
        for k, distance in enumerate(distances, 1):
            deck = point_deck(template, symbols,
                              displaced(coords, fixed, moving, group, distance))
            record = run_point(args.out / f"R_{distance:08.4f}", deck, distance, args)
            state = "already done" if record.get("reused") else f"{record['wall_seconds']:.1f} s"
            outcome = "" if record["returncode"] == 0 else f"  FAILED ({record['returncode']})"
            print(f"[{k}/{len(distances)}] {distance:.4f} Angstrom  {state}{outcome}",
                  flush=True)

    report(collect(args.out, name, args.kink / 1000.0), args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
