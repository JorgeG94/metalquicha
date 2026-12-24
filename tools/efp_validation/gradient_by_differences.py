#!/usr/bin/env python3
"""The gradient of an EFP2 deck, from its energies alone.

    python3 tools/efp_validation/gradient_by_differences.py \\
        validation/inputs/cpu/mqc/efp/water_dimer_efp_turned_gradient.json

Moves each fragment's *atoms* rigidly, runs the deck again with driver Energy
through the executable, and differences the totals. That goes through the
placement of a fragment on its atoms and through the validated energy, and shares
nothing with the code under `driver: Gradient`: not the displacement, not the
rotation, not the reference point, not the spreading over atoms. It is what the
`expected_gradient` of the EFP2 gradient cases was made with.

Prints the per-atom array in Hartree/Bohr, and each fragment's two vectors.
"""

import argparse
import json
import os
import pathlib
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np

REPO = pathlib.Path(__file__).resolve().parent.parent.parent
#: `src/core/mqc_physical_constants.F90`
BOHR = 0.529177210903
STEP = 2.0e-3
STENCIL = ((-2, 1.0 / 12), (-1, -8.0 / 12), (1, 8.0 / 12), (2, -1.0 / 12))


def turn(axis, angle):
    """Rodrigues' rotation matrix about a unit vector."""
    cross = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(angle) * cross + (1 - np.cos(angle)) * cross @ cross


def energy(mqc, deck, symbols, coords, workdir, name):
    """The total of one displaced geometry, coordinates in Bohr."""
    deck = json.loads(json.dumps(deck))
    deck["driver"] = "Energy"
    molecule = deck["molecules"][0]
    molecule.pop("xyz", None)
    molecule["symbols"] = symbols
    molecule["geometry"] = [float(x) for x in (coords * BOHR).ravel()]
    path = workdir / f"{name}.json"
    path.write_text(json.dumps(deck))
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    subprocess.run([mqc, path.name], cwd=workdir, env=env, check=True, capture_output=True)
    document = json.loads((workdir / f"output_{name}.json").read_text())
    return next(iter(document.values()))["total_energy"]


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("deck", type=pathlib.Path)
    parser.add_argument("--mqc", default=str(REPO / "build" / "mqc"))
    parser.add_argument("--jobs", type=int, default=4)
    # Exchange repulsion is not smooth where an orbital overlap crosses zero, so
    # a close cluster needs less than a dimer 3 Angstrom apart does.
    parser.add_argument("--step", type=float, default=STEP, help="Bohr and radian")
    args = parser.parse_args()

    deck = json.loads(args.deck.read_text())
    molecule = deck["molecules"][0]
    here = args.deck.resolve().parent
    lines = (here / molecule["xyz"]).read_text().splitlines()
    rows = [line.split() for line in lines[2 : 2 + int(lines[0])]]
    symbols = [row[0] for row in rows]
    coords = np.array([[float(x) for x in row[1:4]] for row in rows]) / BOHR
    fragments = molecule["fragments"]
    potentials = molecule["fragment_potentials"]
    if isinstance(potentials, str):
        molecule["fragment_potentials"] = str((here / potentials).resolve())
    else:
        molecule["fragment_potentials"] = [str((here / p).resolve()) for p in potentials]

    jobs = {}
    with tempfile.TemporaryDirectory() as scratch, ThreadPoolExecutor(args.jobs) as pool:
        for f, atoms in enumerate(fragments):
            centre = coords[atoms].mean(axis=0)
            for kind in ("shift", "turn"):
                for axis in range(3):
                    unit = np.eye(3)[axis]
                    for point, weight in STENCIL:
                        moved = coords.copy()
                        if kind == "shift":
                            moved[atoms] += point * args.step * unit
                        else:
                            arms = coords[atoms] - centre
                            moved[atoms] = centre + arms @ turn(unit, point * args.step).T
                        name = f"d{f}{kind}{axis}{point + 2}"
                        jobs[f, kind, axis, point] = weight, pool.submit(
                            energy, args.mqc, deck, symbols, moved, pathlib.Path(scratch), name
                        )
        value = {key: weight * job.result() for key, (weight, job) in jobs.items()}

    gradient = np.zeros_like(coords)
    for f, atoms in enumerate(fragments):
        vectors = {
            kind: np.array(
                [sum(value[f, kind, axis, p] for p, _ in STENCIL) / args.step for axis in range(3)]
            )
            for kind in ("shift", "turn")
        }
        print(f"fragment {f}: dE/dX {vectors['shift']}  dE/dw about the centroid {vectors['turn']}")
        # The smallest per-atom array with this sum and this moment: least norm
        # over the six constraints, rather than the closed form the code uses.
        arms = coords[atoms] - coords[atoms].mean(axis=0)
        constraints = np.zeros((6, 3 * len(atoms)))
        for i, (x, y, z) in enumerate(arms):
            constraints[:3, 3 * i : 3 * i + 3] = np.eye(3)
            constraints[3:, 3 * i : 3 * i + 3] = [[0, -z, y], [z, 0, -x], [-y, x, 0]]
        rigid = np.concatenate([vectors["shift"], vectors["turn"]])
        gradient[atoms] = (np.linalg.pinv(constraints) @ rigid).reshape(-1, 3)

    print(json.dumps([[round(float(x), 12) for x in row] for row in gradient], indent=4))
    return 0


if __name__ == "__main__":
    sys.exit(main())
