#!/usr/bin/env python3
"""Draw one bond scan: the seven rows, the interference, the totals, the energy.

Reads the JSON ``bond_scan.py`` writes and makes one figure of four panels.
Distances are Angstrom and energies millihartree. A failed point is a gap in
every curve and a cross on the lower axis, never interpolated over.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

INK, MUTED, GRID = "#191919", "#666666", "#e4e4e4"

# Colour, dashes and marker together, so that a row is told from the others
# without the colour.
ROW_STYLE = {
    "configurational_promotion": ("configurational promotion", "#257de0", "-", "o"),
    "orbital_modification": ("orbital modification", "#f47230", "--", "s"),
    "antisymmetry_exclusion": ("antisymmetry exclusion", "#00b894", "-.", "^"),
    "coulombic_interaction": ("Coulombic interaction", "#f2a600", ":", "D"),
    "sharing_intra_atomic": ("sharing: intra-atomic", "#ee7fac", (0, (5, 1, 1, 1)), "v"),
    "sharing_coulombic": ("sharing: Coulombic", "#008a17", (0, (8, 3)), "P"),
    "interference": ("interference", "#6a4ce2", "-", "X"),
}
PART_STYLE = {
    "E": ("E", INK, "-", "o"),
    "T": ("kinetic, T", "#257de0", "--", "s"),
    "V": ("potential, V", "#f47230", "-.", "^"),
}


def curve(points: list[dict], column: str) -> np.ndarray:
    return np.array([1000.0 * p["values"][column] if p["status"] != "failed" else np.nan
                     for p in points])


def draw(axes, r, curves, focus: float, start: float) -> bool:
    """Plot the curves; returns whether the vertical range cuts any of them."""
    for values, (label, colour, dashes, marker) in curves:
        axes.plot(r, values, color=colour, linestyle=dashes, marker=marker, markersize=4,
                  markevery=(0, 3), linewidth=1.8, label=label)
    stacked = np.array([values for values, _ in curves])
    shown = stacked[:, r >= focus]
    if not np.isfinite(shown).any():
        shown = stacked
    low, high = min(0.0, np.nanmin(shown)), max(0.0, np.nanmax(shown))
    margin = 0.06 * (high - low or 1.0)
    axes.set_ylim(low - margin, high + margin)
    within = stacked[:, r >= start]
    return bool(np.nanmin(within) < low - margin or np.nanmax(within) > high + margin)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("scan", type=Path, help="the JSON of one scan")
    parser.add_argument("--out", type=Path, help="figure to write (default: beside it, .png)")
    parser.add_argument("--title", help="default: the scan's name")
    parser.add_argument("--rmin", type=float, help="shortest distance drawn")
    parser.add_argument("--rmax", type=float, help="longest distance drawn")
    parser.add_argument("--focus", type=float, default=0.8, metavar="FRACTION",
                        help="scale the vertical axes to the points beyond this fraction of "
                             "the distance of lowest energy, so that the repulsive wall "
                             "does not flatten the rest; 0 shows everything (default 0.8)")
    parser.add_argument("--dpi", type=int, default=110, help="default 110")
    args = parser.parse_args()

    scan = json.loads(args.scan.read_text())
    points = scan["points"]
    r = np.array([p["distance"] for p in points])
    failed = np.array([p["status"] == "failed" for p in points])
    if failed.all():
        raise SystemExit(f"{args.scan}: every point failed, nothing to draw")
    lowest = scan["summary"].get("lowest_point", r[~failed][0])
    focus = args.focus * lowest

    plt.rcParams.update({"font.size": 9, "text.color": INK, "axes.labelcolor": INK,
                         "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED})
    figure, panels = plt.subplots(2, 2, figsize=(11.0, 8.2), sharex=True)
    contents = (
        ("Seven rows of the energy of formation, E",
         [(curve(points, f"{row}_E"), style) for row, style in ROW_STYLE.items()]),
        ("Interference row",
         [(curve(points, f"interference_{part}"), style) for part, style in PART_STYLE.items()]),
        ("Energy of formation, all rows together",
         [(curve(points, f"formation_{part}"), style) for part, style in PART_STYLE.items()]),
        ("Energy of the molecule less the free atoms",
         [(curve(points, "formation_E"), PART_STYLE["E"])]),
    )
    start = args.rmin if args.rmin is not None else r[0]
    stop = args.rmax if args.rmax is not None else r[-1]
    clipped = False
    for axes, (title, curves) in zip(panels.flat, contents):
        clipped = draw(axes, r, curves, focus, start) or clipped
        axes.axhline(0.0, color=MUTED, linewidth=0.8, zorder=1)
        axes.axvline(lowest, color=MUTED, linewidth=0.8, linestyle=(0, (2, 2)), zorder=1)
        if failed.any():
            axes.plot(r[failed], np.zeros(failed.sum()), "x", color=INK, markersize=5,
                      transform=axes.get_xaxis_transform(), clip_on=False,
                      label="point failed")
        axes.set_title(title, loc="left", fontsize=10, color=INK)
        axes.grid(color=GRID, linewidth=0.6)
        axes.set_axisbelow(True)
        axes.spines[["top", "right"]].set_visible(False)
        axes.set_ylabel("millihartree")
        axes.set_xlim(start, stop)
        axes.tick_params(labelbottom=True)
        if len(curves) > 1 or failed.any():
            axes.legend(frameon=False, fontsize=8, handlelength=3.6)
    atoms = scan.get("coordinate")
    label = "distance"
    if atoms:
        first, second = atoms["fixed"], atoms["moving"]
        label = (f"{atoms['symbols'][first]}{first} to {atoms['symbols'][second]}{second} "
                 "distance")
    for axes in panels[1]:
        axes.set_xlabel(f"{label} / Angstrom")

    note = f"Dotted vertical line: lowest energy on the grid, {lowest:.2f} Angstrom."
    if clipped:
        note += f" Vertical ranges fit the points beyond {focus:.2f} Angstrom; the wall runs off."
    figure.suptitle(args.title or scan["name"], x=0.01, ha="left", fontsize=12)
    figure.text(0.01, 0.008, note, fontsize=8, color=MUTED)
    figure.tight_layout(rect=(0, 0.025, 1, 0.99))
    out = args.out or args.scan.with_suffix(".png")
    figure.savefig(out, dpi=args.dpi)
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
