#!/usr/bin/env python3
"""Plot the energy analysis of a dynamic run (<MeshName>_Energy.txt, written when "EnergyAnalysis" is true).

Panels (shared time axis, one y-axis each):
  1. kinetic, strain and total energy E (and the external work W when it is not zero)
  2. relative energy balance (E - E0 - W) / max(|E0|, |W|)
  3. relative energy-norm error ||e||_E / sqrt(exact energy)      (only when the exact-solution columns exist)
  4. L2 error of the displacement ||u - u_h||_L2                 (only when the exact-solution columns exist)

Columns are found by their names in the header line, so the script follows the file layout of
DynamicSimulation::NewmarkMethod.

Usage:
  python3 Scripts/plot_energy.py <file_Energy.txt> [-o figure.png] [--show]
The figure is saved next to the input file (<file_Energy>.png) unless -o is given.
"""
import argparse
import os
import sys

import numpy as np
import matplotlib

# Fixed categorical order (blue, orange, aqua, yellow): identity follows the quantity, never its rank
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]
TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"
GRID = "#e5e5e5"


def read_energy_file(path):
    """Returns {column name: array}. The header is the first line starting with '#'."""
    names = None
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                names = line[1:].split()
                break
    if names is None:
        sys.exit(f"{path}: no header line starting with '#'")
    data = np.loadtxt(path, comments="#", ndmin=2)
    if data.shape[1] != len(names):
        sys.exit(f"{path}: {data.shape[1]} data columns but {len(names)} names in the header")
    return {name: data[:, i] for i, name in enumerate(names)}


def style_axis(ax, ylabel):
    ax.set_ylabel(ylabel, color=TEXT_PRIMARY)
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(TEXT_SECONDARY)
    ax.tick_params(colors=TEXT_SECONDARY, labelcolor=TEXT_SECONDARY)


def end_labels(ax, t, curves, min_gap_pt=12.):
    """Direct labels at the right ends of the lines, in text ink (the line next to each label carries the color).
    curves: list of (y array, text). Labels that would overlap are pushed apart vertically (at least min_gap_pt)."""
    fig = ax.figure
    fig.canvas.draw()  # final axis limits, so data -> display is exact
    to_pt = 72. / fig.dpi
    ends = sorted(((ax.transData.transform((t[-1], y[-1]))[1] * to_pt, y[-1], text) for y, text in curves))
    placed = []
    for yPt, yData, text in ends:
        target = yPt if not placed else max(yPt, placed[-1] + min_gap_pt)
        placed.append(target)
        ax.annotate(text, xy=(t[-1], yData), xytext=(6, target - yPt), textcoords="offset points",
                    va="center", ha="left", fontsize=9, color=TEXT_PRIMARY, annotation_clip=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("energy_file", help="<MeshName>_Energy.txt")
    parser.add_argument("-o", "--output", help="output image (default: next to the input, .png)")
    parser.add_argument("--show", action="store_true", help="also open an interactive window")
    args = parser.parse_args()

    if not args.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    col = read_energy_file(args.energy_file)
    required = ["time", "kinetic", "strain", "total(E)", "externalWork(W)", "balance/max(|E0|,|W|)"]
    missing = [name for name in required if name not in col]
    if missing:
        sys.exit(f"{args.energy_file}: missing columns {missing}")
    t = col["time"]
    hasExact = "errEnergyNorm/sqrt(exactEnergy)" in col and "errL2Displacement" in col
    hasWork = np.any(col["externalWork(W)"] != 0.)

    nPanels = 4 if hasExact else 2
    fig, axes = plt.subplots(nPanels, 1, sharex=True, figsize=(8, 2.6 * nPanels), constrained_layout=True)
    title = os.path.basename(args.energy_file)
    fig.suptitle(title, color=TEXT_PRIMARY, fontsize=12)

    # 1. Energies (same unit, one axis)
    ax = axes[0]
    energies = [("kinetic", "Kinetic", "-"), ("strain", "Strain", "-"), ("total(E)", "Total E", "-")]
    if hasWork:
        energies.append(("externalWork(W)", "External work W", "--"))
    for (name, label, ls), color in zip(energies, SERIES):
        ax.plot(t, col[name], color=color, linewidth=2, linestyle=ls, label=label)
    style_axis(ax, "Energy")
    ax.legend(loc="upper left", bbox_to_anchor=(1.12, 1.0), frameon=False, labelcolor=TEXT_PRIMARY)
    ax.set_title("Energy", loc="left", color=TEXT_PRIMARY, fontsize=10)

    # 2. Relative energy balance
    ax = axes[1]
    balance = col["balance/max(|E0|,|W|)"]
    ax.plot(t, balance, color=SERIES[0], linewidth=2)
    ax.axhline(0., color=TEXT_SECONDARY, linewidth=0.8)
    style_axis(ax, "(E - E0 - W) / max(|E0|,|W|)")
    ax.set_title(f"Relative energy balance (max |value| = {np.max(np.abs(balance)):.3e})",
                 loc="left", color=TEXT_PRIMARY, fontsize=10)

    if hasExact:
        # 3. Relative energy-norm error
        ax = axes[2]
        relErr = col["errEnergyNorm/sqrt(exactEnergy)"]
        ax.plot(t, relErr, color=SERIES[0], linewidth=2)
        style_axis(ax, "||e||_E / sqrt(E_exact)")
        ax.set_title(f"Relative energy-norm error (max = {np.max(relErr):.3e})",
                     loc="left", color=TEXT_PRIMARY, fontsize=10)

        # 4. L2 error of the displacement
        ax = axes[3]
        l2 = col["errL2Displacement"]
        ax.plot(t, l2, color=SERIES[0], linewidth=2)
        style_axis(ax, "||u - u_h||_L2")
        ax.set_title(f"L2 error of the displacement (max = {np.max(l2):.3e})",
                     loc="left", color=TEXT_PRIMARY, fontsize=10)

    axes[-1].set_xlabel("Time", color=TEXT_PRIMARY)
    end_labels(axes[0], t, [(col[name], label) for name, label, _ in energies])

    output = args.output or os.path.splitext(args.energy_file)[0] + ".png"
    fig.savefig(output, dpi=150)
    print(f"Saved {output}")
    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
