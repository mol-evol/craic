#!/usr/bin/env python3
"""The paper's figure 2 and its statistics, from the output of bali_trees.py.

    python benchmarks/figure2.py benchmarks/results/bali_trees_mafft.csv --out figure2.png

Prints the table in docs/validation.md ("Trees on BAliBASE (figure 2)") and, with
--out, draws the figure (.png at 300 dpi, or .svg / .pdf by the extension):

* a, b: distance from each family's tree to the tree of its reference alignment,
  unmasked and after each mask; normalised Robinson-Foulds (a) and the matching
  split distance in leaves moved per split, i.e. divided by the n - 3 splits of
  an unrooted binary tree of n leaves (b). Means +- s.e. over the families in
  which every mask left a tree; each mask beside its random control.
* c: the share of columns each column mask removes, for every family.

Tests are paired Wilcoxon signed-rank tests over the same families. Needs scipy,
and matplotlib for the figure.
"""
import argparse
import csv

import numpy as np
from scipy.stats import wilcoxon

# (column suffix in bali_trees.py's output, legend label, colour, random control?)
MASKS = [
    ("full", "no mask", "#0b0b0b", False),
    ("col", "columns below 0.5 removed", "#eb6834", False),
    ("rcol", "random columns, same number", "#eb6834", True),
    ("resm", "lowest-scoring residues, same number", "#2a78d6", False),
    ("rres", "random residues, same number", "#2a78d6", True),
    ("resb", "all residues below 0.5", "#c9a227", False),
    ("gappy", "trimAl gappyout", "#1baf7a", False),
]
SETS = [("RV12", "20–40% identity (RV12)"), ("RV11", "<20% identity (RV11)")]
METRICS = [("rf", "Robinson–Foulds distance\nto the reference-alignment tree"),
           ("msd", "matching split distance\n(leaves moved per split)")]


def read(path):
    """Rows of bali_trees.py's CSV, numbers as floats (nan where blank)."""
    with open(path) as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        for k, v in r.items():
            if k not in ("family", "set", "aligner"):
                r[k] = float(v) if v != "" else np.nan
    return rows


def with_every_tree(rows):
    """The families in which every mask left enough columns for a tree."""
    needed = [f"{m}_{k}_ref" for m, _ in METRICS for k, *_ in MASKS]
    return [r for r in rows if not any(np.isnan(r[c]) for c in needed)]


def distance(rows, metric, mask):
    """Distance to the reference-alignment tree; the matching split distance per split."""
    d = np.array([r[f"{metric}_{mask}_ref"] for r in rows])
    if metric == "msd":
        d = d / np.array([r["n_seqs"] - 3 for r in rows])
    return d


def removed_pct(rows, column):
    return 100 * np.array([r[column] / r["n_cols"] for r in rows])


def in_set(rows, name):
    return [r for r in rows if r["set"] == name]


def statistics(rows):
    """The figure 2 table, as lines of text."""
    trees = with_every_tree(rows)
    order = [s for s, _ in SETS][::-1]                 # RV11 first, as in the docs
    p = lambda a, b, m, g: wilcoxon(distance(g, m, a), distance(g, m, b)).pvalue  # noqa: E731

    def row(label, cell):
        return (f"{label:<56}" + "".join(f"{cell(s):<30}" for s in order)).rstrip()

    lines = [row("", lambda s: f"{s} ({len(in_set(trees, s))} families)")]
    lines.append(row("columns removed by the mask, median (all families)",
                     lambda s: f"{np.median(removed_pct(in_set(rows, s), 'cols_removed')):.0f}% "
                               f"of {len(in_set(rows, s))}"))
    for m, name, fmt in (("rf", "RF", ".3f"), ("msd", "matching split distance", ".2f")):
        lines.append(row(f"{name}, unmasked -> columns masked", lambda s: (
            f"{distance(in_set(trees, s), m, 'full').mean():{fmt}} -> "
            f"{distance(in_set(trees, s), m, 'col').mean():{fmt}} "
            f"(p = {p('col', 'full', m, in_set(trees, s)):.2g})")))
    for a, b, label in (("col", "rcol", "column mask vs as many random columns"),
                        ("resb", "full", "residues below 0.5 masked vs unmasked"),
                        ("resm", "rres", "lowest-scoring vs as many random residues")):
        lines.append(row(label + ", p (RF, MSD)", lambda s: ", ".join(
            f"{p(a, b, m, in_set(trees, s)):.2g}" for m, _ in METRICS)))
    return lines


def tint(colour, f=0.55):
    rgb = np.array([int(colour[i:i + 2], 16) for i in (1, 3, 5)]) / 255
    return tuple(rgb + (1 - rgb) * f)


def draw(rows, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch

    ink, grid = "#444444", "#e6e6e6"
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 7.5, "axes.labelsize": 7.5,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.edgecolor": ink,
        "xtick.color": ink, "ytick.color": ink, "axes.spines.top": False,
        "axes.spines.right": False, "hatch.linewidth": 0.6,
    })
    trees = with_every_tree(rows)
    fig = plt.figure(figsize=(6.9, 5.2))
    gs = fig.add_gridspec(2, 2, width_ratios=[2.15, 1], hspace=0.42, wspace=0.28,
                          left=0.09, right=0.99, top=0.84, bottom=0.1)
    bars = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0])]
    strip = fig.add_subplot(gs[:, 1])

    def tidy(ax, labels):
        ax.set_xticks(range(len(SETS)))
        ax.set_xticklabels(labels)
        ax.set_xlim(-0.55, len(SETS) - 0.45)
        ax.yaxis.grid(True, color=grid, linewidth=0.6)
        ax.set_axisbelow(True)

    width = 0.115
    offsets = (np.arange(len(MASKS)) - (len(MASKS) - 1) / 2) * (width + 0.012)
    for ax, (metric, ylabel), top in zip(bars, METRICS, (0.75, 1.6)):
        for gi, (s, _) in enumerate(SETS):
            g = in_set(trees, s)
            for (mask, _, colour, control), dx in zip(MASKS, offsets):
                d = distance(g, metric, mask)
                ax.bar(gi + dx, d.mean(), width, yerr=d.std(ddof=1) / np.sqrt(len(d)),
                       color=tint(colour) if control else colour,
                       hatch="//////" if control else None, edgecolor=colour, linewidth=0,
                       error_kw=dict(ecolor=ink, elinewidth=0.8, capsize=2, capthick=0.8))
        tidy(ax, [f"{label}\n{len(in_set(trees, s))} families" for s, label in SETS])
        ax.set_ylim(0, top)
        ax.set_ylabel(ylabel)

    rng = np.random.default_rng(1)                    # horizontal jitter only
    for gi, (s, _) in enumerate(SETS):
        g = in_set(rows, s)
        for dx, column, colour in ((-0.2, "cols_removed", MASKS[1][2]),
                                   (0.2, "gappy_cols_removed", MASKS[-1][2])):
            pct = removed_pct(g, column)
            strip.scatter(gi + dx + rng.uniform(-0.09, 0.09, len(pct)), pct, s=7,
                          color=colour, alpha=0.6, linewidths=0)
            med = np.median(pct)
            strip.plot([gi + dx - 0.13, gi + dx + 0.13], [med, med], color="black", linewidth=2)
            strip.text(gi + dx + 0.15, med, f"{med:.0f}", va="center", fontsize=7)
    tidy(strip, [label.replace(" (", "\n(") for _, label in SETS])
    strip.set_ylim(0, 102)
    strip.set_yticks(range(0, 101, 20))
    strip.set_ylabel("columns removed (%)")
    strip.legend(handles=[
        Line2D([], [], marker="o", linestyle="", color=MASKS[1][2], markersize=5,
               label="match probability\nbelow 0.5"),
        Line2D([], [], marker="o", linestyle="", color=MASKS[-1][2], markersize=5,
               label="trimAl gappyout"),
        Line2D([], [], color="black", linewidth=2, label="median")],
        loc="upper left", frameon=False, fontsize=6.5, handlelength=1.2, borderaxespad=0.2)

    fig.legend(handles=[Patch(facecolor=tint(c) if control else c, edgecolor=c, linewidth=0,
                              hatch="//////" if control else None, label=label)
                        for _, label, c, control in MASKS],
               loc="upper left", bbox_to_anchor=(0.075, 0.995), ncol=3, frameon=False,
               fontsize=6.8, handlelength=1.6, columnspacing=1.2, handletextpad=0.5)
    for ax, letter in zip(bars + [strip], "abc"):
        ax.text(-0.02, 1.02, letter, transform=ax.transAxes, fontsize=10,
                fontweight="bold", ha="right", va="bottom")
    fig.savefig(out, dpi=300)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("csv", help="bali_trees.py's output, e.g. benchmarks/results/bali_trees_mafft.csv")
    ap.add_argument("--out", help="draw the figure to this file (.png, .svg or .pdf)")
    args = ap.parse_args()
    rows = read(args.csv)
    print("\n".join(statistics(rows)))
    if args.out:
        draw(rows, args.out)


if __name__ == "__main__":
    main()
