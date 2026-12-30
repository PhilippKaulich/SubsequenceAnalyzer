"""Plots of the analysis results.

Every function creates and returns a new matplotlib Figure and neither shows nor
saves it: use ``fig.show()``, ``plt.show()`` or ``fig.savefig(...)``.
"""

from collections import Counter

import matplotlib.pyplot as plt
import pandas as pd
from adjustText import adjust_text
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator, PercentFormatter

from .analysis import C_TERM, FULL_LENGTH, N_AND_C_TERM, N_TERM

TRUNCATION_COLORS = {FULL_LENGTH: "#fffea3", N_TERM: "#ffb482",
                     C_TERM: "#8de5a1", N_AND_C_TERM: "#a1c9f4"}

# side chain radius in Angstrom
RESIDUE_RADIUS = {"A": 0.77, "C": 1.22, "D": 1.43, "E": 1.77, "F": 1.90,
                  "G": 0.00, "H": 1.78, "I": 1.56, "K": 2.08, "L": 1.54,
                  "M": 1.80, "N": 1.45, "P": 1.25, "Q": 1.75, "R": 2.38,
                  "S": 1.08, "T": 1.24, "V": 1.29, "W": 2.21, "Y": 2.13}


def plot_cleavage_sites(sites: pd.DataFrame, title: str = None):
    """Heatmap (rows X, columns X') with the totals of X' (top) and X (right)."""
    fig = plt.figure(figsize=(7.2, 6.6), layout="constrained")
    grid = fig.add_gridspec(2, 2, width_ratios=[5, 1], height_ratios=[1, 5])
    heat = fig.add_subplot(grid[1, 0])
    top = fig.add_subplot(grid[0, 0], sharex=heat)
    right = fig.add_subplot(grid[1, 1], sharey=heat)

    image = heat.imshow(sites.to_numpy(), cmap="Blues", vmin=0, aspect="auto")
    heat.set_xticks(range(len(sites.columns)), sites.columns)
    heat.set_yticks(range(len(sites.index)), sites.index)
    heat.set_xlabel(r"X|$\bf{X'}$", fontsize=13)
    heat.set_ylabel(r"$\bf{X}$|X'", fontsize=13)
    top.bar(range(len(sites.columns)), sites.sum(axis=0), color="grey")
    top.set_ylabel("Count")
    right.barh(range(len(sites.index)), sites.sum(axis=1), color="grey")
    right.set_xlabel("Count")
    top.tick_params(labelbottom=False)
    right.tick_params(labelleft=False)
    top.yaxis.set_major_locator(MaxNLocator(3, integer=True))
    right.xaxis.set_major_locator(MaxNLocator(2, integer=True))
    for ax in (top, right):
        ax.spines[["top", "right"]].set_visible(False)
    fig.colorbar(image, ax=right, label="Count", aspect=30,
                 ticks=MaxNLocator(5, integer=True))
    if title:
        fig.suptitle(title)
    return fig


def plot_truncations(truncations: dict):
    """Pie chart of {category: number of proteoforms}."""
    shown = {name: n for name, n in truncations.items() if n}
    if not shown:
        raise ValueError("No proteoforms to display")
    fig, ax = plt.subplots(figsize=(7, 5.5), layout="constrained")
    ax.pie(list(shown.values()), labels=[f"{name}\n(n = {n})" for name, n in shown.items()],
           colors=[TRUNCATION_COLORS[name] for name in shown], autopct="%.1f%%",
           startangle=90, wedgeprops={"linewidth": 1, "edgecolor": "black"})
    return fig


def plot_methionine_excision(table: pd.DataFrame):
    """Counts per following residue (left), ratio against residue size (right)."""
    if table.empty:
        raise ValueError("No proteoforms with (excised) start methionine")
    fig, (counts, ratio) = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained")
    table.rename(columns={"cleaved": "Met cleaved", "not_cleaved": "Met not cleaved"}).plot.bar(
        ax=counts, color=["red", "black"], rot=0)
    counts.set_xlabel("Residue after the start methionine")
    counts.set_ylabel("Proteoforms")

    share = table["cleaved"] / table.sum(axis=1)
    radius = [RESIDUE_RADIUS[residue] for residue in table.index]
    ratio.scatter(radius, share, color="black")
    ratio.set_ylim(-0.05, 1.08)
    ratio.yaxis.set_major_formatter(PercentFormatter(1))
    ratio.set_xlabel("Radius of the following residue / Å")
    ratio.set_ylabel("Methionine excision")
    adjust_text([ratio.text(x, y, residue, color="red")
                 for x, y, residue in zip(radius, share, table.index)], ax=ratio)
    return fig


def plot_proteoforms(proteoforms: pd.DataFrame, protein: str, title: str = ""):
    """Proteoforms of one protein as bars along its sequence, colored by PrSMs."""
    fig, ax = plt.subplots(figsize=(8, 5.5), layout="constrained")
    colors = ScalarMappable(Normalize(0, proteoforms["prsms"].max()), "YlOrRd")
    ax.barh(range(len(proteoforms)), proteoforms["end"] - proteoforms["start"],
            left=proteoforms["start"], color=colors.to_rgba(proteoforms["prsms"]))
    ax.set_xlim(0, len(protein))
    ax.set_yticks([])
    ax.set_xlabel("Residue position")
    ax.set_ylabel("Proteoforms")
    ax.set_title(title)
    fig.colorbar(colors, ax=ax, label="#PrSMs", ticks=MaxNLocator(5, integer=True))
    return fig


def plot_termini(proteoforms: pd.DataFrame, protein: str, title: str = "",
                 max_labels: int = 6):
    """Positions of the N- and C-termini, by proteoforms (top) and PrSMs (bottom).

    The highest bars of each kind are labeled with their site X|X' ("." marks the
    end of the protein), up to ``max_labels`` and only where there is space.
    """
    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True, layout="constrained")
    padded = f".{protein}."
    for ax, weights, label in ((axes[0], [1] * len(proteoforms), "#Proteoforms"),
                               (axes[1], proteoforms["prsms"], "#PrSMs")):
        for column, name, color in (("start", "N-term", "black"), ("end", "C-term", "red")):
            counts = Counter()
            for position, weight in zip(proteoforms[column], weights):
                counts[position] += weight
            ax.bar(list(counts), list(counts.values()), label=name, color=color, alpha=0.5)
            labeled = []
            for position, count in counts.most_common():
                if len(labeled) == max_labels:
                    break
                if any(abs(position - other) < 0.05 * len(protein) for other in labeled):
                    continue
                labeled.append(position)
                ax.annotate(f"{padded[position]}|{padded[position + 1]}", (position, count),
                            ha="center", va="bottom", fontsize=8, color=color)
        ax.set_ylabel(label)
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        ax.margins(y=0.1)
    axes[0].legend()
    axes[0].set_title(title)
    axes[1].set_xlabel("Cut position (number of residues before the cut)")
    return fig
