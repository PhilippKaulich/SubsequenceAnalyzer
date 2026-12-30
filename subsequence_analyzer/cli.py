"""Command line interface: python -m subsequence_analyzer --help"""

import argparse
import logging
from pathlib import Path

import pandas as pd

from .analysis import analyze
from .readers import FORMATS, read_fasta, read_proteoforms


def save_tables(result, folder) -> list:
    """Write all result tables as csv files and return their paths."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    truncations = pd.DataFrame(
        list(result.truncations.items()), columns=["category", "proteoforms"])
    tables = {"cleavage_sites": (result.cleavage_sites, True),
              "truncations": (truncations, False),
              "methionine_excision": (result.methionine_excision, True),
              "matches": (result.matches, False)}
    paths = []
    for name, (table, index) in tables.items():
        paths.append(folder / f"{name}.csv")
        table.to_csv(paths[-1], index=index)
    return paths


def save_plots(result, folder) -> list:
    """Write the overview plots as png files and return their paths."""
    import matplotlib.pyplot as plt
    from . import plots

    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    paths = []
    for name, has_data, plot, data in (
            ("cleavage_sites", result.cleavage_sites.to_numpy().any(),
             plots.plot_cleavage_sites, result.cleavage_sites),
            ("truncations", any(result.truncations.values()),
             plots.plot_truncations, result.truncations),
            ("methionine_excision", len(result.methionine_excision),
             plots.plot_methionine_excision, result.methionine_excision)):
        if has_data:
            fig = plot(data)
            paths.append(folder / f"{name}.png")
            fig.savefig(paths[-1], dpi=200)
            plt.close(fig)
    return paths


def main(argv=None):
    parser = argparse.ArgumentParser(
        prog="subsequence_analyzer",
        description="Analyze proteoform termini and potential cleavage sites.")
    parser.add_argument("proteoforms", help="ProSight PD export, sequence list or TopPIC table")
    parser.add_argument("fasta", help="fasta file used for the database search")
    parser.add_argument("-o", "--output", default="results", help="output folder")
    parser.add_argument("--format", choices=FORMATS, help="default: detected automatically")
    parser.add_argument("--prsms", action="store_true",
                        help="weight cleavage sites by the number of PrSMs")
    parser.add_argument("--no-plots", action="store_true", help="only write csv files")
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(message)s")

    try:
        result = analyze(read_proteoforms(args.proteoforms, args.format),
                         read_fasta(args.fasta), weight_by_prsms=args.prsms)
    except (OSError, ValueError) as error:
        parser.exit(1, f"Error: {error}\n")
    paths = save_tables(result, args.output)
    if not args.no_plots:
        paths += save_plots(result, args.output)
    for name, count in result.truncations.items():
        print(f"{name}: {count}")
    print("Cleavage events:", int(result.cleavage_sites.to_numpy().sum()))
    print("Saved:", *paths, sep="\n  ")
