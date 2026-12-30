"""End-to-end tests with the demo data."""
from pathlib import Path

import matplotlib
import pytest

from subsequence_analyzer import analyze, read_fasta, read_proteoforms
from subsequence_analyzer.cli import main

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from subsequence_analyzer import plots  # noqa: E402

DATASETS = Path(__file__).parent.parent / "Datasets"
FASTA = DATASETS / "Ecoli_K12_UP000000625.fasta"
PROTEOFORMS = DATASETS / "Demo_ProSightResults.txt"


@pytest.fixture(scope="module")
def proteins():
    return read_fasta(FASTA)


@pytest.fixture(scope="module")
def result(proteins):
    return analyze(read_proteoforms(PROTEOFORMS), proteins)


def test_reference_values(result):
    assert read_proteoforms(PROTEOFORMS).attrs["prosight_version"] == "4.0"
    assert result.total == 739 and len(result.not_found) == 1
    assert result.cleavage_sites.to_numpy().sum() == 654
    assert list(result.truncations.values()) == [128, 424, 155, 31]
    assert result.methionine_excision.loc["A"].to_dict() == {"cleaved": 63, "not_cleaved": 1}


def test_plots(result, proteins):
    accession = result.proteins()["accession"][0]
    proteoforms = result.proteoforms_of(accession)
    for fig in (plots.plot_cleavage_sites(result.cleavage_sites, "title"),
                plots.plot_truncations(result.truncations),
                plots.plot_methionine_excision(result.methionine_excision),
                plots.plot_proteoforms(proteoforms, proteins[accession], accession),
                plots.plot_termini(proteoforms, proteins[accession], accession)):
        fig.canvas.draw()
        plt.close(fig)


def test_command_line(tmp_path):
    main([str(PROTEOFORMS), str(FASTA), "-o", str(tmp_path)])
    assert {p.name for p in tmp_path.iterdir()} == {
        "cleavage_sites.csv", "cleavage_sites.png", "truncations.csv", "truncations.png",
        "methionine_excision.csv", "methionine_excision.png", "matches.csv"}


def test_command_line_error(tmp_path, capsys):
    with pytest.raises(SystemExit) as error:
        main(["missing.csv", str(FASTA)])
    assert error.value.code == 1
    assert "missing.csv" in capsys.readouterr().err
