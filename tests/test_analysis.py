import os

import pytest

from AnalyzeCleavageSites import AnalyzeCleavageSites
from ReadFastaFile import ReadFastaFile
from ReadProteoforms import ReadProteoforms
from Settings import Settings


#            0123456789...
PROT_A = "MAKLDPSTWRGHEY"
PROT_B = "MSKLDPSTWQ"          # shares "KLDPSTW" with PROT_A
PROT_C = "GAVLIKDE"            # fragment, does not start with M

FASTA = {"P1": PROT_A, "P2": PROT_B, "P3": PROT_C}


@pytest.fixture
def analysis():
    return AnalyzeCleavageSites(fasta_dict=dict(FASTA))


def test_truncation_checks(analysis):
    assert not analysis.check_nterminal_truncation(0, PROT_A)
    assert not analysis.check_nterminal_truncation(1, PROT_A)  # Met excision
    assert analysis.check_nterminal_truncation(1, PROT_C)      # no Met
    assert analysis.check_nterminal_truncation(5, PROT_A)
    assert not analysis.check_cterminal_truncation(PROT_A, len(PROT_A))
    assert analysis.check_cterminal_truncation(PROT_A, 5)


def test_find_cleavage_sites(analysis):
    # "LDPST" -> N-term K|L, C-term T|W
    assert analysis.find_cleavage_sites("LDPST", PROT_A) == [["T", "W"], ["K", "L"]]
    assert analysis.find_cleavage_sites("AKLDPSTWRGHEY", PROT_A) == []


def test_find_subsequence_termini_proteoform_level(analysis):
    sequences = ["AKLDPSTWRGHEY",  # Met excised, full length
                 "MAKLDPST",       # C-term truncated, T|W
                 "DPSTWRGHEY",     # N-term truncated, L|D
                 "LDPST",          # ambiguous (P1, P2), N: K|L, C: T|W in both
                 "NOTINFASTA"]
    prsms = [3, 2, 5, 4, 1]
    aa_df, acc, truncations, met = analysis.find_subsequence_termini(
        sequences, prsms, level=Settings.proteoform_level,
        min_proteoforms_per_accession=1)
    assert aa_df.loc["T", "W"] == 2
    assert aa_df.loc["L", "D"] == 1
    assert aa_df.loc["K", "L"] == 1
    assert aa_df.values.sum() == 4
    # [N- and C-term, N-term, C-term, Full length]
    assert truncations == [1, 1, 1, 1]
    assert met[Settings.cleaved] == ["A"]
    assert met[Settings.not_cleaved] == ["A"]
    assert set(acc) == {"P1", "P2"}
    assert len(acc["P1"][1]) == 4


def test_prsm_level_weights_counts(analysis):
    aa_df, *_ = analysis.find_subsequence_termini(
        ["MAKLDPST"], [7], level=Settings.prsm_level)
    assert aa_df.loc["T", "W"] == 7


def test_ambiguous_with_different_sites_is_ignored(analysis):
    # "KLDPSTW" ends at C-term R (P1) vs Q (P2) -> C-term site ambiguous,
    # N-term A|K vs S|K -> ambiguous as well
    aa_df, *_ = analysis.find_subsequence_termini(["KLDPSTW"], [1])
    assert aa_df.values.sum() == 0


def test_prosight_confidence_filter(analysis):
    aa_df, _, truncations, _ = analysis.find_subsequence_termini(
        ["MAKLDPST", "DPSTWRGHEY"], [1, 1],
        prosight_subsequence=["High", "Low"],
        prosight_annotated=["Low", "High"])
    assert aa_df.values.sum() == 1
    assert truncations == [0, 0, 1, 1]


def test_analyze_met_cleavage():
    absolut, ratio = AnalyzeCleavageSites.analyze_met_cleavage(
        {Settings.cleaved: ["A", "A", "S"], Settings.not_cleaved: ["A", "K"]})
    assert absolut == {"A": [2, 1], "K": [0, 1], "S": [1, 0]}
    assert ratio["A"] == pytest.approx(2 / 3)


def test_aa_content_in_database():
    a = AnalyzeCleavageSites(fasta_dict={"X": "MAMA"})
    df = a.analyze_aa_content_in_database()
    assert df.loc["M", "A"] == 2
    assert df.loc["A", "M"] == 1
    assert df.values.sum() == 3


def test_read_fasta_file(tmp_path):
    fasta = tmp_path / "test.fasta"
    fasta.write_text(">sp|P1|A_HUMAN\nMAKL\nDPST\n>sp|P2|B_HUMAN\nMUKL\n>plain\nMKK\n")
    d = ReadFastaFile().read_fasta_file(str(fasta))
    assert d == {"P1": "MAKLDPST", "plain": "MKK"}


@pytest.mark.parametrize("raw, clean", [
    ("MKRSSIVLK", "MKRSSIVLK"),
    ("M.KSDSDPR.T", "KSDSDPR"),
    (".M(Acetyl)KRSS(+79.97)IVLK.D", "MKRSSIVLK"),
    ("A.(M)[Acetyl]KSD.E", "MKSD"),
    ("Y.NRPADHF.", "NRPADHF"),
])
def test_clear_sequence(raw, clean):
    assert ReadProteoforms.clear_sequence(raw) == clean


def test_read_sequence_list(tmp_path):
    f = tmp_path / "list.csv"
    f.write_text("Sequence\nM.KSDSDPR.T\nAKLD\n")
    df = ReadProteoforms().read_sequence_list(str(f))
    assert list(df["Sequence"]) == ["KSDSDPR", "AKLD"]
    assert list(df["#PrSMs"]) == [1, 1]


def test_read_prosight_demo():
    demo = os.path.join(os.path.dirname(__file__), "..", "Datasets",
                        "Demo_ProSightResults.txt")
    r = ReadProteoforms()
    df = r.read_prosight_results(demo, pd_version="ProSight v4.0")
    assert len(df) > 0
    assert r.annotated_confidence in df.columns


def test_read_prosight_wrong_version():
    with pytest.raises(ValueError):
        ReadProteoforms().read_prosight_results("x.txt", pd_version="v9")


DATASETS = os.path.join(os.path.dirname(__file__), "..", "Datasets")


def test_read_prosight_autodetect_version():
    r = ReadProteoforms()
    r.read_prosight_results(os.path.join(DATASETS, "Demo_ProSightResults.txt"),
                            pd_version="ProSight v4.2")
    assert r.pd_version == "ProSight v4.0"
    r2 = ReadProteoforms()
    r2.read_prosight_results(os.path.join(DATASETS, "Demo_ProSightResults.txt"))
    assert r2.pd_version == "ProSight v4.0"


def test_demo_end_to_end():
    a = AnalyzeCleavageSites(os.path.join(DATASETS, "Ecoli_K12_UP000000625.fasta"))
    r = ReadProteoforms()
    df = r.read_prosight_results(os.path.join(DATASETS, "Demo_ProSightResults.txt"))
    aa_df, acc, truncations, met = a.find_subsequence_termini(
        df[r.sequence], df[r.prsms], list(df[r.subsequence_confidence]),
        list(df[r.annotated_confidence]))
    assert len(a.not_found) <= 1
    assert aa_df.values.sum() > 600
    assert sum(truncations) == len(df) - len(a.not_found)
