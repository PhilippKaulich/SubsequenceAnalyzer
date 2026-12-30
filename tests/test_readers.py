import pytest

from subsequence_analyzer import clean_sequence, read_fasta, read_proteoforms
from subsequence_analyzer.readers import PROSIGHT, SEQUENCE_LIST, TOPPIC


@pytest.fixture
def write(tmp_path):
    def _write(text, name="input.txt"):
        path = tmp_path / name
        path.write_text(text, encoding="utf-8")
        return path
    return _write


def test_read_fasta(write):
    path = write(">sp|P1|A_HUMAN\nMAKL\nDPST\n>sp|P2|B_HUMAN\nMUKL\n>plain\nMKK\n")
    assert read_fasta(path) == {"P1": "MAKLDPST", "plain": "MKK"}


def test_read_fasta_without_proteins(write):
    with pytest.raises(ValueError):
        read_fasta(write("no fasta"))


@pytest.mark.parametrize("raw, clean", [
    ("MKRSSIVLK", "MKRSSIVLK"),
    ("M.KSDSDPR.T", "KSDSDPR"),
    (".M(Acetyl)KRSS(+79.97)IVLK.D", "MKRSSIVLK"),
    ("A.(M)[Acetyl]KSD.E", "MKSD"),
    ("A.K(GGIML)[15.9974]PE.", "KGGIMLPE"),
    ("Y.NRPADHF.", "NRPADHF"),
    ("MKUK", "MKUK"),
])
def test_clean_sequence(raw, clean):
    assert clean_sequence(raw) == clean


@pytest.mark.parametrize("text, prsms", [
    ("Sequence\nM.KSDSDPR.T\nAKLD\n", [1, 1]),
    ("Sequence,#PrSMs\nKSDSDPR,3\nAKLD,5\n", [3, 5]),
    ("Sequence;#PrSMs\nKSDSDPR;3\nAKLD;5\n", [3, 5]),
    ("\ufeffSequence\t#PrSMs\nKSDSDPR\t3\nAKLD\t5\n", [3, 5]),
])
def test_sequence_list(write, text, prsms):
    table = read_proteoforms(write(text))
    assert table.attrs["format"] == SEQUENCE_LIST
    assert list(table["sequence"]) == ["KSDSDPR", "AKLD"]
    assert list(table["prsms"]) == prsms


def test_rows_without_sequence_are_ignored(write):
    table = read_proteoforms(write("Sequence,#PrSMs\nAKLD,1\n,2\n"))
    assert list(table["sequence"]) == ["AKLD"]


def test_invalid_prsm_count(write):
    with pytest.raises(ValueError, match="PrSMs"):
        read_proteoforms(write("Sequence,#PrSMs\nAKLD,\n"))


def test_toppic_with_parameter_block(write):
    text = ("********************** Parameters **********************\n"
            "Proteoform-level cutoff type:\tFDR\n"
            "********************** Parameters **********************\n\n"
            "Data file name\tProtein accession\tProteoform\n"
            "a\tP1\tM.(A)[Acetyl]KLD.\n"
            "a\tP1\tM.AKLD.\n")
    table = read_proteoforms(write(text))
    assert table.attrs["format"] == TOPPIC
    assert list(table["sequence"]) == ["AKLD"]


def test_wrong_format(write):
    path = write("Sequence\nAKLD\n")
    with pytest.raises(ValueError, match="ProSight PD"):
        read_proteoforms(path, PROSIGHT)
    with pytest.raises(ValueError, match="Unknown format"):
        read_proteoforms(path, "csv")
    with pytest.raises(ValueError, match="no column"):
        read_proteoforms(write("a,b\n1,2\n"))
