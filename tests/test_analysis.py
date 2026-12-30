import pandas as pd
import pytest

from subsequence_analyzer import analyze, count_dipeptides
from subsequence_analyzer.analysis import (
    C_TERM, FULL_LENGTH, N_AND_C_TERM, N_TERM, ProteinIndex, c_terminal_site,
    classify_truncation, methionine_excision, n_terminal_site)

P1 = "MAKLDPSTWRGHEY"
P2 = "MSKLDPSTWQ"       # shares KLDPSTW with P1
P3 = "GAVLIKDE"         # does not start with M
PROTEINS = {"P1": P1, "P2": P2, "P3": P3}


def run(*sequences, **columns):
    weight = columns.pop("weight_by_prsms", False)
    return analyze(pd.DataFrame({"sequence": sequences, **columns}), PROTEINS, weight)


def events(result):
    """{"X|X'": count} without zeros"""
    stacked = result.cleavage_sites.stack()
    return {f"{x}|{y}": n for (x, y), n in stacked[stacked > 0].items()}


@pytest.mark.parametrize("protein, start, end, expected", [
    (P1, 0, 14, FULL_LENGTH),
    (P1, 1, 14, FULL_LENGTH),       # start methionine excised
    (P3, 1, 8, N_TERM),             # position 1, but no methionine
    (P1, 4, 14, N_TERM),
    (P1, 0, 8, C_TERM),
    (P1, 3, 8, N_AND_C_TERM),
])
def test_classify_truncation(protein, start, end, expected):
    assert classify_truncation(protein, start, end) == expected


def test_sites():
    assert n_terminal_site(P1, 3) == ("K", "L")
    assert n_terminal_site(P1, 1) is None
    assert c_terminal_site(P1, 8) == ("T", "W")
    assert c_terminal_site(P1, len(P1)) is None


def test_methionine_excision():
    assert methionine_excision(P1, 0) == ("A", "not_cleaved")
    assert methionine_excision(P1, 1) == ("A", "cleaved")
    assert methionine_excision(P1, 2) is None
    assert methionine_excision(P3, 1) is None


def test_protein_index():
    index = ProteinIndex(PROTEINS)
    assert index.find("KLDPSTW") == [("P1", 2), ("P2", 2)]
    assert index.find(P3) == [("P3", 0)]
    assert index.find("EYMS") == []             # not across two proteins
    assert ProteinIndex({"A": "AKAK"}).find("AK") == [("A", 0)]
    with pytest.raises(ValueError):
        index.find("")


def test_analyze():
    result = run("AKLDPSTWRGHEY", "MAKLDPST", "DPSTWRGHEY", "LDPST", "NOTFOUND")
    assert events(result) == {"T|W": 2, "L|D": 1, "K|L": 1}
    assert result.truncations == {FULL_LENGTH: 1, N_TERM: 1, C_TERM: 1, N_AND_C_TERM: 1}
    assert result.methionine_excision.loc["A"].to_dict() == {"cleaved": 1, "not_cleaved": 1}
    assert result.not_found == ["NOTFOUND"]
    assert (result.total, result.ambiguous) == (5, 1)
    assert result.proteins().to_dict("records") == [
        {"accession": "P1", "proteoforms": 4, "prsms": 4}]
    assert list(result.proteoforms_of("P1")["start"]) == [0, 1, 3, 4]


def test_weight_by_prsms_affects_only_cleavage_sites():
    result = run("MAKLDPST", prsms=[7], weight_by_prsms=True)
    assert events(result) == {"T|W": 7}
    assert result.truncations[C_TERM] == 1
    assert events(run("MAKLDPST", prsms=[7])) == {"T|W": 1}


def test_site_that_differs_between_proteins_is_not_counted():
    # N-terminal A|K or S|K, C-terminal W|R or W|Q; both are N- and C-truncated
    result = run("KLDPSTW")
    assert events(result) == {}
    assert result.truncations[N_AND_C_TERM] == 1


def test_truncation_that_differs_between_proteins_is_not_counted():
    # N-terminally truncated in A, C-terminally truncated in B
    table = pd.DataFrame({"sequence": ["GHIK"]})
    result = analyze(table, {"A": "MSTGHIK", "B": "GHIKLL"})
    assert result.ambiguous == 1
    assert not any(result.truncations.values())


def test_search_engine_flags():
    result = run("MAKLDPST", "DPSTWRGHEY", subsequence=[True, False], annotated=[False, True])
    assert events(result) == {"T|W": 1}
    assert result.truncations == {FULL_LENGTH: 1, N_TERM: 0, C_TERM: 1, N_AND_C_TERM: 0}


def test_nothing_found():
    result = run("QQQ")
    assert events(result) == {}
    assert result.matches.empty and result.proteins().empty
    assert result.methionine_excision.empty


def test_progress_reaches_total():
    calls = []
    analyze(pd.DataFrame({"sequence": ["LDPST"] * 3}), PROTEINS,
            progress=lambda done, total: calls.append((done, total)))
    assert calls[-1] == (3, 3)


def test_count_dipeptides():
    counts = count_dipeptides({"A": "MAMA", "B": "A"})
    assert counts.loc["M", "A"] == 2
    assert counts.loc["A", "M"] == 1
    assert counts.to_numpy().sum() == 3
