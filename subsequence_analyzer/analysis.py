"""Mapping of proteoforms to proteins and analysis of their termini.

Positions are 0-based and the end is exclusive, as in Python slices.
A cleavage site X|X' is the pair of residues before and after a cut.
"""

import bisect
import logging
from collections import Counter
from dataclasses import dataclass, field

import pandas as pd

from .readers import AMINO_ACIDS

log = logging.getLogger(__name__)

FULL_LENGTH = "Full length"
N_TERM = "N-term truncated"
C_TERM = "C-term truncated"
N_AND_C_TERM = "N- and C-term truncated"
TRUNCATIONS = (FULL_LENGTH, N_TERM, C_TERM, N_AND_C_TERM)


@dataclass
class AnalysisResult:
    """Result of :func:`analyze`."""

    #: number of cleavage events, rows X, columns X'
    cleavage_sites: pd.DataFrame
    #: number of proteoforms per entry of TRUNCATIONS
    truncations: dict
    #: index: residue after the start methionine; columns: cleaved, not_cleaved
    methionine_excision: pd.DataFrame
    #: one row per proteoform and protein: accession, start, end, sequence, prsms
    matches: pd.DataFrame
    #: sequences that are in none of the proteins
    not_found: list = field(default_factory=list)
    #: number of proteoforms that were analyzed / occur in several proteins
    total: int = 0
    ambiguous: int = 0

    def proteins(self, min_proteoforms: int = 2) -> pd.DataFrame:
        """Proteins with their number of proteoforms and PrSMs, largest first."""
        table = self.matches.groupby("accession").agg(
            proteoforms=("sequence", "size"), prsms=("prsms", "sum")).reset_index()
        table = table[table["proteoforms"] >= min_proteoforms]
        return table.sort_values(["proteoforms", "accession"], ascending=[False, True],
                                 ignore_index=True)

    def proteoforms_of(self, accession: str) -> pd.DataFrame:
        """Proteoforms of one protein, sorted by position."""
        table = self.matches[self.matches["accession"] == accession]
        return table.sort_values(["start", "end", "prsms"], ignore_index=True)


class ProteinIndex:
    """Fast lookup of the proteins that contain a sequence."""

    def __init__(self, proteins: dict):
        self._accessions = list(proteins)
        self._text = "\n".join(proteins.values())
        self._starts, position = [], 0
        for sequence in proteins.values():
            self._starts.append(position)
            position += len(sequence) + 1

    def find(self, sequence: str) -> list:
        """Return [(accession, start), ...], first occurrence in each protein."""
        if not sequence:
            raise ValueError("Empty sequence")
        hits, position = [], self._text.find(sequence)
        while position != -1:
            i = bisect.bisect_right(self._starts, position) - 1
            hits.append((self._accessions[i], position - self._starts[i]))
            if i + 1 == len(self._starts):
                break
            position = self._text.find(sequence, self._starts[i + 1])
        return hits


def is_n_truncated(protein: str, start: int) -> bool:
    """Excision of the start methionine does not count as truncation."""
    return not (start == 0 or (start == 1 and protein[0] == "M"))


def is_c_truncated(protein: str, end: int) -> bool:
    return end != len(protein)


def n_terminal_site(protein: str, start: int):
    """(X, X') of the cut that created the N-terminus, None if not truncated."""
    return (protein[start - 1], protein[start]) if is_n_truncated(protein, start) else None


def c_terminal_site(protein: str, end: int):
    """(X, X') of the cut that created the C-terminus, None if not truncated."""
    return (protein[end - 1], protein[end]) if is_c_truncated(protein, end) else None


def classify_truncation(protein: str, start: int, end: int) -> str:
    n, c = is_n_truncated(protein, start), is_c_truncated(protein, end)
    return {(False, False): FULL_LENGTH, (True, False): N_TERM,
            (False, True): C_TERM, (True, True): N_AND_C_TERM}[n, c]


def methionine_excision(protein: str, start: int):
    """(residue after the start methionine, "cleaved" / "not_cleaved") or None."""
    if start > 1 or len(protein) < 2 or protein[0] != "M":
        return None
    return protein[1], "cleaved" if start == 1 else "not_cleaved"


def _consensus(values):
    """The common value if all proteins agree, otherwise None."""
    values = set(values)
    return values.pop() if len(values) == 1 else None


def analyze(proteoforms: pd.DataFrame, proteins: dict, weight_by_prsms: bool = False,
            progress=None) -> AnalysisResult:
    """Analyze the termini of all proteoforms.

    If a proteoform occurs in several proteins, a property (cleavage site,
    truncation, methionine excision) is only counted if it is the same in all.

    Parameters
    ----------
    proteoforms
        Table from :func:`~subsequence_analyzer.read_proteoforms`, or any
        DataFrame with a column ``sequence`` and optionally ``prsms``,
        ``subsequence`` and ``annotated``.
    proteins
        {accession: sequence}
    weight_by_prsms
        Count every cleavage site once per PrSM instead of once per proteoform.
        Truncations and methionine excision always count proteoforms.
    progress
        Optional function, called with (number processed, total).
    """
    table = proteoforms.assign(**{
        name: default for name, default in
        (("prsms", 1), ("subsequence", True), ("annotated", False))
        if name not in proteoforms.columns})
    index = ProteinIndex(proteins)
    sites, truncations, methionine = Counter(), Counter(), Counter()
    matches, not_found, ambiguous = [], [], 0

    rows = table[["sequence", "prsms", "subsequence", "annotated"]]
    for number, (sequence, prsms, subsequence, annotated) in enumerate(
            rows.itertuples(index=False, name=None)):
        if progress and number % 100 == 0:
            progress(number, len(table))
        hits = [(accession, proteins[accession], start, start + len(sequence))
                for accession, start in index.find(sequence)]
        if not hits:
            not_found.append(sequence)
            continue
        ambiguous += len(hits) > 1
        matches += [(accession, start, end, sequence, prsms)
                    for accession, _, start, end in hits]

        if subsequence:
            for site in (_consensus(n_terminal_site(p, start) for _, p, start, _ in hits),
                         _consensus(c_terminal_site(p, end) for _, p, _, end in hits)):
                if site:
                    sites[site] += prsms if weight_by_prsms else 1

        truncation = FULL_LENGTH if annotated else _consensus(
            classify_truncation(p, start, end) for _, p, start, end in hits)
        if truncation:
            truncations[truncation] += 1
            excision = _consensus(methionine_excision(p, start) for _, p, start, _ in hits)
            if excision:
                methionine[excision] += 1

    if progress:
        progress(len(table), len(table))
    if not_found:
        log.warning("%d of %d proteoforms not found in the fasta file, e.g. %s",
                    len(not_found), len(table), ", ".join(not_found[:3]))
    return AnalysisResult(
        cleavage_sites=_site_matrix(sites),
        truncations={name: truncations[name] for name in TRUNCATIONS},
        methionine_excision=_methionine_table(methionine),
        matches=pd.DataFrame(matches, columns=["accession", "start", "end",
                                               "sequence", "prsms"]),
        not_found=not_found, total=len(table), ambiguous=ambiguous)


def count_dipeptides(proteins: dict) -> pd.DataFrame:
    """All theoretical cleavage sites of the proteins, rows X, columns X'."""
    counts = Counter()
    for sequence in proteins.values():
        counts.update(zip(sequence, sequence[1:]))
    return _site_matrix(counts)


def _site_matrix(counts) -> pd.DataFrame:
    return pd.DataFrame([[counts[x, x_prime] for x_prime in AMINO_ACIDS]
                         for x in AMINO_ACIDS],
                        index=pd.Index(AMINO_ACIDS, name="X"),
                        columns=pd.Index(AMINO_ACIDS, name="X'"))


def _methionine_table(counts) -> pd.DataFrame:
    residues = sorted({residue for residue, _ in counts})
    return pd.DataFrame({state: [counts[r, state] for r in residues]
                         for state in ("cleaved", "not_cleaved")},
                        index=pd.Index(residues, name="residue"), dtype=int)
