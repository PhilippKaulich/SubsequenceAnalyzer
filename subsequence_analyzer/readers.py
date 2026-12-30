"""Reading of fasta files and proteoform identifications.

All proteoform formats are converted into the same table, so the analysis does
not need to know where the data came from:

============= ==============================================================
sequence      plain amino acid sequence
prsms         number of proteoform spectrum matches
subsequence   use the proteoform for the cleavage site analysis
annotated     count the proteoform as full length, whatever its position
============= ==============================================================
"""

import logging
import re

import pandas as pd
from Bio import SeqIO

log = logging.getLogger(__name__)

AMINO_ACIDS = tuple("ACDEFGHIKLMNPQRSTVWY")

PROSIGHT = "ProSight PD"
TOPPIC = "TopPIC"
SEQUENCE_LIST = "Sequence list"
FORMATS = (PROSIGHT, SEQUENCE_LIST, TOPPIC)

# version: (annotated proteoform search, subsequence search)
PROSIGHT_CONFIDENCE_COLUMNS = {
    "4.0": ("Confidence (by Search Engine): ProSightPD 4.0 Annotated Proteoform Search Node",
            "Confidence (by Search Engine): ProSightPD 4.0 Subsequence Search"),
    "4.1": ("Confidence (by Search Engine): ProSightPD 4.1 Annotated Proteoform Search",
            "Confidence (by Search Engine): ProSightPD 4.1 Subsequence Search"),
    "4.2": ("Confidence (by Search Engine): ProSightPD 4.2 Annotated Proteoform Search",
            "Confidence (by Search Engine): ProSightPD 4.2 Subsequence Search"),
}

_SEPARATORS = ("\t", ",", ";")
# [mass shift] or (Modification); parentheses that only enclose residues,
# as in TopPIC's "(M)[Acetyl]", are part of the sequence
_MODIFICATION = re.compile(r"\[[^\]]*\]|\((?![A-Z]+\))[^)]*\)")


def read_fasta(path) -> dict:
    """Return {accession: sequence}.

    The accession is taken from UniProt headers (sp|P12345|NAME), otherwise the
    record id is used. Entries with non-standard residues (U, X, ...) are skipped.
    """
    allowed = set(AMINO_ACIDS)
    proteins, skipped = {}, 0
    with open(path, encoding="utf-8") as handle:
        for record in SeqIO.parse(handle, "fasta"):
            sequence = str(record.seq).upper()
            if not set(sequence) <= allowed:
                skipped += 1
                continue
            parts = record.id.split("|")
            proteins[parts[1] if len(parts) > 1 else record.id] = sequence
    if not proteins:
        raise ValueError(f"No protein sequences found in {path}")
    log.info("%s: %d proteins (%d with non-standard residues skipped)",
             path, len(proteins), skipped)
    return proteins


def clean_sequence(sequence: str) -> str:
    """Remove flanking residues, modifications and mass shifts.

    >>> clean_sequence("M.(K)[Acetyl]S(+79.97)DSDPR.T")
    'KSDSDPR'

    Unknown residues (e.g. U) are kept: dropping them would silently turn the
    proteoform into a different sequence.
    """
    sequence = _MODIFICATION.sub("", sequence)
    parts = sequence.split(".")
    if len(parts) == 3:
        sequence = parts[1]
    return re.sub(r"[^A-Z]", "", sequence)


def read_proteoforms(path, file_format: str = None) -> pd.DataFrame:
    """Read proteoforms into the common table described in the module docstring.

    ``file_format`` is one of FORMATS; by default it is detected from the
    column names. For ProSight PD, the version is stored in
    ``result.attrs["prosight_version"]``.
    """
    if file_format is not None and file_format not in FORMATS:
        raise ValueError(f"Unknown format {file_format!r}, choose one of {FORMATS}")
    raw = _read_table(path)
    file_format = file_format or _detect_format(raw)
    convert = {PROSIGHT: _from_prosight, TOPPIC: _from_toppic,
               SEQUENCE_LIST: _from_sequence_list}[file_format]
    table = convert(raw)
    table.attrs["format"] = file_format

    empty = table["sequence"] == ""
    if empty.any():
        log.warning("%d rows without a sequence ignored", empty.sum())
        table = table[~empty]
    table = table.reset_index(drop=True)
    log.info("%s: %d proteoforms (%s)", path, len(table), file_format)
    return table


def _read_table(path) -> pd.DataFrame:
    """Find the header line (TopPIC writes its parameters above it) and read."""
    with open(path, encoding="utf-8-sig", errors="replace") as handle:
        for line_number, line in enumerate(handle):
            for separator in _SEPARATORS:
                columns = [c.strip().strip('"') for c in line.split(separator)]
                if {"Sequence", "Proteoform", "cleanSeq"} & set(columns):
                    return pd.read_csv(path, sep=separator, skiprows=line_number,
                                       on_bad_lines="warn", low_memory=False,
                                       encoding="utf-8-sig", encoding_errors="replace")
    raise ValueError(f"{path}: no column 'Sequence' (ProSight PD, sequence list) or "
                     "'Proteoform' (TopPIC) found")


def _detect_format(raw) -> str:
    if _prosight_version(raw):
        return PROSIGHT
    return SEQUENCE_LIST if "Sequence" in raw.columns else TOPPIC


def _prosight_version(raw):
    for version, columns in PROSIGHT_CONFIDENCE_COLUMNS.items():
        if set(columns) <= set(raw.columns):
            return version
    return None


def _table(sequences, prsms, subsequence=True, annotated=False) -> pd.DataFrame:
    sequences = sequences.fillna("").astype(str).map(clean_sequence)
    return pd.DataFrame({"sequence": sequences, "prsms": prsms,
                         "subsequence": subsequence, "annotated": annotated})


def _prsm_counts(column) -> pd.Series:
    counts = pd.to_numeric(column, errors="coerce")
    if counts.isna().any():
        raise ValueError(f"Column {column.name!r}: {counts.isna().sum()} rows "
                         "without a valid number of PrSMs")
    return counts.astype(int)


def _require(raw, *columns):
    missing = [c for c in columns if c not in raw.columns]
    if missing:
        raise ValueError(f"Missing columns: {', '.join(missing)}. Correct format selected?")


def _from_prosight(raw) -> pd.DataFrame:
    version = _prosight_version(raw)
    if version is None:
        raise ValueError("No ProSight PD confidence columns found (supported versions: "
                         f"{', '.join(PROSIGHT_CONFIDENCE_COLUMNS)})")
    _require(raw, "Sequence", "# PrSMs")
    annotated, subsequence = PROSIGHT_CONFIDENCE_COLUMNS[version]
    table = _table(raw["Sequence"], _prsm_counts(raw["# PrSMs"]),
                   raw[subsequence] == "High", raw[annotated] == "High")
    table.attrs["prosight_version"] = version
    return table


def _from_sequence_list(raw) -> pd.DataFrame:
    _require(raw, "Sequence")
    prsms = _prsm_counts(raw["#PrSMs"]) if "#PrSMs" in raw.columns else 1
    return _table(raw["Sequence"], prsms)


def _from_toppic(raw) -> pd.DataFrame:
    """Every sequence counts once, however many modified forms were found."""
    column = "cleanSeq" if "cleanSeq" in raw.columns else "Proteoform"
    _require(raw, column)
    return _table(raw[column], 1).drop_duplicates("sequence")
