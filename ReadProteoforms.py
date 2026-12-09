# -*- coding: utf-8 -*-
"""
Reading of proteoform identifications (ProSight PD, TopPIC, sequence lists).

@author: Philipp T. Kaulich
"""

import re

import pandas as pd

import ProteomicTools
from Settings import Settings


proteomic_tools = ProteomicTools.ProteomicTools()


PROSIGHT_CONFIDENCE_COLUMNS = {
    "ProSight v4.0": (
        "Confidence (by Search Engine): ProSightPD 4.0 Annotated Proteoform Search Node",
        "Confidence (by Search Engine): ProSightPD 4.0 Subsequence Search"),
    "ProSight v4.1": (
        "Confidence (by Search Engine): ProSightPD 4.1 Annotated Proteoform Search",
        "Confidence (by Search Engine): ProSightPD 4.1 Subsequence Search"),
    "ProSight v4.2": (
        "Confidence (by Search Engine): ProSightPD 4.2 Annotated Proteoform Search",
        "Confidence (by Search Engine): ProSightPD 4.2 Subsequence Search"),
}


class ReadProteoforms:
    def __init__(self):
        self.mass = 'Theo. Mass [Da]'
        self.sequence = 'Sequence'
        self.residue_cleavage = '% Residue Cleavages'
        self.prsms = '# PrSMs'
        self.c_score = 'Best PrSM C-Score'
        self.annotated_confidence = None
        self.subsequence_confidence = None

    def read_prosight_results(self, file: str,
                              pd_version: str = None) -> pd.DataFrame:
        """
        Reads proteoforms exported from Proteome Discoverer (txt). If the
        columns of ``pd_version`` are not present, the ProSight PD version
        is detected automatically from the column names
        (see ``self.pd_version``).
        """
        if pd_version is not None and pd_version not in PROSIGHT_CONFIDENCE_COLUMNS:
            raise ValueError("Unknown ProSight PD version: {} (supported: {})".format(
                pd_version, ", ".join(PROSIGHT_CONFIDENCE_COLUMNS)))
        df = pd.read_csv(file, on_bad_lines="warn", delimiter="\t")
        missing = [col for col in (self.sequence, self.prsms) if col not in df.columns]
        if missing:
            raise ValueError("Columns missing in {}: {}. Is this a ProSight PD "
                             "proteoform export?".format(file, missing))
        candidates = ([pd_version] if pd_version else []) +             [v for v in PROSIGHT_CONFIDENCE_COLUMNS if v != pd_version]
        for version in candidates:
            if all(col in df.columns for col in PROSIGHT_CONFIDENCE_COLUMNS[version]):
                break
        else:
            raise ValueError("No ProSight PD confidence columns found in {} "
                             "(supported versions: {})".format(
                                 file, ", ".join(PROSIGHT_CONFIDENCE_COLUMNS)))
        if pd_version is None:
            print("Detected", version)
        elif version != pd_version:
            print("Columns of {} not found, detected {}".format(pd_version, version))
        self.pd_version = version
        self.annotated_confidence, self.subsequence_confidence = \
            PROSIGHT_CONFIDENCE_COLUMNS[version]
        print("Opened", file)
        print("Number of all identified proteoforms:", len(df.index))
        return df

    @staticmethod
    def clear_sequence(seq: str) -> str:
        """
        Removes flanking residues, modifications and mass shifts, e.g.
        'M.KS(+79.97)[Acetyl]DSDPR.T' -> 'KSDSDPR'. Parentheses that only
        enclose residues (TopPIC style, e.g. '(M)[Acetyl]') are kept as
        residues.
        """
        seq = re.sub(r"\[.*?\]|\((?![A-Z]+\))[^)]*\)", "", str(seq))
        if seq.count(".") >= 2:
            seq = seq.split(".")[1]
        return "".join(aa for aa in seq if aa in Settings.aa_list)

    def clear_sequences(self, sequences) -> list:
        return [self.clear_sequence(seq) for seq in sequences]

    def read_toppic_results(self, file: str) -> pd.DataFrame:
        """
        Reads a TopPIC proteoform table. The sequence is taken from the
        'cleanSeq' column, or derived from 'Proteoform' if absent.
        """
        df = pd.read_csv(file, on_bad_lines="warn", sep=None, engine="python")
        if "cleanSeq" not in df.columns:
            if "Proteoform" not in df.columns:
                raise ValueError("TopPIC file needs a 'cleanSeq' or "
                                 "'Proteoform' column")
            df["cleanSeq"] = self.clear_sequences(df["Proteoform"])
        print("Opened", file)
        print("Number of proteoforms:", len(df.index))
        print("Analysis is sequence-based! Modified proteoforms with the same "
              "amino acid sequence are not counted multiple times")
        return df

    def read_sequence_list(self, file: str) -> pd.DataFrame:
        """
        Reads a csv/tsv file with a 'Sequence' column and optionally a
        '#PrSMs' column.
        """
        df = None
        for sep in (",", "\t", ";"):
            candidate = pd.read_csv(file, on_bad_lines="warn", sep=sep)
            if Settings.database_sequence in candidate.columns:
                df = candidate
                break
        if df is None:
            raise ValueError("No '{}' column found in {} (supported "
                             "separators: comma, tab, semicolon)".format(
                                 Settings.database_sequence, file))
        df = df.dropna(subset=[Settings.database_sequence])
        df[Settings.database_sequence] = self.clear_sequences(
            df[Settings.database_sequence])
        if Settings.database_prsms not in df.columns:
            print("No {} column found, each proteoform is counted once".format(
                Settings.database_prsms))
            df[Settings.database_prsms] = 1
        print("Opened", file)
        print("Number of proteoforms:", len(df.index))
        return df

    def extract_properties_multiple_data(self, all_data_dict_df: dict,
                                         c_score_filter: int = 0) -> dict:
        """
        Extracts properties of multiple ProSight PD results
        ({file_name: dataframe}). read_prosight_results must be called first.
        """
        dict_data = {"file_names": [], "sequences": [], "masses": [], "seq_mass": [],
                     "gravys": [], "pis": [], "annotated": [], "subsequence": [],
                     "residue_cleavage": [], "c_score": [], "prsms": []}
        for file, data in all_data_dict_df.items():
            data = data[data[self.c_score] > c_score_filter]
            masses = list(data[self.mass])
            sequences = list(data[self.sequence])
            dict_data["file_names"].append([file, file])
            dict_data["sequences"].append(sequences)
            dict_data["masses"].append(masses)
            dict_data["seq_mass"].append(list(zip(sequences, masses)))
            dict_data["gravys"].append(
                [proteomic_tools.calculate_gravy(seq) for seq in sequences])
            dict_data["pis"].append(
                [proteomic_tools.calculate_pI(seq) for seq in sequences])
            dict_data["annotated"].append(list(data[self.annotated_confidence]))
            dict_data["subsequence"].append(list(data[self.subsequence_confidence]))
            dict_data["residue_cleavage"].append(list(data[self.residue_cleavage]))
            dict_data["c_score"].append(list(data[self.c_score]))
            dict_data["prsms"].append(list(data[self.prsms]))
        return dict_data
