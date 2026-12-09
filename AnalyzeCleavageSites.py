# -*- coding: utf-8 -*-
"""
Core analysis of proteoform termini and potential cleavage sites.

@author: Philipp T. Kaulich

Changelog
- v1.0.0 first release
- v1.0.1 minor bugfixes
- v1.0.2 include ambiguous subsequence proteoforms (can arise from multiple
         proteins) if proteins have the same potential cleavage site
- v1.0.3 visualization: added histograms to heatmap
- v2.0.0 added protein analysis
- v2.1.0 compatibility with pandas >= 2 (copy-on-write), bugfixes, tests
"""

from collections import Counter

import pandas as pd

import ReadFastaFile
from Settings import Settings
from Tools import check_multiple_lists_are_identical, \
    only_one_unique_element_in_list


# Index positions of the truncation counter list
# [N- and C-term, N-term, C-term, Full length]
N_AND_C_TERM, N_TERM, C_TERM, FULL_LENGTH = range(4)


class AnalyzeCleavageSites:
    def __init__(self, fasta_file: str = None, fasta_dict: dict = None):
        """
        Parameters
        ----------
        fasta_file : str, optional
            Path to the fasta file used for the database search.
        fasta_dict : dict, optional
            Already loaded {accession: sequence} dictionary. Takes precedence
            over ``fasta_file`` (useful for tests and re-use).
        """
        self.ReadFastaFile = ReadFastaFile.ReadFastaFile()
        if fasta_dict is not None:
            self.fasta_dict = fasta_dict
        elif fasta_file is not None:
            self.fasta_dict = self.ReadFastaFile.read_fasta_file(fasta_file)
        else:
            raise ValueError("Either fasta_file or fasta_dict is required")

    def find_subsequence_in_full_sequence(self, subsequence: str,
                                          full_sequence: str) -> tuple:
        """
        Returns (start, end) position of the subsequence within the full
        sequence (first amino acid: 0, end exclusive).
        """
        start_pos = full_sequence.find(subsequence)
        end_pos = start_pos + len(subsequence)
        return start_pos, end_pos

    @staticmethod
    def check_nterminal_truncation(start_pos: int, full_sequence: str = None) -> bool:
        """
        True if N-terminally truncated. A proteoform starting at position 1
        is only considered non-truncated (start methionine excision) if the
        full length protein actually starts with a methionine.
        """
        if start_pos == 0:
            return False
        if start_pos == 1:
            return full_sequence is not None and full_sequence[0] != "M"
        return True

    @staticmethod
    def check_cterminal_truncation(full_sequence: str, end_pos: int) -> bool:
        """ True if C-terminally truncated """
        return end_pos != len(full_sequence)

    def check_truncations(self, truncations, full_sequence, start_pos, end_pos,
                          annotated):
        """
        Increments the matching field of
        truncations = [N- and C-term, N-term, C-term, Full length]
        """
        n_term_truncation = self.check_nterminal_truncation(start_pos, full_sequence)
        c_term_truncation = self.check_cterminal_truncation(full_sequence, end_pos)
        if annotated or (not n_term_truncation and not c_term_truncation):
            truncations[FULL_LENGTH] += 1
        elif n_term_truncation and c_term_truncation:
            truncations[N_AND_C_TERM] += 1
        elif n_term_truncation:
            truncations[N_TERM] += 1
        else:
            truncations[C_TERM] += 1
        return truncations

    @staticmethod
    def analyze_methionine_cleavage_site(start_pos: int, full_sequence: str) -> list:
        """
        Returns [cleaved, not_cleaved]: the amino acid following the start
        methionine if it was cleaved or not cleaved, respectively (False
        otherwise).
        """
        cleaved, not_cleaved = False, False
        if len(full_sequence) < 2 or full_sequence[0] != "M":
            return [cleaved, not_cleaved]
        if start_pos == 0:
            not_cleaved = full_sequence[1]
        elif start_pos == 1:
            cleaved = full_sequence[1]
        return [cleaved, not_cleaved]

    def find_cleavage_sites(self, subsequence: str, full_sequence: str) -> list:
        """
        Returns the potential cleavage sites [[X, X'], ...] of a subsequence
        proteoform within the full length protein (C-terminal site first).
        """
        start_pos, end_pos = self.find_subsequence_in_full_sequence(
            subsequence, full_sequence)
        cleav_list = []
        if self.check_cterminal_truncation(full_sequence, end_pos):
            cleav_list.append([full_sequence[end_pos - 1], full_sequence[end_pos]])
        if self.check_nterminal_truncation(start_pos, full_sequence):
            cleav_list.append([full_sequence[start_pos - 1], full_sequence[start_pos]])
        return cleav_list

    @staticmethod
    def _show_progress(i, total):
        if i % 500 == 0:
            print("{} (= {:.0%}) proteoforms processed".format(i, i / total))

    def find_subsequence_termini(self,
                                 sequences: list,
                                 prsms: list,
                                 prosight_subsequence: list = None,
                                 prosight_annotated: list = None,
                                 level: str = Settings.proteoform_level,
                                 min_proteoforms_per_accession: int = 5):
        """
        Analyzes all proteoforms.

        level: Settings.proteoform_level counts each proteoform once,
        Settings.prsm_level weights each proteoform by its number of PrSMs.

        Returns
        -------
        aa_df : pd.DataFrame
            Potential cleavage sites, rows: X (sorted descending), columns: X'.
        accession_proteoforms : dict
            {accession: [full_sequence, [[start, end, sequence, prsms], ...]]}
            for accessions with at least ``min_proteoforms_per_accession``.
        truncations : list
            [N- and C-term, N-term, C-term, Full length]
        met_cleav : dict
            {cleaved: [aa, ...], not_cleaved: [aa, ...]}
        """
        sequences = list(sequences)
        prsms = list(prsms)
        number_sequences = len(sequences)
        # rows = X, columns = X'
        aa_df = pd.DataFrame(0, columns=Settings.aa_list, index=Settings.aa_list)
        ambiguous = 0
        number_considered_subsequence_proteoforms = 0
        truncations = [0, 0, 0, 0]
        accession_proteoforms = {}
        met_cleav = {Settings.not_cleaved: [], Settings.cleaved: []}
        not_found = []
        for index, (sequence, prsm) in enumerate(zip(sequences, prsms)):
            subsequence = True
            if prosight_subsequence:
                subsequence = prosight_subsequence[index] == "High"
            annotated = False
            if prosight_annotated:
                annotated = prosight_annotated[index] == "High"
            self._show_progress(index, number_sequences)
            prots = self.ReadFastaFile.find_sequence(self.fasta_dict, sequence)
            counter_ = prsm if level == Settings.prsm_level else 1
            if len(prots) > 1:
                ambiguous += 1
            elif len(prots) == 0:
                not_found.append(sequence)
                continue
            # If the proteoform can arise from multiple proteins, the
            # X|X' sites must be identical for all of them.
            nterm_sites, cterm_sites = [], []
            truncations_temp = []
            met_sites = []
            for accession in prots:
                full_sequence = self.ReadFastaFile.find_protein(self.fasta_dict,
                                                                accession)
                start_pos, end_pos = self.find_subsequence_in_full_sequence(
                    sequence, full_sequence)
                accession_proteoforms.setdefault(accession, [full_sequence, []])
                accession_proteoforms[accession][1].append(
                    [start_pos, end_pos, sequence, prsm])
                truncations_temp.append(self.check_truncations(
                    [0, 0, 0, 0], full_sequence, start_pos, end_pos, annotated))
                met_sites.append(self.analyze_methionine_cleavage_site(
                    start_pos, full_sequence))
                if self.check_cterminal_truncation(full_sequence, end_pos):
                    cterm_sites.append((full_sequence[end_pos - 1],
                                        full_sequence[end_pos]))
                else:
                    cterm_sites.append(None)
                if self.check_nterminal_truncation(start_pos, full_sequence):
                    nterm_sites.append((full_sequence[start_pos - 1],
                                        full_sequence[start_pos]))
                else:
                    nterm_sites.append(None)

            cterm_unique = only_one_unique_element_in_list(cterm_sites) \
                and cterm_sites[0] is not None
            nterm_unique = only_one_unique_element_in_list(nterm_sites) \
                and nterm_sites[0] is not None
            if subsequence:
                if cterm_unique:
                    x, x_prime = cterm_sites[0]
                    aa_df.loc[x, x_prime] += counter_
                if nterm_unique:
                    x, x_prime = nterm_sites[0]
                    aa_df.loc[x, x_prime] += counter_
                if cterm_unique or nterm_unique:
                    number_considered_subsequence_proteoforms += 1
            # consider truncation / Met excision only if equal for all proteins
            if check_multiple_lists_are_identical(truncations_temp):
                truncations = [i + j for i, j in zip(truncations, truncations_temp[0])]
                if only_one_unique_element_in_list([tuple(m) for m in met_sites]):
                    cleaved, not_cleaved = met_sites[0]
                    if cleaved:
                        met_cleav[Settings.cleaved].append(cleaved)
                    if not_cleaved:
                        met_cleav[Settings.not_cleaved].append(not_cleaved)
        aa_df = aa_df.sort_index(ascending=False)
        accession_proteoforms = {
            acc: value for acc, value in accession_proteoforms.items()
            if len(value[1]) >= min_proteoforms_per_accession}
        if not_found:
            print("{} proteoforms not found in fasta file, e.g.:".format(len(not_found)))
            for seq in not_found[:5]:
                print("   ", seq)
        self.not_found = not_found
        print("Ambiguous proteoforms (multiple proteins):", ambiguous)
        print("Considered subsequence proteoforms:",
              number_considered_subsequence_proteoforms)
        print("Total potential cleavage events: {}".format(aa_df.sum().sum()))
        return aa_df, accession_proteoforms, truncations, met_cleav

    @staticmethod
    def analyze_met_cleavage(met_cleav: dict) -> tuple:
        """
        Summarizes the output ``met_cleav`` of find_subsequence_termini.

        Returns
        -------
        absolut_cleaved_sum : dict  {aa: [#cleaved, #not_cleaved]}
        ratio_cleaved_sum : dict    {aa: #cleaved / (#cleaved + #not_cleaved)}
        """
        notcleaved = Counter(met_cleav[Settings.not_cleaved])
        cleaved = Counter(met_cleav[Settings.cleaved])
        print("Number of not-cleaved start methionines", sum(notcleaved.values()))
        print("Number of cleaved start methionines", sum(cleaved.values()))
        absolut_cleaved_sum, ratio_cleaved_sum = {}, {}
        print("AA\tCleaved\tNot-Cleaved")
        for aa in Settings.aa_list:
            if aa not in notcleaved and aa not in cleaved:
                continue
            absolut_cleaved_sum[aa] = [cleaved[aa], notcleaved[aa]]
            print(aa, cleaved[aa], notcleaved[aa], sep="\t")
            ratio_cleaved_sum[aa] = cleaved[aa] / (cleaved[aa] + notcleaved[aa])
        return absolut_cleaved_sum, ratio_cleaved_sum

    def analyze_aa_content_in_database(self) -> pd.DataFrame:
        """
        Counts all dipeptides (theoretical cleavage sites X|X') in the
        database. Rows: X (sorted descending), columns: X'.
        """
        counts = Counter()
        for sequence in self.fasta_dict.values():
            counts.update(zip(sequence, sequence[1:]))
        df = pd.DataFrame(0, columns=Settings.aa_list,
                          index=list(reversed(Settings.aa_list)))
        for (x, x_prime), n in counts.items():
            if x in df.index and x_prime in df.columns:
                df.loc[x, x_prime] = n
        print(df.to_string())
        return df

    @staticmethod
    def save_data(df, file_name):
        df.to_csv(file_name)
        print(file_name, "successfully saved")
