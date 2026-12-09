# -*- coding: utf-8 -*-
"""
Reading of fasta files and lookup of proteoform sequences.

@author: Philipp T. Kaulich
"""

from Bio import SeqIO

import ProteomicTools
from Settings import Settings


class ReadFastaFile:

    def read_fasta_file(self, fasta_file: str) -> dict:
        """
        Returns {accession: sequence}. For UniProt headers
        (sp|P12345|NAME_HUMAN) the accession is extracted, otherwise the
        full record id is used. Entries containing non-standard amino
        acids (e.g. U, X, B, Z) are skipped.
        """
        allowed = set(Settings.aa_list)
        fasta_dict = {}
        skipped = 0
        with open(fasta_file) as handle:
            for record in SeqIO.parse(handle, "fasta"):
                name, sequence = record.id, str(record.seq).upper()
                if not set(sequence) <= allowed:
                    skipped += 1
                    continue
                parts = name.split("|")
                accession = parts[1] if len(parts) > 1 else name
                fasta_dict[accession] = sequence
        print("Loaded fasta file", fasta_file, "with", len(fasta_dict), "entries")
        if skipped:
            print(skipped, "entries with non-standard amino acids were skipped")
        return fasta_dict

    @staticmethod
    def find_sequence(fasta_dict: dict, seq: str) -> list:
        """ Returns all accessions whose sequence contains ``seq`` """
        return [acc for acc, protein in fasta_dict.items() if seq in protein]

    @staticmethod
    def find_protein(fasta_dict: dict, accession: str) -> str:
        return fasta_dict[accession]

    @staticmethod
    def number_of_proteins_filter(fasta_dict: dict, max_mass: float) -> int:
        """ Number of proteins with a mass below ``max_mass`` (Da) """
        p = ProteomicTools.ProteomicTools()
        n = sum(1 for seq in fasta_dict.values() if p.calculate_mass(seq) < max_mass)
        print("Number of proteins <", max_mass, ":", n)
        return n
