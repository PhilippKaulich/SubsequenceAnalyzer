"""Analysis of proteoform termini and potential cleavage sites.

>>> from subsequence_analyzer import read_fasta, read_proteoforms, analyze
>>> proteins = read_fasta("database.fasta")
>>> proteoforms = read_proteoforms("proteoforms.csv")
>>> result = analyze(proteoforms, proteins)
>>> result.cleavage_sites          # DataFrame, rows X, columns X'
"""

from .analysis import AnalysisResult, analyze, count_dipeptides
from .readers import clean_sequence, read_fasta, read_proteoforms

__version__ = "3.0.0"

__all__ = ["AnalysisResult", "analyze", "clean_sequence", "count_dipeptides",
           "read_fasta", "read_proteoforms"]
