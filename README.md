# Subsequence Analyzer

 <p align="center">
<img src="https://img.shields.io/badge/python-3.10+-blue.svg" alt="Python Version">
<img src="https://img.shields.io/badge/license-BSD--3--Clause-blue.svg" alt="License">
<a href="https://github.com/PhilippKaulich/SubsequenceAnalyzer/actions/workflows/tests.yml"><img src="https://github.com/PhilippKaulich/SubsequenceAnalyzer/actions/workflows/tests.yml/badge.svg" alt="Tests"></a>
</p>

**Summary**: The tool analyzes the proteoform termini and graphically displays various properties of the identified termini.

**Input**: Sequence list of identified proteoforms or exported proteoform identifications from Proteome Discoverer (ProSight PD) and the fasta file used for the database search.

**Output**: Various visualizations for the identified termini and potential cleavage events.


## Contents

- [Abstract](#abstract)
- [Technical Description](#technical-description)
- [Installation](#installation)
- [Usage](#usage)
    - [Graphical User Interface](#graphical-user-interface)
    - [Command line](#command-line)
    - [In your own Python code](#in-your-own-python-code)
- [Input Data](#input-data)
    - [Identified Proteoforms](#identified-proteoforms)
    - [Fasta File](#fasta-file)
- [Data Sets for Testing](#data-sets-for-testing)
- [Output](#output)
    - [Potential cleavage analysis of subsequence proteoforms](#potential-cleavage-analysis-of-subsequence-proteoforms)
    - [Analyze Potential Cleavage Fasta File](#analyze-potential-cleavage-fasta-file)
    - [N-terminal Methionine Excision](#n-terminal-methionine-excision)
    - [Number of Annotated and Subsequence Proteoforms](#number-of-annotated-and-subsequence-proteoforms)
    - [Visualization of Identified Proteoforms for Specific Proteins](#visualization-of-identified-proteoforms-for-specific-proteins)
- [Code structure and tests](#code-structure-and-tests)
- [Contributions](#contributions)
- [Changelog](#changelog)
- [Use of AI](#use-of-ai)
- [License](#license)


## Abstract

Top-down Proteomics identifies intact proteoforms with all their modifications and truncations. Subsequence proteoforms arises from truncations of annotated proteoforms, which can occur, for example, due to proteolytic processing, alternative splicing or (artificial) chemical cleavage.

The tool analyzes the proteoform termini and graphically displays various properties of the identified termini. The following analyses can be performed:

- Potential cleavage analysis of subsequence proteoforms
- Analysis of N-terminal Methionine Excision
- Analysis of truncation events
- Visualization of Identified Proteoforms for Specific Proteins

Note that annotated proteoforms are only proteoforms that have the same length as deposited in the fasta file or where only the start methionine has been cleaved. Proteoforms where the signal peptide has been cleaved are considered as N-terminal truncated proteoforms.


## Technical Description

For each proteoform, the tool searches the corresponding full length protein in the fasta database and checks whether it is an N- and/or C-terminal truncated proteoform. The subsequence proteoforms are examined for their possible cleavage sites with respect to the full length protein (**Figure 1**). If the proteoform can be assigned to multiple proteins, the tool checks if the corresponding amino acids N- and C-terminal are the same for all assigned proteins. If this is not the case, the site is not counted due to ambiguity. The same rule applies to the truncation type and the start methionine. If a sequence occurs several times within one protein, the first occurrence is used. N-terminally non-truncated proteoforms (or with only start methionine cleaved) are used for start methionine cleavage analysis.

<img src="Various/TechnicalDescription.png" style="zoom:57%" alt="Result_Methionin_Cleavage"/>

**Figure 1**: Determination of potential cleavage sites by analyzing subsequence proteoforms. The tool searches for each proteoform their corresponding full length protein in the fasta file and identifies the potential cleavage sites.


## Installation

Python 3.10 or higher is required. A virtual environment is recommended:

```bash
git clone https://github.com/PhilippKaulich/SubsequenceAnalyzer.git
cd SubsequenceAnalyzer
python -m venv .venv
# Windows: .venv\Scripts\activate    Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt
```

To use the analysis in another project without the graphical user interface:

```bash
pip install git+https://github.com/PhilippKaulich/SubsequenceAnalyzer.git
```


## Usage

### Data Sets for Testing

The [Datasets](Datasets) folder contains:

| File | Content |
|---|---|
| `20210709_Uniprot_Human_reviewed.fasta` | Human UniProt/Swiss-Prot fasta file |
| `Kaulich_2022_MultiCVFAIMS_Human_withPrSMs.csv` | Sequence list of human proteoforms with #PrSMs |
| `McCool_23000Proteoforms_finalScience.csv` | Sequence list (TopPIC format) of ~23,000 human proteoforms |
| `Ecoli_K12_UP000000625.fasta` | *E. coli* K-12 reference proteome (UniProt UP000000625) |
| `Demo_ProSightResults.txt` | *E. coli* proteoforms exported from ProSight PD 4.0 |

The demo data (`Ecoli_K12_UP000000625.fasta` + `Demo_ProSightResults.txt`) can be loaded with one click in the GUI. The human fasta file can be combined with the two human sequence lists . The expected results are shown in [Output](#output).


## Output

The figures show the results of the demo data (`Datasets/Demo_ProSightResults.txt` and `Datasets/Ecoli_K12_UP000000625.fasta`): 738 of 739 proteoforms are found in the fasta file, with 654 potential cleavage events. Plots can be exported in different file formats from the plot window.


### Potential cleavage analysis of subsequence proteoforms

The tool identifies the X and X’ cleavage site of subsequence proteoforms, whereby X is the residue before (N-terminal of) and X’ the residue after (C-terminal of) the cut. Both N-terminal and/or C-terminal truncated subsequence proteoforms are considered.

<img src="Various/Result_Heatmap.png" style="zoom:100%" alt="Result_Heatmap"/>

**Figure 3**: Potential cleavage analysis plot. The heatmap shows the potential cleavage sites between two amino acids determined by the subsequence proteoforms, with the X site shown vertically and the X' site shown horizontally. The histograms show the total number of amino acids determined at the X' site (top) or at the X site (right).


### Analyze Potential Cleavage Fasta File

The tool calculates all theoretical proteoform termini of all proteins in the database (that is, it basically calculates the number of all dipeptide combinations in the database).

<img src="Various/Result_AnalyzeFastaFile.png" style="zoom:95%" alt="Result_AnalyzeFastaFile"/>

**Figure 4**: Theoretical possible cleavage events in the entire fasta file.


### N-terminal Methionine Excision

The tool identifies all proteoforms whose N-terminus is not truncated, or where only the start methionine is cleaved. The influence of the following amino acid and its size on methionine cleavage is analyzed.

<img src="Various/Result_Methionin_Cleavage_relativeAndAbsolut.png" style="zoom:57%" alt="Result_Methionin_Cleavage_relative"/>

**Figure 5**: Plots displaying the N-terminal methionine cleavage excision properties. Left: bar plot showing the count of amino acids at the N-term if the start methionine is cleaved (red bars, Met cleaved) and in the position after the methionine if the start methionine is not cleaved (black bars, Met not-cleaved). Right: the percentage of methionine cleavage before a given amino acid, with the amino acid radius shown on the x-axis.


### Number of Annotated and Subsequence Proteoforms

The tool identifies the number of annotated, N-terminal, C-terminal and N- and C-terminal truncation proteoforms.


<img src="Various/Result_Truncation_PieChart.png" style="zoom:85%" alt="Result_Proteoform_Truncation_PieChart"/>

**Figure 6**: Number and percentage of identified C-terminal, N-terminal, C- and N-terminal or non-truncated (full length) proteoforms displayed as a pie chart.


### Visualization of Identified Proteoforms for Specific Proteins


<img src="Various/Result_ProteoformVisualization.png" style="zoom:75%" alt="Result_ProteoformVisualization"/>

**Figure 7**: Visualization of the identified proteoforms compared to the full-length proteoform. The x-axis shows the amino acid position of the full-length proteoform (as deposited in the fasta file). The identified proteoforms are plotted as bars along the y-axis. If the number of PrSMs is specified in the input file, the proteoforms are color coded with respect to their abundance (#PrSMs).


<img src="Various/Result_ProteoformVisualization_ProteoformsAndPrSMs.png" style="zoom:65%" alt="Result_ProteoformVisualization_ProteoformsAndPrSMs"/>

**Figure 8**: Visualization of the N- and C-termini of the identified proteoforms. Shown are the relative amino acid positions (compared to the full-length proteoform) identified as the N-terminus (gray) or C-terminus (red), and the number of proteoforms (top) and PrSMs (bottom). In addition, the potential cleavage event leading to the N- and C-terminus is shown in the form X|X' above the highest columns. The character '.' describes the canonical N-terminus or C-terminus, which means, for example, that the identified N-terminus '.|M' is the canonical N-terminus.


## Code structure and tests

| Module | Content |
|---|---|
| `subsequence_analyzer/readers.py` | reads fasta and proteoform files into one common table |
| `subsequence_analyzer/analysis.py` | the analysis, independent of file formats, plots and GUI |
| `subsequence_analyzer/plots.py` | one function per plot, returns a matplotlib figure |
| `subsequence_analyzer/cli.py`, `gui.py` | command line and graphical user interface |

A new input format only needs a function in `readers.py` that returns the common table.

```bash
pip install -r requirements-dev.txt
pytest
```


## Contributions

PTK, Python script written, basic ideas

JR, If a proteoform can be assigned to multiple proteins and they share the same potential cleavage sites, the proteoform can still be considered.

AT, Many ideas for data visualization


## Changelog

- v1.0.0 (July 2021) First release
- v1.0.1 (January 2022) Minor bugfixes
- v1.0.2 (November 2022): Included ambiguous subsequence proteoforms (can arise from multiple proteins) if all proteins have the same potential cleavage site
- v1.0.3 (December 2022): Improved visualization, added histograms to heatmap
- v2.0.1 (January 2023): New Graphical User Interface, added proteoform protein analysis
- v2.1.0 (December 2026): Compatibility with pandas 3 (copy-on-write: the cleavage heatmap was empty before) and matplotlib (>= 3.9), stricter handling of ambiguous proteoforms (X and X' must both match), start methionine excision only for proteins starting with M, fixed TopPIC selection in the GUI, redesigned GUI (responsive, background analysis, result summary, demo data button, automatic ProSight PD version detection), E. coli demo fasta, unit tests and CI
- v3.0.0 (December 2026): Restructured as installable package with separate modules for reading, analysis, plots and GUI; new command line interface. Fixes: proteoforms whose truncation type differs between several matching proteins (e.g. N-terminal in one, C-terminal in another) were counted although ambiguous; exported TopPIC tables could not be read; non-standard residues were removed from sequence lists; colors of the proteoform plot did not match the color bar; repeated methionine plots were drawn on top of each other. The former modules (`AnalyzeCleavageSites.py`, `MyPlots.py`, ...) were replaced


## Use of AI

The code and parts of the texts of versions 2.1.0 and 3.0.0 of this project (bugfixes, restructuring, redesigned GUI, tests and README revision) were generated with the help of Claude (Anthropic), an AI assistant. The author is responsible for the content.


## License

The tool is available under the BSD 3-Clause license. See the [LICENSE](LICENSE) file for more info.


