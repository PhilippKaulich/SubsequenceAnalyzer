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
- [Requirements](#requirements)
    - [Packages](#packages)
- [How to run the Script](#how-to-run-the-script)
- [Input Data](#input-data)
    - [Identified Proteoforms](#identified-proteoforms)
    - [Fasta File](#fasta-file)
- [Graphical User Interface](#graphical-user-interface)
    - [Input data](#input-data-1)
    - [Results](#results)
    - [Proteoforms of a protein](#proteoforms-of-a-protein)
- [Data Sets for Testing](#data-sets-for-testing)
- [Output](#output)
    - [Potential cleavage analysis of subsequence proteoforms](#potential-cleavage-analysis-of-subsequence-proteoforms)
    - [Analyze Potential Cleavage Fasta File](#analyze-potential-cleavage-fasta-file)
    - [N-terminal Methionine Excision](#n-terminal-methionine-excision)
    - [Number of Annotated and Subsequence Proteoforms](#number-of-annotated-and-subsequence-proteoforms)
    - [Visualization of Identified Proteoforms for Specific Proteins](#visualization-of-identified-proteoforms-for-specific-proteins)
- [Tests](#tests)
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

For each proteoform, the tool searches the corresponding full length protein in the fasta database and checks whether it is an N- and/or C-terminal truncated proteoform. The subsequence proteoforms are examined for their possible cleavage sites with respect to the full length protein (**Figure 1**). If the proteoform can be assigned to multiple proteins, the tool checks if the corresponding amino acids N- and C-terminal are the same for all assigned proteins. If this is not the case, the subsequence proteoform is not considered further due to ambiguity. N-terminally non-truncated proteoforms (or with only start methionine cleaved) are used for start methionine cleavage analysis.

<img src="Various/TechnicalDescription.png" style="zoom:57%" alt="Result_Methionin_Cleavage"/>

**Figure 1**: Determination of potential cleavage sites by analyzing subsequence proteoforms. The tool searches for each proteoform their corresponding full length protein in the fasta file and identifies the potential cleavage sites.


## Requirements

- Python 3.10 or higher

### Packages

All packages are listed in [requirements.txt](requirements.txt):

- adjustText
- biopython
- matplotlib
- numpy
- pandas (1.5 or newer, including pandas 2.x/3.x)
- PyQt5
- pyteomics
- seaborn


## How to run the Script

Use of a virtual environment (venv or Anaconda) is recommended:

```bash
git clone https://github.com/PhilippKaulich/SubsequenceAnalyzer.git
cd SubsequenceAnalyzer
python -m venv .venv
# Windows: .venv\Scripts\activate    Linux/macOS: source .venv/bin/activate
pip install -r requirements.txt
python GUI.py
```



## Input Data

### Identified Proteoforms

The tool allows different input formats for the identified proteoforms:

- **Sequence list**: A csv file (comma, tab or semicolon separated) containing one column labeled `Sequence` with all identified proteoform sequences. The sequences can be in the format `MKRSSIVLKPRSAADSRP` (ProSight output format) or `.M(Acetyl)KRSS(+79)IVLKPRSAADSRP.D` (TopPIC output format); flanking residues, modifications and mass shifts are removed automatically. An optional second column labeled `#PrSMs` contains the number of proteoform spectrum matches of the associated proteoform. Example: [Kaulich_2022_MultiCVFAIMS_Human_withPrSMs.csv](Datasets/Kaulich_2022_MultiCVFAIMS_Human_withPrSMs.csv)
- **Proteome Discoverer (ProSight PD 4.0, 4.1, 4.2)**: Exported proteoform results as txt file. Use "File -> Export -> To Text" in Proteome Discoverer and select the matching ProSight PD version in the GUI. Example: [Demo_ProSightResults.txt](Datasets/Demo_ProSightResults.txt)
- **TopPIC**: proteoform table (column `cleanSeq` or `Proteoform`). Not yet fully supported, the analysis is sequence based.

### Fasta File

Fasta file, which was also used for database search. If database search was performed against a XML file, download the corresponding Fasta-file from UniProt.



## Graphical User Interface

<img src="Various/GUI_v2.png" alt="GUI"/>

**Figure 2**: Graphical User Interface after running the analysis with the demo data.

**Quick start:** click **Load demo data (E. coli)** and then **Run analysis**.

### Input data

1. **Fasta file**: fasta file used for the database search, see [Input Data](#input-data).
2. **Proteoforms**: proteoform file, see [Input Data](#input-data).
3. **Format**: ProSight PD, Sequence list or TopPIC.
4. **Version**: ProSight PD version of the export. "Auto-detect" recognizes the version from the column names.
5. **Count**: Proteoform Level counts every proteoform once, PrSMs Level weights every proteoform by its number of PrSMs (only meaningful if the input contains PrSM counts).
6. **Run analysis**: reads the input files and analyzes all proteoforms in the background. A summary (proteoforms found in the fasta file, potential cleavage events, truncations) is shown in the window, details are printed to the command line.
7. **Analyze fasta only**: calculates all theoretical cleavage sites (dipeptides) of the fasta file and shows them as heatmap.

### Results

1. **Potential cleavage**: heatmap of the X and X' positions of N- and C-terminally truncated subsequence proteoforms.
2. **Truncations**: pie chart of full length, N-terminal, C-terminal and N- and C-terminal truncated proteoforms.
3. **Methionine excision**: N-terminal methionine excision depending on the following amino acid.
4. **Export CSV**: saves the potential cleavage site matrix as csv file.

### Proteoforms of a protein

Select a protein (sorted by number of proteoforms) and click **Show** to visualize its proteoforms relative to the full length sequence.


## Data Sets for Testing

The [Datasets](Datasets) folder contains:

| File | Content |
|---|---|
| `20210709_Uniprot_Human_reviewed.fasta` | Human UniProt/Swiss-Prot fasta file |
| `Kaulich_2022_MultiCVFAIMS_Human_withPrSMs.csv` | Sequence list of human proteoforms with #PrSMs |
| `McCool_23000Proteoforms_finalScience.csv` | Sequence list (TopPIC format) of ~23,000 human proteoforms |
| `Ecoli_K12_UP000000625.fasta` | *E. coli* K-12 reference proteome (UniProt UP000000625) |
| `Demo_ProSightResults.txt` | *E. coli* proteoforms exported from ProSight PD 4.0 |

The demo data (`Ecoli_K12_UP000000625.fasta` + `Demo_ProSightResults.txt`) can be loaded with one click in the GUI. The human fasta file can be combined with the two human sequence lists (format "Sequence list"). A detailed description of the expected output results after running the script is shown in [Output](#output).


 ## Output

 Settings:

- Input fasta file: `Datasets/Ecoli_K12_UP000000625.fasta`
- Input proteoform file: `Datasets/Demo_ProSightResults.txt`
- Format: ProSight PD (Auto-detect)
- Count: Proteoform Level

As soon as 'Run analysis' is pressed, the analysis starts. The progress of the calculations is displayed in the command line. If there are proteoforms in the input that cannot be assigned to an accession number, these are also output in the command line.

 All charts can be exported in different file formats.


### Potential cleavage analysis of subsequence proteoforms

The tool identifies the X and X’ cleavage site of subsequence proteoforms, whereby X represents the N-terminal and X’ the C-terminal cleavage position, respectively. Both N-terminal and/or C-terminal truncated subsequence proteoforms are considered.

<img src="Various/Result_Heatmap.png" style="zoom:100%" alt="Result_Heatmap"/>

**Figure 3**: Potential cleavage analysis plot. The heatmap shows the potential cleavage sites between two amino acids determined by the subsequence proteoforms, with the X site shown vertically and the X' site shown horizontally. The histograms show the total number of amino acids determined at the X' site (right) or at the X site (top).


<img src="Various/CMD_Output.PNG" style="zoom:100%" alt="CMD_Output"/>


**Figure 4:** Potential cleavage analysis command line output. The command line shows the loaded input files (fasta- and proteoform txt-file), the number of considered subsequence proteoforms and the number of potential cleavage events.


### Analyze Potential Cleavage Fasta File

The tool calculates all theoretical proteoform termini of all proteins in the database (that is, it basically calculates the number of all dipeptide combinations in the database).

<img src="Various/Result_AnalyzeFastaFile.png" style="zoom:95%" alt="Result_AnalyzeFastaFile"/>

**Figure 5**: Theoretical possible cleavage events in the entire fasta file.


### N-terminal Methionine Excision

The tool identifies all proteoforms whose N-terminus is not truncated, or where only the start methionine is cleaved. The influence of the following amino acid and its size on methionine cleavage is analyzed.

<img src="Various/Result_Methionin_Cleavage_relativeAndAbsolut.png" style="zoom:57%" alt="Result_Methionin_Cleavage_relative"/>

**Figure 6**: Plots displaying the N-terminal methionine cleavage excision properties. A) bar plot showing the count of amino acids at the N-term if the start methionine is cleaved (red bars, Met cleaved) and in the position after the methionine if the start methionine is not cleaved (black bars, Met not-cleaved). B) shows the percentage of methionine cleavage before a given amino acid, with the amino acid radius shown on the x-axis.


### Number of Annotated and Subsequence Proteoforms

The tool identifies the number of annotated, N-terminal, C-terminal and N- and C-terminal truncation proteoforms.


<img src="Various/Result_Truncation_PieChart.png" style="zoom:85%" alt="Result_Proteoform_Truncation_PieChart"/>

**Figure 7**: Percentage of identified C-terminal, N-terminal, C- and N-terminal or non-truncated (full length) proteoforms displayed as a pie chart.


### Visualization of Identified Proteoforms for Specific Proteins


<img src="Various/Result_ProteoformVisualization.png" style="zoom:75%" alt="Result_ProteoformVisualization"/>

**Figure 8**: Visualization of the identified proteoforms compared to the full-length proteoform. The x-axis shows the amino acid position of the full-length proteoform (as deposited in the fasta file). The identified proteoforms are plotted as bars along the y-axis. If the number of PrSMs is specified in the input file, the proteoforms are color coded with respect to their abundance (#PrSMs).


<img src="Various/Result_ProteoformVisualization_CMD.png" style="zoom:60%" alt="Result_ProteoformVisualization"/>

**Figure  9**: Visualization of the identified proteoforms compared to the full-length proteoform in the command line window. The first row shows the full-length proteoform (as deposited in the fasta file) and the following rows show the identified proteoforms. The columns show 1) the start amino acid of the proteoform (compared to the full-length proteoform), 2) the end amino acid of the proteoform, 3) the proteoform sequence, and 4) the number of associated PrSMs.


<img src="Various/Result_ProteoformVisualization_ProteoformsAndPrSMs.png" style="zoom:65%" alt="Result_ProteoformVisualization_ProteoformsAndPrSMs"/>

**Figure 10**: Visualization of the N- and C-termini of the identified proteoforms. Shown are the relative amino acid positions (compared to the full-length proteoform) identified as the N-terminus (gray) or C-terminus (red), and the number of A) PrSMs and B) proteoforms. In addition, the potential cleavage event leading to the N- and C-terminus is shown in the form X|X' above the respective columns. The character '.' describes the canonical N-terminus or C-terminus, which means, for example, that the identified N-terminus '.|M' is the canonical N-terminus.


## Tests

The core analysis (without GUI) is covered by unit tests:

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
- v2.1.0: Compatibility with current pandas (2.x/3.x, copy-on-write: the cleavage heatmap was empty before) and matplotlib (>= 3.9), stricter handling of ambiguous proteoforms (X and X' must both match), start methionine excision only for proteins starting with M, fixed TopPIC selection in the GUI, redesigned GUI (responsive, background analysis, result summary, demo data button, automatic ProSight PD version detection), E. coli demo fasta, unit tests and CI


## Use of AI

The code and parts of the texts of version 2.1.0 of this project (bugfixes, redesigned GUI, tests and README revision) were generated with the help of Claude (Anthropic), an AI assistant. The author is responsible for the content.


## License

The tool is available under the BSD 3-Clause license. See the [LICENSE](LICENSE) file for more info.


