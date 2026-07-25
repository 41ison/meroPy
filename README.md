![GitHub License](https://img.shields.io/github/license/41ison/meroPy)
![GitHub Release](https://img.shields.io/github/v/release/41ison/meroPy)

# meroPy - MEROPS proteomics analysis tool
<p align="left">
<img src="https://github.com/41ison/meroPy/blob/main/assets/icon/icon_master.png", width="100">
</p>

meroPy is a proteomics tool written in Python for extracting protease specificities from the MEROPS database and combining them with proteomics cleavage inputs to generate comprehensive Sankey networks, catalytic-specific analyses, and chord diagrams. The purpose is to provide you with intuitive visualizations related to protease activity and specificity. Every single result can be audited. If you want to run meroPy using a Graphical User Interface (GUI), check the [BUILD.md](https://github.com/41ison/meroPy/blob/main/BUILD.md) documentation.

## Prerequisites

It is highly recommended to create a virtual environment before installing the dependencies. You can do so by using the following commands in your python console:

```python
conda create --name meroPy python=3.12.4
conda activate meroPy
```

Now that you have activated the virtual environment, you can install the required dependencies.


```bash
pip install pandas plotly requests beautifulsoup4 openpyxl
pip install kaleido matplotlib seaborn numpy
```

## Input format

Your input file (`tsv`, `csv`, `txt` or `xlsx` format) should contain the following columns:

| Column Name | Type | Description | Example |
|--------------------|----------------|--------------------|----------------|
| `sample_group` | String | Sample or experimental condition identifier | "Control", "Treatment", "Diseased" |
| `protein_id` | String | Protein identifier (e.g., UniProt ID) | "P12345", "KRAS_HUMAN" |
| `peptide_sequence` | String | Amino acid sequence of the identified peptide | "LPQGRVSEALK" |
| `protein_sequence` | String | Full amino acid sequence of the parent protein | "MKVLPQGRVSEALKYSTALVQP..." |

### Optional columns

| Column Name | Type | Description | Default Behavior |
|-----------------|----------------|-----------------|-----------------------|
| `substrate_name` | String | Human-readable protein/substrate name | Uses `protein_id` if not provided |

### Data requirements

-   **Peptide sequences** must be exact substrings of their corresponding protein sequences
-   **Amino acid codes** must be standard 1-letter codes
-   **No missing values** in required columns
-   **Case insensitive**: Sequences are automatically converted to uppercase, so you don't need to care about the case of the input sequences

## Usage

meroPy provides an intuitive CLI using Python's `argparse`. Execution parameters allow you to define input files and override the standard output directory.

### How to use

To run an analysis using the default `merops_output` directory:

```bash
python meroPy.py -i my_input_file.tsv
```

**First Run** (downloads MEROPS): - Downloads \~2-5 MB data file - Takes 10-30 seconds depending on connection - Creates `merops_cleavages.txt` for future use

**Subsequent Runs** (uses local MEROPS): - Loads from `merops_cleavages.txt` - Much faster (1-2 seconds to load)

### Specifying exactly where to output

If you'd like to group separate runs, specify your desired target directory using the `-o` or `--output` argument:

```bash
python meroPy.py -i conditions_experiment_xyz.tsv -o output_experiment_xyz
```

### Help for arguments

You can view complete command-line documentation using the `--help` argument:

```bash
python meroPy.py --help
```

## Graphical User Interface (GUI)

If you prefer not to use the command line, meroPy ships with a desktop GUI (`meropy_gui.py`) that exposes the same analysis through point-and-click widgets. See [BUILD.md](https://github.com/41ison/meroPy/blob/main/BUILD.md) for how to build and package it.

The GUI lets you pick the input file and output directory and adjust the following analysis parameters:

| Parameter | Default | Description |
|-----------|---------|-------------|
| Top N families per catalytic type | 4 | How many protease families are shown individually per catalytic type in the hierarchical Sankey diagram; the rest are grouped into a "[Catalytic Type] - Other" category. |
| Top N substrates to display | 25 | Maximum number of individual substrates shown in the visualizations; remaining substrates are aggregated into an "Other substrates" category. |
| Termini to analyze | Both | Restrict the analysis to N-terminal, C-terminal, or both termini. |
| Full-confidence observation count | 1000 | Observation count that maps to full confidence (weight = 1.0) using `min(1.0, log10(N + 1) / log10(full_confidence_n + 1))`. Lowering it trusts sparse families sooner at the cost of higher overfitting risk. |

A **Help** button in the controls row opens a single dialog that explains all of these parameters, so the guidance is always available while you set up a run.

## Output files

Running meroPy generates several figures and tables within the defined output folder:

- **Analysis report**: A structured text hierarchical summary (`analysis_report.txt`).
- **Sankey diagrams**: 
   - 4-level hierarchical: Flow from Sample -> Catalytic Type -> Protease Family -> Substrate. (`hierarchical_sankey_diagram.html` & `.png`)
   - 2-level simplified: Connects Sample -> Catalytic Type. (`catalytic_type_sankey_diagram.html`)
- **Chord diagrams**: Interconnections per sample group without overwhelming substrate labels (for legibility).
- **Summary statistics folder**: Holds visualizations and their corresponding raw tab-separated tsv data tables for distribution and activity verification. The purpose of tsv files is to allow you to audit the results or to reconstruct the plots in other software.

------------------------------------------------------------------------

### Limitations and considerations

1.  **Peptide must exist in protein**:
    -   Algorithm requires exact match
    -   Modifications (phosphorylation, oxidation, acetylation, etc.) must be removed
    -   Mismatches will result in no cleavage site found
2.  **Multiple occurrences**:
    -   Currently uses first occurrence only
    -   Repeated sequences may have multiple cleavage sites
    -   Consider filtering duplicate peptides if needed
3.  **Prediction confidence**:
    -   Based on motif matching only
    -   Does not consider protease expression levels
    -   Should be validated experimentally
    -   Not all proteases have extensive cleavage data
    -   Some families may have limited specificity information
    -   Novel proteases won't be in database
4.  **Padding with 'X'**:
    -   Terminal peptides have incomplete motifs
    -   May reduce prediction accuracy
    -   Excluded from frequency calculations
5.  **Data quality**:
    -   Examine frequency distributions (should be reasonable)
    -   Check consensus motifs (should match known biology)
    -   Validate top predictions against literature

------------------------------------------------------------------------

### Error handling

**Peptide Not Found in Protein**: - Silently skips (no cleavage site recorded) - Check console output for number processed - Verify sequences match exactly

**MEROPS Download Failure**:

```         
Warning: Could not load MEROPS data. Using built-in knowledge...
```

-   Falls back to curated data
-   Analysis continues with reduced accuracy
-   Consider manual download and placement

------------------------------------------------------------------------

## References

### MEROPS database

-   Website: https://www.ebi.ac.uk/merops/
-   Citation: Rawlings ND, et al. (2018) The MEROPS database of proteolytic enzymes. Nucleic Acids Research.
