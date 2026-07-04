# meroPy - MEROPS proteomics analysis tool

meroPy is a proteomics tool written in Python for extracting protease specificities from the MEROPS database and combining them with proteomics cleavage inputs to generate comprehensive Sankey networks, catalytic-specific analyses, and chord diagrams. The basic idea is to provide you with intuitive visualizations related to protease activity and specificity.

## Prerequisites

It is highly recommended to create a virtual environment before installing the dependencies. You can do so by using the following commands in your python console:

```python
conda create --name meroPy python=3.8
conda activate meroPy
```

Now that you have activated the virtual environment, you can install the required dependencies.


```bash
pip install pandas plotly requests beautifulsoup4 openpyxl
pip install kaleido matplotlib seaborn numpy
```

## Input format

Your input file (`tsv` or `csv` format) should contain the following columns:
- `sample_group` (mandatory): An identifier indicating the experimental condition or sample type.
- `protein_id` (mandatory): The IDs of the proteins.
- `peptide_sequence` (mandatory): The identified peptide sequence.
- `protein_sequence` (mandatory): The full protein sequence.
- `substrate_name` (optional): Name of the underlying substrate.

## Usage

meroPy provides an intuitive CLI using Python's `argparse`. Execution parameters allow you to define input files and override the standard output directory.

### Basic execution

To run an analysis using the default `merops_output` directory:

```bash
python meroPy.py -i my_input_file.tsv
```

### Specifying exactly where to output

If you'd like to group separate runs, specify your desired target directory using the `-o` or `--output` argument:

```bash
python meroPy.py -i conditions_experiment_xyz.tsv -o output_experiment_xyz
```

### Displaying help

You can view complete command-line documentation using the `--help` argument:

```bash
python meroPy.py --help
```

## Output files

Running meroPy generates several figures and tables within the defined output folder:

- **Analysis report**: A structured text hierarchical summary (`analysis_report.txt`).
- **Sankey diagrams**: 
   - 4-level hierarchical: Flow from Sample -> Catalytic Type -> Protease Family -> Substrate. (`hierarchical_sankey_diagram.html` & `.png`)
   - 2-level simplified: Connects Sample -> Catalytic Type. (`catalytic_type_sankey_diagram.html`)
- **Chord diagrams**: Interconnections per sample group without overwhelming substrate labels (for legibility).
- **Summary statistics folder**: Holds visualizations and their corresponding raw tab-separated tsv data tables for distribution and activity verification. The purpose of tsv files is to allow you to audit the results or to reconstruct the plots in other software.
