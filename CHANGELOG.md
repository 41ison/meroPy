# Changelog

All notable changes to meroPy are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).
Versions follow the tag naming used in this repository (`v.MAJOR.MINOR.PATCH`).

## [v.1.3.0] - 2026-10-20

### Added

- **Target Protein tab**: a new second tab in the GUI that draws a 1-D map of a
  single protein with every known or inferred endoproteolytic cleavage site
  plotted as a pin at the scissile bond (between P1 and P1′), colour-coded by
  catalytic type (Aspartic, Cysteine, Glutamic, Metallo, Serine, Threonine,
  Mixed/Unknown). Hovering over a pin shows the bond, the P4–P4′ motif, the
  peptidase name/MEROPS code/catalytic type, and either MEROPS evidence and
  reference or sample group/peptide count/predicted family for user data.
  - **MEROPS reference mode**: browse all MEROPS substrate records for a
    protein by UniProt accession or substrate name, with filters for
    organism, catalytic type, and cleavage type.
  - **User data mode**: maps every peptide terminus in the loaded dataset
    onto the protein's sequence, coloured by predicted catalytic type once an
    analysis run has completed.
  - **Comparative overlay mode**: shows both layers together, tagging user
    sites as known/novel against MEROPS and MEROPS sites as observed/not
    observed.
  - Zoom/pan toolbar, a sortable site table linked to pin highlighting, and
    **Export PNG / SVG / CSV** of the figure or mapped-site table.
  - Full-length sequences are fetched from UniProt REST and cached locally
    (`uniprot_sequences.json`), with an offline fallback to a local FASTA
    file via the **Sequence FASTA** field.
  - A **Reset** control and colour-coded controls (`ColorButton`) were added
    to the tab's UI.
- `meropy_target.py` and `meropy_sequences.py` modules implementing the
  underlying substrate/site data model and sequence retrieval, with unit
  test coverage (`tests/test_target.py`, `tests/test_sequences.py`).

### Changed

- `merops_data.pkl` cache format bumped to **version 3** to include the
  per-site substrate table required by the Target Protein tab. Existing
  users should press **Update MEROPS data** (or regenerate the cache with
  `scripts/build_merops_cache.py`) after upgrading.
- Unified `merops_data.pkl` so it serves both the meroPy and Samorodnitsky
  scoring systems from a single cache file.
- Reorganized the GUI so user-data loading controls appear at the top, with
  updated accent styling and messaging.

## [v.1.2.0] - 2026-08-01

Last release prior to the Target Protein tab. See `git log` for history
predating this changelog.

[v.1.3.0]: https://github.com/41ison/meroPy/compare/v.1.2.0...v.1.3.0
[v.1.2.0]: https://github.com/41ison/meroPy/releases/tag/v.1.2.0
