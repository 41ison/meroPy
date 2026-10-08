"""
meroPy proteomics analysis tool
Extracts protease specificity data from MEROPS and combines with proteomics data
to generate Sankey diagrams showing sample -> protease family -> substrate relationships

Author: Alison FA Chaves
Version: meroPy release 1.0.0
Date: 2026
"""

import requests
import pandas as pd
import plotly.graph_objects as go
from bs4 import BeautifulSoup
import re
import math
from typing import Dict, List, Tuple
import os
import sys
import pickle
import time
import contextlib
from collections import Counter, defaultdict
import io
import numpy as np
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.path import Path
from matplotlib.text import TextPath
from matplotlib.transforms import Affine2D
from matplotlib.font_manager import FontProperties
import seaborn as sns
from matplotlib.patches import Rectangle, PathPatch
from matplotlib.collections import PatchCollection
from pathlib import Path as PathlibPath


def resource_path(relative_path):
    """
    Resolve a path to a bundled, read-only resource.

    Works both when running from source (resolved relative to this file's
    directory) and when frozen by PyInstaller (resolved relative to the
    temporary extraction directory, ``sys._MEIPASS``).
    """
    if getattr(sys, "frozen", False):
        base_path = getattr(sys, "_MEIPASS", os.path.dirname(sys.executable))
    else:
        base_path = os.path.dirname(os.path.abspath(__file__))
    return os.path.join(base_path, relative_path)


def get_app_data_dir():
    """
    Return a writable, per-user directory for caches generated at runtime
    (e.g. the parsed MEROPS pickle). Never write into the (potentially
    read-only) bundle directory.
    """
    if sys.platform == "darwin":
        base = PathlibPath.home() / "Library" / "Application Support" / "meroPy"
    elif sys.platform.startswith("win"):
        base = (
            PathlibPath(
                os.environ.get("LOCALAPPDATA", PathlibPath.home() / "AppData" / "Local")
            )
            / "meroPy"
        )
    else:
        base = (
            PathlibPath(os.environ.get("XDG_CACHE_HOME", PathlibPath.home() / ".cache"))
            / "meroPy"
        )
    base.mkdir(parents=True, exist_ok=True)
    return base


# --------------------------------------------------------------------------
# Unified MEROPS cache
#
# A single ``merops_data.pkl`` holds the data needed by *both* scoring
# systems, so the "Update MEROPS data" button produces one self-contained
# file that works everywhere (including inside a frozen Windows build, where
# the current working directory is not writable/predictable and the raw
# 29 MB substrate text file is not available):
#
#   {
#       "format":   "meroPy-merops-cache",
#       "version":  2,
#       "created":  <epoch seconds>,
#       "family":   {"S01": {"P4": [...], ...}, ...},   # meroPy scoring
#       "protease": {"S01.131": {"P4": [...], ...}, ...},  # Samorodnitsky
#       "substrate": {"columns": [...], "rows": [[...], ...]},  # v3: per-site
#                     substrate cleavage table (Target Protein tab)
#   }
#
# Caches written by older versions (a bare family-level dict, and the
# separate ``merops_protease_data.pkl``) are still readable; see
# ``_normalize_merops_cache``.
# --------------------------------------------------------------------------

MEROPS_CACHE_FILENAME = "merops_data.pkl"
MEROPS_LEGACY_PROTEASE_FILENAME = "merops_protease_data.pkl"
MEROPS_CACHE_FORMAT = "meroPy-merops-cache"
MEROPS_CACHE_VERSION = 3

# Columns of the substrate cleavage table stored in the v3 cache.
SUBSTRATE_COLUMNS = (
    "cleavage_id",
    "substrate_acc",
    "substrate_name",
    "organism",
    "p1_pos",
    "site_motif",
    "peptidase_code",
    "peptidase_name",
    "family",
    "catalytic_type",
    "evidence",
    "cleavage_type",
    "reference",
    "ref_id",
)

# Raw MEROPS substrate exports, in order of preference.
MEROPS_SOURCE_FILENAMES = (
    "merops_substrate_search.txt",
    "Substrate_search.txt",
    "merops_cleavages.txt",
)

MEROPS_POSITIONS = (
    "P4",
    "P3",
    "P2",
    "P1",
    "P1_prime",
    "P2_prime",
    "P3_prime",
    "P4_prime",
)

# MEROPS catalytic-type letter (first character of a family/peptidase code)
# → human-readable catalytic type. N (asparagine), P (mixed), U (unknown) and
# bare X (unassigned) are grouped as "Mixed/Unknown".
CATALYTIC_TYPE_BY_LETTER = {
    "A": "Aspartic (A)",
    "C": "Cysteine (C)",
    "S": "Serine (S)",
    "M": "Metallo (M)",
    "T": "Threonine (T)",
    "G": "Glutamic (G)",
    "N": "Mixed/Unknown",
    "P": "Mixed/Unknown",
    "U": "Mixed/Unknown",
    "X": "Mixed/Unknown",
}

CATALYTIC_TYPE_ORDER = (
    "Aspartic (A)",
    "Cysteine (C)",
    "Glutamic (G)",
    "Metallo (M)",
    "Serine (S)",
    "Threonine (T)",
    "Mixed/Unknown",
    "Unknown",
)


def find_merops_source_file():
    """
    Locate a raw MEROPS substrate export, searching the current working
    directory, the writable app-data directory and the bundle directory.
    Returns a path or ``None``.
    """
    search_dirs = [
        os.getcwd(),
        str(get_app_data_dir()),
        os.path.dirname(resource_path("")),
    ]
    seen = set()
    for directory in search_dirs:
        if not directory or directory in seen:
            continue
        seen.add(directory)
        for name in MEROPS_SOURCE_FILENAMES:
            candidate = os.path.join(directory, name)
            if os.path.exists(candidate):
                return candidate
    return None


def merops_cache_candidates():
    """
    Return ``[(path, source_label), ...]`` for the caches to try, in order:
    the writable per-user cache first, then the read-only bundled copy.
    """
    return [
        (str(get_app_data_dir() / MEROPS_CACHE_FILENAME), "app-data"),
        (resource_path(MEROPS_CACHE_FILENAME), "bundled"),
    ]


def _looks_like_specificity_map(obj):
    """True if ``obj`` looks like {key: {position: [aa, ...]}}."""
    if not isinstance(obj, dict) or not obj:
        return False
    first = next(iter(obj.values()))
    return isinstance(first, dict) and any(p in first for p in MEROPS_POSITIONS)


def _normalize_merops_cache(obj):
    """
    Coerce any supported on-disk cache payload into
    ``{"family": dict|None, "protease": dict|None, "version": int}``.

    Handles the unified v2 payload as well as legacy bare dictionaries
    (family-level ``merops_data.pkl`` or protease-level
    ``merops_protease_data.pkl``), which are told apart by whether the keys
    are full MEROPS peptidase identifiers such as ``S01.131``.
    """
    if isinstance(obj, dict) and obj.get("format") == MEROPS_CACHE_FORMAT:
        return {
            "family": obj.get("family") or None,
            "protease": obj.get("protease") or None,
            "substrate": obj.get("substrate") or None,
            "version": obj.get("version", MEROPS_CACHE_VERSION),
        }

    if not _looks_like_specificity_map(obj):
        return {"family": None, "protease": None, "substrate": None, "version": 0}

    keys = list(obj.keys())
    dotted = sum(1 for k in keys if isinstance(k, str) and "." in k)
    if dotted > len(keys) / 2:
        return {"family": None, "protease": obj, "substrate": None, "version": 1}
    return {"family": obj, "protease": None, "substrate": None, "version": 1}


def read_merops_cache(path):
    """
    Read a MEROPS cache file. Returns the normalized dict described in
    ``_normalize_merops_cache``, or ``None`` if the file cannot be read.
    """
    try:
        with open(path, "rb") as f:
            return _normalize_merops_cache(pickle.load(f))
    except Exception as e:
        print(f"⚠ Could not read MEROPS cache {path}: {e}")
        return None


def write_merops_cache(
    family_data=None, protease_data=None, substrate_data=None, path=None
):
    """
    Write the unified cache, preserving whichever section is not supplied
    (so updating one scoring system's data never discards the other's).

    ``substrate_data`` is either a pandas DataFrame with ``SUBSTRATE_COLUMNS``
    or the already-serialised ``{"columns": [...], "rows": [...]}`` form.

    The file is written to a temporary name and then moved into place, so an
    interrupted or failed write cannot leave a half-written pickle behind -
    a real risk on Windows, where the app-data cache is the only copy.
    """
    path = path or str(get_app_data_dir() / MEROPS_CACHE_FILENAME)

    if (
        family_data is None or protease_data is None or substrate_data is None
    ) and os.path.exists(path):
        existing = read_merops_cache(path) or {}
        if family_data is None:
            family_data = existing.get("family")
        if protease_data is None:
            protease_data = existing.get("protease")
        if substrate_data is None:
            substrate_data = existing.get("substrate")

    if isinstance(substrate_data, pd.DataFrame):
        substrate_data = serialize_substrate_table(substrate_data)

    payload = {
        "format": MEROPS_CACHE_FORMAT,
        "version": MEROPS_CACHE_VERSION,
        "created": time.time(),
        "family": family_data or {},
        "protease": protease_data or {},
        "substrate": substrate_data or {},
    }

    tmp_path = f"{path}.tmp"
    with open(tmp_path, "wb") as f:
        pickle.dump(payload, f, protocol=4)
    os.replace(tmp_path, path)
    return path


# --------------------------------------------------------------------------
# Substrate cleavage table (per-site MEROPS records)
# --------------------------------------------------------------------------
#
# ``Substrate_search.txt`` is tab-separated with no header. The column layout
# (0-based) was inferred from the data and matches the ``Substrate_search.sql``
# dump on the MEROPS FTP site:
#
#    0  cleavage id            'CLE0166506'
#    1  peptidase code         'A01.001', 'CLE_M24', 'S01.UPW'
#    2  substrate name         'alcohol dehydrogenase'
#    3  cleavage description   'peptide-Ala107+Val-peptide'
#    4-11 P4 P3 P2 P1 P1' P2' P3' P4'  (3-letter codes, '-' if absent)
#   12  reference              '<%Thatcher %etal, 1980[20090511A888]%>'
#   13  substrate UniProt acc  'P00334'   (NULL for synthetic substrates)
#   14  P1 residue number      107  (scissile bond is 107 | 108)
#   15  organism               'Drosophila melanogaster'
#   16  peptidase name         'pepsin A'
#   17-18 internal ids (mostly NULL)
#   19  residue range          '1-256'
#   20  evidence code          'MS', 'NT', 'CS', 'AA', 'Y', 'MU', 'NU'
#   21  secondary evidence     'VT'
#   22  cleavage type          'physiological', 'non-physiological', ...
# --------------------------------------------------------------------------

_REF_ID_RE = re.compile(r"\[([0-9A-Za-z]+)\]")


def _clean_field(value):
    """Strip the single quotes MEROPS wraps around text fields; NULL → ''."""
    if value is None:
        return ""
    value = value.strip()
    if value == "NULL":
        return ""
    if len(value) >= 2 and value[0] == "'" and value[-1] == "'":
        value = value[1:-1].strip()
    return value.replace("\\'", "'")


def serialize_substrate_table(df):
    """DataFrame → compact, pickle-friendly ``{"columns", "rows"}`` dict."""
    cols = list(SUBSTRATE_COLUMNS)
    return {"columns": cols, "rows": df[cols].values.tolist()}


def deserialize_substrate_table(obj):
    """Inverse of ``serialize_substrate_table``. Returns an empty frame if
    ``obj`` is missing or malformed."""
    if isinstance(obj, pd.DataFrame):
        return obj
    if not obj or "columns" not in obj or "rows" not in obj:
        return pd.DataFrame(columns=list(SUBSTRATE_COLUMNS))
    df = pd.DataFrame(obj["rows"], columns=obj["columns"])
    if "p1_pos" in df.columns:
        df["p1_pos"] = df["p1_pos"].astype(int)
    return df


def parse_merops_substrate_cleavages(cleavage_text, aa_3to1=None, log=print):
    """
    Parse the raw ``Substrate_search.txt`` export into a per-site table with
    ``SUBSTRATE_COLUMNS``. Rows without a UniProt accession or an integer P1
    position (synthetic peptides, incomplete records) are skipped.

    ``site_motif`` is the P4–P4' octapeptide in 1-letter code, with ``X`` for
    unknown/modified residues and ``-`` where MEROPS has no residue.
    """
    if aa_3to1 is None:
        aa_3to1 = MeropsAnalyzer(use_local_data=False).aa_3to1

    def to1(code):
        code = _clean_field(code)
        if not code or code == "-":
            return "-"
        return aa_3to1.get(code, "X")

    # Intern repeated strings (names, organisms, references, motifs) so the
    # pickled cache stores each distinct value once instead of per row.
    _pool = {}

    def intern(value):
        return _pool.setdefault(value, value)

    rows = []
    n_skipped = 0
    for line in cleavage_text.splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 23:
            n_skipped += 1
            continue

        acc = _clean_field(parts[13])
        pos_text = _clean_field(parts[14])
        if not acc or not pos_text:
            n_skipped += 1
            continue
        try:
            p1_pos = int(float(pos_text))
        except ValueError:
            n_skipped += 1
            continue
        if p1_pos < 1:
            n_skipped += 1
            continue

        code = _clean_field(parts[1])
        family = code[4:] if code.startswith("CLE_") else code.split(".")[0]
        reference = _clean_field(parts[12])
        if reference.startswith("<%") and reference.endswith("%>"):
            reference = reference[2:-2]
        m = _REF_ID_RE.search(reference)
        ref_id = m.group(1) if m else ""
        if m:
            reference = reference[: m.start()].strip()
        reference = reference.replace("%etal", "et al.")

        rows.append(
            [
                _clean_field(parts[0]),
                intern(acc),
                intern(_clean_field(parts[2])),
                intern(_clean_field(parts[15])),
                p1_pos,
                intern("".join(to1(p) for p in parts[4:12])),
                intern(code),
                intern(_clean_field(parts[16])),
                intern(family),
                intern(get_catalytic_type_from_code(family)),
                intern(_clean_field(parts[20])),
                intern(_clean_field(parts[22])),
                intern(reference),
                intern(ref_id),
            ]
        )

    df = pd.DataFrame(rows, columns=list(SUBSTRATE_COLUMNS))
    log(
        f"✓ Parsed {len(df)} substrate cleavage records for "
        f"{df['substrate_acc'].nunique()} substrates ({n_skipped} rows skipped)"
    )
    return df


def get_catalytic_type_from_code(code):
    """Module-level wrapper around ``MeropsAnalyzer.get_catalytic_type``."""
    return MeropsAnalyzer.get_catalytic_type(None, code)


def load_substrate_cleavages(log=print, allow_download=True):
    """
    Return the substrate cleavage table as a DataFrame. Order of preference:
    cached v3 section → local raw export → download. Returns ``None`` when
    nothing is available. When parsed from a raw file or download, the result
    is written back into the app-data cache (other sections preserved).
    """
    raw_path = find_merops_source_file()
    for path, label in merops_cache_candidates():
        if not os.path.exists(path):
            continue
        # A newer raw export beats a stale cache (same rule as the scoring data).
        if raw_path and os.path.getmtime(raw_path) > os.path.getmtime(path):
            continue
        cache = read_merops_cache(path)
        if cache and cache.get("substrate"):
            df = deserialize_substrate_table(cache["substrate"])
            if len(df):
                log(f"✓ Loaded {len(df)} MEROPS substrate cleavages ({label} cache)")
                return df

    text = None
    if raw_path:
        log(f"Parsing substrate cleavages from {raw_path}")
        with open(raw_path, "r", encoding="utf-8", errors="replace") as f:
            text = f.read()
    elif allow_download:
        log("Downloading MEROPS substrate data …")
        text = MeropsAnalyzer(use_local_data=False).download_merops_substrate_data(
            save_to_file=False
        )
    if not text:
        return None

    df = parse_merops_substrate_cleavages(text, log=log)
    if len(df):
        try:
            write_merops_cache(substrate_data=df)
        except Exception as e:
            log(f"⚠ Could not write substrate cache: {e}")
    return df


class _LogStream:
    """
    File-like object that forwards text written to it (e.g. via ``print``)
    to a log callback, one line at a time. Used to route the pipeline's
    stdout-based progress reporting into a GUI log widget without touching
    every individual ``print`` call.
    """

    def __init__(self, log_func):
        self._log_func = log_func
        self._buffer = ""

    def write(self, text):
        self._buffer += text
        while "\n" in self._buffer:
            line, self._buffer = self._buffer.split("\n", 1)
            self._log_func(line)

    def flush(self):
        if self._buffer:
            self._log_func(self._buffer)
            self._buffer = ""


class MeropsAnalyzer:
    def __init__(self, use_local_data=True, full_confidence_n=1000):
        self.base_url = "https://www.ebi.ac.uk/merops"
        self.ftp_base = "https://ftp.ebi.ac.uk/pub/databases/merops/current_release"
        self.specificity_data = {}
        self.family_data = {}
        self.substrate_cleavages = None
        self.use_local_data = use_local_data
        self.termini = "both"

        # Which scoring system to use when assigning proteases to cleavages.
        #   "meropy"        -> the built-in frequency-based scoring (unchanged)
        #   "samorodnitsky" -> the z-score + IQR-outlier method of
        #                      Samorodnitsky et al. 2024 (doi:10.1186/s12931-024-02933-9)
        self.scoring_system = "meropy"

        # Number of observed cleavage sites at which a protease family reaches
        # "full confidence" (weight = 1.0) in calculate_family_weight().
        # User-controllable; 1000 is the recommended default.
        self.full_confidence_n = full_confidence_n

        self.aa_3to1 = {
            "ALA": "A",
            "ARG": "R",
            "ASN": "N",
            "ASP": "D",
            "CYS": "C",
            "GLN": "Q",
            "GLU": "E",
            "GLY": "G",
            "HIS": "H",
            "ILE": "I",
            "LEU": "L",
            "LYS": "K",
            "MET": "M",
            "PHE": "F",
            "PRO": "P",
            "SER": "S",
            "THR": "T",
            "TRP": "W",
            "TYR": "Y",
            "VAL": "V",
            "Ala": "A",
            "Arg": "R",
            "Asn": "N",
            "Asp": "D",
            "Cys": "C",
            "Gln": "Q",
            "Glu": "E",
            "Gly": "G",
            "His": "H",
            "Ile": "I",
            "Leu": "L",
            "Lys": "K",
            "Met": "M",
            "Phe": "F",
            "Pro": "P",
            "Ser": "S",
            "Thr": "T",
            "Trp": "W",
            "Tyr": "Y",
            "Val": "V",
        }

        self.aa_1to3 = {v: k.upper() for k, v in self.aa_3to1.items() if k.isupper()}

        if use_local_data:
            self.load_merops_data()

    def convert_aa_3to1(self, aa_code):
        """
        Convert 3-letter amino acid code to 1-letter code
        Handles various formats and modified residues
        """
        if not aa_code or aa_code in ["-", "NULL", "null", ""]:
            return None

        aa_code = aa_code.strip().strip("'")

        if len(aa_code) == 1 and aa_code.upper() in "ACDEFGHIKLMNPQRSTVWY":
            return aa_code.upper()

        if aa_code in self.aa_3to1:
            return self.aa_3to1[aa_code]

        aa_upper = aa_code.upper()
        if aa_upper in self.aa_3to1:
            return self.aa_3to1[aa_upper]

        if len(aa_code) >= 3:
            base_aa = aa_code[:3]
            if base_aa in self.aa_3to1:
                return self.aa_3to1[base_aa]
            if base_aa.upper() in self.aa_3to1:
                return self.aa_3to1[base_aa.upper()]

        special_cases = {
            "TyI": "Y",  # Iodinated tyrosine -> Tyr
            "Ac": None,  # Acetyl group
            "ac": None,
            "Nle": "L",  # Norleucine -> Leu
            "Orn": "K",  # Ornithine -> Lys
            "hPhe": "F",  # Homophenylalanine -> Phe
            "Cha": "F",  # Cyclohexylalanine -> Phe
            "Abu": "A",  # Aminobutyric acid -> Ala
        }

        if aa_code in special_cases:
            return special_cases[aa_code]

        return None

    def get_catalytic_type(self, family_code: str) -> str:
        """
        Extract catalytic type from family code
        ONLY A, C, S, M, T are recognized - all others are classified as Unknown

        A01 → Aspartic (A)
        C14 → Cysteine (C)
        S01 → Serine (S)
        M10 → Metallo (M)
        T01 → Threonine (T)
        G01 → Glutamic (G)
        XM12 → Metallo (M)   (leading 'X' stripped, like 'CLE_')
        N*, P* (mixed), U* (unknown), bare X* → Mixed/Unknown
        anything else / empty → Unknown
        """
        if not family_code or family_code == "Unknown":
            return "Unknown"

        # Strip 'CLE_' prefix used by MEROPS for family-level cleavage entries
        # e.g., 'CLE_M24' → 'M24' so we read 'M' not 'C'
        if family_code.startswith("CLE_"):
            family_code = family_code[4:]

        # Strip a leading 'X' the same way as 'CLE_': MEROPS X-prefixed
        # homologue codes (e.g. 'XM12', 'XS26', 'XT01') carry the true
        # catalytic-type letter after the 'X', so 'XM12' should read as
        # Metallo rather than falling through to Unknown.
        # A bare 'X' (e.g. 'X', 'X01') has no letter after it and is an
        # unassigned-type record, which falls into Mixed/Unknown below.
        if (
            len(family_code) > 1
            and family_code[0].upper() == "X"
            and family_code[1].upper() in CATALYTIC_TYPE_BY_LETTER
            and family_code[1].upper() != "X"
        ):
            family_code = family_code[1:]

        if not family_code:
            return "Unknown"

        first_char = family_code[0].upper()

        return CATALYTIC_TYPE_BY_LETTER.get(first_char, "Unknown")

    def get_catalytic_type_color_scheme(self) -> Dict[str, str]:
        """
        Color scheme for catalytic types
        Only A, C, S, M, T have distinct colors - all others are gray
        """
        return {
            "Aspartic (A)": "#27AE60",
            "Cysteine (C)": "#9B59B6",
            "Serine (S)": "#E74C3C",
            "Metallo (M)": "#3498DB",
            "Threonine (T)": "#E91E63",
            "Glutamic (G)": "#F39C12",
            "Mixed/Unknown": "#7F8C8D",
            "Unknown": "#95A5A6",
        }

    def add_catalytic_type_annotation(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Add catalytic type column to dataframe
        """
        df["catalytic_type"] = df["protease_family"].apply(self.get_catalytic_type)
        return df

    def get_top_families_per_type(
        self, df: pd.DataFrame, top_n: int = 4
    ) -> Dict[str, List[str]]:
        """
        Get top N families for each catalytic type
        """
        top_families = {}

        for cat_type in df["catalytic_type"].unique():
            type_df = df[df["catalytic_type"] == cat_type]
            family_counts = type_df["protease_family"].value_counts().head(top_n)
            top_families[cat_type] = family_counts.index.tolist()

        return top_families

    def _hex_to_rgb(self, hex_color: str) -> Tuple[int, int, int]:
        """Convert hex color to RGB tuple"""
        hex_color = hex_color.lstrip("#")
        return tuple(int(hex_color[i : i + 2], 16) for i in (0, 2, 4))

    def _darken_color(self, hex_color: str, factor: float = 0.7) -> str:
        """Darken a hex color by a factor (0-1)"""
        r, g, b = self._hex_to_rgb(hex_color)
        r = int(r * factor)
        g = int(g * factor)
        b = int(b * factor)
        return f"#{r:02x}{g:02x}{b:02x}"

    def _lighten_color(self, hex_color: str, factor: float = 1.2) -> str:
        """Lighten a hex color by a factor (>1 lightens, <1 darkens)"""
        r, g, b = self._hex_to_rgb(hex_color)
        r = min(255, int(r * factor))
        g = min(255, int(g * factor))
        b = min(255, int(b * factor))
        return f"#{r:02x}{g:02x}{b:02x}"

    def _get_node_count(
        self,
        df: pd.DataFrame,
        label: str,
        sample_groups: List,
        catalytic_types: List,
        families: List,
        substrates: List,
    ) -> int:
        """Get count for a node"""
        if label in sample_groups:
            return df[df["sample_group"] == label].shape[0]
        elif label in catalytic_types:
            return df[df["catalytic_type"] == label].shape[0]
        elif label in families:
            return df[df["family_display"] == label].shape[0]
        elif label in substrates:
            return df[df["substrate_display"] == label].shape[0]
        return 0

    def download_merops_substrate_data(self, save_to_file=True):
        """
        Download substrate cleavage data from MEROPS FTP site
        Uses Substrate_search.txt which contains formatted cleavage data
        """
        print("Downloading MEROPS substrate cleavage data...")

        urls_to_try = [
            f"{self.ftp_base}/Substrate_search.txt",
            f"{self.ftp_base}/database_files/substrate_search.txt",
            f"{self.ftp_base}/database_files/cleavages.lib",
        ]

        for url in urls_to_try:
            try:
                print(f"  Trying: {url}")
                response = requests.get(url, timeout=90)
                response.raise_for_status()

                if save_to_file:
                    # Always write to the writable per-user app-data directory:
                    # the working directory of a frozen app (e.g. Program Files
                    # on Windows) is often read-only.
                    raw_path = str(get_app_data_dir() / "merops_substrate_search.txt")
                    with open(raw_path, "w", encoding="utf-8") as f:
                        f.write(response.text)
                    print(f"✓ Downloaded and saved to {raw_path}")

                return response.text
            except Exception as e:
                print(f"  Failed: {e}")
                continue

        print("Error: Could not download MEROPS data from any URL")
        return None

    def parse_merops_cleavage_data(self, cleavage_text):
        """
        Parse MEROPS substrate cleavage data from Substrate_search.txt
        Format: Tab-delimited with columns:
        [0] Cleavage_ID, [1] Protease_Family, [2] Substrate, [3] Description,
        [4] P4, [5] P3, [6] P2, [7] P1, [8] P1', [9] P2', [10] P3', [11] P4', ...

        IMPORTANT: MEROPS uses 3-letter amino acid codes, we convert to 1-letter
        """
        specificity_db = defaultdict(
            lambda: {
                "P4": [],
                "P3": [],
                "P2": [],
                "P1": [],
                "P1_prime": [],
                "P2_prime": [],
                "P3_prime": [],
                "P4_prime": [],
            }
        )

        lines = cleavage_text.strip().split("\n")

        parsed_count = 0
        skipped_count = 0
        modified_residues = defaultdict(int)

        print("\n  Parsing MEROPS cleavage data...")

        for line_num, line in enumerate(lines, 1):
            if not line.strip():
                continue

            parts = line.split("\t")

            if len(parts) < 12:
                skipped_count += 1
                continue

            try:
                family_code = parts[1].strip().strip("'")

                if family_code.startswith("CLE_"):
                    family_code = family_code[4:]

                if "." in family_code:
                    family = family_code.split(".")[0]
                else:
                    family = family_code

                positions = [
                    "P4",
                    "P3",
                    "P2",
                    "P1",
                    "P1_prime",
                    "P2_prime",
                    "P3_prime",
                    "P4_prime",
                ]
                position_data = {}
                has_valid_position = False

                for i, pos in enumerate(positions):
                    col_idx = 4 + i
                    if col_idx < len(parts):
                        aa_3letter = parts[col_idx].strip().strip("'")
                        aa_1letter = self.convert_aa_3to1(aa_3letter)

                        if aa_1letter:
                            position_data[pos] = aa_1letter
                            has_valid_position = True
                        elif aa_3letter and aa_3letter not in ["-", "NULL", "null", ""]:
                            modified_residues[aa_3letter] += 1

                if has_valid_position:
                    for pos, aa in position_data.items():
                        specificity_db[family][pos].append(aa)
                    parsed_count += 1
                else:
                    skipped_count += 1

            except Exception as e:
                skipped_count += 1
                continue

        final_db = {}
        for family, positions in specificity_db.items():
            if any(len(aas) > 0 for aas in positions.values()):
                final_db[family] = positions

        print(f"  ✓ Parsed {parsed_count} cleavage sites")
        print(f"  ✓ Found {len(final_db)} protease families with specificity data")
        print(
            f"  ⓘ Skipped {skipped_count} entries (modified residues or incomplete data)"
        )

        if modified_residues:
            print(f"  ⓘ Top modified residues skipped:")
            for res, count in sorted(
                modified_residues.items(), key=lambda x: x[1], reverse=True
            )[:5]:
                print(f"     {res}: {count} occurrences")

        return final_db

    def parse_merops_protease_data(self, cleavage_text):
        """
        Parse MEROPS substrate cleavage data keyed by *specific protease*
        (the full MEROPS peptidase identifier, e.g. ``S01.131``) rather than
        collapsed to its family (``S01``).

        Same input format as ``parse_merops_cleavage_data``; only the grouping
        key differs. Used by the Samorodnitsky scoring system.
        """
        positions = list(MEROPS_POSITIONS)
        specificity = defaultdict(lambda: {pos: [] for pos in positions})

        print("\n  Parsing protease-level MEROPS specificity...")

        for line in cleavage_text.strip().split("\n"):
            if not line.strip():
                continue

            parts = line.split("\t")
            if len(parts) < 12:
                continue

            protease = parts[1].strip().strip("'")
            if protease.startswith("CLE_"):
                protease = protease[4:]
            if not protease or protease in ("-", "NULL"):
                continue

            for i, pos in enumerate(positions):
                aa = self.convert_aa_3to1(parts[4 + i].strip().strip("'"))
                if aa:
                    specificity[protease][pos].append(aa)

        final_db = {
            protease: posmap
            for protease, posmap in specificity.items()
            if any(len(aas) > 0 for aas in posmap.values())
        }

        print(f"  ✓ Parsed specificity for {len(final_db)} specific proteases")
        return final_db

    def load_merops_data(self):
        """
        Load family-level MEROPS data from the unified cache, a local raw
        substrate file, or a fresh download - in that order.
        """
        source_path = find_merops_source_file()

        for cache_file, _source in merops_cache_candidates():
            if not os.path.exists(cache_file):
                continue

            # A newer raw export supersedes the cache.
            if source_path is not None and os.path.getmtime(
                source_path
            ) > os.path.getmtime(cache_file):
                continue

            print(f"Loading MEROPS data from cache ({cache_file})...")
            cached = read_merops_cache(cache_file)
            family_data = (cached or {}).get("family")
            if family_data:
                self.specificity_data = family_data
                print(
                    f"✓ Loaded cached specificity data for "
                    f"{len(self.specificity_data)} protease families"
                )
                # Keep the protease-level table around so the Samorodnitsky
                # scoring does not have to re-read the file.
                if (cached or {}).get("protease"):
                    self.protease_specificity_data = cached["protease"]
                return

        if source_path is not None:
            print(f"Loading MEROPS data from {source_path}...")
            try:
                with open(source_path, "r", encoding="utf-8") as f:
                    cleavage_text = f.read()

                self.specificity_data = self.parse_merops_cleavage_data(cleavage_text)

                if self.specificity_data and len(self.specificity_data) > 0:
                    print(
                        f"✓ Loaded specificity data for {len(self.specificity_data)} protease families"
                    )
                    # Parse both levels in one pass so the cache we write is
                    # usable by either scoring system.
                    self.protease_specificity_data = self.parse_merops_protease_data(
                        cleavage_text
                    )
                    try:
                        path = write_merops_cache(
                            family_data=self.specificity_data,
                            protease_data=self.protease_specificity_data,
                        )
                        print(f"Saved parsed data to cache ({path})")
                    except Exception as e:
                        print(f"⚠ Could not save cache: {e}")

                    self._print_family_stats()
                    return
                else:
                    print(f"⚠ {source_path} did not contain usable data")
            except Exception as e:
                print(f"⚠ Error reading {source_path}: {e}")

        print("Local MEROPS data not found. Downloading...")
        cleavage_text = self.download_merops_substrate_data(save_to_file=False)

        if cleavage_text:
            self.specificity_data = self.parse_merops_cleavage_data(cleavage_text)

            if self.specificity_data and len(self.specificity_data) > 0:
                print(
                    f"✓ Loaded specificity data for {len(self.specificity_data)} protease families"
                )
                self.protease_specificity_data = self.parse_merops_protease_data(
                    cleavage_text
                )
                try:
                    path = write_merops_cache(
                        family_data=self.specificity_data,
                        protease_data=self.protease_specificity_data,
                    )
                    print(f"Saved parsed data to cache ({path})")
                except Exception as e:
                    print(f"⚠ Could not save cache: {e}")
                self._print_family_stats()
            else:
                print(
                    "⚠ Downloaded data did not contain usable specificity information"
                )
                print("Using built-in knowledge base...")
                self.load_builtin_specificity()
        else:
            print(
                "Warning: Could not download MEROPS data. Using built-in knowledge..."
            )
            self.load_builtin_specificity()

    def _print_family_stats(self):
        """Print statistics about loaded MEROPS data"""
        print("\n  Family statistics:")
        family_sizes = [
            (fam, sum(len(aas) for aas in pos.values()))
            for fam, pos in self.specificity_data.items()
        ]
        family_sizes.sort(key=lambda x: x[1], reverse=True)

        for fam, size in family_sizes[:10]:
            print(f"    {fam}: {size} cleavage sites")

        if len(family_sizes) > 10:
            print(f"    ... and {len(family_sizes) - 10} more families")
        print()

    def load_builtin_specificity(self):
        """
        Load curated specificity data based on MEROPS literature
        Used as fallback if download fails
        """
        self.specificity_data = {
            "S01": {
                "P1": ["K", "R"],
                "P2": ["A", "V", "L", "I", "F", "Y", "W"],
                "P1_prime": ["A", "G", "S", "T", "V"],
            },
            "S08": {"P1": ["A", "F", "L", "M", "V", "Y", "W"], "P4": ["P", "A", "S"]},
            "C01": {
                "P2": ["V", "L", "F", "Y", "W"],
                "P1": ["R", "K", "F", "L"],
                "P1_prime": ["G", "A"],
            },
            "C14": {
                "P4": ["D", "V", "L", "I", "E", "W"],
                "P1": ["D"],
                "P2": ["E", "V", "H", "T"],
                "P1_prime": ["G", "A", "S"],
            },
            "M10": {
                "P1": ["L", "F", "Y", "I", "V"],
                "P1_prime": ["A", "L", "M", "I"],
                "P3": ["P"],
            },
            "M12": {"P1": ["A", "L", "V", "F"], "P1_prime": ["A", "V", "L"]},
            "A01": {
                "P1": ["F", "L", "Y", "W", "V", "I"],
                "P1_prime": ["F", "L", "Y", "W", "V", "I"],
                "P2": ["F", "L", "M"],
            },
            "T01": {"P1": ["A", "V", "L", "I", "F", "Y"], "P3": ["A", "V", "L", "I"]},
        }

        print(
            f"✓ Loaded built-in specificity data for {len(self.specificity_data)} families"
        )

    def find_cleavage_sites(
        self, peptide_seq: str, protein_seq: str
    ) -> List[Tuple[int, int]]:
        """
        Find all positions where the peptide appears in the protein sequence
        """
        cleavage_sites = []
        peptide_len = len(peptide_seq)

        start = 0
        while True:
            pos = protein_seq.find(peptide_seq, start)
            if pos == -1:
                break
            cleavage_sites.append((pos, pos + peptide_len))
            start = pos + 1

        return cleavage_sites

    def extract_cleavage_motif(
        self, protein_seq: str, cleavage_pos: int, n_term: bool = True
    ) -> Dict[str, str]:
        """
        Extract P4-P1 (N-terminal) or P1'-P4' (C-terminal) motif around cleavage site
        """
        if n_term:
            start = max(0, cleavage_pos - 4)
            end = cleavage_pos
            motif = protein_seq[start:end]

            if len(motif) < 4:
                motif = "X" * (4 - len(motif)) + motif

            positions = ["P4", "P3", "P2", "P1"]
        else:
            start = cleavage_pos
            end = min(len(protein_seq), cleavage_pos + 4)
            motif = protein_seq[start:end]

            if len(motif) < 4:
                motif = motif + "X" * (4 - len(motif))

            positions = ["P1_prime", "P2_prime", "P3_prime", "P4_prime"]

        return {pos: aa for pos, aa in zip(positions, motif)}

    def calculate_positional_frequency(self, motifs_df: pd.DataFrame) -> pd.DataFrame:
        """
        Calculate amino acid frequency at each position (P4 to P4')
        """
        positions = [
            "P4",
            "P3",
            "P2",
            "P1",
            "P1_prime",
            "P2_prime",
            "P3_prime",
            "P4_prime",
        ]
        frequency_data = []

        for pos in positions:
            if pos in motifs_df.columns:
                aa_counts = motifs_df[pos].value_counts()
                total = len(motifs_df)

                for aa, count in aa_counts.items():
                    if aa != "X":
                        frequency_data.append(
                            {
                                "position": pos,
                                "amino_acid": aa,
                                "count": count,
                                "frequency": count / total,
                            }
                        )

        return pd.DataFrame(frequency_data)

    def get_consensus_motif(
        self, motifs_df: pd.DataFrame, min_frequency: float = 0.2
    ) -> str:
        """
        Generate consensus motif from frequency data
        """
        positions = [
            "P4",
            "P3",
            "P2",
            "P1",
            "P1_prime",
            "P2_prime",
            "P3_prime",
            "P4_prime",
        ]
        consensus = []

        for pos in positions:
            if pos in motifs_df.columns:
                aa_counts = motifs_df[pos].value_counts()
                aa_counts = aa_counts[aa_counts.index != "X"]

                if len(aa_counts) > 0:
                    most_frequent_aa = aa_counts.index[0]
                    frequency = aa_counts.iloc[0] / len(motifs_df)

                    if frequency >= min_frequency:
                        consensus.append(most_frequent_aa)
                    else:
                        consensus.append("x")
                else:
                    consensus.append("X")
            else:
                consensus.append("X")

        p4_p1 = "".join(consensus[:4])
        p1_p4_prime = "".join(consensus[4:])

        return f"{p4_p1}|{p1_p4_prime}"

    def calculate_family_weight(self, family: str) -> float:
        """
        Calculate a weight based on the number of known substrates (observations).
        Penalizes families with very few observations to prevent overfitting to sparse data.

        Weight = min(1.0, log10(N + 1) / log10(full_confidence_n + 1))

        ``full_confidence_n`` is the observation count that maps to full
        confidence (weight = 1.0). It is user-controllable via
        ``self.full_confidence_n``; 1000 is the recommended default and filters
        out small, study-specific families. Lowering it (e.g. 100) trusts
        sparse families sooner at the cost of a higher overfitting risk.

        With the recommended default of 1000:
        - N = 10 -> 1/3 = 0.33
        - N = 100 -> 2/3 = 0.66
        - N = 1000 -> 3/3 = 1.0
        """
        if family not in self.specificity_data:
            return 0.0

        data = self.specificity_data[family]
        n_obs = 0
        if data:
            n_obs = max(len(aas) for aas in data.values())

        if n_obs == 0:
            return 0.0

        # Guard against a non-positive threshold; fall back to the default.
        full_confidence_n = getattr(self, "full_confidence_n", 1000)
        if not full_confidence_n or full_confidence_n <= 0:
            full_confidence_n = 1000

        weight = min(1.0, math.log10(n_obs + 1) / math.log10(full_confidence_n + 1))
        return weight

    def match_motif_to_protease(
        self, motif_dict: Dict[str, str]
    ) -> List[Tuple[str, float]]:
        """
        Match extracted motif to MEROPS protease families using frequency-based scoring
        """
        family_scores = {}

        for family, specificity in self.specificity_data.items():
            weight = self.calculate_family_weight(family)

            if weight < 0.1:  # Skip families with extremely low data
                continue

            position_scores = []

            for pos, observed_aa in motif_dict.items():
                if observed_aa == "X":
                    continue

                if pos in specificity and len(specificity[pos]) > 0:
                    known_aas = specificity[pos]

                    if observed_aa in known_aas:
                        # Bayesian smoothing for frequency: (count + 1) / (total + 20)
                        # This dampens 1/1 = 100% to 2/21 = ~10%
                        # While 400/1000 = 40% becomes 401/1020 = ~39%
                        # This works better than simple weighting for position-specific sparse data
                        count = known_aas.count(observed_aa)
                        total = len(known_aas)
                        background = 0.05
                        frequency = count / total
                        rel_freq = frequency - background

                        if pos in ["P1", "P1_prime"]:
                            position_scores.append(rel_freq * 2.0)
                        else:
                            position_scores.append(rel_freq)
                    else:
                        if pos in ["P1", "P1_prime"]:
                            position_scores.append(-0.2)
                        else:
                            position_scores.append(-0.1)

            valid_positions = sum(1 for p, aa in motif_dict.items() if aa != "X")

            if valid_positions > 0:
                avg_score = sum(position_scores) / valid_positions
                normalized_score = max(0, min(1, (avg_score + 0.2) / 1.2))
                final_score = normalized_score * weight
                family_scores[family] = final_score

        sorted_families = sorted(
            family_scores.items(), key=lambda x: x[1], reverse=True
        )

        return sorted_families if sorted_families else [("Unknown", 0.0)]

    def process_cleavage_sites(
        self, df: pd.DataFrame
    ) -> Tuple[pd.DataFrame, pd.DataFrame]:
        """
        Process peptide sequences to extract cleavage sites and motifs
        """
        all_cleavage_data = []

        print("\nProcessing cleavage sites...")
        for idx, row in df.iterrows():
            peptide_seq = str(row["peptide_sequence"]).upper()
            protein_seq = str(row["protein_sequence"]).upper()

            cleavage_sites = self.find_cleavage_sites(peptide_seq, protein_seq)

            if cleavage_sites:
                n_term_pos = cleavage_sites[0][0]
                c_term_pos = cleavage_sites[0][1]

                base_record = {
                    "sample_group": row["sample_group"],
                    "protein_id": row["protein_id"],
                    "peptide_sequence": peptide_seq,
                    "n_term_cleavage_pos": n_term_pos,
                    "c_term_cleavage_pos": c_term_pos,
                    "substrate_name": row.get("substrate_name", row["protein_id"]),
                }

                # Each peptide terminus is a distinct cleavage event whose full
                # P4-P4' motif straddles a single scissile bond:
                #   N-terminal cut: P4-P1 = upstream protein residues,
                #                   P1'-P4' = first residues of the peptide
                #   C-terminal cut: P4-P1 = last residues of the peptide,
                #                   P1'-P4' = downstream protein residues
                # "both" analyzes each terminus as an independent cleavage record.
                if self.termini in ("N", "both"):
                    n_cut_motif = {
                        **self.extract_cleavage_motif(
                            protein_seq, n_term_pos, n_term=True
                        ),
                        **self.extract_cleavage_motif(
                            protein_seq, n_term_pos, n_term=False
                        ),
                    }
                    all_cleavage_data.append(
                        {**base_record, "terminus": "N", **n_cut_motif}
                    )

                if self.termini in ("C", "both"):
                    c_cut_motif = {
                        **self.extract_cleavage_motif(
                            protein_seq, c_term_pos, n_term=True
                        ),
                        **self.extract_cleavage_motif(
                            protein_seq, c_term_pos, n_term=False
                        ),
                    }
                    all_cleavage_data.append(
                        {**base_record, "terminus": "C", **c_cut_motif}
                    )

            if (idx + 1) % 100 == 0:
                print(f"  Processed {idx + 1}/{len(df)} peptides...")

        cleavage_df = pd.DataFrame(all_cleavage_data)
        frequency_df = self.calculate_positional_frequency(cleavage_df)

        print(f"✓ Extracted {len(cleavage_df)} cleavage sites")

        return cleavage_df, frequency_df

    def _load_protease_specificity(self) -> Dict[str, Dict[str, List[str]]]:
        """
        Load MEROPS substrate specificity keyed by *specific protease* (the full
        MEROPS peptidase identifier, e.g. ``S01.131``) rather than by family.

        The meroPy scoring collapses peptidases to their family (``S01``); the
        Samorodnitsky et al. (2024) method instead assigns individual proteases
        to substrates, so it needs this finer-grained table. The raw substrate
        file is parsed once and the result cached on the instance and to
        ``merops_protease_data.pkl`` (alongside the family cache).
        """
        if getattr(self, "protease_specificity_data", None):
            return self.protease_specificity_data

        source_path = find_merops_source_file()

        # 1. Unified cache (app-data, then bundled), unless a newer raw export
        #    is available. Falls back to the legacy standalone protease pickle
        #    written by earlier versions.
        legacy_cache = str(get_app_data_dir() / MEROPS_LEGACY_PROTEASE_FILENAME)
        candidates = merops_cache_candidates() + [(legacy_cache, "legacy")]

        for cache_file, _source in candidates:
            if not os.path.exists(cache_file):
                continue
            if source_path is not None and os.path.getmtime(
                source_path
            ) > os.path.getmtime(cache_file):
                continue

            cached = read_merops_cache(cache_file)
            protease_data = (cached or {}).get("protease")
            if protease_data:
                self.protease_specificity_data = protease_data
                print(
                    f"Loaded protease-level specificity for "
                    f"{len(protease_data)} proteases (cache: {cache_file})"
                )
                return self.protease_specificity_data

        # 2. Raw substrate export, if one is lying around.
        if source_path is not None:
            print(f"Parsing protease-level MEROPS specificity from {source_path}...")
            with open(source_path, "r", encoding="utf-8") as f:
                cleavage_text = f.read()
        else:
            # 3. Nothing cached and no raw file: download it. This keeps a
            #    frozen app self-sufficient - it never needs a text file next
            #    to the executable.
            print("No protease-level MEROPS data cached. Downloading from MEROPS...")
            cleavage_text = self.download_merops_substrate_data(save_to_file=False)
            if not cleavage_text:
                raise FileNotFoundError(
                    "Samorodnitsky scoring needs MEROPS substrate data, but no "
                    "cache was found and the download failed. Use 'Update MEROPS "
                    "data' while connected to the internet, then re-run."
                )

        self.protease_specificity_data = self.parse_merops_protease_data(cleavage_text)

        if not self.protease_specificity_data:
            raise ValueError(
                "MEROPS substrate data contained no usable protease-level "
                "specificity information."
            )

        try:
            # Merge into the unified cache without disturbing family data.
            write_merops_cache(protease_data=self.protease_specificity_data)
        except Exception as e:
            print(f"⚠ Could not save protease cache: {e}")

        return self.protease_specificity_data

    def _annotate_with_protease_families_samorodnitsky(
        self, df: pd.DataFrame
    ) -> pd.DataFrame:
        """
        Assign a *specific protease* to each cleavage using the Samorodnitsky
        et al. (2024) z-score + IQR-outlier method (doi:10.1186/s12931-024-02933-9).

        Unlike the meroPy scoring (which reports a protease *family*), this
        method follows the manuscript by assigning individual MEROPS peptidases
        (e.g. ``S01.131``) to substrates:

        1. For every specific protease and cleavage position, tabulate how many
           MEROPS substrates carry each amino acid; ``mu``/``sigma`` are the mean
           and standard deviation of those per-amino-acid substrate counts.
        2. A cleavage's z-score for a protease is the sum over its motif
           positions of ``z = (x - mu) / sigma``, where ``x`` is the substrate
           count for the observed residue.
        3. Each cleavage is assigned to the specific protease with the highest
           z-score -- its most likely origin ("a higher z-score implied a higher
           likelihood that the protease cleaved a protein"). The per-protease
           outlier threshold ``Q3 + 1.5 * IQR`` (over that protease's z-scores
           across all cleavages) is retained as a confidence indicator in the
           boolean ``assignment_is_outlier`` column.

        The assigned peptidase code is stored in both ``protease`` and
        ``protease_family`` (so the catalytic-type mapping and visualisations
        keep working); ``prediction_confidence`` holds the (unbounded) z-score.
        A cleavage is "Unknown" only if no protease yields a usable z-score.

        Note: the manuscript gates assignment on the per-protease outlier test
        (a many-to-many protease->substrate map suited to complex mixtures). For
        a per-cleavage single-protease label -- and for datasets dominated by a
        single specificity, such as a PICS library with one test protease --
        best-match (argmax z) is used instead, since there the true protease's
        matching cuts are the bulk of its distribution rather than an outlier
        tail.
        """
        print(
            "\nAnnotating with specific proteases "
            "(Samorodnitsky z-score + IQR outlier)..."
        )
        specificity = self._load_protease_specificity()

        # Per-(protease, position) count statistics: counts, mean, std.
        stats: Dict[str, Dict[str, Tuple]] = {}
        for protease, posmap in specificity.items():
            pstats = {}
            for pos, aas in posmap.items():
                if not aas:
                    continue
                counts = Counter(aas)
                values = list(counts.values())
                if len(values) < 2:
                    continue
                sigma = float(np.std(values))
                if sigma == 0:
                    continue
                pstats[pos] = (counts, float(np.mean(values)), sigma)
            if pstats:
                stats[protease] = pstats

        proteases = list(stats.keys())
        print(f"  Scoring against {len(proteases)} specific proteases...")

        motifs = [
            {
                "P4": row.get("P4", "X"),
                "P3": row.get("P3", "X"),
                "P2": row.get("P2", "X"),
                "P1": row.get("P1", "X"),
                "P1_prime": row.get("P1_prime", "X"),
                "P2_prime": row.get("P2_prime", "X"),
                "P3_prime": row.get("P3_prime", "X"),
                "P4_prime": row.get("P4_prime", "X"),
            }
            for _, row in df.iterrows()
        ]
        n = len(motifs)

        # z_scores[protease] is a list aligned with df rows (None if undefined).
        z_scores: Dict[str, List] = {}
        for protease in proteases:
            pstats = stats[protease]
            column = [None] * n
            for i, motif in enumerate(motifs):
                total = 0.0
                valid = 0
                for pos, aa in motif.items():
                    if aa == "X":
                        continue
                    ps = pstats.get(pos)
                    if ps is None:
                        continue
                    counts, mu, sigma = ps
                    total += (counts.get(aa, 0) - mu) / sigma
                    valid += 1
                if valid:
                    column[i] = total
            z_scores[protease] = column

        # Per-protease outlier threshold (Q3 + 1.5 * IQR across all cleavages),
        # retained as a confidence indicator for the assigned protease.
        thresholds: Dict[str, float] = {}
        for protease in proteases:
            vals = [z for z in z_scores[protease] if z is not None]
            if len(vals) < 4:
                thresholds[protease] = None
                continue
            q1, q3 = np.percentile(vals, [25, 75])
            thresholds[protease] = q3 + 1.5 * (q3 - q1)

        assigned = []
        confidence = []
        second = []
        second_conf = []
        is_outlier = []
        for i in range(n):
            ranked = sorted(
                (
                    (protease, z_scores[protease][i])
                    for protease in proteases
                    if z_scores[protease][i] is not None
                ),
                key=lambda t: t[1],
                reverse=True,
            )

            if ranked:
                best_protease, best_z = ranked[0]
                assigned.append(best_protease)
                confidence.append(float(best_z))
                thr = thresholds.get(best_protease)
                is_outlier.append(bool(thr is not None and best_z > thr))
                if len(ranked) > 1:
                    second.append(ranked[1][0])
                    second_conf.append(float(ranked[1][1]))
                else:
                    second.append("")
                    second_conf.append(0.0)
            else:
                assigned.append("Unknown")
                confidence.append(0.0)
                is_outlier.append(False)
                second.append("")
                second_conf.append(0.0)

        df["protease"] = assigned
        df["protease_family"] = assigned
        df["prediction_confidence"] = confidence
        df["assignment_is_outlier"] = is_outlier
        df["second_best_family"] = second
        df["second_best_confidence"] = second_conf

        n_assigned = sum(1 for a in assigned if a != "Unknown")
        n_distinct = len({a for a in assigned if a != "Unknown"})
        print(
            f"✓ Assigned {n_assigned}/{n} cleavages to a specific protease "
            f"({n_distinct} distinct proteases; best-match z-score)"
        )

        return df

    def create_samorodnitsky_zscore_panels(
        self, df: pd.DataFrame, output_file: str
    ) -> None:
        """
        Panel plot of Samorodnitsky z-score distributions, laid out as
        catalytic type (rows) x sample group (columns).

        For each recognised catalytic type (A, C, M, S, T) the most-assigned
        specific protease is shown. In every cell the faded light-gray
        histogram is *all* cleavages in that sample group and the coloured
        histogram (the meroPy catalytic-type colour) is the subset assigned to
        that protease; the dashed line marks the per-sample ``Q3 + 1.5 * IQR``
        outlier gate retained from the Samorodnitsky method. This makes it easy
        to see whether the true (assigned) cuts sit in the bulk of the
        distribution or out in the outlier tail, and whether that pattern
        shifts across sample groups.

        Only meaningful for ``scoring_system == "samorodnitsky"`` (it needs the
        specific-protease ``protease`` column and the protease-level
        specificity table).
        """
        positions = [
            "P4",
            "P3",
            "P2",
            "P1",
            "P1_prime",
            "P2_prime",
            "P3_prime",
            "P4_prime",
        ]
        colors = self.get_catalytic_type_color_scheme()
        specificity = self._load_protease_specificity()

        if "protease" not in df.columns:
            print("⚠ No 'protease' column; skipping Samorodnitsky panel plot")
            return

        # Most-assigned scorable protease per recognised catalytic type.
        recognized = [
            "Aspartic (A)",
            "Cysteine (C)",
            "Metallo (M)",
            "Serine (S)",
            "Threonine (T)",
        ]
        top_by_type = {}
        for ct in recognized:
            vc = df.loc[df["catalytic_type"] == ct, "protease"].value_counts()
            vc = vc[vc.index.isin(specificity.keys())]
            if len(vc):
                top_by_type[ct] = vc.index[0]
        if not top_by_type:
            print("⚠ No scorable recognised catalytic types; skipping panel plot")
            return

        groups = sorted(df["sample_group"].unique())

        def z_column(protease: str) -> pd.Series:
            posmap = specificity[protease]
            total = pd.Series(0.0, index=df.index)
            valid = pd.Series(0, index=df.index)
            for pos in positions:
                if pos not in df.columns:
                    continue
                aas = posmap.get(pos, [])
                if not aas:
                    continue
                cnt = Counter(aas)
                counts = list(cnt.values())
                if len(counts) < 2:
                    continue
                sigma = float(np.std(counts))
                if sigma == 0:
                    continue
                mu = float(np.mean(counts))
                colvals = df[pos]
                present = colvals.notna() & (colvals != "X")
                contrib = colvals.map(lambda aa: (cnt.get(aa, 0) - mu) / sigma).astype(
                    float
                )
                total = total + contrib.where(present, 0.0)
                valid = valid + present.astype(int)
            return total.where(valid > 0, np.nan)

        row_types = list(top_by_type.keys())
        zcols = {ct: z_column(top_by_type[ct]) for ct in row_types}

        nrows, ncols = len(row_types), len(groups)
        fig, axes = plt.subplots(
            nrows,
            ncols,
            figsize=(4.2 * ncols, 3.0 * nrows),
            squeeze=False,
            dpi=150,
        )
        for r, ct in enumerate(row_types):
            prot = top_by_type[ct]
            col = colors.get(ct, "#95A5A6")
            zc = zcols[ct]
            zvalid = zc.dropna()
            if len(zvalid) == 0:
                continue
            bins = np.linspace(zvalid.min(), zvalid.max(), 45)
            for c, grp in enumerate(groups):
                ax = axes[r][c]
                gmask = (df["sample_group"] == grp).values
                zall_g = zc[gmask].dropna()
                zass_g = zc[gmask & (df["protease"] == prot).values].dropna()
                ax.hist(zall_g, bins=bins, color="#d3d7de", alpha=0.9)
                ax.hist(zass_g, bins=bins, color=col, alpha=0.9)
                if len(zall_g) >= 4:
                    q1, q3 = np.percentile(zall_g, [25, 75])
                    gate = q3 + 1.5 * (q3 - q1)
                    ax.axvline(gate, color="#2c3e50", ls="--", lw=1.4)
                    pct = 100 * (zass_g > gate).mean() if len(zass_g) else float("nan")
                    ax.set_title(
                        f"{grp}\nassigned={len(zass_g)}, {pct:.0f}% > gate({gate:.1f})",
                        fontsize=8,
                    )
                else:
                    ax.set_title(f"{grp}\nassigned={len(zass_g)}", fontsize=8)
                if c == 0:
                    ax.set_ylabel(
                        f"{ct}\n{prot}\ncount",
                        color=col,
                        fontweight="bold",
                        fontsize=9,
                    )
                if r == nrows - 1:
                    ax.set_xlabel("z-score")

        fig.suptitle(
            "Samorodnitsky z-score distributions by catalytic type (rows) "
            "x sample group (columns)\nlight gray = all cuts, colour = cuts "
            "assigned to top protease",
            fontsize=13,
            fontweight="bold",
        )
        fig.tight_layout(rect=[0, 0, 1, 0.96])
        fig.savefig(output_file, dpi=150, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        print(f"✓ {output_file}")

    def annotate_with_protease_families(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Annotate proteomics data with predicted protease families using MEROPS data
        """
        if getattr(self, "scoring_system", "meropy") == "samorodnitsky":
            return self._annotate_with_protease_families_samorodnitsky(df)

        print("\nAnnotating with protease families...")
        protease_families = []
        confidence_scores = []
        second_best_families = []
        second_best_scores = []

        for idx, row in df.iterrows():
            motif_dict = {
                "P4": row.get("P4", "X"),
                "P3": row.get("P3", "X"),
                "P2": row.get("P2", "X"),
                "P1": row.get("P1", "X"),
                "P1_prime": row.get("P1_prime", "X"),
                "P2_prime": row.get("P2_prime", "X"),
                "P3_prime": row.get("P3_prime", "X"),
                "P4_prime": row.get("P4_prime", "X"),
            }

            matches = self.match_motif_to_protease(motif_dict)

            if matches and len(matches) > 0:
                best_family, best_score = matches[0]
                protease_families.append(best_family)
                confidence_scores.append(best_score)

                if len(matches) > 1:
                    second_family, second_score = matches[1]
                    second_best_families.append(second_family)
                    second_best_scores.append(second_score)
                else:
                    second_best_families.append("")
                    second_best_scores.append(0.0)
            else:
                protease_families.append("Unknown")
                confidence_scores.append(0.0)
                second_best_families.append("")
                second_best_scores.append(0.0)

            if (idx + 1) % 100 == 0:
                print(f"  Annotated {idx + 1}/{len(df)} cleavages...")

        df["protease_family"] = protease_families
        df["prediction_confidence"] = confidence_scores
        df["second_best_family"] = second_best_families
        df["second_best_confidence"] = second_best_scores

        print(f"✓ Annotation complete")

        return df

    def analyze_by_sample_group(self, df: pd.DataFrame) -> Dict[str, Dict]:
        """
        Analyze cleavage specificity for each sample group separately
        """
        results = {}

        for sample_group in df["sample_group"].unique():
            group_df = df[df["sample_group"] == sample_group]
            cleavage_df, frequency_df = self.process_cleavage_sites(group_df)
            consensus = self.get_consensus_motif(cleavage_df)

            results[sample_group] = {
                "cleavage_df": cleavage_df,
                "frequency_df": frequency_df,
                "consensus_motif": consensus,
                "n_peptides": len(cleavage_df),
            }

        return results

    def load_proteomics_data(self, filepath: str) -> pd.DataFrame:
        """
        Load proteomics dataset
        """
        try:
            if filepath.endswith(".tsv") or filepath.endswith(".txt"):
                df = pd.read_csv(filepath, sep="\t")
            elif filepath.endswith(".csv"):
                df = pd.read_csv(filepath)
            elif filepath.endswith(".xlsx"):
                df = pd.read_excel(filepath)
            else:
                raise ValueError("File must be .csv, .tsv, .txt, or .xlsx")

            required_cols = [
                "sample_group",
                "protein_id",
                "peptide_sequence",
                "protein_sequence",
            ]
            for col in required_cols:
                if col not in df.columns:
                    raise ValueError(f"Missing required column: {col}")

            if "substrate_name" not in df.columns:
                df["substrate_name"] = df["protein_id"]

            valid_aas = set("ACDEFGHIKLMNPQRSTVWY")
            sample_peptide = str(df["peptide_sequence"].iloc[0]).upper()

            if not all(aa in valid_aas for aa in sample_peptide if aa.isalpha()):
                print("⚠ Warning: Sequences appear to contain non-standard amino acids")
                print(
                    "  This tool expects 1-letter amino acid codes (ACDEFGHIKLMNPQRSTVWY)"
                )

            return df
        except Exception as e:
            print(f"Error loading proteomics data: {e}")
            return pd.DataFrame()

    def get_protease_color_scheme(self) -> Dict[str, str]:
        """
        Generate consistent color scheme for protease families
        """
        color_palette = {
            "S01": "#E74C3C",
            "S08": "#E67E22",
            "S09": "#F39C12",
            "S28": "#D35400",
            "C01": "#9B59B6",
            "C14": "#8E44AD",
            "C19": "#AF7AC5",
            "M10": "#3498DB",
            "M12": "#2980B9",
            "M13": "#5DADE2",
            "M02": "#1ABC9C",
            "A01": "#27AE60",
            "A02": "#229954",
            "A28": "#52BE80",
            "T01": "#E91E63",
            "T03": "#C2185B",
            "Unknown": "#95A5A6",
            "Mixed": "#7F8C8D",
        }

        return color_palette

    def create_hierarchical_sankey(
        self,
        df: pd.DataFrame,
        output_prefix: str = "hierarchical_sankey",
        top_n_families: int = 4,
        top_n_substrates: int = 25,
    ):
        """
        Create hierarchical Sankey diagram:
        Sample Group → Catalytic Type → Top Families → Top Substrates
        """
        df = self.add_catalytic_type_annotation(df)

        top_families_dict = self.get_top_families_per_type(df, top_n_families)

        def categorize_family(row):
            cat_type = row["catalytic_type"]
            family = row["protease_family"]

            if cat_type in top_families_dict and family in top_families_dict[cat_type]:
                return family
            else:
                return f"{cat_type} - Other"

        df["family_display"] = df.apply(categorize_family, axis=1)

        top_substrates = (
            df["substrate_name"].value_counts().head(top_n_substrates).index.tolist()
        )
        df["substrate_display"] = df["substrate_name"].apply(
            lambda x: x if x in top_substrates else "Other Substrates"
        )

        sample_groups = sorted(df["sample_group"].unique().tolist())
        catalytic_types = sorted(df["catalytic_type"].unique().tolist())
        families = sorted(df["family_display"].unique().tolist())
        substrates = sorted(df["substrate_display"].unique().tolist())
        node_labels = []

        for sg in sample_groups:
            node_labels.append(f"<b>{sg}</b>")

        for ct in catalytic_types:
            node_labels.append(f"<b>{ct}</b>")

        for fam in families:
            if " - Other" in fam:
                node_labels.append(f"<i>{fam}</i>")
            else:
                node_labels.append(f"<b>{fam}</b>")

        for sub in substrates:
            if sub == "Other Substrates":
                node_labels.append("<i>Other Substrates</i>")
            else:
                node_labels.append(sub)

        clean_labels = sample_groups + catalytic_types + families + substrates
        label_to_idx = {label: idx for idx, label in enumerate(clean_labels)}
        cat_type_colors = self.get_catalytic_type_color_scheme()

        family_to_catalytic_type = {}
        for fam in families:
            if " - Other" in fam:
                cat_type = fam.replace(" - Other", "")
                family_to_catalytic_type[fam] = cat_type
            else:
                for cat_type, fam_list in top_families_dict.items():
                    if fam in fam_list:
                        family_to_catalytic_type[fam] = cat_type
                        break
                if fam not in family_to_catalytic_type:
                    fam_rows = df[df["family_display"] == fam]
                    if len(fam_rows) > 0:
                        family_to_catalytic_type[fam] = fam_rows["catalytic_type"].iloc[
                            0
                        ]
                    else:
                        family_to_catalytic_type[fam] = "Unknown"

        node_colors = []

        for _ in sample_groups:
            node_colors.append("#AED6F1")

        for cat_type in catalytic_types:
            node_colors.append(cat_type_colors.get(cat_type, "#95A5A6"))

        for fam in families:
            cat_type = family_to_catalytic_type.get(fam, "Unknown")
            base_color = cat_type_colors.get(cat_type, "#95A5A6")

            if " - Other" in fam:
                node_colors.append(self._darken_color(base_color, 0.7))
            else:
                node_colors.append(self._lighten_color(base_color, 1.1))

        for sub in substrates:
            if sub == "Other Substrates":
                node_colors.append("#D5D8DC")
            else:
                node_colors.append("#F5B7B1")

        sources = []
        targets = []
        values = []
        link_colors = []

        flow1 = (
            df.groupby(["sample_group", "catalytic_type"])
            .size()
            .reset_index(name="count")
        )
        for _, row in flow1.iterrows():
            sources.append(label_to_idx[row["sample_group"]])
            targets.append(label_to_idx[row["catalytic_type"]])
            values.append(row["count"])

            color = cat_type_colors.get(row["catalytic_type"], "#95A5A6")
            r, g, b = self._hex_to_rgb(color)
            link_colors.append(f"rgba({r},{g},{b},0.4)")

        flow2 = (
            df.groupby(["catalytic_type", "family_display"])
            .size()
            .reset_index(name="count")
        )
        for _, row in flow2.iterrows():
            sources.append(label_to_idx[row["catalytic_type"]])
            targets.append(label_to_idx[row["family_display"]])
            values.append(row["count"])

            color = cat_type_colors.get(row["catalytic_type"], "#95A5A6")
            r, g, b = self._hex_to_rgb(color)
            link_colors.append(f"rgba({r},{g},{b},0.35)")

        flow3 = (
            df.groupby(["family_display", "substrate_display"])
            .size()
            .reset_index(name="count")
        )
        for _, row in flow3.iterrows():
            sources.append(label_to_idx[row["family_display"]])
            targets.append(label_to_idx[row["substrate_display"]])
            values.append(row["count"])
            cat_type = family_to_catalytic_type.get(row["family_display"], "Unknown")
            color = cat_type_colors.get(cat_type, "#95A5A6")

            r, g, b = self._hex_to_rgb(color)
            link_colors.append(f"rgba({r},{g},{b},0.3)")

        fig = go.Figure(
            data=[
                go.Sankey(
                    arrangement="snap",
                    node=dict(
                        pad=22,
                        thickness=26,
                        line=dict(color="white", width=2),
                        label=node_labels,
                        color=node_colors,
                        customdata=[
                            self._get_node_count(
                                df,
                                label,
                                sample_groups,
                                catalytic_types,
                                families,
                                substrates,
                            )
                            for label in clean_labels
                        ],
                        hovertemplate="%{label}<br>Count: %{customdata}<extra></extra>",
                    ),
                    link=dict(
                        source=sources,
                        target=targets,
                        value=values,
                        color=link_colors,
                        hovertemplate="%{source.label} → %{target.label}<br>Count: %{value}<extra></extra>",
                    ),
                    textfont=dict(size=16, family="Arial", color="black"),
                )
            ]
        )

        fig.update_layout(
            title={
                "text": "Hierarchical Protease Analysis<br>"
                + "<sub>Sample Group → Catalytic Type (A,C,S,M,T) → Protease Family → Substrate</sub>",
                "x": 0.5,
                "xanchor": "center",
                "font": {"size": 26, "family": "Arial Black"},
            },
            font=dict(size=15, family="Arial"),
            height=1300,
            width=2200,
            plot_bgcolor="white",
            paper_bgcolor="white",
        )

        html_file = f"{output_prefix}_diagram.html"
        fig.write_html(html_file)
        print(f"✓ Hierarchical Sankey saved: {html_file}")

        data_file = f"{output_prefix}_data.tsv"
        sankey_data = []

        for i, row in flow1.iterrows():
            sankey_data.append(
                {
                    "source_level": "Sample Group",
                    "source_name": row["sample_group"],
                    "target_level": "Catalytic Type",
                    "target_name": row["catalytic_type"],
                    "count": row["count"],
                }
            )

        for i, row in flow2.iterrows():
            sankey_data.append(
                {
                    "source_level": "Catalytic Type",
                    "source_name": row["catalytic_type"],
                    "target_level": "Protease Family",
                    "target_name": row["family_display"],
                    "count": row["count"],
                }
            )

        for i, row in flow3.iterrows():
            sankey_data.append(
                {
                    "source_level": "Protease Family",
                    "source_name": row["family_display"],
                    "target_level": "Substrate",
                    "target_name": row["substrate_display"],
                    "count": row["count"],
                }
            )

        pd.DataFrame(sankey_data).to_csv(data_file, sep="\t", index=False)
        print(f"✓ Sankey data saved: {data_file}")

        return fig, df

    def create_simple_catalytic_sankey(
        self,
        df: pd.DataFrame,
        output_prefix: str = "catalytic_sankey",
        top_n_substrates: int = 15,
    ):
        """
        Create simple 2-level Sankey: Sample Group → Catalytic Type → Substrates
        """
        if "catalytic_type" not in df.columns:
            df = self.add_catalytic_type_annotation(df)

        top_substrates = (
            df["substrate_name"].value_counts().head(top_n_substrates).index.tolist()
        )
        df["substrate_display"] = df["substrate_name"].apply(
            lambda x: x if x in top_substrates else "Other Substrates"
        )

        sample_groups = sorted(df["sample_group"].unique().tolist())
        catalytic_types = sorted(df["catalytic_type"].unique().tolist())
        substrates = sorted(df["substrate_display"].unique().tolist())

        node_labels = (
            [f"<b>{sg}</b>" for sg in sample_groups]
            + [f"<b>{ct}</b>" for ct in catalytic_types]
            + substrates
        )

        clean_labels = sample_groups + catalytic_types + substrates
        label_to_idx = {label: idx for idx, label in enumerate(clean_labels)}

        cat_colors = self.get_catalytic_type_color_scheme()
        node_colors = (
            ["#AED6F1"] * len(sample_groups)
            + [cat_colors.get(ct, "#95A5A6") for ct in catalytic_types]
            + ["#F5B7B1" if s != "Other Substrates" else "#D5D8DC" for s in substrates]
        )

        sources, targets, values, link_colors = [], [], [], []

        flow1 = (
            df.groupby(["sample_group", "catalytic_type"])
            .size()
            .reset_index(name="count")
        )
        for _, row in flow1.iterrows():
            sources.append(label_to_idx[row["sample_group"]])
            targets.append(label_to_idx[row["catalytic_type"]])
            values.append(row["count"])
            color = cat_colors.get(row["catalytic_type"], "#95A5A6")
            r, g, b = self._hex_to_rgb(color)
            link_colors.append(f"rgba({r},{g},{b},0.4)")

        flow2 = (
            df.groupby(["catalytic_type", "substrate_display"])
            .size()
            .reset_index(name="count")
        )
        for _, row in flow2.iterrows():
            sources.append(label_to_idx[row["catalytic_type"]])
            targets.append(label_to_idx[row["substrate_display"]])
            values.append(row["count"])
            color = cat_colors.get(row["catalytic_type"], "#95A5A6")
            r, g, b = self._hex_to_rgb(color)
            link_colors.append(f"rgba({r},{g},{b},0.3)")

        fig = go.Figure(
            data=[
                go.Sankey(
                    node=dict(
                        pad=24,
                        thickness=28,
                        line=dict(color="white", width=2),
                        label=node_labels,
                        color=node_colors,
                    ),
                    link=dict(
                        source=sources, target=targets, value=values, color=link_colors
                    ),
                    textfont=dict(size=15, family="Arial", color="black"),
                )
            ]
        )

        fig.update_layout(
            title={
                "text": "Simplified Catalytic Type Analysis<br>"
                + "<sub>Sample → Catalytic Type (A,C,S,M,T) → Substrate</sub>",
                "x": 0.5,
                "xanchor": "center",
                "font": {"size": 22, "family": "Arial Black"},
            },
            font=dict(size=14, family="Arial"),
            height=900,
            width=1700,
        )

        fig.write_html(f"{output_prefix}_diagram.html")

        print(f"✓ Simple catalytic Sankey saved")
        return fig

    def create_chord_diagram(
        self,
        df: pd.DataFrame,
        sample_group: str,
        output_file: str,
        top_n_substrates: int = 25,
    ):
        """
        Create a high-resolution chord diagram (matplotlib) showing
        catalytic type-substrate connections.

        Substrates are limited to the top ``top_n_substrates`` by cleavage count
        (the remainder folded into an "Other substrates" node) so the ring
        stays readable, and both catalytic-type and substrate labels are drawn
        with radial rotation, right/left alignment, and truncation to avoid
        overlap.
        """
        group_df = df[df["sample_group"] == sample_group].copy()

        if len(group_df) == 0:
            print(f"⚠ No data for sample group: {sample_group}")
            return

        if "catalytic_type" not in group_df.columns:
            group_df = self.add_catalytic_type_annotation(group_df)

        # Limit substrates to the top N for readability; fold the rest into
        # a single "Other substrates" node.
        substrate_counts = group_df["substrate_name"].value_counts()
        top_substrates = substrate_counts.head(top_n_substrates).index.tolist()
        group_df["substrate_display"] = group_df["substrate_name"].apply(
            lambda s: s if s in top_substrates else "Other substrates"
        )

        catalytic_types = sorted(group_df["catalytic_type"].unique())
        substrates = sorted(group_df["substrate_display"].unique())
        all_nodes = catalytic_types + substrates
        n_catalytic_types = len(catalytic_types)
        n_nodes = len(all_nodes)
        matrix = np.zeros((n_nodes, n_nodes))

        for _, row in group_df.iterrows():
            cat_type_idx = catalytic_types.index(row["catalytic_type"])
            substrate_idx = n_catalytic_types + substrates.index(
                row["substrate_display"]
            )
            matrix[cat_type_idx, substrate_idx] += 1

        # Scale the figure (in inches, at fixed dpi) up with node count so the
        # larger fonts below get proportionally more room around the ring and
        # don't overlap. The data-space layout (unit circle) stays fixed;
        # only the physical canvas grows, increasing pixels-per-label.
        fig_dim = float(np.clip(0.65 * n_nodes, 16, 28))
        fig, ax = plt.subplots(figsize=(fig_dim, fig_dim), dpi=300)
        ax.set_aspect("equal")
        ax.axis("off")
        angles = np.linspace(0, 2 * np.pi, n_nodes, endpoint=False)
        radius = 1.0
        positions = np.array([[radius * np.cos(a), radius * np.sin(a)] for a in angles])
        color_scheme = self.get_catalytic_type_color_scheme()
        node_colors = []
        for i, node in enumerate(all_nodes):
            if i < n_catalytic_types:
                node_colors.append(color_scheme.get(node, "#95A5A6"))
            else:
                node_colors.append("#F5B7B1")

        for i in range(n_catalytic_types):
            for j in range(n_catalytic_types, n_nodes):
                if matrix[i, j] > 0:
                    count = matrix[i, j]

                    start = positions[i]
                    end = positions[j]
                    control = np.array([0, 0])

                    verts = [start, control, end]
                    codes = [Path.MOVETO, Path.CURVE3, Path.CURVE3]
                    path = Path(verts, codes)

                    cat_type_name = catalytic_types[i]
                    edge_color = color_scheme.get(cat_type_name, "#95A5A6")

                    r, g, b = (
                        int(edge_color[1:3], 16),
                        int(edge_color[3:5], 16),
                        int(edge_color[5:7], 16),
                    )

                    alpha = min(0.3 + (count / group_df.shape[0]) * 0.5, 0.8)
                    linewidth = np.sqrt(count) * 2.0

                    patch = mpatches.PathPatch(
                        path,
                        facecolor="none",
                        edgecolor=(r / 255, g / 255, b / 255, alpha),
                        linewidth=linewidth,
                        capstyle="round",
                    )
                    ax.add_patch(patch)

        node_size = 400
        for i, (pos, color) in enumerate(zip(positions, node_colors)):
            size = node_size if i < n_catalytic_types else node_size * 0.75
            ax.scatter(
                pos[0],
                pos[1],
                s=size,
                c=[color],
                edgecolors="white",
                linewidths=2.5,
                zorder=10,
            )

        # Draw labels for BOTH catalytic types and substrates. Each label is
        # rotated to follow the circle and aligned so text reads outward,
        # which keeps them legible and non-overlapping even when crowded.
        for i, (pos, label) in enumerate(zip(positions, all_nodes)):
            angle = angles[i]

            if -np.pi / 2 < angle < np.pi / 2:
                ha = "left"
                rotation = np.degrees(angle)
            else:
                ha = "right"
                rotation = np.degrees(angle) + 180

            is_cat_type = i < n_catalytic_types
            display_label = label if len(label) <= 20 else label[:17] + "..."
            label_pos = pos * 1.1

            if is_cat_type:
                ax.text(
                    label_pos[0],
                    label_pos[1],
                    display_label,
                    rotation=rotation,
                    rotation_mode="anchor",
                    ha=ha,
                    va="center",
                    fontsize=16,
                    fontweight="bold",
                    bbox=dict(
                        boxstyle="round,pad=0.35",
                        facecolor=node_colors[i],
                        alpha=0.85,
                        edgecolor="white",
                        linewidth=1.5,
                    ),
                )
            else:
                ax.text(
                    label_pos[0],
                    label_pos[1],
                    display_label,
                    rotation=rotation,
                    rotation_mode="anchor",
                    ha=ha,
                    va="center",
                    fontsize=12,
                    fontweight="bold",
                    color="#34495E",
                )

        plt.title(
            f"Catalytic Type-Substrate Connections\nSample Group: {sample_group}",
            fontsize=22,
            fontweight="bold",
            pad=24,
        )

        legend_elements = []
        for cat_type in catalytic_types:
            color = color_scheme.get(cat_type, "#95A5A6")
            cat_idx = catalytic_types.index(cat_type)
            n_connections = int(np.sum(matrix[cat_idx, :]))
            legend_elements.append(
                mpatches.Patch(
                    facecolor=color,
                    label=f"{cat_type} ({n_connections})",
                    edgecolor="white",
                    linewidth=1.5,
                )
            )

        ax.legend(
            handles=legend_elements,
            loc="upper right",
            bbox_to_anchor=(1.18, 1.0),
            title="Catalytic Types (n cleavages)",
            title_fontsize=15,
            fontsize=13,
            frameon=True,
            fancybox=True,
            shadow=True,
            edgecolor="black",
            facecolor="white",
            framealpha=0.95,
        )

        # Widen limits so rotated outer labels (now larger) are not clipped.
        ax.set_xlim(-2.1, 2.1)
        ax.set_ylim(-2.1, 2.1)

        plt.tight_layout()
        plt.savefig(output_file, dpi=300, bbox_inches="tight", facecolor="white")
        plt.close()

        print(f"✓ Chord diagram saved: {output_file} (300 DPI)")

        data_file = output_file.replace(".png", "_data.tsv")
        chord_data = []
        for i in range(n_catalytic_types):
            for j in range(n_catalytic_types, n_nodes):
                if matrix[i, j] > 0:
                    chord_data.append(
                        {
                            "catalytic_type": catalytic_types[i],
                            "substrate": substrates[j - n_catalytic_types],
                            "count": int(matrix[i, j]),
                        }
                    )

        if chord_data:
            chord_df = pd.DataFrame(chord_data)
            chord_df.to_csv(data_file, sep="\t", index=False)
            print(f"  └─ Data: {os.path.basename(data_file)}")

    def create_positional_heatmap(
        self,
        frequency_df: pd.DataFrame,
        title: str = "Positional Frequency Heatmap",
        output_file: str = "positional_frequency_heatmap.png",
    ):
        """
        Generate a heatmap of amino acid frequencies at each position
        """
        if frequency_df.empty:
            return

        fig, ax = plt.subplots(figsize=(12, 10), dpi=300)

        positions = [
            "P4",
            "P3",
            "P2",
            "P1",
            "P1_prime",
            "P2_prime",
            "P3_prime",
            "P4_prime",
        ]
        display_positions = ["P4", "P3", "P2", "P1", "P1'", "P2'", "P3'", "P4'"]

        all_aas = [
            "G",
            "A",
            "V",
            "L",
            "I",
            "M",
            "F",
            "W",
            "P",
            "S",
            "T",
            "C",
            "Y",
            "N",
            "Q",
            "D",
            "E",
            "K",
            "R",
            "H",
        ]

        matrix_data = []
        for aa in all_aas:
            row = []
            for pos in positions:
                freq_val = frequency_df[
                    (frequency_df["position"] == pos)
                    & (frequency_df["amino_acid"] == aa)
                ]["frequency"]
                row.append(freq_val.values[0] if len(freq_val) > 0 else 0)
            matrix_data.append(row)

        im = ax.imshow(
            matrix_data,
            cmap="YlOrRd",
            aspect="auto",
            vmin=0,
            vmax=np.max(matrix_data) if np.max(matrix_data) > 0 else 1,
        )

        ax.set_xticks(range(len(positions)))
        ax.set_xticklabels(display_positions, fontsize=12, fontweight="bold")
        ax.set_yticks(range(len(all_aas)))
        ax.set_yticklabels(all_aas, fontsize=11, fontweight="bold")

        cbar = plt.colorbar(im, ax=ax)
        cbar.set_label("Frequency", fontsize=11, fontweight="bold")

        for i in range(len(all_aas)):
            for j in range(len(positions)):
                val = matrix_data[i][j]
                if val > 0.01:
                    text_color = "black" if val < 0.3 else "white"
                    ax.text(
                        j,
                        i,
                        f"{val:.2f}",
                        ha="center",
                        va="center",
                        color=text_color,
                        fontsize=8,
                        fontweight="bold",
                    )

        ax.set_title(title, fontsize=14, fontweight="bold", pad=20)
        ax.set_xlabel("Position", fontsize=12, fontweight="bold")
        ax.set_ylabel("Amino Acid", fontsize=12, fontweight="bold")
        ax.axvline(x=3.5, color="blue", linestyle="--", linewidth=2, alpha=0.7)

        plt.tight_layout()
        plt.savefig(output_file, dpi=300, bbox_inches="tight", facecolor="white")
        plt.close()

        data_file = str(output_file).replace(".png", "_data.tsv")
        heatmap_df = pd.DataFrame(matrix_data, index=all_aas, columns=positions)
        heatmap_df.to_csv(data_file, sep="\t")
        print(f"✓ Saved: {os.path.basename(output_file)}")

    def create_sequence_logo(
        self,
        frequency_df: pd.DataFrame,
        title: str = "Sequence Logo",
        output_file: str = "sequence_logo.png",
    ):
        """
        Create a Sequence Logo where character height is proportional to frequency.
        """
        if frequency_df.empty:
            return

        positions = [
            "P4",
            "P3",
            "P2",
            "P1",
            "P1_prime",
            "P2_prime",
            "P3_prime",
            "P4_prime",
        ]
        display_positions = ["P4", "P3", "P2", "P1", "P1'", "P2'", "P3'", "P4'"]

        weblogo_colors = {
            "G": "green",
            "S": "green",
            "T": "green",
            "Y": "green",
            "C": "green",
            "Q": "green",
            "N": "green",
            "K": "blue",
            "R": "blue",
            "H": "blue",
            "D": "red",
            "E": "red",
            "A": "black",
            "V": "black",
            "L": "black",
            "I": "black",
            "P": "black",
            "W": "black",
            "F": "black",
            "M": "black",
        }

        fig, ax = plt.subplots(figsize=(12, 6), dpi=300)

        font = FontProperties(family="sans-serif", weight="bold")

        x_pos = 0.0
        for pos in positions:
            pos_data = frequency_df[frequency_df["position"] == pos].sort_values(
                "frequency", ascending=True
            )

            y_pos = 0.0
            for _, row in pos_data.iterrows():
                aa = row["amino_acid"]
                freq = row["frequency"]

                if freq < 0.01:
                    continue

                path = TextPath((0, 0), aa, size=1, prop=font)
                bbox = path.get_extents()

                if bbox.width == 0 or bbox.height == 0:
                    continue

                target_width = 0.95
                target_height = freq
                scale_x = target_width / bbox.width
                scale_y = target_height / bbox.height
                x_offset = x_pos + (1 - target_width) / 2
                color = weblogo_colors.get(aa, "black")
                trans = Affine2D().scale(scale_x, scale_y).translate(x_offset, y_pos)
                patch = PathPatch(
                    path,
                    facecolor=color,
                    edgecolor="none",
                    linewidth=0,
                    transform=trans + ax.transData,
                )
                ax.add_patch(patch)
                y_pos += freq

            x_pos += 1

        ax.set_xlim(0, 8)
        ax.set_ylim(0, 1.05)
        ax.set_xticks([x + 0.5 for x in range(8)])
        ax.set_xticklabels(display_positions, fontsize=12, fontweight="bold")
        ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
        ax.set_ylabel("Frequency", fontsize=12, fontweight="bold")
        ax.set_title(title, fontsize=14, fontweight="bold", pad=20)
        ax.axvline(x=4, color="gray", linestyle="--", linewidth=1, alpha=0.5)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

        plt.tight_layout()
        plt.savefig(output_file, dpi=300, bbox_inches="tight", facecolor="white")
        plt.close()
        print(f"✓ Saved: {os.path.basename(output_file)}")

    def create_group_specific_plots(self, df: pd.DataFrame, output_dir: str):
        """
        Generate Heatmaps and SeqLogos for each sample group
        """
        print("\nGenerating group-specific visualizations...")
        output_path = PathlibPath(output_dir) / "summary_statistics"
        output_path.mkdir(exist_ok=True)

        groups = sorted(df["sample_group"].unique())

        for group in groups:
            group_df = df[df["sample_group"] == group]
            if len(group_df) < 1:
                continue

            cleavage_df, freq_df = self.process_cleavage_sites(group_df)
            safe_group = "".join(
                c for c in group if c.isalnum() or c in ("_", "-")
            ).strip()

            self.create_positional_heatmap(
                freq_df,
                title=f"Positional Frequency - {group}",
                output_file=str(output_path / f"heatmap_{safe_group}.png"),
            )

            self.create_sequence_logo(
                freq_df,
                title=f"Sequence Motif - {group}",
                output_file=str(output_path / f"seqlogo_{safe_group}.png"),
            )

    def create_summary_statistics_plots(
        self, df: pd.DataFrame, frequency_df: pd.DataFrame, output_dir: str
    ):
        """
        Create comprehensive summary statistics plots and save TSV data files for reproduction
        """
        output_path = PathlibPath(output_dir)
        output_path.mkdir(exist_ok=True)
        data_path = output_path / "plot_data"
        data_path.mkdir(exist_ok=True)

        print("\nGenerating summary statistics plots...")

        family_counts = df["protease_family"].value_counts()

        # Widen the figure with the number of families so larger tick labels
        # have room and don't crowd/overlap.
        fig_width = max(10, 0.75 * len(family_counts))
        fig, ax = plt.subplots(figsize=(fig_width, 7), dpi=300)

        colors = [
            self.get_protease_color_scheme().get(fam, "#95A5A6")
            for fam in family_counts.index
        ]

        bars = ax.bar(
            range(len(family_counts)),
            family_counts.values,
            color=colors,
            edgecolor="black",
            linewidth=1,
        )
        ax.set_xticks(range(len(family_counts)))
        ax.set_xticklabels(
            family_counts.index, rotation=45, ha="right", fontsize=14, fontweight="bold"
        )
        ax.tick_params(axis="y", labelsize=13)
        ax.set_ylabel("Number of Cleavages", fontsize=16, fontweight="bold")
        ax.set_title(
            "Protease Family Distribution", fontsize=19, fontweight="bold", pad=20
        )
        ax.grid(axis="y", alpha=0.3, linestyle="--")

        for bar in bars:
            height = bar.get_height()
            ax.text(
                bar.get_x() + bar.get_width() / 2.0,
                height,
                f"{int(height)}",
                ha="center",
                va="bottom",
                fontsize=12,
                fontweight="bold",
            )

        plt.tight_layout()
        plt.savefig(
            output_path / "protease_family_distribution.png",
            dpi=300,
            bbox_inches="tight",
            facecolor="white",
        )
        plt.close()

        family_counts_df = pd.DataFrame(
            {"protease_family": family_counts.index, "count": family_counts.values}
        )
        family_counts_df.to_csv(
            data_path / "protease_family_distribution_data.tsv", sep="\t", index=False
        )
        print(f"✓ Saved: protease_family_distribution.png")
        print(f"  └─ Data: plot_data/protease_family_distribution_data.tsv")

        sample_protease = (
            df.groupby(["sample_group", "protease_family"]).size().unstack(fill_value=0)
        )

        # Widen with the number of sample groups (x categories) so larger
        # tick labels don't crowd; the family legend sits outside the axes.
        fig_width = max(10, 1.4 * len(sample_protease.index))
        fig, ax = plt.subplots(figsize=(fig_width, 7), dpi=300)

        sample_protease.plot(
            kind="bar",
            ax=ax,
            color=[
                self.get_protease_color_scheme().get(col, "#95A5A6")
                for col in sample_protease.columns
            ],
            edgecolor="black",
            linewidth=1,
        )

        ax.set_xlabel("Sample Group", fontsize=16, fontweight="bold")
        ax.set_ylabel("Number of Cleavages", fontsize=16, fontweight="bold")
        ax.set_title(
            "Protease Activity by Sample Group", fontsize=19, fontweight="bold", pad=20
        )
        ax.tick_params(axis="y", labelsize=13)
        ax.legend(
            title="Protease Family",
            title_fontsize=14,
            fontsize=12,
            bbox_to_anchor=(1.05, 1),
            loc="upper left",
        )
        ax.set_xticklabels(
            sample_protease.index,
            rotation=45,
            ha="right",
            fontsize=14,
            fontweight="bold",
        )
        ax.grid(axis="y", alpha=0.3, linestyle="--")

        plt.tight_layout()
        plt.savefig(
            output_path / "sample_group_comparison.png",
            dpi=300,
            bbox_inches="tight",
            facecolor="white",
        )
        plt.close()

        sample_protease.to_csv(data_path / "sample_group_comparison_data.tsv", sep="\t")
        print(f"✓ Saved: sample_group_comparison.png")
        print(f"  └─ Data: plot_data/sample_group_comparison_data.tsv")

        if not frequency_df.empty:
            self.create_positional_heatmap(
                frequency_df,
                title="Positional Frequency - Overall",
                output_file=str(output_path / "positional_frequency_heatmap.png"),
            )

        substrate_counts = df["substrate_name"].value_counts().head(15)

        # Taller figure gives each horizontal bar/label more vertical room at
        # the larger font size below.
        fig, ax = plt.subplots(figsize=(12, 9), dpi=300)

        bars = ax.barh(
            range(len(substrate_counts)),
            substrate_counts.values,
            color="#F5B7B1",
            edgecolor="black",
            linewidth=1,
        )
        ax.set_yticks(range(len(substrate_counts)))
        ax.set_yticklabels(substrate_counts.index, fontsize=13)
        ax.tick_params(axis="x", labelsize=13)
        ax.set_xlabel("Number of Cleavages", fontsize=16, fontweight="bold")
        ax.set_title(
            "Top 15 Substrates by Cleavage Count",
            fontsize=19,
            fontweight="bold",
            pad=20,
        )
        ax.grid(axis="x", alpha=0.3, linestyle="--")
        ax.invert_yaxis()

        for i, bar in enumerate(bars):
            width = bar.get_width()
            ax.text(
                width,
                bar.get_y() + bar.get_height() / 2.0,
                f" {int(width)}",
                ha="left",
                va="center",
                fontsize=12,
                fontweight="bold",
            )

        plt.tight_layout()
        plt.savefig(
            output_path / "top_substrates.png",
            dpi=300,
            bbox_inches="tight",
            facecolor="white",
        )
        plt.close()

        substrate_counts_df = pd.DataFrame(
            {"substrate_name": substrate_counts.index, "count": substrate_counts.values}
        )
        substrate_counts_df.to_csv(
            data_path / "top_substrates_data.tsv", sep="\t", index=False
        )
        print(f"✓ Saved: top_substrates.png")
        print(f"  └─ Data: plot_data/top_substrates_data.tsv")

        print(f"✓ All summary statistics plots saved to: {output_dir}")

    def create_all_chord_diagrams(
        self, df: pd.DataFrame, output_dir: str, top_n_substrates: int = 15
    ):
        """
        Create chord diagrams for each sample group showing catalytic type connections
        """
        output_path = PathlibPath(output_dir)
        output_path.mkdir(exist_ok=True)

        print("\nGenerating chord diagrams for each sample group...")

        if "catalytic_type" not in df.columns:
            df = self.add_catalytic_type_annotation(df)

        for sample_group in df["sample_group"].unique():
            safe_name = sample_group.replace(" ", "_").replace("/", "_")
            output_file = output_path / f"chord_{safe_name}.png"
            self.create_chord_diagram(
                df, sample_group, str(output_file), top_n_substrates=top_n_substrates
            )

        print(f"✓ All chord diagrams saved to: {output_dir}")

    def create_catalytic_type_plots(self, df: pd.DataFrame, output_dir: str):
        """Create plots specific to catalytic type analysis and save TSV data"""
        output_path = PathlibPath(output_dir)
        data_path = output_path / "plot_data"
        fig, ax = plt.subplots(figsize=(10, 7), dpi=300)
        cat_counts = df["catalytic_type"].value_counts()
        colors = [
            self.get_catalytic_type_color_scheme().get(ct, "#95A5A6")
            for ct in cat_counts.index
        ]

        bars = ax.bar(
            range(len(cat_counts)),
            cat_counts.values,
            color=colors,
            edgecolor="black",
            linewidth=1,
        )
        ax.set_xticks(range(len(cat_counts)))
        ax.set_xticklabels(
            cat_counts.index, rotation=45, ha="right", fontsize=14, fontweight="bold"
        )
        ax.tick_params(axis="y", labelsize=13)
        ax.set_ylabel("Number of Cleavages", fontsize=16, fontweight="bold")
        ax.set_title(
            "Catalytic Type Distribution (A, C, S, M, T only)",
            fontsize=19,
            fontweight="bold",
            pad=20,
        )
        ax.grid(axis="y", alpha=0.3, linestyle="--")

        for bar in bars:
            height = bar.get_height()
            ax.text(
                bar.get_x() + bar.get_width() / 2.0,
                height,
                f"{int(height)}",
                ha="center",
                va="bottom",
                fontsize=12,
                fontweight="bold",
            )

        plt.tight_layout()
        plt.savefig(
            output_path / "catalytic_type_distribution.png",
            dpi=300,
            bbox_inches="tight",
        )
        plt.close()

        cat_counts_df = pd.DataFrame(
            {"catalytic_type": cat_counts.index, "count": cat_counts.values}
        )
        cat_counts_df.to_csv(
            data_path / "catalytic_type_distribution_data.tsv", sep="\t", index=False
        )
        print(f"✓ Saved: catalytic_type_distribution.png")
        print(f"  └─ Data: plot_data/catalytic_type_distribution_data.tsv")

        sample_cat = (
            df.groupby(["sample_group", "catalytic_type"]).size().unstack(fill_value=0)
        )

        # Widen with the number of sample groups so larger tick labels don't
        # crowd; the catalytic-type legend sits outside the axes.
        fig_width = max(12, 1.4 * len(sample_cat.index))
        fig, ax = plt.subplots(figsize=(fig_width, 7), dpi=300)
        colors = [
            self.get_catalytic_type_color_scheme().get(col, "#95A5A6")
            for col in sample_cat.columns
        ]

        sample_cat.plot(
            kind="bar",
            ax=ax,
            color=colors,
            edgecolor="black",
            linewidth=1,
            stacked=False,
        )
        ax.set_xlabel("Sample Group", fontsize=16, fontweight="bold")
        ax.set_ylabel("Number of Cleavages", fontsize=16, fontweight="bold")
        ax.set_title(
            "Catalytic Type Activity by Sample Group",
            fontsize=19,
            fontweight="bold",
            pad=20,
        )
        ax.tick_params(axis="y", labelsize=13)
        ax.legend(
            title="Catalytic Type",
            title_fontsize=14,
            fontsize=12,
            bbox_to_anchor=(1.05, 1),
            loc="upper left",
        )
        ax.set_xticklabels(
            sample_cat.index, rotation=45, ha="right", fontsize=14, fontweight="bold"
        )
        ax.grid(axis="y", alpha=0.3, linestyle="--")

        plt.tight_layout()
        plt.savefig(
            output_path / "catalytic_type_by_sample.png", dpi=300, bbox_inches="tight"
        )
        plt.close()

        sample_cat.to_csv(data_path / "catalytic_type_by_sample_data.tsv", sep="\t")
        print(f"✓ Saved: catalytic_type_by_sample.png")
        print(f"  └─ Data: plot_data/catalytic_type_by_sample_data.tsv")

    def generate_hierarchical_summary_report(
        self,
        df: pd.DataFrame,
        frequency_df: pd.DataFrame = None,
        parameters: dict = None,
    ) -> str:
        """Generate summary report with hierarchical catalytic type information

        ``parameters`` is an optional dict of the user-selected run parameters
        (input file, termini, top-N settings, full-confidence N, MEROPS data
        source). When provided, they are written into a RUN PARAMETERS section
        so the report is self-documenting and the run is reproducible.
        """
        report = []
        report.append("=" * 60)
        report.append("MEROPS Proteomics Analysis - Hierarchical Summary")
        report.append("Catalytic Types: A (Aspartic), C (Cysteine), S (Serine),")
        report.append("                 M (Metallo), T (Threonine)")
        report.append("All others (G, N, P, U) classified as Unknown")
        report.append("=" * 60)

        if parameters:
            termini_labels = {
                "both": "Both N- and C-terminal",
                "N": "N-terminal only",
                "C": "C-terminal only",
            }
            report.append("\n" + "-" * 60)
            report.append("RUN PARAMETERS (for reproducibility):")
            report.append("-" * 60)
            if parameters.get("timestamp"):
                report.append(f"Analysis run: {parameters['timestamp']}")
            if parameters.get("input_file"):
                report.append(f"Input file: {parameters['input_file']}")
            termini = parameters.get("termini")
            if termini is not None:
                report.append(
                    f"Termini analyzed: {termini_labels.get(termini, termini)}"
                )
            if parameters.get("top_families") is not None:
                report.append(
                    f"Top families per catalytic type: {parameters['top_families']}"
                )
            if parameters.get("top_substrates") is not None:
                report.append(f"Top substrates: {parameters['top_substrates']}")
            if parameters.get("full_confidence_n") is not None:
                report.append(
                    f"Full-confidence observation count: {parameters['full_confidence_n']}"
                )
            if parameters.get("merops_source"):
                report.append(f"MEROPS data source: {parameters['merops_source']}")

        report.append(f"\nTotal cleavages analyzed: {len(df)}")
        report.append(f"Sample groups: {df['sample_group'].nunique()}")
        report.append(f"Catalytic types identified: {df['catalytic_type'].nunique()}")
        report.append(
            f"Protease families identified: {df['protease_family'].nunique()}"
        )
        report.append(f"Unique substrates: {df['substrate_name'].nunique()}")

        if "prediction_confidence" in df.columns:
            avg_conf = df["prediction_confidence"].mean()
            report.append(f"Average prediction confidence: {avg_conf:.2f}")

        report.append("\n" + "-" * 60)
        report.append("CATALYTIC TYPE DISTRIBUTION:")
        report.append("-" * 60)
        cat_counts = df["catalytic_type"].value_counts()
        for cat_type, count in cat_counts.items():
            pct = (count / len(df)) * 100
            avg_conf = df[df["catalytic_type"] == cat_type][
                "prediction_confidence"
            ].mean()
            n_families = df[df["catalytic_type"] == cat_type][
                "protease_family"
            ].nunique()
            report.append(f"\n{cat_type}: {count} ({pct:.1f}%)")
            report.append(f"  Families: {n_families} | Avg Confidence: {avg_conf:.2f}")

            type_df = df[df["catalytic_type"] == cat_type]
            top_fams = type_df["protease_family"].value_counts().head(3)
            report.append("  Top families:")
            for fam, fam_count in top_fams.items():
                report.append(f"    - {fam}: {fam_count}")

        if frequency_df is not None and not frequency_df.empty:
            report.append("\n" + "-" * 60)
            report.append("CLEAVAGE MOTIF ANALYSIS:")
            report.append("-" * 60)
            positions = [
                "P4",
                "P3",
                "P2",
                "P1",
                "P1_prime",
                "P2_prime",
                "P3_prime",
                "P4_prime",
            ]
            for pos in positions:
                pos_data = frequency_df[frequency_df["position"] == pos].nlargest(
                    3, "frequency"
                )
                if not pos_data.empty:
                    report.append(f"\n{pos}:")
                    for _, row in pos_data.iterrows():
                        report.append(
                            f"  {row['amino_acid']}: {row['frequency'] * 100:.1f}% ({row['count']} occurrences)"
                        )

        return "\n".join(report)


def merops_cache_status():
    """
    Report the status of the unified MEROPS cache (``merops_data.pkl``).

    Returns a dict with:
      - ``exists``: bool, whether a usable pkl was found
      - ``path``: str or None, the path that will be used
      - ``mtime``: float or None, last-modified epoch seconds
      - ``source``: "app-data" | "bundled" | None
      - ``version``: cache format version (0 if unreadable, 1 = legacy)
      - ``n_families`` / ``n_proteases``: entry counts (0 if that section is absent)
      - ``has_family`` / ``has_protease``: whether each scoring system is covered
      - ``scoring_systems``: list of supported scoring systems
    """
    missing = {
        "exists": False,
        "path": None,
        "mtime": None,
        "source": None,
        "version": 0,
        "n_families": 0,
        "n_proteases": 0,
        "has_family": False,
        "has_protease": False,
        "has_substrate": False,
        "n_substrate_sites": 0,
        "scoring_systems": [],
    }

    for path, source in merops_cache_candidates():
        if not os.path.exists(path):
            continue

        cached = read_merops_cache(path) or {}
        family = cached.get("family") or {}
        protease = cached.get("protease") or {}
        substrate = cached.get("substrate") or {}
        n_sites = len(substrate.get("rows", [])) if isinstance(substrate, dict) else 0

        # The legacy standalone protease pickle still counts as coverage for
        # the Samorodnitsky system.
        if not protease:
            legacy = str(get_app_data_dir() / MEROPS_LEGACY_PROTEASE_FILENAME)
            if os.path.exists(legacy):
                protease = (read_merops_cache(legacy) or {}).get("protease") or {}

        scoring_systems = []
        if family:
            scoring_systems.append("meropy")
        if protease:
            scoring_systems.append("samorodnitsky")

        return {
            "exists": bool(family or protease),
            "path": path,
            "mtime": os.path.getmtime(path),
            "source": source,
            "version": cached.get("version", 0),
            "n_families": len(family),
            "n_proteases": len(protease),
            "has_family": bool(family),
            "has_protease": bool(protease),
            "has_substrate": n_sites > 0,
            "n_substrate_sites": n_sites,
            "scoring_systems": scoring_systems,
        }

    return missing


def _download_and_cache_impl():
    """
    Download MEROPS substrate data, parse it at both the family and the
    specific-protease level, and write a single unified ``merops_data.pkl``
    to the writable app-data cache. The resulting file serves *both* scoring
    systems, so no raw text file needs to sit next to the executable.

    Returns ``(pkl_path, n_families, n_proteases)``. Raises RuntimeError on
    failure.
    """
    analyzer = MeropsAnalyzer(use_local_data=False)

    cleavage_text = analyzer.download_merops_substrate_data(save_to_file=False)
    if not cleavage_text:
        raise RuntimeError("Could not download MEROPS data from any known URL.")

    specificity_data = analyzer.parse_merops_cleavage_data(cleavage_text)
    if not specificity_data or len(specificity_data) == 0:
        raise RuntimeError(
            "Downloaded MEROPS data did not contain usable specificity information."
        )

    protease_data = analyzer.parse_merops_protease_data(cleavage_text)
    if not protease_data:
        raise RuntimeError(
            "Downloaded MEROPS data did not contain usable protease-level "
            "specificity information."
        )

    substrate_df = parse_merops_substrate_cleavages(
        cleavage_text, aa_3to1=analyzer.aa_3to1
    )

    pkl_path = write_merops_cache(
        family_data=specificity_data,
        protease_data=protease_data,
        substrate_data=substrate_df,
    )

    print(f"✓ Saved parsed MEROPS data to {pkl_path}")
    print(f"✓ {len(specificity_data)} protease families with specificity data")
    print(f"✓ {len(protease_data)} specific proteases with specificity data")
    print(
        f"✓ {len(substrate_df)} substrate cleavage sites for "
        f"{substrate_df['substrate_acc'].nunique()} substrates (Target Protein tab)"
    )
    print("✓ This single file serves both scoring systems and the Target Protein tab")

    return pkl_path, len(specificity_data), len(protease_data)


def download_and_cache_merops_data(log=print):
    """
    Download and cache MEROPS data, optionally routing progress through a
    ``log`` callback (e.g. the GUI log queue).
    Returns ``(pkl_path, n_families, n_proteases)``.
    """
    if log is print:
        return _download_and_cache_impl()

    with contextlib.redirect_stdout(_LogStream(log)):
        return _download_and_cache_impl()


def get_user_parameters():
    """
    Interactive function to get analysis parameters from user
    """
    print("\n" + "=" * 60)
    print("ANALYSIS PARAMETERS")
    print("=" * 60)

    while True:
        try:
            top_families = input(
                "\nTop N families to show per catalytic type [default: 4]: "
            ).strip()
            if top_families == "":
                top_families = 4
                break
            top_families = int(top_families)
            if top_families > 0:
                break
            print("Please enter a positive number.")
        except ValueError:
            print("Invalid input. Please enter a number.")

    while True:
        try:
            top_substrates = input(
                "Top N substrates to display [default: 25]: "
            ).strip()
            if top_substrates == "":
                top_substrates = 25
                break
            top_substrates = int(top_substrates)
            if top_substrates > 0:
                break
            print("Please enter a positive number.")
        except ValueError:
            print("Invalid input. Please enter a number.")

    termini_options = {"1": "both", "2": "N", "3": "C"}
    termini_labels = {
        "both": "Both N- and C-terminal",
        "N": "N-terminal only",
        "C": "C-terminal only",
    }
    while True:
        choice = input(
            "\nWhich termini to analyze?\n"
            "  1) Both N- and C-terminal (default)\n"
            "  2) N-terminal only\n"
            "  3) C-terminal only\n"
            "Selection [default: 1]: "
        ).strip()
        if choice == "":
            termini = "both"
            break
        if choice in termini_options:
            termini = termini_options[choice]
            break
        print("Please enter 1, 2, or 3.")

    while True:
        try:
            full_confidence_n = input(
                "\nFull-confidence observation count (Recommended: 1000): "
            ).strip()
            if full_confidence_n == "":
                full_confidence_n = 1000
                break
            full_confidence_n = int(full_confidence_n)
            if full_confidence_n > 0:
                break
            print("Please enter a positive number.")
        except ValueError:
            print("Invalid input. Please enter a number.")

    print(f"\n✓ Using parameters:")
    print(f"  - Top families per type: {top_families}")
    print(f"  - Top substrates: {top_substrates}")
    print(f"  - Termini analyzed: {termini_labels[termini]}")
    print(f"  - Full-confidence N: {full_confidence_n}")
    print("=" * 60 + "\n")

    return top_families, top_substrates, termini, full_confidence_n


def run_analysis(
    input_file,
    output_dir_name="merops_output",
    top_families=3,
    top_substrates=10,
    termini="both",
    full_confidence_n=1000,
    scoring_system="meropy",
    log=print,
):
    """
    Complete MEROPS analysis workflow with hierarchical visualization.

    Parameters are passed in directly (no blocking ``input()`` prompts), so
    this function can be called from the CLI, the GUI, or any other caller.
    Progress is reported via ``print()`` throughout the pipeline; pass a
    ``log`` callback (e.g. a GUI log-widget appender) to redirect that
    output instead of printing to stdout.

    ``full_confidence_n`` sets the observation count at which a protease family
    reaches full confidence in the weighting (recommended: 1000); it only
    affects the ``"meropy"`` scoring system.

    ``scoring_system`` selects how proteases are assigned to cleavages:
    ``"meropy"`` (frequency-based, the default) or ``"samorodnitsky"``
    (z-score + IQR outlier, doi:10.1186/s12931-024-02933-9).
    """
    if log is print:
        # Default case (CLI): no redirection needed, avoids the overhead
        # (and, since `print` itself writes to `sys.stdout`, the infinite
        # recursion) of routing stdout through a stream that calls `print`.
        return _run_analysis_impl(
            input_file,
            output_dir_name,
            top_families,
            top_substrates,
            termini,
            full_confidence_n,
            scoring_system,
        )

    with contextlib.redirect_stdout(_LogStream(log)):
        return _run_analysis_impl(
            input_file,
            output_dir_name,
            top_families,
            top_substrates,
            termini,
            full_confidence_n,
            scoring_system,
        )


def _run_analysis_impl(
    input_file,
    output_dir_name,
    top_families,
    top_substrates,
    termini,
    full_confidence_n=1000,
    scoring_system="meropy",
):
    output_dir = PathlibPath(output_dir_name)
    output_dir.mkdir(exist_ok=True)

    print("=" * 80)
    print("MEROPS Proteomics Analysis Pipeline")
    print("Catalytic Types: A, C, G, M, S, T (N/P/U/X grouped as Mixed/Unknown)")
    print("=" * 80)
    print(f"\nInput file: {input_file}")
    print(f"Output directory: {output_dir}")
    print()

    print("Initializing MEROPS analyzer...")
    analyzer = MeropsAnalyzer()
    analyzer.termini = termini
    analyzer.full_confidence_n = full_confidence_n
    analyzer.scoring_system = scoring_system
    if scoring_system == "samorodnitsky":
        print("✓ MEROPS data loaded (scoring: Samorodnitsky z-score + IQR)")
    else:
        print(
            f"✓ MEROPS data loaded (scoring: meroPy, "
            f"full-confidence N = {full_confidence_n})"
        )

    print(f"\nLoading data from {input_file}...")
    df = analyzer.load_proteomics_data(input_file)

    if df.empty:
        print("❌ Error: Could not load data. Check file format.")
        return

    print(f"✓ Loaded {len(df)} peptides")
    print(f"  Sample groups: {', '.join(df['sample_group'].unique())}")
    print(f"  Unique proteins: {df['protein_id'].nunique()}")

    print("\nProcessing cleavage sites and extracting motifs...")
    cleavage_df, frequency_df = analyzer.process_cleavage_sites(df)
    print(f"✓ Processed {len(cleavage_df)} cleavage sites")

    print("\nCalculating consensus motif...")
    consensus = analyzer.get_consensus_motif(cleavage_df)
    print(f"✓ Overall consensus: {consensus}")

    print("\nAnalyzing by sample group...")
    group_results = analyzer.analyze_by_sample_group(df)

    for group, results in group_results.items():
        print(f"  {group}:")
        print(f"    - Peptides: {results['n_peptides']}")
        print(f"    - Consensus: {results['consensus_motif']}")

    print("\nAnnotating with MEROPS protease families...")
    df_annotated = analyzer.annotate_with_protease_families(cleavage_df)

    df_annotated = analyzer.add_catalytic_type_annotation(df_annotated)

    print(f"✓ Identified {df_annotated['protease_family'].nunique()} protease families")
    print(f"✓ Grouped into {df_annotated['catalytic_type'].nunique()} catalytic types")

    print("\n  Catalytic type distribution:")
    cat_type_dist = df_annotated["catalytic_type"].value_counts()
    for cat_type, count in cat_type_dist.items():
        avg_conf = df_annotated[df_annotated["catalytic_type"] == cat_type][
            "prediction_confidence"
        ].mean()
        print(
            f"    {cat_type}: {count} ({count / len(df_annotated) * 100:.1f}%) - Avg confidence: {avg_conf:.2f}"
        )

    print("\n  Top families per catalytic type:")
    top_families_dict = analyzer.get_top_families_per_type(
        df_annotated, top_n=top_families
    )
    for cat_type, families in top_families_dict.items():
        print(f"    {cat_type}:")
        for fam in families:
            fam_count = len(df_annotated[df_annotated["protease_family"] == fam])
            print(f"      - {fam}: {fam_count}")

    print("\nGenerating hierarchical Sankey diagram...")
    sankey_prefix = output_dir / "hierarchical_sankey"
    fig, df_final = analyzer.create_hierarchical_sankey(
        df_annotated,
        str(sankey_prefix),
        top_n_families=top_families,
        top_n_substrates=top_substrates,
    )

    print("\nGenerating simplified catalytic type Sankey...")
    simple_sankey_prefix = output_dir / "catalytic_type_sankey"
    analyzer.create_simple_catalytic_sankey(
        df_annotated, str(simple_sankey_prefix), top_n_substrates=top_substrates
    )

    print("\nGenerating chord diagrams...")
    chord_dir = output_dir / "chord_diagrams"
    analyzer.create_all_chord_diagrams(
        df_annotated, str(chord_dir), top_n_substrates=top_substrates
    )

    print("\nGenerating summary statistics plots...")
    stats_dir = output_dir / "summary_statistics"
    analyzer.create_summary_statistics_plots(df_annotated, frequency_df, str(stats_dir))

    analyzer.create_catalytic_type_plots(df_annotated, str(stats_dir))

    if analyzer.scoring_system == "samorodnitsky":
        print("\nGenerating Samorodnitsky z-score panel plot...")
        analyzer.create_samorodnitsky_zscore_panels(
            df_annotated,
            str(output_dir / "samorodnitsky_zscore_panels.png"),
        )

    print("\nSaving results...")

    cleavage_file = output_dir / "cleavage_analysis.csv"
    df_final.to_csv(cleavage_file, index=False)
    print(f"✓ {cleavage_file}")

    frequency_file = output_dir / "amino_acid_frequencies.csv"
    frequency_df.to_csv(frequency_file, index=False)
    print(f"✓ {frequency_file}")

    group_summary_file = output_dir / "sample_group_summary.csv"
    group_summary = []
    for group, results in group_results.items():
        group_summary.append(
            {
                "sample_group": group,
                "n_peptides": results["n_peptides"],
                "consensus_motif": results["consensus_motif"],
            }
        )
    pd.DataFrame(group_summary).to_csv(group_summary_file, index=False)
    print(f"✓ {group_summary_file}")

    cat_type_summary_file = output_dir / "catalytic_type_summary.csv"
    cat_type_summary = (
        df_final.groupby("catalytic_type")
        .agg(
            {
                "peptide_sequence": "count",
                "protease_family": "nunique",
                "substrate_name": "nunique",
                "prediction_confidence": "mean",
            }
        )
        .reset_index()
    )
    cat_type_summary.columns = [
        "catalytic_type",
        "n_cleavages",
        "n_families",
        "n_substrates",
        "avg_confidence",
    ]
    cat_type_summary = cat_type_summary.sort_values("n_cleavages", ascending=False)
    cat_type_summary.to_csv(cat_type_summary_file, index=False)
    print(f"✓ {cat_type_summary_file}")

    family_summary_file = output_dir / "protease_family_summary.csv"
    family_summary = (
        df_final.groupby(["catalytic_type", "protease_family"])
        .agg(
            {
                "peptide_sequence": "count",
                "substrate_name": "nunique",
                "prediction_confidence": "mean",
            }
        )
        .reset_index()
    )
    family_summary.columns = [
        "catalytic_type",
        "protease_family",
        "n_cleavages",
        "n_substrates",
        "avg_confidence",
    ]
    family_summary = family_summary.sort_values(
        ["catalytic_type", "n_cleavages"], ascending=[True, False]
    )
    family_summary.to_csv(family_summary_file, index=False)
    print(f"✓ {family_summary_file}")

    report_file = output_dir / "analysis_report.txt"
    merops_status = merops_cache_status()
    if merops_status["exists"]:
        merops_source = f"{merops_status['source']} cache ({merops_status['path']})"
        merops_source += (
            f", {merops_status['n_families']} families"
            f"/{merops_status['n_proteases']} proteases"
        )
        if merops_status["mtime"]:
            merops_source += f", updated {time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(merops_status['mtime']))}"
    else:
        merops_source = "downloaded live / built-in fallback (no local cache found)"
    run_parameters = {
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S %Z"),
        "input_file": str(input_file),
        "termini": termini,
        "top_families": top_families,
        "top_substrates": top_substrates,
        "full_confidence_n": full_confidence_n,
        "merops_source": merops_source,
    }
    report = analyzer.generate_hierarchical_summary_report(
        df_final, frequency_df, parameters=run_parameters
    )
    with open(report_file, "w") as f:
        f.write(report)
    print(f"✓ {report_file}")

    print("\nGenerating group-specific visualizations...")
    analyzer.create_group_specific_plots(df, str(output_dir))

    print("\n" + "=" * 80)
    print(report)
    print("=" * 80)

    print("\n✅ Analysis complete!")
    print(f"\nAll results saved to: {output_dir.absolute()}")
    print("\nGenerated files:")
    print("  📊 hierarchical_sankey_diagram.html - 4-level hierarchical Sankey")
    print("  📊 catalytic_type_sankey_diagram.html - Simplified 2-level Sankey")
    print("  📊 chord_diagrams/ - Chord diagrams per sample group")
    print("  📊 summary_statistics/ - Statistical plots including:")
    print("      • catalytic_type_distribution.png")
    print("      • catalytic_type_by_sample.png")
    print("      • protease_family_distribution.png")
    print("      • positional_frequency_heatmap.png")
    print("      • top_substrates.png")
    print("  📊 summary_statistics/plot_data/ - TSV data files for plot reproduction:")
    print("      • catalytic_type_distribution_data.tsv")
    print("      • catalytic_type_by_sample_data.tsv")
    print("      • protease_family_distribution_data.tsv")
    print("      • positional_frequency_heatmap_data.tsv")
    print("      • top_substrates_data.tsv")
    print("      • sample_group_comparison_data.tsv")
    print("  📄 cleavage_analysis.csv - Full results with catalytic types")
    print("  📄 catalytic_type_summary.csv - Summary by catalytic type (A,C,S,M,T)")
    print("  📄 protease_family_summary.csv - Families grouped by type")
    print("  📄 analysis_report.txt - Hierarchical report")
    print()

    # Returned so callers (e.g. the GUI's Target Protein tab) can reuse the
    # annotated per-cleavage table without re-reading cleavage_analysis.csv.
    return df_final


if __name__ == "__main__":
    import argparse
    import multiprocessing

    # See meropy_gui.py: prevents a spawned child process from re-running the
    # frozen executable's entry point in packaged builds.
    multiprocessing.freeze_support()

    parser = argparse.ArgumentParser(
        description="MeroPy - MEROPS Proteomics Analysis Tool v2.2\nFiltered Catalytic Type Analysis with Data Export",
        formatter_class=argparse.RawTextHelpFormatter,
        epilog="""
Input file should contain columns:
  - sample_group
  - protein_id
  - peptide_sequence (1-letter amino acid codes)
  - protein_sequence (1-letter amino acid codes)
  - substrate_name (optional)

Features:
  • Interactive threshold selection at runtime
  • Filtered catalytic types: A (Aspartic), C (Cysteine),
    S (Serine), M (Metallo), T (Threonine)
  • All others (G, N, P, U) classified as 'Unknown' (gray)
  • Family nodes color-matched to their catalytic type
  • MEROPS 3-letter codes converted automatically
  • TSV data files saved for all plots (plot reproduction)

Example:
  python MeroPy.py -i peptide_list_for_merops.tsv -o my_custom_output_dir
""",
    )

    parser.add_argument(
        "-i",
        "--input",
        required=True,
        dest="input_file",
        help="Input TSV/CSV file containing proteomics data",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="merops_output",
        dest="output_dir",
        help="Output directory for all generated files (default: merops_output)",
    )

    if len(sys.argv) == 1:
        parser.print_help(sys.stderr)
        sys.exit(1)

    args = parser.parse_args()

    if not os.path.exists(args.input_file):
        print(f"❌ Error: File not found: {args.input_file}")
        sys.exit(1)

    top_families, top_substrates, termini, full_confidence_n = get_user_parameters()

    try:
        run_analysis(
            args.input_file,
            args.output_dir,
            top_families=top_families,
            top_substrates=top_substrates,
            termini=termini,
            full_confidence_n=full_confidence_n,
        )
    except Exception as e:
        print(f"\n❌ Error during analysis: {e}")
        import traceback

        traceback.print_exc()
        sys.exit(1)
