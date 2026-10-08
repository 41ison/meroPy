"""
Target-protein cleavage mapping: GUI-independent data model and plotting.

A cleavage site is identified by its P1 residue number ``pos`` (1-based);
the scissile bond lies between residues ``pos`` and ``pos + 1``.

Sources
-------
* MEROPS substrate records (``meroPy.load_substrate_cleavages``), keyed by
  UniProt accession.
* User peptidomics data: each peptide terminus is an inferred cleavage
  (``MeropsAnalyzer.process_cleavage_sites`` output), optionally enriched
  with the protease-family prediction from a completed analysis run.
"""

from dataclasses import dataclass, field, asdict
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import meroPy

AA_1TO3 = {
    "A": "Ala",
    "R": "Arg",
    "N": "Asn",
    "D": "Asp",
    "C": "Cys",
    "Q": "Gln",
    "E": "Glu",
    "G": "Gly",
    "H": "His",
    "I": "Ile",
    "L": "Leu",
    "K": "Lys",
    "M": "Met",
    "F": "Phe",
    "P": "Pro",
    "S": "Ser",
    "T": "Thr",
    "W": "Trp",
    "Y": "Tyr",
    "V": "Val",
    "U": "Sec",
    "O": "Pyl",
    "X": "Xaa",
}

USER_SITE_TYPE = "User (unassigned)"
USER_SITE_COLOR = "#2C3E50"

CLEAVAGE_TYPES = (
    "physiological",
    "non-physiological",
    "pathological",
    "theoretical",
    "synthetic",
)


@dataclass
class CleavageSite:
    pos: int
    source: str  # "merops" | "user"
    catalytic_type: str = "Unknown"
    peptidase_code: str = ""
    peptidase_name: str = ""
    family: str = ""
    motif: str = ""  # P4..P4' (8 chars) from MEROPS or the sequence
    evidence: str = ""
    cleavage_type: str = ""
    reference: str = ""
    ref_id: str = ""
    organism: str = ""
    # user-data fields
    sample_group: str = ""
    terminus: str = ""
    peptides: List[str] = field(default_factory=list)
    count: int = 1
    predicted_family: str = ""
    confidence: Optional[float] = None
    # comparison
    status: str = ""  # "known" | "novel" | "observed" | "not observed"
    note: str = ""

    def to_row(self) -> dict:
        d = asdict(self)
        d["peptides"] = ";".join(self.peptides)
        return d


# ----------------------------------------------------------------------
# Motifs and labels
# ----------------------------------------------------------------------
def motif_from_sequence(seq: str, pos: int, flank: int = 4) -> str:
    """P4..P1 | P1'..P4' around the bond after residue ``pos`` (1-based);
    positions beyond the termini are shown as ``-``."""
    if not seq:
        return ""
    left = seq[max(0, pos - flank) : pos]
    right = seq[pos : pos + flank]
    left = "-" * (flank - len(left)) + left
    right = right + "-" * (flank - len(right))
    return left + right


def bond_label(seq: Optional[str], pos: int, motif: str = "") -> str:
    """``Arg145 ↓ Ser146`` using the sequence when available, otherwise the
    MEROPS motif."""
    p1 = p1p = "?"
    if seq and 1 <= pos <= len(seq):
        p1 = AA_1TO3.get(seq[pos - 1].upper(), seq[pos - 1])
        if pos < len(seq):
            p1p = AA_1TO3.get(seq[pos].upper(), seq[pos])
    elif motif and len(motif) >= 5:
        p1 = AA_1TO3.get(motif[3], motif[3])
        p1p = AA_1TO3.get(motif[4], motif[4])
    return f"{p1}{pos} \u2193 {p1p}{pos + 1}"


def format_motif(motif: str) -> str:
    if not motif or len(motif) < 8:
        return motif or ""
    return f"{motif[:4]}\u2193{motif[4:]}"


# ----------------------------------------------------------------------
# Building sites
# ----------------------------------------------------------------------
def merops_sites_for(
    acc: str, substrate_df: pd.DataFrame, sequence: Optional[str] = None
) -> List[CleavageSite]:
    """All MEROPS records for ``acc`` as ``CleavageSite`` objects. When a
    sequence is given, positions whose P1 residue disagrees with the
    sequence are flagged in ``note`` (isoform / numbering differences)."""
    if substrate_df is None or substrate_df.empty:
        return []
    acc = acc.split("-")[0]
    sub = substrate_df[substrate_df["substrate_acc"] == acc]
    sites = []
    for r in sub.itertuples(index=False):
        note = ""
        if sequence:
            pos = int(r.p1_pos)
            if pos > len(sequence):
                note = f"position {pos} beyond sequence length {len(sequence)}"
            elif r.site_motif and r.site_motif[3] not in ("-", "X"):
                if sequence[pos - 1].upper() != r.site_motif[3]:
                    note = (
                        f"MEROPS P1={r.site_motif[3]} but sequence has "
                        f"{sequence[pos - 1]} at {pos} (isoform/numbering?)"
                    )
        sites.append(
            CleavageSite(
                pos=int(r.p1_pos),
                source="merops",
                catalytic_type=r.catalytic_type,
                peptidase_code=r.peptidase_code,
                peptidase_name=r.peptidase_name,
                family=r.family,
                motif=r.site_motif,
                evidence=r.evidence,
                cleavage_type=r.cleavage_type,
                reference=r.reference,
                ref_id=r.ref_id,
                organism=r.organism,
                note=note,
            )
        )
    sites.sort(key=lambda s: (s.pos, s.peptidase_code))
    return sites


def user_sites_for(
    protein_id: str,
    cleavage_df: pd.DataFrame,
    sequence: str,
    results_df: Optional[pd.DataFrame] = None,
) -> List[CleavageSite]:
    """
    Inferred cleavage sites for one protein from ``process_cleavage_sites``
    output. Protein N-terminus (pos 0) and C-terminus (pos == length) are
    not cleavages and are dropped. Identical (pos, terminus, sample_group)
    records are aggregated with a count and the list of peptides.

    If ``results_df`` (the annotated output of a completed run) is given,
    sites are coloured by predicted catalytic type and carry the predicted
    family and confidence.
    """
    if cleavage_df is None or cleavage_df.empty:
        return []
    sub = cleavage_df[cleavage_df["protein_id"] == protein_id]
    if sub.empty:
        return []

    pred_lookup: Dict[Tuple, Tuple[str, str, Optional[float]]] = {}
    if results_df is not None and not results_df.empty:
        res = results_df[results_df["protein_id"] == protein_id]
        for r in res.itertuples(index=False):
            pos = int(
                r.n_term_cleavage_pos if r.terminus == "N" else r.c_term_cleavage_pos
            )
            key = (pos, r.terminus, r.sample_group)
            pred_lookup.setdefault(
                key,
                (
                    getattr(r, "catalytic_type", "Unknown"),
                    getattr(r, "protease_family", ""),
                    getattr(r, "prediction_confidence", None),
                ),
            )

    length = len(sequence) if sequence else None
    agg: Dict[Tuple, CleavageSite] = {}
    for r in sub.itertuples(index=False):
        pos = int(r.n_term_cleavage_pos if r.terminus == "N" else r.c_term_cleavage_pos)
        if pos <= 0 or (length and pos >= length):
            continue
        key = (pos, r.terminus, r.sample_group)
        site = agg.get(key)
        if site is None:
            ct, fam, conf = pred_lookup.get(key, (USER_SITE_TYPE, "", None))
            site = CleavageSite(
                pos=pos,
                source="user",
                catalytic_type=ct or USER_SITE_TYPE,
                family=fam or "",
                predicted_family=fam or "",
                confidence=None if conf is None or pd.isna(conf) else float(conf),
                motif=motif_from_sequence(sequence, pos) if sequence else "",
                sample_group=str(r.sample_group),
                terminus=r.terminus,
                peptides=[],
                count=0,
            )
            agg[key] = site
        site.count += 1
        if r.peptide_sequence not in site.peptides:
            site.peptides.append(r.peptide_sequence)

    sites = list(agg.values())
    sites.sort(key=lambda s: (s.pos, s.sample_group, s.terminus))
    return sites


def compare_sites(
    user_sites: List[CleavageSite], merops_sites: List[CleavageSite], tolerance: int = 0
) -> None:
    """Tag user sites ``known``/``novel`` and MEROPS sites
    ``observed``/``not observed`` in place (match within ``tolerance``
    residues)."""
    m_pos = np.array(sorted({s.pos for s in merops_sites}), dtype=int)
    u_pos = np.array(sorted({s.pos for s in user_sites}), dtype=int)

    def near(pos, arr):
        if arr.size == 0:
            return False
        return bool(np.min(np.abs(arr - pos)) <= tolerance)

    for s in user_sites:
        s.status = "known" if near(s.pos, m_pos) else "novel"
    for s in merops_sites:
        s.status = "observed" if near(s.pos, u_pos) else "not observed"


def filter_sites(
    sites: Iterable[CleavageSite],
    catalytic_types: Optional[Sequence[str]] = None,
    cleavage_types: Optional[Sequence[str]] = None,
    sample_groups: Optional[Sequence[str]] = None,
) -> List[CleavageSite]:
    out = []
    for s in sites:
        if catalytic_types is not None and s.catalytic_type not in catalytic_types:
            continue
        if (
            s.source == "merops"
            and cleavage_types is not None
            and s.cleavage_type not in cleavage_types
        ):
            continue
        if (
            s.source == "user"
            and sample_groups is not None
            and s.sample_group not in sample_groups
        ):
            continue
        out.append(s)
    return out


def sites_to_dataframe(
    sites: Iterable[CleavageSite], sequence: Optional[str] = None
) -> pd.DataFrame:
    rows = []
    for s in sites:
        row = s.to_row()
        row["bond"] = bond_label(sequence, s.pos, s.motif)
        rows.append(row)
    cols = [
        "pos",
        "bond",
        "source",
        "status",
        "catalytic_type",
        "family",
        "peptidase_code",
        "peptidase_name",
        "motif",
        "evidence",
        "cleavage_type",
        "reference",
        "ref_id",
        "organism",
        "sample_group",
        "terminus",
        "peptides",
        "count",
        "predicted_family",
        "confidence",
        "note",
    ]
    df = pd.DataFrame(rows)
    if df.empty:
        return pd.DataFrame(columns=cols)
    return df[cols]


# ----------------------------------------------------------------------
# Tooltip text
# ----------------------------------------------------------------------
def tooltip_text(site: CleavageSite, sequence: Optional[str]) -> str:
    lines = [bond_label(sequence, site.pos, site.motif)]
    motif = site.motif or (motif_from_sequence(sequence, site.pos) if sequence else "")
    if motif:
        lines.append(f"P4-P4': {format_motif(motif)}")
    if site.source == "merops":
        name = site.peptidase_name or "?"
        lines.append(f"{name} [{site.peptidase_code}] - {site.catalytic_type}")
        ev = ", ".join(x for x in (site.evidence, site.cleavage_type) if x)
        if ev:
            lines.append(f"Evidence: {ev}")
        if site.reference:
            ref = site.reference + (f" [{site.ref_id}]" if site.ref_id else "")
            lines.append(f"Ref: {ref}")
        if site.status:
            lines.append(
                f"In user data: {'yes' if site.status == 'observed' else 'no'}"
            )
    else:
        lines.append(f"User data - {site.sample_group} ({site.terminus}-terminus)")
        lines.append(f"Peptides: {site.count} ({len(site.peptides)} distinct)")
        if site.predicted_family:
            conf = f" ({site.confidence:.2f})" if site.confidence is not None else ""
            lines.append(
                f"Predicted: {site.predicted_family}{conf} - {site.catalytic_type}"
            )
        if site.status:
            lines.append(f"MEROPS: {'reported' if site.status == 'known' else 'novel'}")
    if site.note:
        lines.append(f"Note: {site.note}")
    return "\n".join(lines)


# ----------------------------------------------------------------------
# Plot
# ----------------------------------------------------------------------
def catalytic_colors() -> Dict[str, str]:
    colors = dict(meroPy.MeropsAnalyzer.get_catalytic_type_color_scheme(None))
    colors[USER_SITE_TYPE] = USER_SITE_COLOR
    return colors


def build_sequence_map(
    ax,
    seq_len: int,
    merops_sites: Sequence[CleavageSite] = (),
    user_sites: Sequence[CleavageSite] = (),
    title: str = "",
    sequence: Optional[str] = None,
) -> List[Tuple[object, CleavageSite]]:
    """
    Draw the 1-D map on ``ax``. MEROPS pins go above the backbone, user
    pins below (so Comparative mode keeps the two sources separable by
    position and marker rather than by colour). Returns ``[(artist, site)]``
    for hover lookup.
    """
    colors = catalytic_colors()
    ax.clear()
    artists: List[Tuple[object, CleavageSite]] = []

    backbone_y = 0.0
    bar_h = 0.18
    ax.add_patch(
        __import__("matplotlib.patches", fromlist=["Rectangle"]).Rectangle(
            (0.5, backbone_y - bar_h / 2),
            seq_len,
            bar_h,
            facecolor="#D5D8DC",
            edgecolor="#7B7D7D",
            linewidth=0.8,
            zorder=1,
        )
    )

    def draw_group(sites, direction, marker):
        # Stack pins sharing the same position so they remain hoverable.
        by_pos: Dict[int, List[CleavageSite]] = {}
        for s in sites:
            by_pos.setdefault(s.pos, []).append(s)
        for pos, group in by_pos.items():
            x = pos + 0.5
            for i, s in enumerate(group):
                tip = direction * (0.45 + 0.22 * i)
                ax.plot(
                    [x, x],
                    [backbone_y + direction * bar_h / 2, tip],
                    color=colors.get(s.catalytic_type, "#95A5A6"),
                    linewidth=0.9,
                    alpha=0.8,
                    zorder=2,
                )
                (art,) = ax.plot(
                    [x],
                    [tip],
                    marker=marker,
                    markersize=7,
                    markerfacecolor=colors.get(s.catalytic_type, "#95A5A6"),
                    markeredgecolor="black"
                    if s.status in ("known", "observed")
                    else "none",
                    markeredgewidth=0.9,
                    linestyle="none",
                    zorder=3,
                    picker=5,
                )
                artists.append((art, s))

    draw_group(merops_sites, +1, "o")
    draw_group(user_sites, -1, "v")

    max_up = 1 + 0.22 * max(
        [
            sum(1 for s in merops_sites if s.pos == p)
            for p in {s.pos for s in merops_sites}
        ]
        or [1]
    )
    max_dn = 1 + 0.22 * max(
        [sum(1 for s in user_sites if s.pos == p) for p in {s.pos for s in user_sites}]
        or [1]
    )
    ax.set_xlim(0, seq_len + 1)
    ax.set_ylim(-max_dn if user_sites else -0.5, max_up if merops_sites else 0.5)
    ax.set_yticks([])
    for side in ("left", "right", "top"):
        ax.spines[side].set_visible(False)
    ax.set_xlabel("Residue")
    ax.text(
        0.5, backbone_y, "N", ha="right", va="center", fontsize=8, fontweight="bold"
    )
    ax.text(
        seq_len + 0.5,
        backbone_y,
        "C",
        ha="left",
        va="center",
        fontsize=8,
        fontweight="bold",
    )
    if title:
        ax.set_title(title, fontsize=10)

    present = [
        t
        for t in meroPy.CATALYTIC_TYPE_ORDER + (USER_SITE_TYPE,)
        if any(s.catalytic_type == t for s in list(merops_sites) + list(user_sites))
    ]
    handles = [
        Line2D(
            [0],
            [0],
            marker="s",
            linestyle="none",
            markersize=7,
            markerfacecolor=colors[t],
            markeredgecolor="none",
            label=t,
        )
        for t in present
    ]
    if merops_sites:
        handles.append(
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="none",
                markersize=6,
                markerfacecolor="#999",
                markeredgecolor="none",
                label="MEROPS (above)",
            )
        )
    if user_sites:
        handles.append(
            Line2D(
                [0],
                [0],
                marker="v",
                linestyle="none",
                markersize=6,
                markerfacecolor="#999",
                markeredgecolor="none",
                label="User data (below)",
            )
        )
    if merops_sites and user_sites:
        handles.append(
            Line2D(
                [0],
                [0],
                marker="o",
                linestyle="none",
                markersize=6,
                markerfacecolor="white",
                markeredgecolor="black",
                label="Matched",
            )
        )
    if handles:
        ax.legend(
            handles=handles,
            loc="upper center",
            bbox_to_anchor=(0.5, -0.34),
            ncol=min(4, len(handles)),
            fontsize=7,
            frameon=False,
        )
    return artists
