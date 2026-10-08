import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

import meroPy  # noqa: E402
import meropy_target as mt  # noqa: E402

SEQ = "MSHHWGYGKHNGPEHWHKDFPIAKGERQSPVDIDTHTAKYDPSLKPLSVSYDQATSLRILNNGHAFNVEFDDSQDKAVLKGGPLDGTYRLIQFHFHWGS"


def _substrate_df():
    rows = [
        [
            "CLE1",
            "P00918",
            "Carbonic anhydrase 2",
            "Homo sapiens (Human)",
            1,
            "---MSHHW",
            "CLE_M24",
            "M24 homologue",
            "M24",
            "Metallo (M)",
            "NT",
            "physiological",
            "Henderson, 1976",
            "X1",
        ],
        [
            "CLE2",
            "P00918",
            "Carbonic anhydrase 2",
            "Homo sapiens (Human)",
            61,
            "SLRILNNG",
            "C01.032",
            "cathepsin L",
            "C01",
            "Cysteine (C)",
            "MS",
            "non-physiological",
            "Biniossek, 2011",
            "X2",
        ],
        [
            "CLE3",
            "P00918",
            "Carbonic anhydrase 2",
            "Homo sapiens (Human)",
            93,
            "LIQFHFHW",
            "S01.151",
            "chymotrypsin",
            "S01",
            "Serine (S)",
            "MS",
            "synthetic",
            "",
            "",
        ],
        # position beyond this (truncated) sequence
        [
            "CLE4",
            "P00918",
            "Carbonic anhydrase 2",
            "Homo sapiens (Human)",
            211,
            "---LKEPI",
            "A32.002",
            "RC1339",
            "A32",
            "Aspartic (A)",
            "MS",
            "non-physiological",
            "Cruz, 2014",
            "X3",
        ],
        # P1 mismatch: MEROPS says W but residue 5 is W? residue 5 = 'W' -> set motif P1 = 'A' to force mismatch
        [
            "CLE5",
            "P00918",
            "Carbonic anhydrase 2",
            "Homo sapiens (Human)",
            5,
            "SHHAGYGK",
            "M10.004",
            "MMP-2",
            "M10",
            "Metallo (M)",
            "MS",
            "physiological",
            "",
            "",
        ],
        [
            "CLE6",
            "P99999",
            "other",
            "Mus musculus",
            10,
            "AAAAAAAA",
            "S01.001",
            "x",
            "S01",
            "Serine (S)",
            "",
            "physiological",
            "",
            "",
        ],
    ]
    return pd.DataFrame(rows, columns=list(meroPy.SUBSTRATE_COLUMNS))


def _cleavage_df():
    # Two peptides from P00918: HFHWGS (pos 93..99 -> N cut at 93, C cut at 99 = len)
    # and SHHWGY (N cut at 1 = after Met1, C cut at 7).
    return pd.DataFrame(
        [
            {
                "sample_group": "A",
                "protein_id": "P00918",
                "peptide_sequence": "HFHWGS",
                "n_term_cleavage_pos": 93,
                "c_term_cleavage_pos": 99,
                "terminus": "N",
            },
            {
                "sample_group": "A",
                "protein_id": "P00918",
                "peptide_sequence": "HFHWGS",
                "n_term_cleavage_pos": 93,
                "c_term_cleavage_pos": 99,
                "terminus": "C",
            },
            {
                "sample_group": "A",
                "protein_id": "P00918",
                "peptide_sequence": "SHHWGY",
                "n_term_cleavage_pos": 1,
                "c_term_cleavage_pos": 7,
                "terminus": "N",
            },
            {
                "sample_group": "B",
                "protein_id": "P00918",
                "peptide_sequence": "SHHWGY",
                "n_term_cleavage_pos": 1,
                "c_term_cleavage_pos": 7,
                "terminus": "C",
            },
            {
                "sample_group": "B",
                "protein_id": "P00918",
                "peptide_sequence": "XSHHWGY",
                "n_term_cleavage_pos": 0,
                "c_term_cleavage_pos": 7,
                "terminus": "C",
            },
            {
                "sample_group": "A",
                "protein_id": "OTHER",
                "peptide_sequence": "QQ",
                "n_term_cleavage_pos": 3,
                "c_term_cleavage_pos": 5,
                "terminus": "N",
            },
        ]
    )


def test_motif_from_sequence():
    assert mt.motif_from_sequence(SEQ, 4) == "MSHHWGYG"
    assert mt.motif_from_sequence(SEQ, 1) == "---MSHHW"
    assert mt.motif_from_sequence(SEQ, len(SEQ) - 1) == SEQ[-5:-1] + SEQ[-1] + "---"
    assert mt.motif_from_sequence("", 4) == ""


def test_bond_label():
    assert mt.bond_label(SEQ, 1) == "Met1 \u2193 Ser2"
    assert mt.bond_label(None, 107, "RTIAVNYT") == "Ala107 \u2193 Val108"
    assert mt.bond_label(None, 5) == "?5 \u2193 ?6"


def test_merops_sites_for_flags_mismatches():
    sites = mt.merops_sites_for("P00918", _substrate_df(), SEQ)
    assert [s.pos for s in sites] == [1, 5, 61, 93, 211]
    by_pos = {s.pos: s for s in sites}
    assert by_pos[1].note == ""
    assert "beyond sequence length" in by_pos[211].note
    assert "isoform/numbering" in by_pos[5].note
    assert by_pos[61].catalytic_type == "Cysteine (C)"
    # isoform suffix is ignored
    assert len(mt.merops_sites_for("P00918-2", _substrate_df())) == 5
    assert mt.merops_sites_for("NOPE", _substrate_df()) == []


def test_user_sites_for_aggregates_and_drops_termini():
    sites = mt.user_sites_for("P00918", _cleavage_df(), SEQ)
    keys = sorted((s.pos, s.terminus, s.sample_group) for s in sites)
    # pos 99 == len(SEQ) (protein C-terminus) and pos 0 are dropped; the two
    # (7, C, B) records aggregate into one site.
    assert keys == [(1, "N", "A"), (7, "C", "B"), (93, "N", "A")]
    seven = [s for s in sites if s.pos == 7][0]
    assert seven.count == 2 and sorted(seven.peptides) == ["SHHWGY", "XSHHWGY"]
    assert all(s.catalytic_type == mt.USER_SITE_TYPE for s in sites)
    assert [s for s in sites if s.pos == 93][0].motif == "LIQFHFHW"


def test_user_sites_use_predictions():
    results = _cleavage_df().copy()
    results["catalytic_type"] = "Serine (S)"
    results["protease_family"] = "S01"
    results["prediction_confidence"] = 0.8
    sites = mt.user_sites_for("P00918", _cleavage_df(), SEQ, results_df=results)
    s93 = [s for s in sites if s.pos == 93][0]
    assert s93.catalytic_type == "Serine (S)"
    assert s93.predicted_family == "S01" and s93.confidence == 0.8


def test_compare_sites_and_tolerance():
    user = mt.user_sites_for("P00918", _cleavage_df(), SEQ)
    merops = mt.merops_sites_for("P00918", _substrate_df(), SEQ)
    mt.compare_sites(user, merops, tolerance=0)
    status = {s.pos: s.status for s in user}
    assert status[1] == "known" and status[93] == "known" and status[7] == "novel"
    mstatus = {s.pos: s.status for s in merops}
    assert mstatus[1] == "observed" and mstatus[61] == "not observed"

    mt.compare_sites(user, merops, tolerance=2)
    assert {s.pos: s.status for s in user}[7] == "known"  # 7 is within 2 of 5


def test_filter_sites():
    merops = mt.merops_sites_for("P00918", _substrate_df(), SEQ)
    only_m = mt.filter_sites(merops, catalytic_types=["Metallo (M)"])
    assert {s.pos for s in only_m} == {1, 5}
    phys = mt.filter_sites(merops, cleavage_types=["physiological"])
    assert {s.pos for s in phys} == {1, 5}
    user = mt.user_sites_for("P00918", _cleavage_df(), SEQ)
    assert {s.pos for s in mt.filter_sites(user, sample_groups=["B"])} == {7}


def test_sites_to_dataframe_and_tooltip():
    merops = mt.merops_sites_for("P00918", _substrate_df(), SEQ)
    user = mt.user_sites_for("P00918", _cleavage_df(), SEQ)
    mt.compare_sites(user, merops)
    df = mt.sites_to_dataframe(merops + user, SEQ)
    assert len(df) == len(merops) + len(user)
    assert df.iloc[0]["bond"] == "Met1 \u2193 Ser2"
    assert "peptides" in df.columns
    assert mt.sites_to_dataframe([]).empty

    tip = mt.tooltip_text(merops[0], SEQ)
    assert "Met1 \u2193 Ser2" in tip and "M24 homologue" in tip and "Henderson" in tip
    utip = mt.tooltip_text(user[0], SEQ)
    assert "User data" in utip and "MEROPS: reported" in utip


def test_build_sequence_map_returns_hover_artists():
    merops = mt.merops_sites_for("P00918", _substrate_df(), SEQ)
    user = mt.user_sites_for("P00918", _cleavage_df(), SEQ)
    fig, ax = plt.subplots()
    artists = mt.build_sequence_map(ax, len(SEQ), merops, user, title="t", sequence=SEQ)
    assert len(artists) == len(merops) + len(user)
    assert ax.get_xlim() == (0, len(SEQ) + 1)
    plt.close(fig)

    fig, ax = plt.subplots()
    assert mt.build_sequence_map(ax, 50) == []
    plt.close(fig)
