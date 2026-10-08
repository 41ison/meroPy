import os
import pickle

import pandas as pd

import meroPy


def test_parse_substrate_cleavages(raw_substrate_text):
    df = meroPy.parse_merops_substrate_cleavages(
        raw_substrate_text, log=lambda *_: None
    )

    assert list(df.columns) == list(meroPy.SUBSTRATE_COLUMNS)
    # 11 fixture rows; 5 have no accession / position and are skipped.
    assert len(df) == 6
    assert df["p1_pos"].dtype.kind == "i"

    first = df.iloc[0]
    assert first["cleavage_id"] == "CLE0166506"
    assert first["substrate_acc"] == "P00334"
    assert first["substrate_name"] == "alcohol dehydrogenase"
    assert first["p1_pos"] == 107
    assert first["site_motif"] == "RTIAVNYT"
    assert first["peptidase_code"] == "A01.001"
    assert first["peptidase_name"] == "pepsin A"
    assert first["family"] == "A01"
    assert first["catalytic_type"] == "Aspartic (A)"
    assert first["organism"] == "Drosophila melanogaster"
    assert first["evidence"] == "NT"
    assert first["cleavage_type"] == "non-physiological"
    assert first["reference"] == "Thatcher et al., 1980"
    assert first["ref_id"] == "20090511A888"


def test_parse_handles_cle_prefix_and_extended_types(raw_substrate_text):
    df = meroPy.parse_merops_substrate_cleavages(
        raw_substrate_text, log=lambda *_: None
    )
    by_id = df.set_index("cleavage_id")

    assert by_id.loc["CLE0126400", "family"] == "A31"
    assert by_id.loc["CLE0126400", "catalytic_type"] == "Aspartic (A)"
    assert by_id.loc["CLE0160156", "family"] == "M24"
    assert by_id.loc["CLE0160156", "p1_pos"] == 1
    # Missing P4..P2 are rendered as '-'
    assert by_id.loc["CLE0160156", "site_motif"].startswith("---")
    assert by_id.loc["CLE0000843", "catalytic_type"] == "Glutamic (G)"
    assert by_id.loc["CLE0003021", "catalytic_type"] == "Mixed/Unknown"


def test_serialize_round_trip(raw_substrate_text):
    df = meroPy.parse_merops_substrate_cleavages(
        raw_substrate_text, log=lambda *_: None
    )
    payload = meroPy.serialize_substrate_table(df)
    back = meroPy.deserialize_substrate_table(payload)
    pd.testing.assert_frame_equal(
        df.reset_index(drop=True), back.reset_index(drop=True)
    )
    assert meroPy.deserialize_substrate_table(None).empty
    assert meroPy.deserialize_substrate_table({}).empty


def test_cache_v3_write_and_status(raw_substrate_text, app_data_dir):
    df = meroPy.parse_merops_substrate_cleavages(
        raw_substrate_text, log=lambda *_: None
    )
    family = {"A01": {p: ["A"] for p in meroPy.MEROPS_POSITIONS}}
    protease = {"A01.001": {p: ["A"] for p in meroPy.MEROPS_POSITIONS}}

    path = meroPy.write_merops_cache(
        family_data=family, protease_data=protease, substrate_data=df
    )
    cache = meroPy.read_merops_cache(path)
    assert cache["version"] == 3
    assert cache["family"] == family
    assert cache["protease"] == protease
    assert len(cache["substrate"]["rows"]) == len(df)

    # Updating one section preserves the others (including substrate).
    meroPy.write_merops_cache(family_data={"S01": family["A01"]})
    cache = meroPy.read_merops_cache(path)
    assert cache["protease"] == protease
    assert len(cache["substrate"]["rows"]) == len(df)

    status = meroPy.merops_cache_status()
    assert status["has_substrate"] is True
    assert status["n_substrate_sites"] == len(df)


def test_legacy_v2_cache_still_loads(app_data_dir):
    path = os.path.join(str(app_data_dir), meroPy.MEROPS_CACHE_FILENAME)
    legacy = {
        "format": meroPy.MEROPS_CACHE_FORMAT,
        "version": 2,
        "created": 0,
        "family": {"A01": {p: ["A"] for p in meroPy.MEROPS_POSITIONS}},
        "protease": {},
    }
    with open(path, "wb") as f:
        pickle.dump(legacy, f)
    cache = meroPy.read_merops_cache(path)
    assert cache["family"] == legacy["family"]
    assert cache["substrate"] is None
    status = meroPy.merops_cache_status()
    assert status["exists"] and not status["has_substrate"]


def test_bare_legacy_dict_cache(app_data_dir):
    path = os.path.join(str(app_data_dir), meroPy.MEROPS_CACHE_FILENAME)
    bare = {"A01": {p: ["A"] for p in meroPy.MEROPS_POSITIONS}}
    with open(path, "wb") as f:
        pickle.dump(bare, f)
    cache = meroPy.read_merops_cache(path)
    assert cache["version"] == 1
    assert cache["family"] == bare
    assert cache["substrate"] is None
