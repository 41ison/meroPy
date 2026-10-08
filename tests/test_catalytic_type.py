import pytest

import meroPy


@pytest.fixture(scope="module")
def analyzer():
    return meroPy.MeropsAnalyzer(use_local_data=False)


@pytest.mark.parametrize(
    "code, expected",
    [
        ("A01", "Aspartic (A)"),
        ("C14", "Cysteine (C)"),
        ("S01.131", "Serine (S)"),
        ("M10", "Metallo (M)"),
        ("T01", "Threonine (T)"),
        ("G01", "Glutamic (G)"),
        ("G05.002", "Glutamic (G)"),
        ("N10", "Mixed/Unknown"),
        ("P01", "Mixed/Unknown"),
        ("U49.001", "Mixed/Unknown"),
        ("X", "Mixed/Unknown"),
        ("XM12", "Metallo (M)"),
        ("XS26", "Serine (S)"),
        ("CLE_M24", "Metallo (M)"),
        ("CLE_A31", "Aspartic (A)"),
        ("", "Unknown"),
        (None, "Unknown"),
        ("Unknown", "Unknown"),
        ("-", "Unknown"),
    ],
)
def test_get_catalytic_type(analyzer, code, expected):
    assert analyzer.get_catalytic_type(code) == expected


def test_module_level_wrapper_matches_method(analyzer):
    for code in ("A01", "G01", "U49", "XM12", ""):
        assert meroPy.get_catalytic_type_from_code(code) == analyzer.get_catalytic_type(
            code
        )


def test_color_scheme_covers_all_types(analyzer):
    colors = analyzer.get_catalytic_type_color_scheme()
    for ct in meroPy.CATALYTIC_TYPE_ORDER:
        assert ct in colors
