import os
import sys

import pytest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

FIXTURES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures")


@pytest.fixture
def fixtures_dir():
    return FIXTURES


@pytest.fixture
def raw_substrate_text():
    with open(
        os.path.join(FIXTURES, "substrate_search_sample.txt"), encoding="utf-8"
    ) as f:
        return f.read()


@pytest.fixture
def app_data_dir(tmp_path, monkeypatch):
    """Redirect the app-data (cache) directory to a temp folder."""
    import meroPy

    monkeypatch.setattr(meroPy, "get_app_data_dir", lambda: tmp_path)
    return tmp_path
