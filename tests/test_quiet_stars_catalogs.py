"""P102/P110 catalogue client guards (no network)."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "quiet_stars"))
import catalogs as cat  # noqa: E402


def test_check_asu_rejects_vizier_error_pages():
    bad = ("Content-Type: application/x-votable+xml\n#\n#INFO\tError=The database is not currently reachable.\t\n"
           "#INFO\tError= \t\n")
    with pytest.raises(RuntimeError, match="not currently reachable"):
        cat.check_asu(bad)
    ok = "#\n#Column\tTIC\nTIC\tTmag\n \tmag\n---\t---\n1\t15.0\n"
    cat.check_asu(ok)
    assert len(cat.parse_asu_tsv(ok)) == 1
