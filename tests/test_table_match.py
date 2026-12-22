"""tools/table_match.py: rounding is forgiven, any real change is not."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from table_match import same_csv, same_json  # noqa: E402

BASE = "star_id,n,P,flag\ns-000153,12,5.843834987863992,True\ns-2,3,,False\n"


def test_last_digit_rounding_matches():
    assert same_csv(BASE, BASE)
    assert same_csv(BASE, BASE.replace("5.843834987863992", "5.843834987863989"))


@pytest.mark.parametrize("old,new", [("5.843834987863992", "5.84383499"), ("s-000153", "s-000154"), (",12,", ",13,"),
                                     ("True", "False"), ("s-2,3,,", "s-2,3,0.0,"), ("s-2,3,,False\n", ""), (",P,", ",Q,")])
def test_real_changes_do_not_match(old, new):
    assert not same_csv(BASE, BASE.replace(old, new))


def test_json_same_rule():
    base = '{"n": 3, "q": [0.2198647561701403, null], "s": "a"}'
    assert same_json(base, base.replace("0.2198647561701403", "0.21986475617014026"))
    for old, new in (("0.2198647561701403", "0.21986476"), ("3", "4"), ('"a"', '"b"'), ("null", "0.0"), ('"n"', '"m"')):
        assert not same_json(base, base.replace(old, new, 1))
