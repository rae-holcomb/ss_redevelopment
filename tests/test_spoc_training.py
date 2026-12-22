"""Sky split and signal injection of the SPOC training pilot (P139)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "spoc_training"))
import inject as inj  # noqa: E402
import split as sp  # noqa: E402


def _pieces():
    t = np.concatenate([np.arange(0, 12, 1 / 48), np.arange(14, 26, 1 / 48)])
    return [dict(t=t, f=np.full(t.size, 500.0), share=0.8), dict(t=t + 27.4, f=np.full(t.size, 900.0), share=0.8)]


def test_injection_amplitude_dilution_and_labels():
    pc = _pieces()
    tobs = np.concatenate([p["t"] for p in pc])
    for seed in range(12):
        d, g, s = inj.make_signal(np.random.default_rng(seed), 13.0, tobs)
        assert np.isclose(100 * np.subtract(*np.percentile(s, [95, 5])), d["rvar_pct"])
        assert d["coverage"] <= inj.MAX_COVER + 1e-9 and inj.RVAR[0] <= d["rvar_pct"] <= inj.RVAR[1]
        assert inj.outcome_at(d["label_period"], d) == "correct"
        assert inj.outcome_at(2 * d["label_period"], d) == "double" and inj.outcome_at(d["label_period"] / 2, d) == "half"
        assert d["inside"] == (d["p_eq"] <= 13.0)


def test_no_signal_is_flat_and_sap_is_diluted():
    pc = _pieces()
    t, f = inj.light_curve(pc)
    assert np.nanmax(np.abs(f)) < 1e-12 and np.isnan(f).any()
    g = np.arange(0, 55, 1 / 144)
    s = 0.01 * np.sin(2 * np.pi * g / 2.0)
    full, dil = (inj.light_curve(pc, g, s, dilute=x)[1] for x in (False, True))
    assert np.isclose(np.nanstd(dil) / np.nanstd(full), 0.8, atol=0.01)


def test_split_by_block_only():
    rng = np.random.default_rng(0)
    lon, lat = rng.uniform(0, 360, 5000), np.degrees(np.arcsin(rng.uniform(-1, 1, 5000)))
    b = pd.Series(sp.block(lon, lat))
    many = pd.Series(np.abs(lat) > 70)
    a = sp.assign(b, many, tries=300)
    assert a == sp.assign(b, many, tries=300) and set(a) == set(b)
    share = b.map(a).value_counts(normalize=True)
    assert all(abs(share[k] - v) < 0.06 for k, v in sp.SHARES.items())
    assert list(sp.block([10, 10, 370], [85, -85, 85])) == ["Ncap0", "Scap0", "Ncap0"]


def test_quiet_limit_allows_no_more_than_asked():
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "claude_files"))
    import judge2 as j2
    conf = np.array([0.9, 0.2, np.nan, 0.7, 0.7, 0.1])
    for n in range(7):
        assert (conf > j2.limit(conf, n)).sum() <= n
    assert (conf > j2.limit(conf, 1)).sum() == 1


def test_without_removes_every_version_of_one_star():
    import judge2
    s = pd.DataFrame(dict(star_id=["a", "a1", "b"], noise_tic=[1, 1, 2]))
    c = pd.DataFrame(dict(star_id=["a", "a1", "a1", "b", "b"], x=range(5)))
    c2, s2 = judge2.without(c, s, 1)
    assert s2.star_id.tolist() == ["b"] and c2.x.tolist() == [3, 4]


def test_weakening_spares_short_periods_and_never_strengthens():
    import weaken as wk
    P = np.geomspace(0.1, 200, 200)
    for z in (-2, 0, 2):
        k = wk.kept(P, z)
        assert (k > 0).all() and (k <= 1).all() and (k[P <= 5] == 1).all()
    assert np.allclose(wk.kept([10, 14, 20, 29, 100]), [0.77, 0.25, 0.25, 0.12, 0.12])
    t = np.arange(0, 300, wk.STEP)
    fast, slow = np.sin(2 * np.pi * t / 2), np.sin(2 * np.pi * t / 16)
    left = fast + slow - wk.removed(fast + slow, 0)
    assert np.abs(left - fast - 0.25 * slow)[7200:-7200].max() < 0.03
