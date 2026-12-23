"""P138 eclipse check (``claude_files/eclipse_screen.py``) and the fault it fixes in ``lc_checks.best_bls``."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]
for p in ("claude_files", "tools/quiet_stars"):
    sys.path.insert(0, str(REPO / p))
import eclipse_screen as es  # noqa: E402
import noise_pool as npl  # noqa: E402

DT = 600 / 86400


def sector(k, seed=0, noise=5e-4, P=None, t0=1.0, depth=0.0, dur=0.15, sign=-1):
    """One 27-d sector with a mid-sector gap; optional box dips."""
    t = 27.4 * k + np.arange(0, 27, DT)
    t = t[np.abs(t - 27.4 * k - 13.5) > 0.6]
    f = np.random.default_rng([seed, k]).normal(0, noise, t.size)
    if P:
        f += sign * depth * (np.abs((t - t0 + P / 2) % P - P / 2) < dur / 2)
    return k + 1, t, f


def flags(**kw):
    n = kw.pop("n", 3)
    s = [sector(k, **kw) for k in range(n)]
    return es.decide(es.scores(es.measure_star({"sap": s, "pdcsap": s})))


def test_quiet_noise_not_flagged():
    assert flags() == []


def test_bumps_not_flagged():
    assert flags(P=9.3, depth=0.03, sign=1) == []


@pytest.mark.parametrize("P,depth", [(9.27, 0.06), (3.1, 0.004), (35.0, 0.03)])
def test_dips_flagged(P, depth):
    """Deep and narrow, shallow and frequent, and an orbit longer than a sector."""
    assert flags(P=P, t0=4.0, depth=depth)


def test_single_dip_needs_both_fluxes():
    a, b = [sector(0, P=99.0, t0=6.0, depth=0.05)], [sector(0)]
    assert any(r.startswith("single") for r in es.decide(es.scores(es.measure_star({"sap": a, "pdcsap": a}))))
    assert not any(r.startswith("single") for r in es.decide(es.scores(es.measure_star({"sap": a, "pdcsap": b}))))


def test_seen_in_sap_only():
    """PDCSAP can lose eclipses: SAP alone is enough."""
    a = [sector(k, P=9.27, t0=4.0, depth=0.06) for k in range(3)]
    b = [sector(k) for k in range(3)]
    assert es.decide(es.scores(es.measure_star({"sap": a, "pdcsap": b})))


def test_edge_dips_not_counted():
    _, t, f = sector(0)
    f = f - 0.05 * ((t < t[0] + 0.15) | (t > t[-1] - 0.15))
    e = es.find_events(es.flatten(t, f))
    assert all(x["edge"] < es.EDGE_DAYS for x in e) and es.pair_snr(e) == 0


def test_scores_flip_is_the_upside_down_curve():
    s = [sector(k, P=9.3, depth=0.03, t0=4.0, sign=1) for k in range(3)]
    m = es.measure_star({"sap": s, "pdcsap": s})
    assert es.decide(es.scores(m)) == [] and any(r.startswith("pair") for r in es.decide(es.scores(m, flip=True)))


def test_fold_is_repeatable():
    """astropy leaves ``depth_snr`` uninitialised where no dip fits; ranking on it gave a different answer on every call."""
    st = es.flatten(*sector(0)[1:])
    assert len({es.fold(st)["snr"] for _ in range(5)}) == 1 and es.fold(st)["snr"] < 50


def test_old_screen_fault():
    """The old star-level step keeps the sector with the best dip-to-bump ratio, and with it that sector's event count: a sector with one
    eclipse hides sectors with three. Documents the fault; the old screen is left as it is."""
    from lc_checks import best_bls
    m = pd.DataFrame([dict(bls_depth_snr=280., bls_n_events=1, bls_period=8.2, bls_dip_to_bump=8.4),
                      dict(bls_depth_snr=450., bls_n_events=3, bls_period=9.27, bls_dip_to_bump=7.1)])
    lc = dict(best_bls(m), flare_rate_per_day=0.0, excess_rms=1.0)
    assert lc["bls_n_events"] == 1 and npl.lc_class("quiet", "", lc)[0] == "quiet"
