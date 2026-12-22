"""P110: the list draw is balanced in Tmag x Teff, prefers checked stars, and respects the cone cap (no data needed)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "claude_files"), str(REPO / "tools" / "quiet_stars")]
import robby_list as rl  # noqa: E402


def sample(n=6000, seed=0):
    rng = np.random.default_rng(seed)
    e = pd.DataFrame(dict(tic=np.arange(n), Tmag=rng.uniform(10, 12, n), Teff=rng.uniform(3000, 7600, n),
                          cone=rng.integers(0, 200, n), n_sectors=rng.integers(1, 30, n), base_weight=1.0))
    e["cell"] = "c" + (e.cone % 10).astype(str)
    e["lc_checked"] = e.Teff < 5000  # like QLP at Tmag 14-15: only cool stars were checked
    e["tmag_step"] = pd.cut(e.Tmag, rl.TMAG_STEPS, labels=[f"{a:.2f}" for a in rl.TMAG_STEPS[:-1]]).astype(str)
    e["teff_bin"] = pd.cut(e.Teff, rl.TEFF_EDGES, labels=rl.TEFF_LABELS).astype(str)
    return e


def test_every_tmag_step_has_the_same_teff_mix():
    s = rl.build(sample()).query("sel")
    t = pd.crosstab(s.tmag_step, s.teff_bin)
    assert len(t) == 8 and (t[rl.TEFF_LABELS[:-1]] == 8).all().all() and (t[">7000"] == 1).all()
    assert s[s.Teff < 5000].lc_checked.all() and not s[s.Teff >= 5000].lc_checked.any()
    assert s.groupby("cone").size().max() <= 5 and (s.selection_weight > 0).all()


def test_short_teff_bin_is_topped_up_only_a_little():
    e = sample()
    e = e[(e.teff_bin != "5000-6000") & (e.teff_bin != "<4000")]
    t = pd.crosstab(*(lambda s: (s.tmag_step, s.teff_bin))(rl.build(e).query("sel")))
    assert (t[["4000-5000", "6000-7000"]] == 11).all().all()


def test_refresh_reasons_drops_giant_and_recomputes_gaia_flags():
    assert rl.refresh_reasons("bright_neighbour;giant;near_lmc", False, True, False) == "high_ruwe;near_lmc"
    assert rl.refresh_reasons(np.nan, False, False, False) == ""
