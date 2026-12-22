"""P145: reduce the six Roman scorecard runs to one small per-star table, and recompute the headline outcomes independently.

Reads runs/romrot[_beyond]_v2a_m<17|19|21>/ (per_star, per_method, per_candidate) under $ROMAN_RUNS and datasets/romrot_v2a.csv.
Writes data/stars.csv.gz (one row per star and magnitude: outcome, truth, loss stage, chance rate) and data/recheck.json.

Loss stage of a star with no right answer ("right" = the scorecard's success: correct or diffrot):
    chosen wrongly     a fitted candidate has a right period, but another period was reported
    declined           a fitted candidate has a right period, but nothing was reported
    lost in fitting    a pooled method proposed a right period, but no fitted candidate has one (dedup, reach limit, drift in the fit)
    never proposed     none of the three pooled methods proposed a right period
chance_fit: probability that a fitted candidate list this long contains a "right" period by luck: the list is scored against the truth
of N_NULL other stars of similar period (60 to 250 places away in period order, i.e. a factor ~1.15 to 1.9).
chance_side: the same probability from the star itself: does a fitted period fall in a window of the same log-width placed just below, and
just above, the star's own success window? Mean of the two (0, 0.5 or 1). It controls for how densely that star's candidates cluster.
"""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
RUNS = Path(os.environ.get("ROMAN_RUNS", "/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs"))
MAGS, POOLED, SUCCESS = (17, 19, 21), ("pairwise_histogram", "lombscargle", "acf_fft"), ("correct", "diffrot")
TOL, P_MAX, N_NULL = 0.10, 0.5 * 49.69403, 40


def classify(m, P, lo, hi):
    """The scorecard's outcome rules, written again from their description (not imported), on arrays."""
    m, P, lo, hi = np.broadcast_arrays(*(np.asarray(x, float) for x in (m, P, lo, hi)))
    near = lambda c: np.abs(m / c - 1) <= TOL                                     # noqa: E731
    band = lambda k: (m >= k * lo * (1 - TOL)) & (m <= k * hi * (1 + TOL))        # noqa: E731
    return np.select([~np.isfinite(m), near(P), band(1), near(P / 2) | band(.5), near(2 * P) | band(2)],
                     ["none", "correct", "diffrot", "half", "double"], "wrong")


def band_edges(man):
    p = [man.P_eq / (1 - man.shear * np.sin(np.radians(man[c])) ** 2) for c in ("minlat", "maxlat")]
    return np.minimum(*p), np.maximum(*p)


man = pd.read_csv(ROOT / "datasets" / "romrot_v2a.csv", float_precision="round_trip").set_index("star_id")
man["lo"], man["hi"] = band_edges(man)
rng = np.random.default_rng(145)
tables, check = [], {}
for which in ("romrot_v2a", "romrot_beyond_v2a"):
    for mag in MAGS:
        d = RUNS / f"{which}_m{mag}"
        ps = pd.read_csv(d / "per_star.csv", dtype={"star_id": str}).set_index("star_id")
        pm, pc = pd.read_csv(d / "per_method.csv"), pd.read_csv(d / "per_candidate.csv")
        met = json.loads((d / "metrics.json").read_text())
        s = man.loc[ps.index]
        want = man[(man.eval_set == "dev") & ((man.P_eq > 35.5) == ("beyond" in which))]
        mine = classify(ps.final_period, s.P_eq, s.lo, s.hi)
        n = len(ps)
        counts = {k: int((mine == k).sum()) for k in ("correct", "diffrot", "half", "double", "wrong", "none")}
        check[d.name] = dict(dataset=met.get("config", {}).get("dataset"), n=n, n_expected=len(want), same_stars=set(want.index) == set(ps.index),
                             holdout_stars=int((s.eval_set != "dev").sum()), duplicates=int(ps.index.duplicated().sum()),
                             errors=int(ps.error.notna().sum()), method_errors=int(pm.error.notna().sum()), counts=counts,
                             disagree_per_star=int((mine != ps.final_outcome).sum()),
                             max_diff_metrics=float(max(abs(met["final"]["overall"][k] - counts[k] / n) for k in counts)),
                             truth_max_diff=float(np.max(np.abs(ps.true_period / s.P_eq - 1))),
                             commit=met.get("config", {}).get("git_commit"), seconds=float(ps.seconds.sum()))
        # stages
        ok = lambda x: x.isin(SUCCESS)  # noqa: E731
        t = pd.DataFrame(index=ps.index)
        t["set"], t["mag"] = "beyond" if "beyond" in which else "main", mag
        t["P_true"], t["P_found"], t["outcome"] = s.P_eq, ps.final_period, mine
        t["proposed"] = ok(pm[pm.method.isin(POOLED)].set_index("star_id").outcome).groupby(level=0).any().reindex(t.index, fill_value=False)
        t["proposed_any"] = ok(pm.set_index("star_id").outcome).groupby(level=0).any().reindex(t.index, fill_value=False)
        fit = pc[pc.P_fit.notna()].copy()
        tr = s.loc[fit.star_id]
        fit["right"] = np.isin(classify(fit.P_fit, tr.P_eq, tr.lo, tr.hi), SUCCESS)
        assert (fit.right.to_numpy() == ok(fit.outcome).to_numpy()).all()
        t["fitted"] = fit.groupby("star_id").right.any().reindex(t.index, fill_value=False)
        t["n_fit"] = fit.groupby("star_id").size().reindex(t.index, fill_value=0)
        won = t.outcome.isin(SUCCESS)
        t["stage"] = np.select([won, t.fitted & (t.outcome != "none"), t.fitted, t.proposed],
                               ["right", "chosen wrongly", "declined", "lost in fitting"], "never proposed")
        right = fit[fit.right].sort_values("redchi")
        best = right.groupby("star_id").first()
        t["blocked_by"] = best.failed_gates.reindex(t.index)
        t["right_rank_redchi"] = fit.assign(r=fit.groupby("star_id").redchi.rank()).loc[lambda x: x.right].groupby("star_id").r.min().reindex(t.index)
        # chance
        order = s.P_eq.sort_values().index
        pos = pd.Series(np.arange(n), order)
        hits = np.zeros(n)
        ii = pos.loc[fit.star_id].to_numpy()
        o = s.loc[order]
        for _ in range(N_NULL):
            j = np.arange(n) + rng.integers(60, 250, n) * rng.choice([-1, 1], n)
            j = np.where((j < 0) | (j >= n), 2 * np.arange(n) - j, j) % n
            r = np.isin(classify(fit.P_fit, o.P_eq.to_numpy()[j][ii], o.lo.to_numpy()[j][ii], o.hi.to_numpy()[j][ii]), SUCCESS)
            hits += np.bincount(ii, r, n) > 0
        t["chance_fit"] = pd.Series(hits / N_NULL, order).reindex(t.index)
        # the success window is the union of [0.9 P, 1.1 P] and [0.9 lo, 1.1 hi]; lo <= hi, and P_eq can lie outside the band
        w0 = np.log(np.minimum(tr.lo, tr.P_eq).to_numpy() * (1 - TOL)); w1 = np.log(np.maximum(tr.hi, tr.P_eq).to_numpy() * (1 + TOL))
        x, w = np.log(fit.P_fit.to_numpy()), w1 - w0
        side = [fit.assign(k=(x >= a) & (x < a + w)).groupby("star_id").k.any() for a in (w0 - w, w1)]
        t["chance_side"] = ((side[0].astype(float) + side[1]) / 2).reindex(t.index, fill_value=0.0)
        for c in ("P_lo", "P_hi"):
            t[c] = s["lo" if c == "P_lo" else "hi"]
        t["rvar"], t["rvar_season"] = s.rvar_f146_mmag, s.rvar_season_mmag
        t["f_blend"], t["sigma"] = s[f"f_blend_m{mag}"], s[f"sigma_mmag_m{mag}"]
        t["snr"] = t.rvar_season * t.f_blend / t.sigma
        for c in ("decay_rot", "decay_days", "spots_at_once", "incl_deg", "shear", "minlat", "maxlat", "p_season_noisefree", "tau_acf_season_days"):
            t[c] = s[c]
        tables.append(t.reset_index())
T = pd.concat(tables, ignore_index=True)
T["group"] = np.select([T.set == "beyond", T.P_true > P_MAX], ["P > 35.5 d", "24.8-35.5 d"], "P <= 24.8 d")
(HERE / "data").mkdir(exist_ok=True)
T.to_csv(HERE / "data" / "stars.csv.gz", index=False, float_format="%.7g", compression=dict(method="gzip", mtime=0))
(HERE / "data" / "recheck.json").write_text(json.dumps(check, indent=1))
print(json.dumps(check, indent=0))
print(T.groupby(["group", "mag"]).outcome.value_counts().unstack(fill_value=0))
print(T.groupby(["group", "mag"]).stage.value_counts().unstack(fill_value=0))
