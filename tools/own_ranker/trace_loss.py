"""Trace every star to the stage where it is lost (P147 step 1; stages in PROTOCOL.md).

Usage: python tools/own_ranker/trace_loss.py trace           -> runs/p147/trace.pkl (with IDs, main checkout)
       python tools/own_ranker/trace_loss.py seeds [flux]    -> runs/p147/seeds_<flux>.csv: right / wrong of each training seed alone, trained and limited as in step 2
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import train as tr  # noqa: E402  pins BLAS threads before numpy
import judge as j  # noqa: E402
import judge2 as j2  # noqa: E402
import kepler_test as kt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pickle  # noqa: E402

import evaluation as ev  # noqa: E402
import ranking_model as rm  # noqa: E402
import visible as vi  # noqa: E402

STAGES = ["right", "too short", "not visible", "never proposed", "lost in the comb fit", "ranked too low", "declined"]
HAND_STAGES = ["right", "too short", "not visible", "never proposed", "lost in the comb fit", "rejected by the comb checks", "ranked too low"]
FEED = ("acf_fft", "lombscargle", "pairwise_histogram")
OTHER = ("acf_fft_highpass", "acf_fft_short", "lombscargle_short", "wavelet")


def stage(d: pd.DataFrame) -> np.ndarray:
    """Our ranker's stage: the first test that applies. Needs bool columns right, too_short, visible, proposed, in_table, first_right."""
    return np.select([d.right, d.too_short, ~d.visible, ~d.proposed, ~d.in_table, ~d.first_right], STAGES[:-1], STAGES[-1])


def hand_stage(d: pd.DataFrame) -> np.ndarray:
    """The hand rules' stage. Needs hand_right and passes (a right candidate passes every check) as well."""
    return np.select([d.hand_right, d.too_short, ~d.visible, ~d.proposed, ~d.in_table, ~d.passes], HAND_STAGES[:-1], HAND_STAGES[-1])


def facts(c: pd.DataFrame, s: pd.DataFrame, scores: np.ndarray, ans: pd.DataFrame) -> pd.DataFrame:
    """One row per star: what each step did with the known period."""
    good = lambda o: o.isin(j.GOOD).to_numpy()  # noqa: E731
    c = c.assign(score=scores).sort_values(["star_id", "score", "cand_index"], ascending=[True, False, True], kind="mergesort")
    c["place"] = c.groupby("star_id").cumcount() + 1
    st = s.set_index("star_id")
    P, lo, hi = (c.star_id.map(st[k]) for k in ("true_period", "period_lo", "period_hi"))
    c["start_right"] = [b > 0 and ev.classify_period(a, b, ev.REL_TOL, (x, y)) in j.GOOD for a, b, x, y in zip(c.period, P, lo, hi)]
    ok, passed = c.relevance >= 1, c.passed_gates.astype(str).str.lower().eq("true")
    d = pd.DataFrame(dict(star_id=s.star_id, true_period=s.true_period, n_sectors=s.n_sectors, too_short=~s.searchable.astype(bool)))
    ans = ans.reindex(s.star_id)
    d["first_period"], d["conf"], d["first"] = ans.first_period.to_numpy(), ans.conf.to_numpy(), ans["first"].fillna(ev.NONE).to_numpy()
    d["answer_period"], d["answer"] = ans.period.to_numpy(), ans.outcome.fillna(ev.NONE).to_numpy()
    d["hand_period"], d["hand_answer"] = s.final_period.to_numpy(), s.final_outcome.fillna(ev.NONE).to_numpy()
    d["right"], d["hand_right"], d["first_right"] = good(d.answer), good(d.hand_answer), good(d["first"])
    has = lambda m: s.star_id.isin(set(c.star_id[m])).to_numpy()  # noqa: E731
    raw = np.any([s[f"stage1_{m}_outcome"].isin(j.GOOD) for m in FEED], axis=0)
    d["in_table"], d["passes"] = has(ok), has(ok & passed)
    d["proposed"] = raw | has(c.start_right) | d.in_table
    d["other_method"] = np.any([s[f"stage1_{m}_outcome"].isin(j.GOOD) for m in OTHER], axis=0)
    d["best_place"] = s.star_id.map(c[ok].groupby("star_id").place.min()).to_numpy()
    for k in ("half", "double"):
        d[f"has_{k}"] = has(c.outcome.eq(k))
    d["first_failed_checks"] = s.star_id.map(c[c.place.eq(1)].set_index("star_id").n_failed_gates).to_numpy()
    best = c[ok].drop_duplicates("star_id").set_index("star_id")
    d["right_failed_checks"], d["right_failed_names"] = s.star_id.map(best.n_failed_gates).to_numpy(), s.star_id.map(best.failed_gates).to_numpy()
    return d


def strength(d: pd.DataFrame, amps: dict, quiet: vi.Quiet, flux: str, key=lambda x: x) -> pd.DataFrame:
    """Add the measures A, B, C at the known period and the quiet stars' levels there. Needs Tmag and host."""
    v, L = [], []
    for r in d.itertuples():
        a = amps[key(r.star_id)][flux][:, 0]
        v.append(vi.combine(a))
        L.append(quiet.levels(flux, r.true_period, r.Tmag, max(len(a), 1), r.host))
    v, L = np.array(v), np.array(L)
    for i, m in enumerate("ABC"):
        d[m] = v[:, i]
        for n, p in enumerate(vi.PCT):
            d[f"{m}{p}"] = L[:, i, n]
    return d


def choose(d: pd.DataFrame) -> str:
    """Revision 1: the measure that calls most rightly answered fake signals visible, mean of the two fluxes."""
    f = d[(d.set == "fake") & d.right]
    share = {m: (f[m] > f[f"{m}95"]).groupby(f.flux).mean() for m in "ABC"}
    print(pd.DataFrame(share).T.round(3).to_string())
    return max(share, key=lambda m: share[m].mean())


def trace() -> None:
    quiet, out = vi.Quiet(), []
    real, fake = (pickle.load(open(vi.RUN / f"amp_{k}.pkl", "rb")) for k in ("real", "fake"))
    mags = {"real130": kt.tables("p139_seta")["sap"][1].set_index("star_id").Tmag, "kepler195": pd.read_csv(tr.ROOT / "tools/spoc_training/kepler_stars.csv").assign(star_id=lambda x: "TIC" + x.tic.astype(str)).set_index("star_id").Tmag}
    host_mag = pd.read_csv(tr.ROOT / "tools/spoc_training/step2_stars.csv").set_index("tic").Tmag
    for flux in tr.TABLE:
        m = tr.load(flux)
        for name, run in (("real130", "p139_seta"), ("kepler195", "p140k")):
            c, s = kt.tables(run)[flux]
            assert s.error.isna().all()
            d = facts(c, s, tr.score(m, c), tr.apply(m, c, s)).assign(flux=flux, set=name, host=0)
            d["strict_answer"] = tr.apply(m, c, s, "strict_1pct").outcome.reindex(d.star_id).to_numpy()
            d["Tmag"], d["source"] = d.star_id.map(mags[name]).to_numpy(), (s.source if "source" in s else "Kepler-field").to_numpy() if name == "real130" else "Kepler-field"
            out.append(strength(d, real, quiet, flux, key=lambda x, n=name: (n, x)))
        c, s = tr.table(flux)
        t = pd.read_csv(tr.OUT / flux / "oof_stars.csv.gz").set_index("star_id")
        o = pd.read_csv(tr.OUT / flux / "oof_scores.csv.gz").score.to_numpy()
        d = facts(c, s, o, j2.decide(t, m["limits"]["hand_rate"])).assign(flux=flux, set="fake", host=s.noise_tic.to_numpy())
        d["is_rotator"], d["Tmag"] = s.is_rotator.astype(bool).to_numpy(), s.noise_tic.map(host_mag).to_numpy()
        for k in ("inj_rvar_pct", "inj_decay_d", "inj_kept_at_label", "inj_shear", "inj_n_spots"):
            d[k] = s[k].to_numpy() if k in s else np.nan
        q = d[~d.is_rotator]
        q.to_csv(vi.RUN / f"quiet_{flux}.csv", index=False)
        d = d[d.is_rotator & d.star_id.isin(set(fake))].reset_index(drop=True)
        assert np.allclose(d.true_period, [fake[k][1] for k in d.star_id], rtol=1e-4)  # same signals as in the table
        out.append(strength(d, {k: v[0] for k, v in fake.items()}, quiet, flux))
    d = pd.concat(out, ignore_index=True)
    m = choose(d)
    d["measure"], d["visible"] = m, d[m] > d[f"{m}95"]
    d["stage"], d["hand_stage"] = stage(d), hand_stage(d)
    d.to_pickle(vi.RUN / "trace.pkl")
    print(d.groupby(["set", "flux"]).size().to_string())


def seeds(flux: str) -> None:
    c, s = tr.table(flux)
    a = [kt.tables(r)[flux] for r in ("p139_seta", "p140k")]
    cA, sA = (pd.concat(x, ignore_index=True) for x in zip(*a))
    assert sA.star_id.is_unique
    part, rows = np.repeat(["real130", "kepler195"], [len(x[1]) for x in a]), []
    for k in j.SEEDS:
        ans = j2.train(c, s, cA, sA, k)[1]
        rows += [dict(flux=flux, seed=k, set=p, right=j2.count(ans.outcome[part == p], True), wrong=j2.count(ans.outcome[part == p], False)) for p in ("real130", "kepler195")]
    pd.DataFrame(rows).to_csv(vi.RUN / f"seeds_{flux}.csv", index=False)
    print(pd.DataFrame(rows).to_string())


if __name__ == "__main__":
    trace() if sys.argv[1] == "trace" else [seeds(f) for f in sys.argv[2:] or tr.TABLE]
