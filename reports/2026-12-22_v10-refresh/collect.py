"""Collect the small tables behind this report from runs/v10/ and the _v9 baselines into data/ (about 15 s).

Steps: v9 (committed baseline), base (unchanged code, this machine), c34 (mission record + wrong split), c1 (+ evolving-spots
check), c2 (+ shortest period) = the proposed _v10. Usage, from the repo root: python reports/2026-12-22_v10-refresh/collect.py
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "benchmarks"), str(ROOT / "claude_files")]
import determinism  # noqa: E402
determinism.pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import evaluation as ev  # noqa: E402
import scorecard as sc  # noqa: E402
from acf_utils import compute_acf  # noqa: E402
from preprocessing import load_smarts_fits  # noqa: E402

RUNS, OUT = ROOT / "runs/v10", Path(__file__).parent / "data"
V9 = {"a_fy": "dev_medium_clean_v2_fullyear", "a_as": "dev_medium_clean_v2_assigned", "b_fy": "dev_medium_b_clean_fullyear",
      "b_as": "dev_medium_b_clean_assigned", "synth": "synth200_s0"}
STEPS = ("v9", "base", "c34", "c1", "c2")
WORSE = {"833625": "a_fy", "037479": "a_as", "004334": "b_fy", "027734": "b_fy", "237806": "b_fy", "045631": "b_fy"}


def per_star(step, s):
    """One run's per-star table with the wrong split (added here for tables written before it existed)."""
    p = ROOT / f"benchmarks/baselines/{V9[s]}_v9_tables" if step == "v9" else RUNS / f"{step}_{s}"
    d = pd.read_csv(p / "per_star.csv")
    if "final_outcome_split" not in d:
        d["meta_mission"] = "none" if s == "synth" else "TESS"
        d = sc.add_wrong_split(d)
    return d.set_index("star_id")


def main():
    T = {(t, s): per_star(t, s) for s in V9 for t in STEPS}
    rows = []
    for (t, s), d in T.items():
        for b, g in [("all", d), *d.groupby("period_bin"), ("0.1-0.5d", d[d.true_period.between(0.1, 0.5)])]:
            f = sc._outcome_block(g)
            rows.append(dict(set=s, step=t, bin=b, **f, **{f"n_{k}": int(round(f[k] * f["n"])) for k in
                                                           ("success", "alias", "wrong", "wrong_systematic", "wrong_other", "none")}))
    pd.DataFrame(rows).to_csv(OUT / "rates.csv", index=False)

    # every star whose outcome changes, step by step
    ch = []
    for s in V9:
        for a, b in (("v9", "base"), ("base", "c1"), ("c1", "c2")):
            A, B = T[a, s], T[b, s].loc[T[a, s].index]
            d = A.final_outcome != B.final_outcome
            ch.append(pd.DataFrame(dict(set=s, change=f"{a}->{b}", P_true=A.true_period, P_before=A.final_period, P_after=B.final_period,
                                        before=A.final_outcome_split, after=B.final_outcome_split, P_noise=B.get("noise_P_ref")))[d])
    pd.concat(ch).rename_axis("star_id").to_csv(OUT / "changed_stars.csv")

    # stars with P < 0.5 d, before and after
    sh = [pd.DataFrame(dict(set=s, P_true=T["c2", s].true_period, base=T["base", s].final_outcome_split, v10=T["c2", s].final_outcome_split,
                            P_base=T["base", s].final_period, P_v10=T["c2", s].final_period))[lambda d: d.P_true < 0.5] for s in V9]
    pd.concat(sh).rename_axis("star_id").to_csv(OUT / "short_period_stars.csv")

    # candidates below the limit, before and after
    c = [pd.read_csv(RUNS / f"{t}_{s}/per_candidate.csv", usecols=["star_id", "P0", "P_fit", "outcome", "passed_gates"]).assign(set=s, step=t)
         for s in V9 for t in ("c1", "c2")]
    c = pd.concat(c)
    c[(c.P0 < 0.25) | (c.P_fit < 0.25)].to_csv(OUT / "short_candidates.csv", index=False)

    # chance matches: give each wrong answer the noise period of every other star in the set; slide the 13.7 d window
    ck = []
    for s in list(V9)[:4]:
        d = T["c2", s]
        w = d[d.final_outcome == ev.WRONG]
        P, pref = w.final_period.to_numpy(), d.noise_P_ref.to_numpy(float)
        near = np.abs(P[:, None] / pref[None, :] - 1) <= ev.REL_TOL
        rng = np.random.default_rng(0)
        sims = np.array([sum(near[i, rng.integers(len(pref))] for i in range(len(P))) for _ in range(5000)])
        centres = np.geomspace(5, 40, 400)  # where most wrong answers lie; a 13.7 d-like window placed anywhere here
        slide = (np.abs(P[:, None] / centres[None, :] - 1) <= ev.REL_TOL).sum(0)
        noise_hit = np.array([ev.noise_period_match(p, q) for p, q in zip(P, w.noise_P_ref)])
        orbit_hit = np.abs(P / 13.7 - 1) <= ev.REL_TOL
        ck.append(dict(set=s, n_wrong=len(w), n_systematic=int((w.final_outcome_split == ev.WRONG_SYSTEMATIC).sum()),
                       n_noise=int(noise_hit.sum()), n_orbit=int(orbit_hit.sum()), n_both=int((noise_hit & orbit_hit).sum()),
                       n_near_27p4=int((np.abs(P / 27.4 - 1) <= ev.REL_TOL).sum()),
                       chance_noise=near.mean(1).sum(), chance_noise_p95=np.quantile(sims, 0.95),
                       p_value_noise=(sims >= noise_hit.sum()).mean(), chance_orbit=slide.mean(), noise_period_known=int(w.noise_P_ref.notna().sum())))
    pd.DataFrame(ck).to_csv(OUT / "chance_matches.csv", index=False)

    # light curves and ACFs of the stars that got worse
    out = {}
    for k, s in WORSE.items():
        man = pd.read_csv(ROOT / f"datasets/{'dev_medium_clean_v2' if s[0] == 'a' else 'dev_medium_b_clean'}.csv")
        r = man[man.star_id.str.endswith(k)].iloc[0]
        sec = None if s.endswith("fy") else [int(x) for x in str(r.sectors).split("-")]
        lc = load_smarts_fits(ROOT / "data/smarts_dev" / r.path, sectors=sec)
        lags, acf = compute_acf(lc.time, lc.flux)
        a, b = T["base", s].loc[r.star_id], T["c2", s].loc[r.star_id]
        out.update({f"{k}_t": lc.time.astype("f4"), f"{k}_f": lc.flux.astype("f4"), f"{k}_lag": lags.astype("f4"), f"{k}_acf": acf.astype("f4"),
                    f"{k}_info": np.array([b.true_period, b.period_lo, b.period_hi, b.final_period, b.noise_P_ref], float),
                    f"{k}_lab": np.array([s, a.final_outcome, b.final_outcome_split])})
    np.savez_compressed(OUT / "worse_stars.npz", **out)
    g = {}
    for s in V9:
        m = json.loads((RUNS / f"c2_{s}/metrics.json").read_text())
        g[s] = dict(union=m["union_recall"]["overall"], runtime=m["runtime"], commit=m["config"]["git_commit"], variant=m["config"]["comb_variant"])
    (OUT / "v10_config.json").write_text(json.dumps(g, indent=1))


if __name__ == "__main__":
    main()
