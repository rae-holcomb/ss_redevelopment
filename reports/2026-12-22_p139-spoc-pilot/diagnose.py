#!/usr/bin/env python3
"""After-the-fact diagnosis of the SPOC pilot (P139): the committed stop rules are applied in tools/spoc_training/judge.py, not here.

Writes data/tradeoff.csv (right and wrong on real rotators when each ranker answers its k most confident stars), data/checks.json and figures/.
Usage: python diagnose.py   (needs runs/p139_* in the main checkout; about 1 min)
"""
import json, pickle, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools" / "spoc_training"))
import judge as j
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, pandas as pd
sys.path.insert(0, str(HERE.parents[1] / "benchmarks"))
import evaluation as ev, inject as inj, ranking_model as rm

D, F = HERE / "data", HERE / "figures"
F.mkdir(exist_ok=True)
LC = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p139/lc")
C = {"hand": "#7f7f7f", "current": "#1f77b4", "pilot": "#d95f02"}
NAME = {"hand": "hand rules", "current": "current ranker", "pilot": "pilot ranker (3 seeds)"}
FL = {"sap": "SAP", "pdcsap": "PDCSAP"}
plain = j.answers


def with_score(c, s, scores, head, thr):
    """judge.answers plus the decline model's confidence and the first-choice period."""
    out = plain(c, s, scores, head, thr)
    top = rm.top1_any(c, scores, s)
    H = rm.head_features(c, scores, rm.feature_matrix(c, j.COLS)[0])
    sc = pd.Series(np.asarray(head(H)), index=H["star_id"])
    return out.assign(conf=sc.reindex(out.index), first_period=top.set_index("star_id")["top_period"].astype(float).reindex(out.index))


j.answers = with_score
blocks = pd.read_csv(HERE.parents[1] / "tools/spoc_training/pilot_stars.csv").set_index("tic")["block"]
rows, checks, keep = [], {}, {}
for fl in FL:
    c, s = rm.load_table(str(j.RUNS / f"p139_{fl}")); s["block"] = s.noise_tic.map(blocks)
    cA, sA = rm.load_table(str(j.RUNS / f"p139_seta_{fl}")); sA = sA[sA["product"].eq("spoc")].reset_index(drop=True)
    cA = cA[cA.star_id.isin(set(sA.star_id))].reset_index(drop=True)
    res = {"current": (j.current(c, s), j.current(cA, sA)), **{f"pilot{k}": j.pilot(c, s, cA, sA, k) for k in j.SEEDS}}
    keep[fl] = (s, sA, res)
    nb = int(res["current"][1].period.notna().sum())
    for w, (q, a) in res.items():
        o = a.sort_values("conf", ascending=False)
        ok, bad = o["first"].isin(j.GOOD).cumsum().to_numpy(), (~o["first"].isin(j.GOOD)).cumsum().to_numpy()
        rows += [dict(flux=fl, who=w, answered=k + 1, right=int(ok[k]), wrong=int(bad[k])) for k in range(len(o))]
        neg = ~s.set_index("star_id").is_rotator.astype(bool)
        checks[f"{fl}_{w}"] = dict(right=int(a.outcome.isin(j.GOOD).sum()), wrong=int((~a.outcome.isin([*j.GOOD, ev.NONE])).sum()), first_right=int(a["first"].isin(j.GOOD).sum()),
                                   same_number_answered=nb, right_at_same=int(ok[nb - 1]), wrong_at_same=int(bad[nb - 1]), false_quiet=int(q.period[neg[neg].index].notna().sum()))
        # exploratory: answer only above the confidence that lets through no more quiet stars than the hand rules do
        nq = int(s.set_index("star_id").final_period[neg[neg].index].notna().sum()); cq = q.conf[neg[neg].index].sort_values(ascending=False).to_numpy()
        hit = a[a.conf > cq[nq]]
        checks[f"{fl}_{w}"].update(quiet_limit=nq, right_quiet_limit=int(hit["first"].isin(j.GOOD).sum()), wrong_quiet_limit=int((~hit["first"].isin(j.GOOD)).sum()),
                                   right_over10=int((a.outcome.isin(j.GOOD) & (sA.set_index("star_id").true_period.reindex(a.index) > 10)).sum()))
    # paired bootstrap over stars: extra wrong and extra right of the 3-seed mean against the current ranker
    g = lambda a, good: (a.outcome.isin(j.GOOD) if good else ~a.outcome.isin([*j.GOOD, ev.NONE])).astype(float).to_numpy()
    base = res["current"][1]; idx = np.random.default_rng(0).integers(0, len(base), (4000, len(base)))
    for nm, good in (("extra_right", True), ("extra_wrong", False)):
        x = np.mean([g(res[f"pilot{k}"][1].reindex(base.index), good) for k in j.SEEDS], 0) - g(base, good)
        checks[f"{fl}_{nm}"] = [float(x.sum()), *map(float, np.percentile(x[idx].sum(1), [2.5, 97.5]))]
T = pd.DataFrame(rows); T.to_csv(D / "tradeoff.csv", index=False)
(D / "checks.json").write_text(json.dumps(checks, indent=1)); print(json.dumps(checks))
d = pd.read_csv(D / "per_star.csv.gz")

# 1 real rotators: right / wrong / declined, and trade-off
fig, ax = plt.subplots(1, 3, figsize=(13, 3.9), gridspec_kw=dict(width_ratios=[1.1, 1, 1]))
lab, y = [], 0
for fl in FL:
    a = d[(d.flux == fl) & (d.set == "real")]
    for w, who in (("hand", ["hand"]), ("current", ["current"]), ("pilot", ["pilot0", "pilot1", "pilot2"])):
        ok = np.mean([a[f"{k}_outcome"].isin(j.GOOD).sum() for k in who]); bad = np.mean([(~a[f"{k}_outcome"].isin([*j.GOOD, ev.NONE])).sum() for k in who])
        ax[0].barh(y, ok, color="#2a9d8f"); ax[0].barh(y, bad, left=ok, color="#c1272d"); ax[0].barh(y, len(a) - ok - bad, left=ok + bad, color="#dddddd")
        ax[0].text(ok / 2, y, f"{ok:.0f}", ha="center", va="center", color="w"); ax[0].text(ok + bad / 2, y, f"{bad:.0f}", ha="center", va="center", color="w")
        lab.append(f"{FL[fl]}: {NAME[w].split(' (')[0]}"); y += 1
    y += .5
ax[0].set_yticks([0, 1, 2, 3.5, 4.5, 5.5], lab); ax[0].invert_yaxis(); ax[0].set_xlabel("130 real rotators"); ax[0].set_title("right (green), wrong (red), declined (grey)", fontsize=10)
for x, fl in zip(ax[1:], FL):
    for w, g_ in T[T.flux == fl].groupby("who"):
        p = w[:5] == "pilot"; x.plot(g_.wrong, g_.right, color=C["pilot" if p else "current"], lw=1.2 if p else 2.2, alpha=.7 if p else 1, label=None if w in ("pilot1", "pilot2") else NAME["pilot" if p else "current"])
        z = checks[f"{fl}_{w}"]; x.plot(z["wrong"], z["right"], "o", color=C["pilot" if p else "current"], ms=7, mec="k")
    h = d[(d.flux == fl) & (d.set == "real")].hand_outcome; x.plot((~h.isin([*j.GOOD, ev.NONE])).sum(), h.isin(j.GOOD).sum(), "s", color=C["hand"], ms=8, mec="k", label=NAME["hand"])
    x.set(xlim=(0, 45), ylim=(0, 80), xlabel="wrong answers", ylabel="right answers", title=f"{FL[fl]}: answering more or fewer stars"); x.legend(fontsize=8, loc="lower right")
fig.tight_layout(); fig.savefig(F / "fig_real_rotators.png", dpi=150); plt.close(fig)

# 2 where the pilot's extra wrong answers are, by true period
B = [0, 1, 3, 5, 10, 20, 100]; bl = ["<1", "1-3", "3-5", "5-10", "10-20", ">20"]
fig, ax = plt.subplots(2, 2, figsize=(11, 6.2))
for r, fl in enumerate(FL):
    for col, st in enumerate(("real", "pilot")):
        a = d[(d.flux == fl) & (d.set == st) & d.is_rotator.astype(bool)]; b = pd.cut(a.true_period, B, labels=False)
        for m, (w, who) in enumerate((("hand", ["hand"]), ("current", ["current"]), ("pilot", ["pilot0", "pilot1", "pilot2"]))):
            ok = np.mean([a[f"{k}_outcome"].isin(j.GOOD).groupby(b).mean().reindex(range(6)) for k in who], 0); bad = np.mean([(~a[f"{k}_outcome"].isin([*j.GOOD, ev.NONE])).groupby(b).mean().reindex(range(6)) for k in who], 0)
            X = np.arange(6) + (m - 1) * .27; ax[r, col].bar(X, ok, .25, color=C[w], label=NAME[w]); ax[r, col].bar(X, -bad, .25, color=C[w], alpha=.45, hatch="///")
        ax[r, col].axhline(0, color="k", lw=.8); ax[r, col].set(ylim=(-.4, 1), xticks=range(6), xticklabels=[f"{t}\n({int((b == n).sum())})" for n, t in enumerate(bl)], title=f"{FL[fl]}: {'real rotators' if st == 'real' else 'injected signals'}")
    ax[r, 0].set_ylabel("wrong  |  right (fraction)")
ax[0, 1].legend(fontsize=8); [x.set_xlabel("true period (d); stars in bin") for x in ax[1]]
fig.tight_layout(); fig.savefig(F / "fig_by_period.png", dpi=150); plt.close(fig)

# 3 false periods on quiet stars
fig, ax = plt.subplots(1, 2, figsize=(11, 3.4), sharey=True); bins = np.logspace(-1, 1.7, 28)
for x, fl in zip(ax, FL):
    a = d[(d.flux == fl) & (d.set == "pilot") & ~d.is_rotator.astype(bool)]
    x.axvspan(13.7 * .9, 13.7 * 1.1, color="gold", alpha=.35, label="within 10% of 13.7 d")
    for w, k in (("hand", "hand"), ("current", "current"), ("pilot", "pilot0")):
        v = a[f"{k}_period"].dropna(); x.hist(v, bins, histtype="step", lw=2, color=C[w], label=f"{NAME[w].split(' (')[0]}{' (seed 0)' if w == 'pilot' else ''}: {len(v)} of {len(a)}")
    x.set(xscale="log", xlabel="false period (d)", title=f"{FL[fl]}, 300 quiet stars"); x.legend(fontsize=8)
ax[0].set_ylabel("stars"); fig.tight_layout(); fig.savefig(F / "fig_false_periods.png", dpi=150); plt.close(fig)

# 4 example failures (validation stars carry no name)
fig, ax = plt.subplots(3, 2, figsize=(13, 7.2)); a = d[(d.flux == "sap") & (d.set == "pilot") & ~d.is_rotator.astype(bool)]
for x, r in zip(ax[:, 0], a[j.near_orbit(a.hand_period)].itertuples()):
    P = pickle.load(open(LC / f"{int(r.noise_tic)}.pkl", "rb")); t0 = P["sap"][0]["t"][0]
    run = [s_ for s_ in P["sap"] if s_["t"][0] - t0 < 85]; t, f = inj.light_curve([dict(s_, t=s_["t"] - t0) for s_ in run]); x.plot(t, 100 * f, ".", ms=1.5, color="k")
    for k in np.arange(0, 85, r.hand_period): x.axvline(k, color="#c1272d", lw=.6, alpha=.6)
    x.set_title(f"SAP, quiet star TIC {int(r.noise_tic)}: hand rules report {r.hand_period:.1f} d", fontsize=9); x.set_ylabel("flux (%)")
import scorecard as sc
s, sA, res = keep["pdcsap"]; o = pd.DataFrame({k: res[f"pilot{k}"][1].outcome for k in j.SEEDS}); per = pd.DataFrame({k: res[f"pilot{k}"][1].period for k in j.SEEDS})
bad = (~o.isin([*j.GOOD, ev.NONE])).all(axis=1) & res["current"][1].outcome.eq(ev.NONE); truth = sA.set_index("star_id").true_period
print("wrong in all 3 seeds and declined by the current ranker:", int(bad.sum()), "of them true period > 10 d:", int((truth[bad[bad].index] > 10).sum()))
tk = {t["star_id"]: t for t in sc.build_tessval_tasks("tessval_v1_pdcsap", LC.parents[1] / "tess_validation")}
for x, i in zip(ax[:, 1], [i for i in truth[bad[bad].index].sort_values().index if truth[i] > 10][-3:]):
    _, t, f, *_ = sc._load(tk[i]); m = t < 85; x.plot(t[m], 100 * f[m], ".", ms=1.5, color="k"); x.set_title(f"PDCSAP, real rotator: true {truth[i]:.1f} d, pilot ranker says {per.loc[i, 0]:.1f} d", fontsize=9)
[x.set_xlabel("days") for x in ax[-1]]; fig.tight_layout(); fig.savefig(F / "fig_failures.png", dpi=150)
