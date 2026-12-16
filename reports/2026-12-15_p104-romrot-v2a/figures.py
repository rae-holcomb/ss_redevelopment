"""P104: rehearse the romrot_v2a quick set (every 10th dev star, P <= 35.5 d) at F146 17, 19, 21 and make the report's figures.

Writes data/rehearsal.csv (delete it to re-score), data/summary.json and figures/*.png."""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "benchmarks"), str(ROOT / "tools")]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import argparse  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import make_romrot_v2a as gen  # noqa: E402
import scorecard as sc  # noqa: E402

FIG, CSV = HERE / "figures", HERE / "data" / "rehearsal.csv"

if __name__ == "__main__":
    if not CSV.exists():
        tasks = [t for m in (17, 19, 21) for t in sc.build_tasks(argparse.Namespace(synthetic=None, manifest=f"romrot_quick_v2a_m{m}"))]
        with ProcessPoolExecutor(3, initializer=determinism.init_worker) as ex:
            rows = list(ex.map(partial(sc.score_one_star, pipeline_methods=sc.DEFAULT_PIPELINE_METHODS, rel_tol=0.1), tasks))
        ps, _ = sc.flatten(rows)
        ps.to_csv(CSV.with_suffix(".tmp"), index=False)
        CSV.with_suffix(".tmp").replace(CSV)
    ps = pd.read_csv(CSV)
    ps["snr"] = ps.meta_rvar_f146_mmag * ps.meta_f_blend / ps.meta_sigma_mmag
    S = {"n": len(ps), "errors": int(ps.error.notna().sum()),
         "outcomes": {int(k): g.final_outcome.value_counts().to_dict() for k, g in ps.groupby("meta_f146")}}

    # 1. what was drawn
    m = gen.load()
    fig, ax = plt.subplots(2, 4, figsize=(15, 6))
    panels = [("P_eq", "period (d)", True), ("rvar_kep_mmag", "Kepler-band Rvar (mmag)", True), ("decay_days", "spot decay time (d)", True),
              ("decay_rot", "spot decay time (rotations)", True), ("shear", "shear", False), ("spots_at_once", "spots at once", True),
              ("incl_deg", "inclination (deg)", False), ("covering_peak", "peak spot coverage", True)]
    for a, (c, lab, log) in zip(ax.flat, panels):
        x = m[c][m[c] > 0] if log else m[c]
        a.hist(x, np.geomspace(x.min(), x.max(), 41) if log else 40, color="C0")
        if log:
            a.set_xscale("log")
        a.set_xlabel(lab)
    ax.flat[-1].axvline(0.5, color="k", ls="--")
    fig.suptitle("romrot_v2a: all 3,750 stars")
    fig.tight_layout(); fig.savefig(FIG / "distributions.png", dpi=120); plt.close(fig)

    # 2. outcomes against period and against amplitude / noise
    fig, ax = plt.subplots(2, 3, figsize=(14, 7), sharey=True)
    for row, (col, edges, lab) in enumerate((("true_period", np.geomspace(0.1, 35.5, 7), "true period (d)"),
                                             ("snr", np.geomspace(0.01, 300, 7), "diluted Rvar / per-point noise"))):
        for a, (mag, g) in zip(ax[row], ps.groupby("meta_f146")):
            b = pd.cut(g[col], edges)
            x = np.sqrt(edges[:-1] * edges[1:])
            n = g.groupby(b, observed=False).size().to_numpy()
            for out, color in (("correct", "C0"), ("diffrot", "C1")):
                k = g.final_outcome.eq(out).groupby(b, observed=False).sum().to_numpy()
                p = np.where(n > 0, k / np.maximum(n, 1), np.nan)
                a.errorbar(x, p, np.sqrt(p * (1 - p) / np.maximum(n, 1)), marker="o", capsize=2, color=color, label=out)
            a.set(xscale="log", xlabel=lab, ylim=(0, 1), title=f"F146 = {mag}" if row == 0 else "")
    ax[0, 0].legend(); ax[0, 0].set_ylabel("fraction of stars"); ax[1, 0].set_ylabel("fraction of stars")
    fig.suptitle("Rehearsal on the quick set (current pipeline)")
    fig.tight_layout(); fig.savefig(FIG / "success.png", dpi=120); plt.close(fig)

    # 3. examples at F146 17: successes and the highest-S/N failures
    g = ps[ps.meta_f146 == 17].sort_values("snr", ascending=False)
    ok = g[g.final_outcome == "correct"]
    bad = g[~g.final_outcome.isin(["correct", "diffrot"])]
    pick = pd.concat([ok.iloc[[len(ok) // 6, len(ok) // 2]], bad.head(3)]) if len(ok) > 2 else bad.head(5)
    man = m.set_index("star_id")
    fig, ax = plt.subplots(len(pick), 1, figsize=(12, 2.1 * len(pick)), sharex=True)
    for a, r in zip(np.atleast_1d(ax), pick.itertuples()):
        lc = gen.make_romrot(man.loc[r.star_id].to_dict() | {"star_id": r.star_id}, 17)
        a.plot(lc.time, 100 * lc.flux, ".", ms=1.5, color="0.6")
        s = man.loc[r.star_id]
        a.plot(lc.time, 100 * s["f_blend_m17"] * gen.romrot_signal(s.to_dict()), color="C3", lw=.8)
        a.set_title(f"{r.final_outcome}   P = {r.true_period:.2f} d   decay {s.decay_rot:.1f} rot   shear {s.shear:+.2f}   amplitude/noise {r.snr:.1f}", fontsize=9)
        a.set_ylabel("flux (%)")
    np.atleast_1d(ax)[-1].set_xlabel("time (d)")
    fig.suptitle("F146 17: two recovered stars, then the three highest-S/N failures (red: noise-free signal)")
    fig.tight_layout(); fig.savefig(FIG / "examples.png", dpi=120); plt.close(fig)

    (HERE / "data" / "summary.json").write_text(json.dumps(S, indent=1))
    print(json.dumps(S, indent=1))
