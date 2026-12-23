"""Small tables and light-curve cuts for this report, from data/p138 in the main checkout. Run once; make_figures.py reads only data/."""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO / "claude_files"), str(REPO / "tools" / "quiet_stars")]
import eclipse_followup as fu  # noqa: E402
import eclipse_review as rv  # noqa: E402
import eclipse_screen as es  # noqa: E402
from eclipse_recheck import paths  # noqa: E402

W, OUT = rv.WORK, HERE / "data"
for f in ("diagnose_stars.csv", "diagnose_missed_ls.csv", "cal_tune.csv", "cal_judge.csv", "pool_stars.csv.gz", "followup_events.csv", "followup_repeat.csv", "followup_catalog.csv", "impact.json", "orbit_edge.csv"):
    shutil.copy2(W / f, OUT / f)
s = pd.read_csv("/".join(map(str, [W, "suspects.csv"]))).drop(columns=["rank_snr"])
v = pd.read_csv(REPO / "tools/quiet_stars/eclipse_verdicts.csv")
v.merge(s.drop(columns=["flag", "flag_flip"]), on="tic").to_csv(OUT / "suspects.csv", index=False, float_format="%.6g")

old = pd.read_csv(rv.DATA / "p113/bulk_checks/lc_sectors_all_spoc_v2.csv.gz", low_memory=False)
old[old.tic.eq(233738966) & old.flux_column.eq("PDCSAP_FLUX")][["sector", "bls_n_events", "bls_dip_to_bump", "bls_depth_snr"]].to_csv(OUT / "removed_star_sectors.csv", index=False)

lc = {}
P = {t: r for t, r in zip(*[pd.read_csv(OUT / "followup_repeat.csv")[c] for c in ("tic", "P_all")])}
P[85790810] = 396.002
for t in (85790810, 185014825, 33831432, 349373467):
    d = rv.load(t)
    t0 = 2914.863 if t == 85790810 else rv.passing_fold(t)["t0"]
    lc[f"{t}_eph"] = np.array([P[t], t0])
    for k in ("sap", "pdcsap"):
        a, y = rv.flat_all(d[k])
        g, b = es.regular(a, y, 30 / 1440) if t != 85790810 else (a, y)
        ok = np.isfinite(b)
        lc[f"{t}_{k}"] = np.array([g[ok], b[ok]], dtype=np.float32 if t == 85790810 else float)
    lc[f"{t}_raw"] = np.concatenate([np.array([x[1], x[2]]) for x in d["sap"]], axis=1)[:, ::3] if t == 85790810 else np.zeros((2, 0))
p = paths()
for t, sec, t0 in fu.EVENTS:
    r = fu.raw([f for f in p[t] if f"-s{sec:04d}" in f][0])
    m = np.abs(r["TIME"] - t0) < 1.0
    lc[f"ev_{t}_{sec}_{t0}"] = np.array([r["TIME"][m] - t0, r["SAP_FLUX"][m], r["PDCSAP_FLUX"][m], r["SAP_BKG"][m]])
f = rv.passing_fold(38607851)
a, y = rv.flat_all([x for x in rv.load(38607851)["pdcsap"] if x[0] in f["sectors"]])
lc["edge_38607851"], lc["edge_38607851_eph"] = np.array([a, y]), np.array([f["period"], f["t0"]])
np.savez_compressed(OUT / "light_curves.npz", **lc)
pg = HERE / "figures" / "all_suspects"
pg.mkdir(exist_ok=True)
print(json.dumps({q.name: q.stat().st_size // 1024 for q in OUT.iterdir()}))
