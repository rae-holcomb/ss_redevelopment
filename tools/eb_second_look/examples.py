#!/usr/bin/env python3
"""P136: light curves, folds and ACFs of example stars for the report. Usage: examples.py <data/p114/lc> <report data dir>  (writes examples.npz)"""
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "claude_files"), str(REPO / "benchmarks")]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import eclipse_look as el  # noqa: E402
import scorecard as sc  # noqa: E402
from acf_utils import compute_acf  # noqa: E402
from tess_lc import load_tess_star  # noqa: E402

FALSE = ["smarts-tess-v1.0-022589", "smarts-tess-v1.0-012421", "smarts-tess-v1.0-009049", "smarts-tess-v1.0-013174"]  # dev, full year


def main(lcroot: str, out: str) -> None:
    det = pd.read_csv(f"{out}/detections.csv")
    s = pd.read_csv(REPO / "datasets/proposed/p135_periodic_vars.csv").set_index("star_id")
    t = pd.read_csv(f"{out}/eb_outcomes.csv")
    j = det[det.source.eq("EB sample, judge") & det.outcome.eq("right")].sort_values("depth")
    good = list(j.star_id.iloc[[0, len(j) // 2]])
    miss = t[t.cls.eq("EB_unequal") & t.split.eq("judge") & t.after.eq("none") & t.in_reach].sort_values("depth", ascending=False)
    pick = [(x, "false") for x in FALSE] + [(x, "recovered") for x in good] + [(x, "missed") for x in miss.star_id.iloc[:2]]
    # Quiet-pool stars that gained the most significant periods (rows.jsonl of quiet_check.py), read from Data_Vault through the links.
    quiet, looks = Path(lcroot).parent / "quiet", {}
    for r in map(json.loads, open(quiet / "rows.jsonl")):
        P, w = el.decide(r["looks"], r["p_max"]) if r["final_period"] is None else (None, None)
        if P and w["snr"] > 85:
            looks[r["star_id"]] = w["period"]
    known = set(pd.read_csv(REPO / "datasets/tess_validation_v1.csv").tic.astype(int))
    assert not known & {int(q[3:]) for q in looks}, "a validation star: do not name it"
    pick += [(x, "quiet pool") for x in looks]
    d, meta = {}, []
    for k, (star, kind) in enumerate(pick):
        if kind == "false":
            _, tt, f = sc._load(dict(kind="file", path=REPO / "data/smarts_dev" / f"{star}.fits", star_id=star, true_period=1.0, load_kwargs={}))[:3]
            P = float(det[det.star_id.eq(star) & det.source.str.endswith("full-year")].period.iloc[0])
        elif kind == "quiet pool":
            lc = load_tess_star(sorted((quiet / "lc" / "spoc" / star).glob("*lc.fits")), flux_column="SAP_FLUX")
            tt, f, P = lc.time, lc.flux, looks[star]
        else:
            lc = load_tess_star(sorted(Path(f"{lcroot}/{s['product'][star]}/{star}").glob("*lc.fits")), flux_column="SAP_FLUX")
            tt, f, P = lc.time, lc.flux, float(s.p_orb[star])
        ok = np.isfinite(f)
        m = el.measure(tt[ok], f[ok], P)
        y = el.flatten(tt[ok], f[ok], max(0.45 * P, 0.5))
        lags, acf = compute_acf(tt, f)
        n = np.searchsorted(lags, 6 * P)
        d |= {f"t{k}": tt[ok].astype("f4"), f"f{k}": f[ok].astype("f4"), f"y{k}": y.astype("f4"), f"lag{k}": lags[:n].astype("f4"), f"acf{k}": acf[:n].astype("f4")}
        meta.append(dict(star_id=star, kind=kind, period=m["period"], depth=m["depth"], snr=m["snr"], failed=";".join(el.failed_tests(m))))
    np.savez_compressed(f"{out}/examples.npz", **d)
    pd.DataFrame(meta).to_csv(f"{out}/examples.csv", index=False)
    print(pd.DataFrame(meta).to_string())


if __name__ == "__main__":
    main(*sys.argv[1:3])
