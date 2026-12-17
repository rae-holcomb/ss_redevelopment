"""Aggregate the item-2 statistics into report/data/ (aggregates only for validation stars; public stars may be per-star).

Run after run5.py on the 5 validation stars (output kept in the main checkout's data/p107/val5/, never in git) and on the
3 public display stars (report data/public3_*).
"""
import json
import os
import sys
from collections import defaultdict

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lcstats as L  # noqa: E402

REP = os.path.join(HERE, "..", "data")
LC = "/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p107/lc"
VAL = "/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p107/val5/v5"
# Validation stars: TICs, class and literature period live only in a gitignored local file (never in git).
_V = pd.read_csv("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/data/p107/val5/val5_stars.csv")
VAL_CLASS = dict(zip(_V.tic, _V.cls))
VAL_TRUTH = {t: p for t, p in zip(_V.tic, _V.truth_period) if p == p}
PUB_CLASS = {188767865: "rotator", 229608472: "quiet", 224596152: "quiet"}
SETS = {"validation5": (VAL, VAL_CLASS), "public3": (os.path.join(REP, "public3"), PUB_CLASS)}


def p2p(f):
    d = np.diff(f)
    return 1.4826 * np.nanmedian(np.abs(d - np.nanmedian(d))) / np.sqrt(2)


def masking_table():
    rows = []
    for name, (pre, cls) in SETS.items():
        m = pd.read_csv(pre + "_mask.csv")
        agg = defaultdict(lambda: [0, 0])
        for b in m.bits:
            for k, (p, n) in json.loads(b).items():
                agg[int(k)][0] += p
                agg[int(k)][1] += n
        for k in sorted(agg):
            rows.append(dict(set=name, what=f"SPOC bit {k}", present_in_tars=agg[k][0], n_spoc=agg[k][1]))
        for a, b, w in [("spoc_good_present", "spoc_good", "SPOC unflagged (bitmask 175)"),
                        ("spoc_bad_present", "spoc_bad", "SPOC flagged (bitmask 175)"),
                        ("spoc_anyflag_present", "spoc_anyflag", "SPOC any flag")]:
            rows.append(dict(set=name, what=w, present_in_tars=int(m[a].sum()), n_spoc=int(m[b].sum())))
        rows.append(dict(set=name, what="TARS cadences absent from SPOC", present_in_tars=int(m.tars_not_in_spoc.sum()),
                         n_spoc=int(m.n_tars.sum())))
        rows.append(dict(set=name, what="star-sectors compared", present_in_tars=len(m), n_spoc=len(m)))
    t = pd.DataFrame(rows)
    t["frac"] = t.present_in_tars / t.n_spoc
    t.to_csv(os.path.join(REP, "tars_masking_vs_spoc.csv"), index=False)
    return t


def junction_and_noise():
    jr, nr = [], []
    for name, (pre, cls) in SETS.items():
        j = pd.read_csv(pre + "_junc.csv")
        j["cls"] = j.tic.map(cls)
        j["jump_ppt"] = j.jump * 1e3
        j = j.drop(columns=["tic"])  # aggregate-only for validation; harmless for public
        j["set"] = name
        if name == "validation5":
            j = j.drop(columns=["sector_a", "sector_b"])  # no sector patterns of validation stars in git
        jr.append(j)
        r = pd.read_csv(pre + "_ramp.csv")
        r["cls"] = r.tic.map(cls)
        r["set"] = name
        r = r.drop(columns=["tic"] + (["sector"] if name == "validation5" else []))
        nr.append(r)
    j = pd.concat(jr)
    j.to_csv(os.path.join(REP, "junction_jumps.csv"), index=False)  # one row per junction, no star IDs
    r = pd.concat(nr)
    r.to_csv(os.path.join(REP, "sector_ramp_rms.csv"), index=False)
    return j, r


def per_star_series(tic):
    """{label: {sector: (t, relflux)}} for the four columns we compare."""
    out = {}
    for prov, col, lab in [("TARS", "raw", "TARS FLUX"), ("TESS-SPOC", "raw", "TESS-SPOC SAP"),
                           ("TESS-SPOC", "pdc", "TESS-SPOC PDCSAP"), ("QLP", "raw", "QLP SAP")]:
        per = {}
        for s, f in L.star_files(LC, tic, prov).items():
            d = L.read(f, prov, col)
            if d is None:
                continue
            t, rf, _ = L.normalised(prov, d)
            if t.size:
                per[s] = (t, rf)
        out[lab] = per
    return out


def p2p_table():
    rows = []
    for name, (_, cls) in SETS.items():
        for tic, c in cls.items():
            for lab, per in per_star_series(tic).items():
                for s, (t, f) in per.items():
                    rows.append(dict(set=name, cls=c, series=lab, sector=s if name == "public3" else np.nan,
                                     p2p_ppt=p2p(f) * 1e3, n=len(t)))
    pd.DataFrame(rows).to_csv(os.path.join(REP, "p2p_noise.csv"), index=False)


def periodograms():
    periods = np.geomspace(0.1, 100, 3000)
    stack = defaultdict(list)
    pub = {}
    for name, (_, cls) in SETS.items():
        for tic, c in cls.items():
            if c != "quiet":
                continue
            for lab, per in per_star_series(tic).items():
                t, f = L.stitched(per)
                pw = L.ls_power(t, f, periods)
                stack[lab].append(pw)
                if name == "public3":
                    pub[f"{tic}|{lab}"] = pw
    np.savez_compressed(os.path.join(REP, "quiet_periodograms.npz"), periods=periods,
                        **{f"stack|{k}": np.median(np.vstack(v), axis=0) for k, v in stack.items()},
                        **{f"pub|{k}": v for k, v in pub.items()}, n_stack=len(stack["TARS FLUX"]))


def display_star(tic=188767865, bin_h=2.0):
    arrs = {}
    for lab, per in per_star_series(tic).items():
        for s, (t, f) in per.items():
            k = np.floor((t - t[0]) * 24 / bin_h).astype(int)
            n = np.bincount(k)
            tb = np.bincount(k, t)[n > 0] / n[n > 0]
            fb = np.bincount(k, f)[n > 0] / n[n > 0]
            arrs[f"{lab}|{s}|t"] = tb
            arrs[f"{lab}|{s}|f"] = fb.astype(np.float32)
    np.savez_compressed(os.path.join(REP, f"display_star_tic{tic}.npz"), **arrs)


def tars_header_summary():
    """Validation rotators: where the per-sector TARS header PER1 lands relative to the literature period (counts only)."""
    truth = VAL_TRUTH
    h = pd.read_csv(VAL + "_tarshdr.csv")
    h = h[h.tic.isin(truth)]
    r = h.PER1 / h.tic.map(truth)
    lab = np.select([np.abs(r - 1) < 0.05, np.abs(r - 0.5) < 0.05 * 0.5 * 2], ["~P", "~P/2"], "other")
    p_lt20 = h.tic.map(truth) < 20
    out = pd.DataFrame(dict(truth_below_20d=p_lt20, where=lab)).value_counts().rename("n_sectors").reset_index()
    out.to_csv(os.path.join(REP, "tars_header_per1_vs_truth.csv"), index=False)
    print(out)
    print("APERTURE values in validation TARS headers:", sorted(pd.read_csv(VAL + "_tarshdr.csv").APERTURE.unique()))


if __name__ == "__main__":
    print(masking_table().to_string())
    junction_and_noise()
    p2p_table()
    periodograms()
    display_star()
    tars_header_summary()
