"""How often does the TESS search find the second period of stars known to have two? (P174; PROTOCOL.md, "K2 recovery test")

Usage: python tools/two_signals/k2_test.py [--n-workers 6]   -> runs/p174/k2_recovery.csv, k2_peaks.csv
"""
import argparse
import json
import os
import pickle
from concurrent.futures import ProcessPoolExecutor

import search as s  # pins BLAS before numpy
import numpy as np
import pandas as pd
from astropy.io import fits

import determinism
import kepler_check as kc
from grade import CLEAR, isolation
from k2_fetch import OUT
from tess_lc import load_tess_sector


def same(p, q) -> bool:
    """Is p the published period q: within 5%, or within 0.5/27 cycles per day?"""
    return bool(abs(p / q - 1) <= 0.05 or abs(1 / p - 1 / q) <= 0.5 / 27)


def pickled(tic, files) -> str:
    """The star's light curves in the format of the other star sets (as tools/spoc_training/pilot.py read_star)."""
    out = OUT / "lc" / f"{tic}.pkl"
    if not out.exists():
        d = {k: [] for k in s.FLUXES}
        for f in sorted(files):
            share = float(fits.getheader(f, 1).get("CROWDSAP") or 1.0)
            for k in s.FLUXES:
                x = load_tess_sector(f, flux_column=k.upper() + "_FLUX")
                if x["time"].size:
                    d[k].append(dict(t=np.asarray(x["time"], float), f=np.asarray(x["flux"], float) + 1.0, share=share, sector=x["sector"]))
        out.parent.mkdir(parents=True, exist_ok=True)
        with open(out.with_suffix(".tmp"), "wb") as h:
            pickle.dump(d, h, protocol=5)
        os.replace(out.with_suffix(".tmp"), out)
    return str(out)


def one(job):
    r, files, k = job
    path = pickled(r["tic"], files)
    rows, peaks = [], []
    for fl in s.FLUXES:
        x = s.load(path, fl)
        row = dict(tic=r["tic"], flux=fl, n=len(x))
        if len(x) >= 2:
            pk = s.search_star((r["tic"], path, r["p1"], r["Tmag"], fl))
            peaks += pk
            ok = [q for q in pk if q["cls"] == "separate" and q["S"] >= k[fl] and q["n_repeat"] >= 2 and q["cycles"] >= 3]
            p1, span = pk[0]["p1"], pk[0]["span"]
            S = s.share(*s.spectra(x, [p1]))
            q, iso = kc.peak(S, r["p2"])
            L = S / s.levels(fl, r["Tmag"], len(x), r["tic"])[0]
            row |= dict(p1_tess=p1, p1_visible=pk[0]["S1"] >= k[fl], p2_near=q, isolation=iso, present=iso >= CLEAR, amp1=pk[0]["amp1"], amp2=s.amplitude(x, r["p2"], [p1]),
                        S_at_p2=float(L[np.abs(s.FREQ - 1 / r["p2"]) <= 0.5 / 27].max()), reported=ok[0]["p2"] if ok else np.nan)
            if ok:
                f = any(same(ok[0]["p2"], r[c]) for c in ("p2", "p3", "p4") if np.isfinite(r[c]))
                row |= dict(found=f, other=not f, clear=isolation(L, s.PER, ok[0]["p2"], span) >= CLEAR)
        rows.append(row)
    return rows, peaks


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-workers", type=int, default=6)
    a = ap.parse_args()
    d, ix = pd.read_csv(s.HERE / "k2_stars.csv"), pd.read_csv(OUT / "files_index.csv")
    lim = json.load(open(s.RUN / "limit.json"))
    jobs = [(r, [str(OUT / f) for f in ix[ix.tic == r["tic"]].relpath], lim) for r in d.to_dict("records")]
    with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
        res = list(ex.map(one, jobs))
    t = pd.DataFrame([x for r, _ in res for x in r])
    for c in ("found", "other", "clear", "present", "p1_visible"):
        t[c] = t[c].eq(True)
    t = d.drop(columns=["ra", "dec"]).merge(t, on="tic")
    t["like_rotators"] = t.Tmag.between(8, 13.5) & (t.contratio < 0.2)
    t.to_csv(s.RUN / "k2_recovery.csv", index=False, float_format="%.6g")
    pd.DataFrame([x for _, r in res for x in r]).to_csv(s.RUN / "k2_peaks.csv", index=False, float_format="%.6g")
    u = t[t.n >= 2]
    print(u.assign(found_clear=u.found & u.clear, missed_present=~u.found & u.present, not_present=~u.present).groupby(["flux", "like_rotators"])[
        ["found", "found_clear", "other", "present", "missed_present", "not_present", "p1_visible"]].sum().join(u.groupby(["flux", "like_rotators"]).size().rename("stars")))
