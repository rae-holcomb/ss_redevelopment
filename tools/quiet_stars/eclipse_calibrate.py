#!/usr/bin/env python3
"""P138 step 3: set and test the limits of ``eclipse_screen`` (rules: ``ECLIPSE_CHECK.md``).

  measure --half tune|judge  -> data/p138/cal/<set>_<tic>.pkl in the main checkout (reads the quiet stars from Data_Vault once; resumable)
  tune                       -> best limits on the tuning half (prints them; copy into ``eclipse_screen.Limits``)
  score --half judge         -> data/p138/cal_<half>.csv, one row per star, with the committed limits

Usage: nice -n 15 python tools/quiet_stars/eclipse_calibrate.py measure --half tune --n-workers 6
"""
from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path[:0] = [str(REPO / "claude_files"), str(HERE)]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import argparse  # noqa: E402
import itertools  # noqa: E402
import os  # noqa: E402
import pickle  # noqa: E402
from concurrent.futures import ProcessPoolExecutor  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import catalogs as cat  # noqa: E402
import eclipse_screen as es  # noqa: E402

DATA = cat.main_checkout() / "data"
OUT = DATA / "p138" / "cal"
QUIET_LC = DATA / "p138" / "quiet_lc"
QUALITY = "hard"
SEED = 138
N_QUIET = 600
MAX_QUIET_FLAGGED = 0.03
GRID = dict(pair_snr=(8., 10., 12., 15., 20., 30.), pair_ratio=(1.25, 1.5, 2.), single_snr=(15., 25., 40., 80.), single_ratio=(1.5, 2., 3.),
            fold_snr=(8., 10., 12., 15., 20.), fold_ratio=(1.25, 1.5, 2.), sap_factor=(1., 1.5, 2., 3.))


def quiet_stars() -> pd.DataFrame:
    """The 600 calibration quiet stars and their half."""
    have = sorted(int(p.stem) for p in (DATA / "p139" / "lc").glob("*.pkl"))
    s = pd.read_csv(REPO / "datasets/proposed/p113_spoc_quiet_stars.csv.gz", usecols=["tic", "passed"], low_memory=False)
    ok = sorted(set(have) & set(s.tic[s.passed]))
    pick = np.random.default_rng(SEED).permutation(ok)[:N_QUIET]
    return pd.DataFrame(dict(tic=pick, half=np.where(np.arange(pick.size) % 2 == 0, "tune", "judge")))


def signal(tic: int) -> dict:
    """The dips injected into one star."""
    r = np.random.default_rng([SEED, tic])
    P = float(np.exp(r.uniform(np.log(0.5), np.log(60))))
    return dict(P=P, t0=float(r.uniform(0, P)), depth=float(10 ** r.uniform(np.log10(0.0005), -1)), dur=float(0.12 * (P / 3) ** (1 / 3) * r.uniform(0.5, 1.3)),
                second=float(r.uniform(0.1, 1)) if r.random() < 0.5 else 0.0)


def dips(t, s: dict, exposure: float):
    """Relative flux (<= 0) of the injected dips: trapezoids with 20% ingress, averaged over the exposure."""
    out = np.zeros(t.size)
    for off in (np.arange(5) - 2) / 5 * exposure:
        for ph, d in ((0.0, s["depth"]), (0.5, s["depth"] * s["second"])):
            x = np.abs((t + off - s["t0"] - ph * s["P"] + s["P"] / 2) % s["P"] - s["P"] / 2)
            out -= d * np.clip((s["dur"] / 2 - x) / (0.2 * s["dur"]), 0, 1) / 5
    return out


def n_eclipses(secs, s: dict) -> int:
    """Eclipses (primary) with data at their centre."""
    t = np.concatenate([t for _, t, _ in secs])
    c = np.round((t - s["t0"]) / s["P"])
    return int(np.unique(c[np.abs(t - s["t0"] - c * s["P"]) < s["dur"] / 4]).size)


def load_pickle(tic: int) -> dict:
    return pickle.load(open(QUIET_LC / f"{tic}.pkl", "rb"))


def read_quiet(half: str) -> int:
    """Copy the half's quiet light curves from Data_Vault to ``QUIET_LC`` (one process, resumable)."""
    from eclipse_recheck import paths
    QUIET_LC.mkdir(parents=True, exist_ok=True)
    q, p = quiet_stars(), paths()
    todo = [int(t) for t in q.tic[q.half.eq(half)] if not (QUIET_LC / f"{t}.pkl").exists()]
    for t in todo:
        save(load_files(p[t]), QUIET_LC / f"{t}.pkl")
    return len(todo)


def load_files(paths) -> dict:
    """Both fluxes of every sector. ``QUALITY`` also drops the cadences SPOC flags for scattered light, which the pipeline's default mask keeps:
    in SAP they put dips into many stars at once, and flagged 13-26% of the quiet tuning stars. The flags do not depend on the star's own flux."""
    from tess_lc import load_tess_sector
    out = {"sap": [], "pdcsap": []}
    for p in paths:
        for k, col in (("sap", "SAP_FLUX"), ("pdcsap", "PDCSAP_FLUX")):
            d = load_tess_sector(p, flux_column=col, quality=QUALITY)
            if d["time"].size >= 50:
                out[k].append((int(d["sector"]), d["time"], d["flux"]))
    return out


def save(obj, f: Path) -> None:
    tmp = f.with_suffix(f".tmp{os.getpid()}")
    with open(tmp, "wb") as fh:
        pickle.dump(obj, fh, protocol=5)
    os.replace(tmp, f)


def one(job) -> int:
    kind, tic, half, src = job
    f = OUT / f"{kind}_{tic}.pkl"
    if f.exists():
        return 0
    rec = dict(kind=kind, tic=tic, half=half)
    fl = load_files(src) if kind == "eb" else load_pickle(tic)
    if kind == "inj":
        s = signal(tic)
        for k, secs in fl.items():
            fl[k] = [(sec, t, (1 + y) * (1 + dips(t, s, float(np.median(np.diff(t))))) - 1) for sec, t, y in secs]
        rec.update(s, n_ecl=n_eclipses(fl["sap"], s))
    rec["m"] = es.measure_star(fl)
    save(rec, f)
    return 1


def jobs(half: str) -> list:
    v = pd.read_csv(REPO / "datasets/proposed/p135_periodic_vars.csv")
    v = v[v.cls.str.startswith("EB") & v.split.eq(half)]
    i = pd.read_csv(DATA / "p114" / "files_index.csv")
    i = i[i["product"].eq("spoc") & i.status.eq("done") & i.tic.isin(v.tic)].drop_duplicates(["tic", "sector"])
    out = [("eb", int(t), half, [str(DATA / "p114" / "lc" / r) for r in g.relpath]) for t, g in i.groupby("tic")]
    q = quiet_stars()
    return out + [(k, int(t), half, None) for t in q.tic[q.half.eq(half)] for k in ("quiet", "inj")]


def load_half(half: str) -> list:
    out = []
    for kind, tic, *_ in jobs(half):
        r = pickle.load(open(OUT / f"{kind}_{tic}.pkl", "rb"))
        r["s"] = es.scores(r.pop("m"))
        out.append(r)
    return out


def tune() -> es.Limits:
    v = pd.read_csv(REPO / "datasets/proposed/p135_periodic_vars.csv").set_index("tic")
    recs = load_half("tune")
    quiet = [r["s"] for r in recs if r["kind"] == "quiet"]
    ebs = [r["s"] for r in recs if r["kind"] == "eb" and v.cls[r["tic"]] != "EB_contact"]
    inj = [r["s"] for r in recs if r["kind"] == "inj" and r["n_ecl"] >= 2]
    # each route separately first: which stars does (limit, ratio, sap_factor) flag? then combine by OR
    def route(kind, snr, ratio, fac):
        lim = es.Limits(**{f"{r}_snr": (snr if r == kind else np.inf) for r in ("pair", "single", "fold")}, **{f"{kind}_ratio": ratio}, sap_factor=fac)
        return [np.array([bool(es.decide(s, lim)) for s in grp]) for grp in (quiet, ebs, inj)]
    R = {(k, a, b, c): route(k, a, b, c) for k in ("pair", "single", "fold") for a in GRID[f"{k}_snr"] for b in GRID[f"{k}_ratio"] for c in GRID["sap_factor"]}
    rows = []
    for c in GRID["sap_factor"]:
        opts = [[(a, b) for a in GRID[f"{k}_snr"] for b in GRID[f"{k}_ratio"]] for k in ("pair", "single", "fold")]
        for p, s, f in itertools.product(*opts):
            q, e, i = (R["pair", *p, c][n] | R["single", *s, c][n] | R["fold", *f, c][n] for n in range(3))
            rows.append((*p, *s, *f, c, q.mean(), e.mean(), i.mean()))
    d = pd.DataFrame(rows, columns=["pair_snr", "pair_ratio", "single_snr", "single_ratio", "fold_snr", "fold_ratio", "sap_factor", "quiet", "eb", "inj"])
    d["score"] = d.eb + d.inj
    d.to_csv(DATA / "p138" / "tune_grid.csv", index=False, float_format="%.5g")
    ok = d[d.quiet <= MAX_QUIET_FLAGGED].sort_values(["score", "pair_snr", "fold_snr", "single_snr"], ascending=False)
    print(f"{len(quiet)} quiet, {len(ebs)} EBs, {len(inj)} injected; {len(ok)} of {len(d)} grid points allowed")
    print(ok.head(12).round(4).to_string(index=False))
    for cap in (0.0, 0.01, 0.02, 0.03, 0.05, 0.1):
        b = d[d.quiet <= cap + 1e-9].sort_values("score", ascending=False)
        print("cap", cap, b.head(1).round(3).to_dict("records"))
    return ok.iloc[0]


def score(half: str) -> pd.DataFrame:
    v = pd.read_csv(REPO / "datasets/proposed/p135_periodic_vars.csv").set_index("tic")
    rows = []
    for kind, tic, *_ in jobs(half):
        r = pickle.load(open(OUT / f"{kind}_{tic}.pkl", "rb"))
        s, m = es.scores(r["m"]), r["m"]
        row = {k: x for k, x in r.items() if k != "m"} | dict(routes=";".join(es.decide(s)), routes_flip=";".join(es.decide(es.scores(m, flip=True))), n_sectors=len({x for f in m["sap"]["folds"] for x in f["sectors"]}))
        if kind == "eb":
            row.update(cls=v.cls[tic], P=v.p_orb[tic], depth=v.depth1[tic], dur=v.width1[tic] * v.p_orb[tic])
        for k, x in s.items():
            b = max(x["folds"], default=(0, 0, 0))
            row.update({f"{k}_pair": x["pair_snr"], f"{k}_pair_ratio": x["pair_ratio"], f"{k}_single": x["single_snr"], f"{k}_fold": b[0], f"{k}_fold_ratio": b[1]})
        rows.append(row)
    d = pd.DataFrame(rows)
    d["flag"], d["flag_flip"] = d.routes.ne(""), d.routes_flip.ne("")
    d.to_csv(DATA / "p138" / f"cal_{half}.csv", index=False, float_format="%.5g")
    print(half, d.groupby("kind")[["flag", "flag_flip"]].agg(["sum", "size"]).to_string())
    return d


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("step", choices=["measure", "tune", "score"])
    ap.add_argument("--half", choices=["tune", "judge"], default="tune")
    ap.add_argument("--n-workers", type=int, default=1)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if a.step == "measure":
        print("read from the drive", read_quiet(a.half), flush=True)
        j = jobs(a.half)
        with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
            print(a.half, "jobs", len(j), "new", sum(ex.map(one, j, chunksize=4)))
    elif a.step == "tune":
        tune()
    else:
        score(a.half)


if __name__ == "__main__":
    main()
