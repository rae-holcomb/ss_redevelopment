"""P112 pilot: measure every light curve of every pilot star the same way (jumps, noise, ASAS-SN agreement, period recovery, injected signal kept).

Reads ``data/p112/pilot`` (ours), ``data/p112/lc`` (published), ``data/p112/asassn``. Writes to the folder given: ``metrics.csv`` (star x pipeline x
normalisation), ``kept.csv`` (star x pipeline x injected period x phase), ``levels.csv`` (sector levels) and ``curves.npz`` (6-h bins).

Usage: python tools/lc_pilot/evaluate.py OUTDIR [--n-workers 4]
"""
from __future__ import annotations

import argparse
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import select_stars as S  # noqa: E402  (pins BLAS threads before numpy)
import measure as M  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import readers as RD  # noqa: E402

BASE = S.K.OUT.parent
OURS = {"raw3": "3x3 aperture, uncorrected", "raw1": "1 pixel, uncorrected", "cpm1": "unpopular 1 px", "cpm3": "unpopular 3x3", "poly3": "unpopular 3x3 + polynomial"}
REFERENCE = {"cpm1": "raw1", "cpm3": "raw3", "poly3": "raw3", "tglc_aper": "raw3", "tglc_psf": "raw3"}
PUBLISHED = {"TESS-SPOC": ("spoc_sap", "spoc_pdcsap"), "QLP": ("qlp",), "TARS": ("tars",), "TGLC": ("tglc_aper", "tglc_psf"), "CDIPS": ("cdips_raw", "cdips_pca")}
INJ = [(P, ph) for P in (15.0, 30.0, 60.0, 120.0) for ph in (0.0, 0.25)]


def ours(tic: int, sectors, key: str, variant: str) -> list:
    out = []
    for s in sectors:
        p = BASE / "pilot" / "unpopular" / str(tic) / f"s{s:04d}_{variant}.npz"
        if p.exists():
            z = np.load(p)
            ok = np.isfinite(z["time"]) & np.isfinite(z[key])
            out.append(dict(sector=s, camera=int(z["camera"]), ccd=int(z["ccd"]), time=z["time"][ok], flux=z[key][ok].astype(float)))
    return out


def tglc_ours(tic: int, sectors, pipe: str, variant: str) -> list:
    out = []
    for s in sectors:
        f = sorted((BASE / "pilot" / "tglc" / str(tic) / variant / f"s{s:04d}").rglob("*.fits"))
        if f:
            out.append(RD.read_sector(f[0], pipe, keep_levels=True))
    return out


def shared_cadences(a: list, b: list, max_lost: int = 5) -> tuple:
    """Two reductions of the same sectors, cut to the cadences both kept (TGLC's own clipping changes by a few cadences when a signal is injected)."""
    A, B = [], []
    for x, y in zip(a, b):
        _, i, j = np.intersect1d(np.round(x["time"], 5), np.round(y["time"], 5), return_indices=True)
        if x["sector"] != y["sector"] or max(len(x["time"]), len(y["time"])) - i.size > max_lost:
            raise ValueError(f"sector {x['sector']}: the two reductions differ by more than {max_lost} cadences")
        A.append(dict(x, time=x["time"][i], flux=x["flux"][i]))
        B.append(dict(y, time=y["time"][j], flux=y["flux"][j]))
    return A, B


def measure_one(s, name: str, lc: list, keep: bool, g) -> dict:
    j, n = M.joins(lc), M.p2p_noise(lc)
    pick = lambda kind: [abs(x["jump_slope"]) for x in j if x["kind"] == kind and np.isfinite(x["jump_slope"])]  # noqa: E731
    js, jo = pick("sector"), pick("orbit")
    r = dict(tic=s.tic, group=s.group, era=s.era, pipeline=name, keep_levels=keep, n_sectors=len(lc), n_sector_joins=len(js), n_orbit_joins=len(jo),
             jump_sector=np.median(js) if js else np.nan, jump_sector_max=max(js) if js else np.nan, jump_orbit=np.median(jo) if jo else np.nan,
             p2p_30min_ppt=1e3 * np.median([x["p2p_30min"] for x in n]))
    if g is not None:
        r |= {f"ground_{k}": v for k, v in M.ground_agreement(lc, *g).items()}
    if s.group == "rotator" and not keep:
        r |= {k: v for k, v in M.recovery(lc, s.truth_period).items() if np.isscalar(v)}
    return r


def star(row: dict) -> tuple:
    warnings.simplefilter("ignore")
    s = pd.Series(row)
    sectors = list(map(int, s.sectors.split()))
    met, kept, lev, cur = [], [], [], {}
    g = None
    if s.group == "lpv":
        q = S.ground_lc(s.tic, s.ra, s.dec)
        q = q[q.time.between(s.btjd_start - 20, s.btjd_end + 20)]
        gf = 10 ** (-0.4 * (q.mag - q[q.time.between(s.btjd_start, s.btjd_end)].mag.median())).to_numpy() - 1
        g = (q.time.to_numpy(), gf)
        cur[f"{s.tic}|ground|t"], cur[f"{s.tic}|ground|f"] = g
    sets = {k: ours(s.tic, sectors, k, "none") for k in OURS}
    for k in ("tglc_aper", "tglc_psf"):
        sets[f"{k}_ours"] = tglc_ours(s.tic, sectors, k, "none")
    can_keep = {k: True for k in sets}
    for prov, pipes in PUBLISHED.items():
        d = BASE / "lc" / str(s.tic) / prov
        fs = sorted(d.glob("*.fits")) if d.exists() else []
        for p in pipes if fs else ():
            try:
                sets[p] = [RD.read_sector(f, p, keep_levels=p.startswith("spoc")) for f in fs]
                can_keep[p] = p.startswith("spoc")
            except Exception as e:  # noqa: BLE001
                print(s.tic, p, type(e).__name__, str(e)[:100], flush=True)
    for name, secs in sets.items():
        secs = sorted((x for x in secs if x["time"].size), key=lambda x: x["time"][0])
        if not secs:
            continue
        for keep in (False, True) if can_keep[name] else (False,):
            lc = M.normalise(secs, keep)
            met.append(measure_one(s, name, lc, keep, g))
            for x in lc:
                t, f, _ = M.bin_mean(x["time"], x["flux"], 0.25)
                k = f"{s.tic}|{name}|{int(keep)}|{x['sector']}"
                cur[k + "|t"], cur[k + "|f"] = t.astype(np.float32), f.astype(np.float32)
                if keep:
                    lev.append(dict(tic=s.tic, group=s.group, pipeline=name, sector=x["sector"], camera=x["camera"], ccd=x["ccd"], level=1 + float(np.median(x["flux"])),
                                    over_expected=float(np.median(next(q for q in secs if q["sector"] == x["sector"])["flux"])) / (M.TMAG10_E_PER_S * 10 ** (-0.4 * (s.Tmag - 10)))))
    # injected signals: transfer of each correction over that of its uncorrected aperture, levels kept
    def tr(get, key, P, ph):
        a, b = get(key, f"P{P:g}_ph{ph:g}"), get(key, "none")
        if not a or len(a) != len(b):
            return None
        if key.startswith("tglc"):
            a, b = shared_cadences(a, b)
        # one constant for both: the injected signal must not be divided out differently
        c = np.nanmedian(np.concatenate([x["flux"] for x in b]))
        rel = lambda L: [dict(x, flux=x["flux"] / c) for x in L]  # noqa: E731
        return M.transfer(rel(a), rel(b), lambda t: M.slow_signal(t, P, 0.02, ph), min_level_range=0.01)
    for P, ph in INJ:
        get = lambda k, v: ours(s.tic, sectors, k, v)  # noqa: E731
        t = {k: tr(get, k, P, ph) for k in OURS}
        if (P, ph) == (30.0, 0.0):
            for k in ("tglc_aper", "tglc_psf"):
                x = tr(lambda kk, v: tglc_ours(s.tic, sectors, kk, v), k, P, ph)
                if x:
                    t[f"{k}_ours"] = x
        for k, x in t.items():
            if x is None:
                continue
            ref = t.get(REFERENCE.get(k.replace("_ours", ""), k))
            if ref is None:
                continue
            f = M.kept_fraction(x, ref)
            kept.append(dict(tic=s.tic, group=s.group, era=s.era, pipeline=k, period=P, phase=ph, kept_within=f["within"], kept_between=f["between"], kept_total=f["total"],
                             transfer_within=x["within"], shape_residual=x["shape_residual"], n_sectors=x["n_sectors"]))
    return met, kept, lev, cur


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("outdir")
    ap.add_argument("--n-workers", type=int, default=4)
    a = ap.parse_args(argv)
    import determinism
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    rows = pd.read_csv(S.OUTFILE).to_dict("records")
    with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
        res = list(ex.map(star, rows))
    for i, name in enumerate(("metrics", "kept", "levels")):
        pd.DataFrame([x for r in res for x in r[i]]).to_csv(out / f"{name}.csv", index=False, float_format="%.6g")
    np.savez_compressed(out / "curves.npz", **{k: v for r in res for k, v in r[3].items()})
    print({n: sum(len(r[i]) for r in res) for i, n in enumerate(("metrics", "kept", "levels"))})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
