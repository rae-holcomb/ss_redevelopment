"""P124, second half: how often do the current ``unpopular`` version and the triple report a period on quiet stars?
Protocol: reports/2026-12-22_p124-false-periods/PROTOCOL.md

python tools/lc_pilot/false_periods.py draw                      -> data/stars.csv (100 stars; catalogue and footprint queries only)
python tools/lc_pilot/false_periods.py fetch [--streams 3]       -> <main checkout>/data/p124/cutouts/ (resumable; stops above 55 GB, or if the sizes predict more)
python tools/lc_pilot/false_periods.py score [--n-workers 4]     -> data/answers.csv, data/apertures.csv; light curves in <main checkout>/data/p124/lc/
python tools/lc_pilot/false_periods.py verify                    -> data/verify.csv (needs the Data_Vault drive: published light curves)
"""
from __future__ import annotations

import argparse
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import tune_unpopular as T  # noqa: E402  (pins BLAS threads before numpy)
import fast_unpopular as F  # noqa: E402
import fetch_cutouts as FC  # noqa: E402
import measure as M  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pick_unpopular as K  # noqa: E402

S, ROOT = FC.S, Path(__file__).resolve().parents[2]
D = ROOT / "reports" / "2026-12-22_p124-false-periods" / "data"
BASE = S.K.OUT.parents[1] / "p124"
PUBLISHED = Path("/Volumes/Data_Vault/p102_quiet_noise")
SEED, CAP_GB, LEN = 124, 55.0, 4
TMAG10 = 16300.0                                                         # e-/s at Tmag 10 with the real TESS PRF (P131, 176 stars); fixed here, whatever the module's default
ERAS = {"30min": (1, 26), "10min": (27, 55)}
BINS = {(10.0, 11.5): 12, (11.5, 12.5): 19, (12.5, 13.5): 19}            # stars per era
PER_CONE = 3                                                             # per era: neighbours on the sky share systematics
SETTINGS = {"NP": F.BASE_NOPOLY, "PO": F.BASE_POLY, "C": dict(n=100, reg=1.0, k=100, terms=0, preg=0.0)}
VERSIONS = {"current": (("NP",), None), "triple": (("NP", "PO", "C"), "vote"), "with polynomial": (("PO",), None), "C": (("C",), None), "plain aperture": (("plain",), None)}
SAME, ORBIT = K.SAME, (12.5, 15.0)


# --- stars ----------------------------------------------------------------------------------------------------------------

def eligible() -> pd.DataFrame:
    """Catalogue-quiet stars that passed P102's light-curve checks (before its cap on the pool's composition), never used here, not in a validation set."""
    p = pd.read_csv(ROOT / "datasets" / "proposed" / "p102_noise_pool_v3_1.csv.gz")
    p = p[p.catalog_class.eq("quiet") & p.lc_class.isin(["quiet", "systematic_common_mode"])]
    p = p[~p.tic.isin(S.K.forbidden_tics()) & ~p.tic.isin(pd.read_csv(S.OUTFILE).tic)]
    c = pd.read_csv(S.K.OUT.parents[1] / "p102" / "candidates.csv.gz", usecols=["tic", "ra", "dec"], low_memory=False).drop_duplicates("tic")
    return p.merge(c, on="tic", validate="one_to_one")


def runs(sectors: set, a: int, b: int) -> list:
    """Every run of ``LEN`` consecutive sectors inside [a, b]."""
    return [list(range(s, s + LEN)) for s in sorted(sectors) if a <= s and s + LEN - 1 <= b and set(range(s, s + LEN)) <= sectors]


def draw() -> pd.DataFrame:
    """Random order; each star gets the first era and brightness bin that still has room, and a random run of 4 sectors that MAST serves."""
    p, rng = eligible(), np.random.default_rng(SEED)
    p = p.sort_values("tic").iloc[rng.permutation(len(p))]
    room = {(e, b): n for e in ERAS for b, n in BINS.items()}
    cones, out = {}, []
    for s in p.itertuples():
        b = next((b for b in BINS if b[0] <= s.Tmag < b[1]), None)
        pub = {int(x) for x in s.sectors.strip("[]").split(",") if x.strip()}
        eras = list(ERAS) if rng.random() < 0.5 else list(ERAS)[::-1]
        for e in eras:
            if b is None or not room[e, b] or cones.get((e, s.cone), 0) >= PER_CONE or not runs(pub, *ERAS[e]):
                continue
            foot = S.K.footprint(pd.DataFrame([dict(tic=s.tic, ra=s.ra, dec=s.dec)]))
            ok = runs(pub & set(foot.sector), *ERAS[e])
            if not ok:
                print("MAST does not serve 4 sectors", s.tic, e)
                continue
            w = ok[rng.integers(len(ok))]
            f = foot.drop_duplicates("sector").set_index("sector").loc[w]
            room[e, b] -= 1
            cones[e, s.cone] = cones.get((e, s.cone), 0) + 1
            out.append(dict(tic=s.tic, ra=s.ra, dec=s.dec, Tmag=s.Tmag, era=e, sectors=" ".join(map(str, w)), camera_ccd=" ".join(f"{a}/{c}" for a, c in zip(f.camera, f.ccd)),
                            cone=s.cone, lc_class=s.lc_class, catalog_reasons=s.catalog_reasons, pool_pipeline=s.pipeline, n_sectors_published=len(pub)))
            break
        if not any(room.values()):
            break
    print("places left:", {k: v for k, v in room.items() if v})
    m = pd.DataFrame(out)
    return m.iloc[rng.permutation(len(m))].reset_index(drop=True)        # download order


# --- cutouts --------------------------------------------------------------------------------------------------------------

def fetch(m: pd.DataFrame, streams: int) -> int:
    FC.CUT = BASE / "cutouts"
    FC.CUT.mkdir(parents=True, exist_ok=True)
    j = pd.DataFrame([dict(tic=s.tic, ra=s.ra, dec=s.dec, era=s.era, sector=int(k), size=50) for s in m.itertuples() for k in s.sectors.split()])
    stop = []

    def gb():
        """(on disk, predicted total) from the mean size per era so far."""
        x = j.assign(mb=[(lambda f: f.stat().st_size / 1e6 if f else np.nan)(FC.path_of(r.tic, r.sector, r.size)) for r in j.itertuples()])
        mean = x.era.map(x.groupby("era").mb.mean())
        return x.mb.sum() / 1e3, x.mb.fillna(mean).fillna(200.0).sum() / 1e3, x.groupby("era").mb.count().min()

    def one(r):
        if stop:
            return
        FC.get(r)
        have, want, n = gb()
        if have > CAP_GB or (n >= 15 and want > CAP_GB):
            stop.append((have, want))
    with ThreadPoolExecutor(streams) as ex:
        list(ex.map(one, j.itertuples()))
    miss = [(int(x.tic), int(x.sector)) for x in j.itertuples() if not FC.path_of(x.tic, x.sector, x.size)]
    print("STOPPED: size cap" if stop else "DONE", stop, len(j) - len(miss), "of", len(j), "GB (have, predicted)", [round(x, 1) for x in gb()[:2]], "missing", miss, flush=True)
    return 1 if miss else 0


# --- light curves and answers -----------------------------------------------------------------------------------------------

def star(row: dict) -> tuple:
    warnings.simplefilter("ignore")
    import pixel_injection as PI
    s, c0 = pd.Series(row), time.process_time()
    FC.CUT = BASE / "cutouts"
    lcs, ap = {k: [] for k in ("plain", *SETTINGS)}, []
    for k in map(int, s.sectors.split()):
        path = FC.path_of(s.tic, k, 50)
        t, f = F.load(path)
        cut = PI.read_cutout(path)
        r, c = cut.pixel_of(s.ra, s.dec)
        q = F.solve(t, f, r, c, s.Tmag, np.zeros((1, t.size)), list(SETTINGS.values()))
        for n in lcs:
            v = F.version(q, None if n == "plain" else F.name(SETTINGS[n]))
            g = np.isfinite(v)
            lcs[n].append(dict(sector=k, camera=0, ccd=0, time=t[g], flux=v[g]))
        try:                                                             # share of a star's light in the 3x3 aperture, from the real TESS PRF
            psf = PI.TessPRF.for_cutout(cut, root=S.K.OUT.parents[1] / "tess_prf")((50, 50), r, c)
            i, j = int(round(r)), int(round(c))
            own = float(psf[i - 1:i + 2, j - 1:j + 2].sum()) * PI.star_flux(s.Tmag, TMAG10)
        except Exception as e:  # noqa: BLE001  (a missing PRF must not cost the star its answers)
            print("no PRF", s.tic, k, e, flush=True)
            own = np.nan
        ap.append(dict(tic=s.tic, sector=k, aperture_flux=float(np.median(lcs["plain"][-1]["flux"])), own_flux=own))
    out, keep = [], {}
    for n, lc in lcs.items():
        x = M.normalise(lc, False)
        P, con = T.answer(x)
        noise = 1e3 * float(np.median([z["p2p_30min"] for z in M.p2p_noise(x)]))
        out.append(dict(tic=s.tic, setting=n, found=P, contrast=con, noise_ppt=noise))
        keep[f"{n}|t"], keep[f"{n}|f"] = np.concatenate([z["time"] for z in x]), np.concatenate([z["flux"] for z in x]).astype(np.float32)
        keep[f"{n}|s"] = np.concatenate([np.full(len(z["time"]), z["sector"]) for z in x])
    (BASE / "lc").mkdir(exist_ok=True)
    np.savez_compressed(BASE / "lc" / f"{s.tic}.npz", **keep)
    print(f"{s.tic} {time.process_time() - c0:.0f} s CPU", flush=True)
    return out, ap


def _safe(row: dict) -> tuple:
    try:
        return star(row)
    except Exception as e:  # noqa: BLE001  (one bad star must not stop the others; it is listed as missing)
        print("FAILED", row["tic"], type(e).__name__, e, flush=True)
        return [], []


def reported(a: pd.DataFrame) -> pd.DataFrame:
    """One row per star and version: the period reported (nan = none)."""
    w, out = a.set_index(["tic", "setting"])[["found", "contrast"]].unstack("setting"), []
    for n, (v, rule) in VERSIONS.items():
        for tic, r in w.iterrows():
            ans = [(r["found"][k], r["contrast"][k]) for k in v]
            out.append(dict(tic=tic, version=n, found=K.combine(ans, rule) if rule else ans[0][0]))
    return pd.DataFrame(out)


# --- is a reported period real? ---------------------------------------------------------------------------------------------

def semi_amplitude(t, f, P: float, sector) -> float:
    """Least-squares sinusoid at period ``P`` with one offset per sector (relative flux)."""
    X = np.column_stack([np.sin(2 * np.pi * t / P), np.cos(2 * np.pi * t / P), *[(sector == k).astype(float) for k in np.unique(sector)]])
    return float(np.hypot(*np.linalg.lstsq(X, f, rcond=None)[0][:2]))


def judge(P: float, ours: float, plain_period: float, amps: dict, elsewhere: dict) -> str:
    """The rule of PROTOCOL.md. ``amps``: semi-amplitude at P in uncorrected light curves of the same sectors; ``elsewhere``: periods our pipeline finds in published
    light curves, same and other sectors."""
    near = lambda x: np.isfinite(x) and abs(x / P - 1) <= SAME  # noqa: E731
    match = [k for k, v in elsewhere.items() if near(v)]
    if match and not ORBIT[0] <= P <= ORBIT[1]:
        return "likely real"
    if not match and not near(plain_period) and amps and min(amps.values()) < 0.5 * ours:
        return "false"
    return "uncertain"


def verify(m: pd.DataFrame, a: pd.DataFrame) -> pd.DataFrame:
    from tess_lc import load_tess_sector
    if not (PUBLISHED / "files_index.csv").exists():
        raise SystemExit("plug in the Data_Vault drive")
    ix = pd.read_csv(PUBLISHED / "files_index.csv", usecols=["tic", "product", "sector", "relpath"])
    r = reported(a)
    r = r[r.found.notna() & r.version.isin(["current", "triple", "with polynomial", "C"])]
    out = []
    for tic, g in r.groupby("tic"):
        win = set(map(int, m.set_index("tic").sectors[tic].split()))
        z = np.load(BASE / "lc" / f"{tic}.npz")
        pub, where = {}, {}
        for q in ix[ix.tic == tic].itertuples():
            for col in ("SAP_FLUX", "PDCSAP_FLUX") if q.product == "spoc" else ("SAP_FLUX",):
                try:
                    d = load_tess_sector(PUBLISHED / q.relpath, flux_column=col)
                except Exception as e:  # noqa: BLE001
                    print("skip", tic, q.relpath, col, e, flush=True)
                    continue
                if np.isfinite(d["flux"]).sum() > 100:
                    pub.setdefault((q.product, col, q.sector in win), []).append(dict(sector=int(q.sector), camera=0, ccd=0, time=d["time"], flux=d["flux"]))
        for k, x in pub.items():                                         # flux may be stored around 0 or around 1; both end as relative flux - 1
            pub[k] = [dict(y, flux=y["flux"] - np.nanmedian(y["flux"])) for y in x]
            where[f"{k[0]} {k[1]} {'same' if k[2] else 'other'}"] = T.answer(pub[k])[0]
        plain = float(a[(a.tic == tic) & (a.setting == "plain")].found.iloc[0])
        for q in g.itertuples():
            own = VERSIONS[q.version][0]                                 # the version whose own answer is the reported one
            n = min(own, key=lambda v: abs(np.nan_to_num(a[(a.tic == tic) & (a.setting == v)].found.iloc[0], nan=1e9) - q.found))
            amp = lambda lab: semi_amplitude(z[f"{lab}|t"], z[f"{lab}|f"], q.found, z[f"{lab}|s"])  # noqa: E731,B023
            amps = {"plain aperture": amp("plain")}
            for k, x in pub.items():
                if k[2] and k[1] == "SAP_FLUX":
                    t, f, sec = (np.concatenate(v) for v in ([y["time"] for y in x], [y["flux"] for y in x], [np.full(len(y["time"]), y["sector"]) for y in x]))
                    ok = np.isfinite(t) & np.isfinite(f)
                    amps[f"{k[0]} SAP"] = semi_amplitude(t[ok], f[ok], q.found, sec[ok])
            out.append(dict(tic=tic, version=q.version, found=q.found, from_setting=n, amp_ours=amp(n), plain_period=plain, verdict=judge(q.found, amp(n), plain, amps, where),
                            amps="; ".join(f"{k} {1e3 * v:.2f}" for k, v in amps.items()), published="; ".join(f"{k} {v:.2f}" for k, v in where.items())))
    return pd.DataFrame(out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("step", choices=("draw", "fetch", "score", "verify"))
    ap.add_argument("--streams", type=int, default=3)
    ap.add_argument("--n-workers", type=int, default=4)
    a = ap.parse_args(argv)
    D.mkdir(parents=True, exist_ok=True)
    if a.step == "draw":
        m = draw()
        if set(m.tic) & S.K.forbidden_tics():
            raise SystemExit("validation stars are off limits")
        m.to_csv(D / "stars.csv", index=False)
        print(m.groupby("era").agg(stars=("tic", "size"), cones=("cone", "nunique")), len(m))
        return 0
    m = pd.read_csv(D / "stars.csv")
    if a.step == "fetch":
        return fetch(m, a.streams)
    if a.step == "score":
        import determinism
        FC.CUT = BASE / "cutouts"
        ready = [r for r in m.to_dict("records") if all(FC.path_of(r["tic"], int(k), 50) for k in r["sectors"].split())]
        with ProcessPoolExecutor(a.n_workers, initializer=determinism.init_worker) as ex:
            r = list(ex.map(_safe, ready))
        pd.DataFrame([x for y in r for x in y[0]]).to_csv(D / "answers.csv", index=False, float_format="%.6g")
        pd.DataFrame([x for y in r for x in y[1]]).to_csv(D / "apertures.csv", index=False, float_format="%.6g")
        print("DONE", sum(bool(y[0]) for y in r), "of", len(m), "stars scored", flush=True)
        return 0
    verify(m, pd.read_csv(D / "answers.csv")).to_csv(D / "verify.csv", index=False, float_format="%.5g")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
