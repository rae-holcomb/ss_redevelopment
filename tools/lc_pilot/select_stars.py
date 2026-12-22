"""P112 star selection, step 2: draw the pilot stars from ``candidates.py``'s tables and write ``datasets/proposed/p112_pilot_stars.csv``.

Rules (every one has a column in the output)
--------------------------------------------
* One window of 4-5 consecutive sectors per star, inside one cadence era (30 min S1-26, 10 min S27-55, 200 s S56-96; 4 sectors in the 200-s
  era to limit the download), every sector served by TESScut, and published by QLP
  for the quiet stars and rotators (preferred for the variables, where QLP is patchier). Long runs: the stretch with most TESS-SPOC sectors.
* 15 long-period variables and 15 quiet stars, five per era; 10 cluster rotators, five in S7-11 and five in S34-37. CDIPS stops at
  S55, so no rotator can have both CDIPS and 200-s data.
* Tmag: the rotators set five Tmag slots per era; the other groups take the closest acceptable star to each slot (200 s: the 10-min slots).
* Light of other TIC stars within 42 arcsec (2 pixels) at most 30 per cent of the star's own; 65 per cent for the rotators,
  because NGC 2516 is crowded and only six of its candidates pass 30.
* Long-period variables: simultaneous ASAS-SN g photometry in the window with >= 25 good points (error < 0.2 mag), a range >= 0.10 mag, and >= 90 per cent of
  the variance of its 5-day medians on timescales longer than about 1.5 sectors.
* TESS-SPOC coverage of the window is preferred (it is the only published source with usable levels), not required.

Ground light curves (~0.4 MB per star, shortlist only) are cached in ``<main checkout>/data/p112/asassn/``.

Usage: python tools/lc_pilot/select_stars.py [--shortlist-only]
"""
from __future__ import annotations

import argparse
import io
import json
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import candidates as K  # noqa: E402  (pins BLAS threads before numpy)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

GROUND = K.OUT.parent / "asassn"
ASASSN = "https://asassn-v3.ifa.hawaii.edu/v3"
OUTFILE = K.ROOT / "datasets" / "proposed" / "p112_pilot_stars.csv"
ERAS = {"30min": (1, 26, 5), "10min": (27, 55, 5), "200s": (56, 96, 4)}  # first, last sector, longest window
NB_MAX, NB_MAX_ROTATOR, NB_RADIUS = 0.30, 0.65, 42.0


def era_of(s: int) -> str:
    return next(e for e, (a, b, _) in ERAS.items() if a <= s <= b)


def windows(foot: set, required: set, spoc: set, extra: set) -> dict:
    """Best window per era: ``{era: [sectors]}``; most SPOC sectors, then most sectors in ``extra``, then the longest, then the earliest."""
    out = {}
    for era, (a, b, longest) in ERAS.items():
        ok = {s for s in foot & required if a <= s <= b}
        w = [list(range(s, s + n)) for n in range(4, longest + 1) for s in ok if set(range(s, s + n)) <= ok]
        if w:
            out[era] = max(w, key=lambda x: (len(set(x) & spoc) / len(x) + 0.5 * len(set(x) & extra) / len(x), len(x), -x[0]))
    return out


def neighbour_fraction(s) -> float:
    """Tmag-band light of other TIC stars within ``NB_RADIUS`` arcsec over the star's own (same measure for every group)."""
    t = K.asu_table("IV/39/tic82", "TIC,Disp,Tmag", **{"-c": f"{s.ra:.5f} {s.dec:+.5f}", "-c.rs": f"{NB_RADIUS:.0f}"})
    if not len(t) or not (t.TIC == s.tic).any():  # the star itself must be in its own cone; if not, the answer is incomplete
        raise RuntimeError(f"incomplete TIC cone for TIC {s.tic}: {len(t)} rows")
    t = t[(t.TIC != s.tic) & (t.Disp.fillna("").astype(str).str.strip() == "")]
    return float(np.nansum(10 ** (-0.4 * (pd.to_numeric(t.Tmag, errors="coerce") - s.Tmag))))


def _get(url: str) -> bytes:
    for k in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "python-urllib"}), timeout=55) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code != 429 or k == 4:
                raise
            time.sleep(float(e.headers.get("Retry-After") or 10) + 1)
    raise RuntimeError(url)


def ground_lc(tic: int, ra: float, dec: float) -> pd.DataFrame | None:
    """ASAS-SN Sky Patrol V3 g-band light curve: ``time`` (BTJD), ``mag``, ``mag_err``, ``camera``; unflagged detections only. Cached."""
    p = GROUND / f"TIC{tic}.csv"
    if not p.exists():
        GROUND.mkdir(parents=True, exist_ok=True)
        rows = json.loads(_get(f"{ASASSN}/stars/cone?ra={ra:.6f}&dec={dec:.6f}&r=8"))["rows"]
        time.sleep(2.1)  # anonymous limit: 30 requests a minute
        txt = _get(f"{ASASSN}/stars/{rows[0]['star_id']}/lc?format=csv").decode() if rows else "# no source within 8 arcsec\n"
        time.sleep(2.1)
        tmp = p.with_suffix(".tmp")
        tmp.write_text(txt)
        tmp.replace(p)
    txt = p.read_text()
    if txt.startswith("# no source"):
        return None
    d = pd.read_csv(io.StringIO(txt), comment="#")
    d = d[(d.band == "g") & (d.detected == 1) & (d.quality == 0) & (d.mag_err < 0.2)]
    return pd.DataFrame(dict(time=d.bjd - 2457000.0, mag=d.mag, mag_err=d.mag_err, camera=d.camera)).reset_index(drop=True)


def ground_window(g: pd.DataFrame | None, t0: float, t1: float) -> dict:
    """Is the star slow and smooth during its own window? ``g_range`` = 5-95 per cent range of 5-day medians [mag]; ``g_slow_frac`` = share of
    their variance that a polynomial with one term per ~27 d follows (timescales longer than ~1.5 sectors)."""
    out = dict(g_n=0, g_range=np.nan, g_slow_frac=np.nan)
    if g is None:
        return out
    w = g[g.time.between(t0, t1)]
    out["g_n"] = len(w)
    b = w.groupby(np.floor((w.time - t0) / 5.0)).agg(t=("time", "median"), m=("mag", "median"), n=("mag", "size"))
    b = b[b.n >= 2]
    deg = max(2, int(round((t1 - t0) / 27.0)))
    if len(b) < deg + 4:
        return out
    x = (b.t - 0.5 * (t0 + t1)) / (0.5 * (t1 - t0))
    r = b.m - np.polyval(np.polyfit(x, b.m, deg), x)
    dof = (len(b) - 1) / (len(b) - deg - 1)
    return dict(out, g_range=float(np.percentile(b.m, 95) - np.percentile(b.m, 5)), g_slow_frac=float(1 - dof * r.var(ddof=0) / b.m.var(ddof=0)))


def sector_dates() -> pd.DataFrame:
    """Start and end (BTJD) of every sector, from the MAST time stamps of the QLP records of candidate stars (metadata query, cached)."""
    from astroquery.mast import Observations
    prod = pd.read_csv(K.OUT / "products.csv")
    q = prod[prod["product"] == "QLP"]
    need, tics = set(q.sector), []
    while need:  # few stars that between them have every sector
        best = q[q.sector.isin(need)].groupby("tic").sector.nunique().idxmax()
        tics.append(int(best))
        need -= set(q[q.tic == best].sector)

    def fetch():
        o = Observations.query_criteria(target_name=[str(t) for t in tics], provenance_name="QLP", dataproduct_type="timeseries")
        return pd.DataFrame(dict(sector=[int(x) for x in o["sequence_number"]], start=[float(x) - 56999.5 for x in o["t_min"]],
                                 end=[float(x) - 56999.5 for x in o["t_max"]]))
    return K.C._cached(f"sector-dates:{tics}", fetch).groupby("sector").agg(start=("start", "min"), end=("end", "max"))


def pick(slots, pool: pd.DataFrame, rank, max_per_ccd: int = 2) -> pd.DataFrame:
    """One star per Tmag slot: smallest |dTmag| - bonus, never the same star twice, at most ``max_per_ccd`` from one camera/CCD/sector."""
    left, got, used = pool.copy(), [], {}
    for s in slots:
        for i in ((left.Tmag - s).abs() - rank(left)).sort_values().index:
            key = left.at[i, "first_ccd"]
            if used.get(key, 0) < max_per_ccd:
                used[key] = used.get(key, 0) + 1
                got.append(left.loc[i].to_dict() | dict(tmag_slot=float(s)))
                left = left.drop(i)
                break
    return pd.DataFrame(got)


def table() -> pd.DataFrame:
    """One row per (candidate star, era) that has a window, with every selection criterion that needs no light curve."""
    c = pd.read_csv(K.OUT / "candidates.csv", dtype={"gaia_dr2": "Int64"})
    prod, foot = pd.read_csv(K.OUT / "products.csv"), pd.read_csv(K.OUT / "footprint.csv")
    ps = {k: set(g.sector) for k, g in prod.groupby(["tic", "product"])}
    fs = {k: g.set_index("sector") for k, g in foot.groupby("tic")}
    dates, rows = sector_dates(), []
    for s in c.to_dict("records"):
        t = s["tic"]
        if t not in fs:
            continue
        have = {p: ps.get((t, p), set()) for p in K.PROVENANCES}
        foot = set(fs[t].index)
        need = {"rotator": have["QLP"] & have["CDIPS"], "quiet": have["QLP"], "lpv": foot}[s["group"]]
        for era, w in windows(foot, need, have["TESS-SPOC"], have["QLP"] | have["TGLC"]).items():
            f = fs[t].loc[w]
            cc = [f"{int(a)}/{int(b)}" for a, b in zip(f.camera, f.ccd)]
            row = dict(s, era=era, sectors=" ".join(map(str, w)), n_sectors=len(w), camera_ccd=" ".join(cc),
                       n_ccd_changes=sum(x != y for x, y in zip(cc[:-1], cc[1:])), first_ccd=f"{w[0]}:{cc[0]}",
                       btjd_start=round(float(dates.start[w[0]]), 2), btjd_end=round(float(dates.end[w[-1]]), 2))
            for p, name in (("TESS-SPOC", "n_spoc"), ("QLP", "n_qlp"), ("TARS", "n_tars"), ("CDIPS", "n_cdips"), ("TGLC", "n_tglc")):
                row[name] = len(set(w) & have[p])
            rows.append(row)
    return pd.DataFrame(rows)


def fill(d: pd.DataFrame, col_fn, workers: int = 4) -> list:
    with ThreadPoolExecutor(workers) as ex:
        return list(ex.map(col_fn, d.itertuples()))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--shortlist-only", action="store_true", help="stop before fetching ground-based light curves")
    ap.add_argument("--n-ground", type=int, default=32, help="long-period variables per era to check against ASAS-SN")
    a = ap.parse_args(argv)
    d = table()
    print(d.groupby(["group", "era"]).tic.nunique().unstack(), flush=True)

    # rotators first: they set the Tmag slots
    r = d[(d.group == "rotator") & d.era.isin(["30min", "10min"])].copy()
    r["nb_frac"] = fill(r, neighbour_fraction)
    r = r[r.nb_frac <= NB_MAX_ROTATOR]
    parts, slots = [], {}
    lo, hi = r.Tmag.min(), r.Tmag.max()
    for era in ("30min", "10min"):
        pool = r[(r.era == era) & ~r.tic.isin([t for p in parts for t in p.tic])]
        got = pick(np.linspace(lo, hi, 5), pool, lambda x: 0 * x.Tmag, max_per_ccd=99)
        assert len(got) == 5, f"only {len(got)} rotators for {era}"
        slots[era] = np.sort(got.Tmag.to_numpy())
        parts.append(got)
    slots["200s"] = slots["10min"]
    print("Tmag slots", {k: v.round(2).tolist() for k, v in slots.items()}, flush=True)

    taken: set = set()
    for group in ("quiet", "lpv"):
        for era in ("200s", "30min", "10min"):  # hardest first
            pool = d[(d.group == group) & (d.era == era) & ~d.tic.isin(taken)].copy()
            dist = np.min(np.abs(pool.Tmag.to_numpy()[:, None] - slots[era][None]), axis=1)
            pool["key"] = dist - 0.4 * pool.n_spoc / pool.n_sectors
            pool = pool.sort_values("key").head(60 if group == "quiet" else 2 * a.n_ground).copy()
            pool["nb_frac"] = fill(pool, neighbour_fraction)
            pool = pool[pool.nb_frac <= NB_MAX]
            if group == "lpv":
                pool = pool.head(a.n_ground)
                print(f"lpv {era}: {len(pool)} to check against ASAS-SN", flush=True)
                if a.shortlist_only:
                    continue
                g = [ground_window(ground_lc(s.tic, s.ra, s.dec), s.btjd_start, s.btjd_end) for s in pool.itertuples()]
                pool = pool.assign(**pd.DataFrame(g, index=pool.index))
                ok = (pool.g_n >= 25) & (pool.g_range >= 0.10) & (pool.g_slow_frac >= 0.90)
                print(f"    {int(ok.sum())} pass; failed on points {int((pool.g_n < 25).sum())}, range {int((pool.g_range < 0.1).sum())}, "
                      f"smoothness {int((pool.g_slow_frac < 0.9).sum())}", flush=True)
                pool = pool[ok]
            got = pick(slots[era], pool, lambda x: 0.4 * x.n_spoc / x.n_sectors)
            taken |= set(got.tic)
            parts.append(got)
    if a.shortlist_only:
        return 0
    f = pd.concat(parts, ignore_index=True)
    assert not set(f.tic) & K.forbidden_tics() and f.tic.is_unique
    f["spoc_covered"] = f.n_spoc == f.n_sectors
    f["star_id"] = "TIC" + f.tic.astype(str)
    cols = ["star_id", "tic", "gaia_dr2", "group", "era", "sectors", "n_sectors", "camera_ccd", "n_ccd_changes", "Tmag", "tmag_slot", "nb_frac",
            "var_type", "truth_period", "truth_period_2", "amp_ground_mag", "g_n", "g_range", "g_slow_frac", "Vmag", "spoc_covered", "n_spoc", "n_qlp",
            "n_tars", "n_tglc", "n_cdips", "ra", "dec", "ecl_lat", "Teff", "btjd_start", "btjd_end", "source_name", "truth_ref"]
    f = f[cols].sort_values(["group", "era", "Tmag"]).round({"nb_frac": 4, "g_range": 3, "g_slow_frac": 3, "Tmag": 3, "tmag_slot": 3})
    f.to_csv(OUTFILE, index=False)
    print(f.groupby(["group", "era"]).agg(n=("tic", "size"), t_min=("Tmag", "min"), t_max=("Tmag", "max"), spoc=("spoc_covered", "sum")), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
