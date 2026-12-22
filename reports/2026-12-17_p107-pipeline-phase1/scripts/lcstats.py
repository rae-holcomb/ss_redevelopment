"""P107 phase 1, item 2: per-product light-curve readers and comparison statistics (TARS vs TESS-SPOC vs QLP vs TGLC/eleanor-lite).

Inputs are per-star folders <root>/<tic>/<PROVENANCE>/*.fits as written by fetch5.py. Nothing here writes per-star results
into the repo; callers aggregate.
"""
from __future__ import annotations

import glob
import re
from pathlib import Path

import numpy as np
from astropy.io import fits

# Raw (not short-window detrended) column per product, plus the detrended one where it exists.
COLS = {
    "TARS": dict(time="TIME", raw="FLUX", qual=None),                      # CPM-corrected; the only flux column
    "TESS-SPOC": dict(time="TIME", raw="SAP_FLUX", pdc="PDCSAP_FLUX", qual="QUALITY"),
    "QLP": dict(time="TIME", raw="SAP_FLUX", det="KSPSAP_FLUX", qual="QUALITY"),
    "TGLC": dict(time="time", raw="aperture_flux", psf="psf_flux", det="cal_aper_flux", qual="TESS_flags"),
    "GSFC-ELEANOR-LITE": dict(time="TIME", raw="RAW_FLUX", det="CORR_FLUX", qual="QUALITY"),
}
SPOC_DEFAULT = 175


def sector_of(path: str) -> int:
    m = re.search(r"-s(\d{4})", Path(path).name) or re.search(r"_s(\d{4})", Path(path).name)
    return int(m.group(1))


def read(path: str, prov: str, col: str = "raw") -> dict:
    c = COLS[prov]
    with fits.open(path) as h:
        d = h[1].data
        if c[col] not in d.columns.names or c["time"] not in d.columns.names:
            return None              # e.g. a stray non-light-curve product in the TESS-SPOC folder
        t = np.asarray(d[c["time"]], float)
        f = np.asarray(d[c[col]], float)
        q = np.asarray(d[c["qual"]]).astype(np.int64) if c.get("qual") else np.zeros(t.size, np.int64)
        hdr = dict(h[1].header) if prov == "TARS" else {}
    return dict(time=t, flux=f, quality=q, sector=sector_of(path), header=hdr)


def star_files(root, tic, prov):
    fs = sorted(glob.glob(str(Path(root) / str(tic) / prov / "*.fits")))
    out = {}
    for f in fs:
        s = sector_of(f)
        with fits.open(f) as h:
            if COLS[prov]["raw"] not in h[1].columns.names:
                continue
        if s > 200:          # TESS-SPOC multi-sector/odd products (e.g. s1751): not single sectors
            continue
        out.setdefault(s, f)
    return out


def good(prov, d, mask="default"):
    ok = np.isfinite(d["time"]) & np.isfinite(d["flux"])
    if prov == "TESS-SPOC" and mask == "default":
        ok &= (d["quality"] & SPOC_DEFAULT) == 0
    elif prov in ("QLP", "GSFC-ELEANOR-LITE") and mask == "default":
        ok &= d["quality"] == 0
    elif prov == "TGLC" and mask == "default":
        ok &= d["quality"] == 0
    return ok


def normalised(prov, d, mask="default"):
    ok = good(prov, d, mask)
    t, f = d["time"][ok], d["flux"][ok]
    med = np.nanmedian(f) if f.size else np.nan
    return t, f / med - 1.0, med


def match_times(t_ref, t, tol):
    """Boolean over t_ref: a cadence of t within tol (days)."""
    if t.size == 0:
        return np.zeros(t_ref.size, bool)
    ts = np.sort(t)
    i = np.clip(np.searchsorted(ts, t_ref), 1, ts.size - 1)
    dmin = np.minimum(np.abs(ts[i] - t_ref), np.abs(ts[i - 1] - t_ref))
    return dmin <= tol


def masking_vs_spoc(tars: dict, spoc: dict) -> dict:
    """Which SPOC cadences survive in the TARS file (same sector). Returns counts by SPOC quality bit."""
    cad = np.nanmedian(np.diff(spoc["time"]))
    tt = tars["time"][np.isfinite(tars["time"]) & np.isfinite(tars["flux"])]
    st = spoc["time"]
    fin = np.isfinite(st)
    present = match_times(st[fin], tt, 0.45 * cad)
    q = spoc["quality"][fin]
    sap_ok = np.isfinite(spoc["flux"][fin])
    res = dict(n_spoc=int(fin.sum()), n_tars=int(tt.size), cad_min=float(cad * 1440))
    bad = (q & SPOC_DEFAULT) != 0
    res["spoc_good_present"] = int((present & ~bad & sap_ok).sum()); res["spoc_good"] = int((~bad & sap_ok).sum())
    res["spoc_bad_present"] = int((present & bad).sum()); res["spoc_bad"] = int(bad.sum())
    res["spoc_anyflag_present"] = int((present & (q != 0)).sum()); res["spoc_anyflag"] = int((q != 0).sum())
    bits = {}
    for b in range(17):
        m = (q & (1 << b)) != 0
        if m.any():
            bits[1 << b] = (int((present & m).sum()), int(m.sum()))
    res["bits"] = bits
    # TARS cadences that SPOC does not have at all
    res["tars_not_in_spoc"] = int((~match_times(tt, st[fin], 0.45 * cad)).sum())
    return res


def edge_stats(t, f, edge=1.0):
    """Orbit split at the largest gap; medians of the first/last `edge` days of each orbit (relative flux)."""
    if t.size < 20:
        return None
    gaps = np.diff(t)
    k = int(np.argmax(gaps))
    orbits = [(t[: k + 1], f[: k + 1]), (t[k + 1:], f[k + 1:])] if gaps[k] > 0.5 else [(t, f)]
    out = []
    for to, fo in orbits:
        if to.size < 10:
            continue
        a = np.nanmedian(fo[to < to[0] + edge]); b = np.nanmedian(fo[to > to[-1] - edge])
        out.append(dict(t0=to[0], t1=to[-1], start=a, end=b))
    return out


def junctions(per_sector: dict, edge=1.0, max_gap=3.0):
    """Jumps at boundaries between consecutive data stretches (orbit-to-orbit inside a sector, and sector-to-sector when the
    next sector starts within max_gap days). per_sector: {sector: (t, relflux)}. Returns list of dict(kind, jump)."""
    segs = []
    for s in sorted(per_sector):
        t, f = per_sector[s]
        es = edge_stats(t, f, edge)
        if not es:
            continue
        for j, e in enumerate(es):
            segs.append(dict(sector=s, orbit=j, **e))
    segs.sort(key=lambda e: e["t0"])
    out = []
    for a, b in zip(segs[:-1], segs[1:]):
        if b["t0"] - a["t1"] > max_gap:
            continue
        out.append(dict(kind="orbit" if a["sector"] == b["sector"] else "sector", sector_a=a["sector"], sector_b=b["sector"],
                        jump=b["start"] - a["end"]))
    return out


def ramp_amp(t, f, edge=1.0):
    es = edge_stats(t, f, edge)
    if not es:
        return np.nan
    return float(np.nanmax([max(abs(e["start"]), abs(e["end"])) for e in es]))


def stitched(per_sector: dict, timestep=1800.0):
    t = np.concatenate([per_sector[s][0] for s in sorted(per_sector)])
    f = np.concatenate([per_sector[s][1] for s in sorted(per_sector)])
    o = np.argsort(t)
    t, f = t[o], f[o]
    dt = timestep / 86400
    idx = np.round((t - t[0]) / dt).astype(int)
    n = idx.max() + 1
    s = np.zeros(n); c = np.zeros(n)
    np.add.at(s, idx, f); np.add.at(c, idx, 1)
    ok = c > 0
    return (t[0] + np.arange(n) * dt)[ok], (s / np.where(ok, c, 1))[ok]


def ls_power(t, f, periods):
    from astropy.timeseries import LombScargle
    """LS power on a regular frequency grid (0.01-10.01 c/d, step 2e-4 c/d), interpolated onto ``periods``."""
    f = f - np.nanmean(f)
    freq = np.arange(0.01, 10.01, 2e-4)
    pw = LombScargle(t, f).power(freq, method="fast")
    return np.interp(1.0 / periods, freq, pw)
