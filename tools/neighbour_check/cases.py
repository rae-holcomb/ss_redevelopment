"""The stars and signals of the neighbour-check test, and their neighbours' positions from Gaia (P180; PROTOCOL.md, section 6).

Usage: python tools/neighbour_check/cases.py    -> runs/p180/cases.csv, <main>/data/p180/gaia/*.csv
The causes found by P164 and P174 are NOT in cases.csv: only which group a signal belongs to. The Gaia query asks for position, G and colour, nothing on variability.
"""
import sys
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "short_periods"))
import sp_stars as sp  # noqa: E402  pins BLAS threads before numpy
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.io import fits  # noqa: E402

import neighbour_check as nc  # noqa: E402

MAIN = sp.MAIN
RUN, GAIA_DIR = MAIN / "runs" / "p180", MAIN / "data" / "p180" / "gaia"
MIRROR = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"  # same lists as the ESA archive, about ten times faster
REACH, FAINTEST = 240.0, 20.5  # arcsec, G
KEY = HERE.parents[1] / "reports/2026-12-23_p164-short-periods/data/per_star.csv"


def files(tic: int) -> list:
    out = []
    for root in ("data/p147", "data/p140"):
        i = pd.read_csv(MAIN / root / "files_index.csv")
        i = i[(i.tic == tic) & i.relpath.str.endswith("lc.fits")].sort_values("sector")
        f = [MAIN / root / p for p in i.relpath if (MAIN / root / p).exists()]
        out = out or f
    return out


def answers() -> pd.DataFrame:
    """Every period the working method reports on the 570 fresh rotators."""
    out = []
    for w in ("dev", "judge"):
        r = sp.scored(w)
        s = r["stars"].assign(star_id="TIC" + r["stars"].tic.astype(str)).set_index("star_id").rename(columns=dict(period="P_known", period_2="P_known_2"))
        out.append(sp.tf.report(r["wide"], sp.LIMITS).join(s))
    d = pd.concat(out)
    d = d[d.outcome.ne("none")]
    return d.assign(field=np.where(d.source.eq("Kepler"), "Kepler", "cluster"), signal="reported")


def second_signals() -> pd.DataFrame:
    """The 20 second signals that P174 matched, and the main signals of the same stars as a control."""
    n = pd.read_csv(MAIN / "runs/p174/neighbours.csv").merge(pd.read_csv(MAIN / "runs/p174/hints.csv")[["tic", "p1", "ra", "dec", "Tmag"]], on="tic")
    fresh = pd.read_csv(HERE.parent / "own_ranker/fresh_stars.csv").set_index("tic").set
    n["set"] = n.tic.map(fresh).fillna("second-signal check")
    a = n.assign(period=n.p2, signal="second", group="neighbour")
    b = n.assign(period=n.p1, signal="main of second", group="right")
    return pd.concat([a, b])[["tic", "period", "signal", "group", "set", "ra", "dec", "Tmag"]].assign(field="Kepler", source="Kepler", star_id=lambda x: "TIC" + x.tic.astype(str))


def table() -> pd.DataFrame:
    d = answers().reset_index() if "star_id" not in answers().columns else answers()
    k = pd.read_csv(KEY).set_index("star_id")
    cause = d.star_id.map(k.cause)
    short, ok = d.period < 1, d.outcome.eq("correct")
    d["group"] = np.select([ok, short & cause.eq("neighbour"), short], ["right", "neighbour", "other short"], "wrong, 1 d or longer")
    s = second_signals()
    s = s[~((s.signal == "second") & s.tic.isin(d.tic[(d.group == "neighbour")]))]  # the same star and signal
    d = pd.concat([d, s], ignore_index=True)
    return d[["star_id", "tic", "period", "P_known", "outcome", "flux", "agreement", "signal", "group", "set", "field", "source", "Tmag", "contratio", "ra", "dec"]]


def gaia(tic: int, ra: float, dec: float) -> pd.DataFrame:
    """Everything Gaia lists within 4 arcmin down to G = 20.5: position, G, colour. Cached."""
    f = GAIA_DIR / f"TIC{tic}.csv"
    if not f.exists():
        GAIA_DIR.mkdir(parents=True, exist_ok=True)
        q = urllib.parse.urlencode({"-source": "I/355/gaiadr3", "-c": f"{ra:.6f}{dec:+.6f}", "-c.rs": f"{REACH:.0f}", "-out": "Source,RA_ICRS,DE_ICRS,Gmag,BP-RP", "-out.max": "50000", "Gmag": f"<{FAINTEST}"})
        for k in range(4):
            try:
                with urllib.request.urlopen(urllib.request.Request(MIRROR + "?" + q, headers={"User-Agent": "python-urllib"}), timeout=60) as r:
                    txt = r.read().decode()
                break
            except OSError:
                if k == 3:
                    raise
        if "#INFO\tERROR" in txt or "VizieR Astronomical Server" not in txt:
            raise RuntimeError(f"incomplete answer for TIC {tic}")
        rows = [x.split("\t") for x in txt[txt.index("#"):].splitlines() if x and not x.startswith("#")]
        assert [x.strip() for x in rows[0]] == ["Source", "RA_ICRS", "DE_ICRS", "Gmag", "BP-RP"]
        d = pd.DataFrame(rows[3:], columns=["source_id", "ra", "dec", "g_mag", "bp_rp"]).apply(lambda x: pd.to_numeric(x.str.strip(), errors="coerce"))
        assert len(d) and "g_mag" in d, tic
        tmp = f.with_suffix(".part")
        d.to_csv(tmp, index=False)
        tmp.replace(f)
    return pd.read_csv(f)


def tess_mag(G, bp_rp):
    """Gaia -> TESS magnitude, Stassun et al. 2019, eq. 1; a fixed offset without a colour."""
    c = np.asarray(bp_rp, float)
    t = np.asarray(G, float) - 0.00522555 * c**3 + 0.0891337 * c**2 - 0.633923 * c + 0.0324473
    return np.where(np.isfinite(t), t, np.asarray(G, float) - 0.430)


def star_list(tic: int, ra: float, dec: float, size: float) -> tuple:
    """(target first, then every Gaia star bright enough to make a wave of this size; whether Gaia goes deep enough).

    The target is the brightest Gaia star within 6 arcsec; others within half a pixel can't be told from it and are left out (counted in `blended`)."""
    g = gaia(tic, ra, dec)
    g["mag"] = tess_mag(g.g_mag, g.bp_rp)
    g["sep"] = 3600 * np.hypot((g.ra - ra) * np.cos(np.radians(dec)), g.dec - dec)
    near = g[g.sep < 6].sort_values("g_mag")
    me = (near if len(near) else g.sort_values("sep")).iloc[[0]]
    need = nc.faintest_needed(size, me.mag.iloc[0])
    close = (g.sep < 10.5) & (g.source_id != me.source_id.iloc[0])
    o = g[(g.source_id != me.source_id.iloc[0]) & ~close & (g.mag < need)].sort_values("sep")
    return pd.concat([me, o], ignore_index=True).assign(blended=int(close.sum())), bool(need < FAINTEST - 0.5)


if __name__ == "__main__":
    d = table()
    miss = d.ra.isna()
    for i in d.index[miss]:
        h = fits.getheader(files(d.tic[i])[0])
        d.loc[i, ["ra", "dec"]] = h["RA_OBJ"], h["DEC_OBJ"]
    RUN.mkdir(parents=True, exist_ok=True)
    d.to_csv(RUN / "cases.csv", index=False)
    print(d.groupby(["group", "signal", "set", "field"]).size().to_string())
    pos = d.drop_duplicates("tic")
    print(len(d), "signals of", len(pos), "stars; without files:", [t for t in pos.tic if not files(t)])
    with ThreadPoolExecutor(6) as ex:
        n = [len(x) for x in ex.map(lambda r: gaia(r.tic, r.ra, r.dec), pos.itertuples())]
    print("Gaia rows per star", np.percentile(n, [0, 50, 100]))
