"""P73: which TESS pixels carry the coherent signals that SMARTS noise sources put into ranker v1's wrong answers?

For each noise source and sector: fetch a TESScut FFI cutout, take the band-limited (P +- 2/27 1/d) part of the SMARTS
noise stack as a template, and regress every background-subtracted pixel on it. A blended star shows up as a point
source in that map. `fetch` needs the network (public MAST / Gaia queries); `analyse` writes `data/`; `figures` reads only `data/`.

    $PY pixel_check.py fetch CUTDIR && $PY pixel_check.py analyse CUTDIR && $PY pixel_check.py figures
"""
import glob, io, sys, zipfile, warnings
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent; DATA = HERE / "data"; FIG = HERE / "figures"
STACKS = HERE.parents[0] / "2026-11-22_p65-noise-periods" / "data" / "offender_stacks.npz"
# tic: (period band lo, hi, sectors where the stack signal is strong, ra, dec)
SRC = {10001638867: (1.33, 1.45, (6, 9), 84.489044, -69.130707), 10002408980: (1.39, 1.43, (1, 13), 72.63578, -70.076653),
       10001742265: (.965, .985, (11, 12), 82.730118, -66.466553), 10001514155: (.935, .96, (4, 11), 112.248817, -66.898308)}
WIDE = (10001638867, 9, 47)     # also search a 47x47 px (16') field
T0 = 1325.36                    # BTJD of SMARTS t = 0, from cross-correlating 10001742265's stack with its pixels (both sectors agree)


def fetch(cut):
    """Download the cutouts (TESScut) and Gaia DR3 neighbours (G < 16.5, 3.2')."""
    import requests
    jobs = [(T, s, 15) for T, v in SRC.items() for s in v[2]] + [WIDE]
    for T, s, n in jobs:
        out = cut / f"{T}_{s}_{n}"
        if list(out.glob("*.fits")): continue
        ra, dec = SRC[T][3:]
        r = requests.get("https://mast.stsci.edu/tesscut/api/v0.1/astrocut", params=dict(ra=ra, dec=dec, y=n, x=n, units="px", sector=s), timeout=600)
        r.raise_for_status(); zipfile.ZipFile(io.BytesIO(r.content)).extractall(out)
    for T, v in SRC.items():
        q = (f"SELECT source_id,ra,dec,phot_g_mean_mag AS gmag,bp_rp,phot_variable_flag FROM gaiadr3.gaia_source WHERE 1=CONTAINS("
             f"POINT('ICRS',ra,dec),CIRCLE('ICRS',{v[3]},{v[4]},0.053)) AND phot_g_mean_mag<16.5")
        r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=180)
        r.raise_for_status(); pd.read_csv(io.StringIO(r.text)).to_csv(DATA / f"gaia_{T}.csv", index=False)


def band(t, X, P, T=27.):
    """Least-squares component of X at 1/P +- 2/T, with slower terms fitted jointly."""
    u = t - t.mean(); fs = 1 / P + np.arange(-2, 3) / T; slow = np.arange(1, int(.55 / P * T) + 1) / T
    trig = lambda ff: [g(2 * np.pi * f * u) for f in ff for g in (np.cos, np.sin)]
    B = np.column_stack(trig(fs)); L = np.column_stack([np.ones_like(u), u] + trig(slow))
    return B @ np.linalg.lstsq(np.c_[B, L], X, rcond=None)[0][:B.shape[1]]


def load(cut, T, s, n=15):
    from astropy.io import fits; from astropy.wcs import WCS
    h = fits.open(glob.glob(str(cut / f"{T}_{s}_{n}" / "*.fits"))[0]); d = h[1].data
    q = (d["QUALITY"] == 0) & np.isfinite(d["TIME"]); t, F = d["TIME"][q].astype(float), d["FLUX"][q].astype(float)
    ok = np.isfinite(F).all((1, 2)); t, F = t[ok], F[ok]; med = np.median(F, 0)
    return t, F, med, np.median(F[:, med < np.percentile(med, 25)], 1), WCS(h[2].header)


def analyse(cut):
    """Amplitude maps, the target-aperture comparison, the wide search and the sector-9 light curves -> data/."""
    z = np.load(STACKS); st = {int(a): z["flux"][i] for i, a in enumerate(z["tic"])}; rows, maps = [], {}
    stack = lambda t, T: np.interp(t - T0, z["t"], st[T])
    for T, (lo, hi, secs, ra, dec) in SRC.items():
        P = np.sqrt(lo * hi)
        for s in secs:
            t, F, med, bg, w = load(cut, T, s); ny, nx = med.shape; gb = band(t, stack(t, T)[:, None], P)[:, 0]
            xb = band(t, F.reshape(len(t), -1) - bg[:, None], P); m = ((xb * gb[:, None]).mean(0) / gb.std() * np.sqrt(2)).reshape(ny, nx)
            tx, ty = [float(v) for v in w.all_world2pix(ra, dec, 0)]; yy, xx = np.mgrid[:ny, :nx]
            ap = (abs(yy - round(ty)) <= 1) & (abs(xx - round(tx)) <= 1); flux = med[ap].sum() - 9 * np.median(bg)
            W = np.clip(m, 0, None) * (np.hypot(xx - tx, yy - ty) < 4); W[W < .3 * W.max()] = 0
            cx, cy = (W * xx).sum() / W.sum(), (W * yy).sum() / W.sum(); amp = gb.std() * np.sqrt(2)
            rows.append(dict(tic=T, sector=s, P=P, stack_amp_ppm=amp * 1e6, aperture_flux=flux, expected_es=amp * flux, measured_es=m[ap].sum(),
                             ratio=m[ap].sum() / (amp * flux), r_aperture=np.corrcoef(xb.reshape(-1, ny, nx)[:, ap].sum(1), gb)[0, 1], centroid_offset_arcsec=np.hypot(cx - tx, cy - ty) * 21))
            g = pd.read_csv(DATA / f"gaia_{T}.csv"); gx, gy = w.all_world2pix(g.ra, g.dec, 0)
            maps.update({f"{T}_{s}_med": med, f"{T}_{s}_amp": m, f"{T}_{s}_pos": [tx, ty, cx, cy], f"{T}_{s}_gaia": np.c_[gx, gy, g.gmag]})
    T, s, n = WIDE; t, F, med, bg, w = load(cut, T, s, n)
    k = ((t > 1546) & (t < 1554.3)) | ((t > 1559.3) & (t < 1567)); t, F, bg = t[k], F[k], bg[k]   # drop scattered light
    g = stack(t, T); gb = band(t, g[:, None], 1.39)[:, 0]; xb = band(t, F.reshape(len(t), -1) - bg[:, None], 1.39)
    m = ((xb * gb[:, None]).mean(0) / gb.std() * np.sqrt(2)).reshape(n, n); r = m / (xb.std(0).reshape(n, n) * np.sqrt(2))
    c = n // 2; raw = F[:, c - 1:c + 2, c - 1:c + 2].sum((1, 2)) - 9 * bg
    need = next(x for x in rows if x["tic"] == T and x["sector"] == s)["expected_es"]
    print(f"wide field: need {need:.1f} e/s; largest positive pixel with r > 0.6: {m[r > .6].max():.2f} e/s, any r: {m.max():.2f} e/s")
    maps.update(wide_amp=m, wide_r=r, wide_need=need, lc_t=t, lc_stack=g / np.median(g) - 1, lc_raw=raw / np.median(raw) - 1)
    np.savez_compressed(DATA / "maps.npz", **maps); d = pd.DataFrame(rows); d.to_csv(DATA / "summary.csv", index=False); print(d.round(3).to_string())


def figures():
    """All README figures from data/."""
    import matplotlib.pyplot as plt
    z = np.load(DATA / "maps.npz"); d = pd.read_csv(DATA / "summary.csv")
    fig, ax = plt.subplots(4, 4, figsize=(17, 16))
    for i, (T, v) in enumerate(SRC.items()):
        for k, s in enumerate(v[2]):
            med, m = z[f"{T}_{s}_med"], z[f"{T}_{s}_amp"]; tx, ty, cx, cy = z[f"{T}_{s}_pos"]; g = z[f"{T}_{s}_gaia"]; q = d[(d.tic == T) & (d.sector == s)].iloc[0]
            for a, im, kw, ti in ((ax[i, 2 * k], np.log10(np.clip(med - med.min() + 1, 1, None)), dict(cmap="Greys_r"), "log median flux"),
                                  (ax[i, 2 * k + 1], m, dict(cmap="RdBu_r", vmin=-abs(m).max(), vmax=abs(m).max()), f"e/s following the {q.P:.2f} d signal (r = {q.r_aperture:.2f})")):
                fig.colorbar(a.imshow(im, origin="lower", **kw), ax=a, shrink=.75); a.plot(tx, ty, "x", c="tab:orange", ms=11, mew=3, label="noise source")
                a.scatter(g[:, 0], g[:, 1], s=4 * np.clip(17 - g[:, 2], 0, None) ** 1.6, ec="tab:cyan", fc="none", label="Gaia G < 16.5")
                a.set(xlim=(-.5, 14.5), ylim=(-.5, 14.5)); a.set_title(f"TIC {T} s{s}: {ti}", fontsize=9)
    ax[0, 0].legend(fontsize=7, loc="upper left"); fig.tight_layout(); fig.savefig(FIG / "fig_pixel_maps.png", dpi=85)
    f2, ax = plt.subplots(1, 2, figsize=(16, 4.5), width_ratios=(2.4, 1)); t = z["lc_t"]; b = np.arange(t[0], t[-1], .25)
    gap = t < 1557
    for c, k, o, l in (("tab:blue", "lc_stack", 0, "SMARTS noise light curve"), ("tab:orange", "lc_raw", -25, "raw TESS pixels (3x3, background-subtracted; shifted -25)")):
        y = 1e3 * z[k]
        for j, h in enumerate((gap, ~gap)): ax[0].plot(t[h], y[h] - np.median(y[h]) + o, c=c, lw=.9, label=l if j == 0 else None)
    ax[0].set(xlabel="BTJD (d)", ylabel="relative flux (ppt)", title="TIC 10001638867, sector 9: a 1.38 d signal in SMARTS that the pixels do not show"); ax[0].legend(fontsize=8, loc="lower right")
    x = np.arange(len(d)); ax[1].bar(x, d.ratio, color=["tab:red" if t == 10001638867 else "tab:blue" if t in (10002408980, 10001742265) else "0.6" for t in d.tic]); ax[1].axhline(0, c="k", lw=.8); ax[1].axhline(1, c="k", ls=":", lw=1)
    ax[1].set_xticks(x, [f"{str(t)[-7:]}\ns{s}" for t, s in zip(d.tic, d.sector)], fontsize=7); ax[1].set(ylabel="signal in target pixels / SMARTS amplitude", title="dotted: pixels explain the whole signal")
    f2.tight_layout(); f2.savefig(FIG / "fig_hump_and_ratio.png", dpi=95)
    return fig, f2


if __name__ == "__main__":
    warnings.filterwarnings("ignore"); import matplotlib; matplotlib.use("Agg")
    figures() if sys.argv[1] == "figures" else dict(fetch=fetch, analyse=analyse)[sys.argv[1]](Path(sys.argv[2]))
