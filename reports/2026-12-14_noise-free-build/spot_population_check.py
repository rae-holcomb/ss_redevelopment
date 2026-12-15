"""Are the simulated stars' spot populations physical? Spot count, covering fraction and burn-in, ours and SMARTS's. ~2 min.

Needs data/smarts_dev (pass its path) for the SMARTS panels. Writes data/smarts_spot_population.csv, data/spot_population.csv
and figures/fig_spot_population.png, figures/fig_burn_in.png.

SMARTS numbers come from its recipe (Claytor+2022 Eqs. 3-8 and butterpy's emergence code): rate 0.87 x activity spots/day at
cycle maximum, peak flux drop 3e-4 x activity x (width / mean width)^2, lifetimes in rotations. They ignore the cycle
phase and any burn-in, so they are upper estimates of a typical year.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "tools")]
import run_noise_free as rnf  # noqa: E402  (pins BLAS before numpy)
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from astropy.io import fits  # noqa: E402

ss = rnf.ss
BLUE, ORANGE, GREY = "#2a6f97", "#c2571a", "#9aa5ab"
RATE = 0.871  # butterpy spots/day at activity 1
P = np.array(rnf.PERIODS)


def old_count(period, decay_rot=5.0, activity=1.0):
    """Spots at once under a fixed daily rate (our first version, and SMARTS)."""
    decay = period * decay_rot
    return RATE * activity * 0.5 * np.sqrt(np.pi) * (decay + np.maximum(2, decay / 5))


def smarts_table(root):
    m = pd.read_csv(ROOT / "datasets" / "dev_medium_clean_v2.csv")
    width = 10 * np.exp(-0.25 * np.arange(5))
    n = np.exp(0.5 * np.arange(5))
    n = n / n.sum()
    per_spot = 3e-4 * np.sum(n * width ** 2) / np.sum(n * width) ** 2
    m["spots_at_once"] = old_count(m.true_period, m.tspot, m.activity)
    m["covering_pct"] = 100 * m.spots_at_once * per_spot * m.activity / (4 * ss.SPOT_CONTRAST)
    rows = []
    for r in m.itertuples():
        with fits.open(root / Path(r.path).name) as h:
            t, f = (np.asarray(h[1].data[c], float) for c in ("time", "flux"))
        ok = np.isfinite(f)
        t, f = t[ok] - t[ok][0], f[ok] / np.median(f[ok])
        seg = [np.ptp(np.percentile(f[(t >= a) & (t < a + 54.8)], [5, 95])) if np.sum((t >= a) & (t < a + 54.8)) > 500 else np.nan
               for a in (0, 301)]
        rows.append((np.ptp(np.percentile(f, [5, 95])), *seg))
    m[["amp", "amp_first2", "amp_last2"]] = rows
    return m[["star_id", "true_period", "activity", "tspot", "incl", "spots_at_once", "covering_pct", "amp", "amp_first2", "amp_last2"]]


def our_table():
    rows = []
    for period in P:
        for rep in range(8):
            star = next(s for s in DESIGN if s["sim_id"] == f"A_P{period:g}_standard_r{rep:02d}")
            time, valid, _, spots, _ = rnf.simulate(dict(star, runs=star["runs"][:1]))
            t = time[valid][::60]
            count = np.mean(np.sum([spots.area_at(k, t) / spots.area[k] for k in range(len(spots))], axis=0))
            rows.append(dict(period=period, rep=rep, spots_at_once=count,
                             covering_pct=100 * ss.covering_fraction(spots, t).mean()))
    return pd.DataFrame(rows)


def burn_in():
    """Mean covering fraction through the year for 40 d stars, with the pre-observation spots cut to k decay times."""
    t, out = np.linspace(0, 356, 90), {}
    for k in (0, 1, 3):
        total = []
        for seed in range(40):
            sp = ss.butterpy_spots(40.0, 356.0, seed)
            keep = sp.t_peak > -k * 200
            cut = ss.SpotSet(*(getattr(sp, n)[keep] for n in ("lat", "lon0", "t_peak", "area", "tau_grow", "tau_decay")))
            total.append(100 * ss.covering_fraction(cut, t))
        out[k] = np.mean(total, axis=0)
    return t, out


def main(root):
    s, o = smarts_table(root), our_table()
    s.to_csv(HERE / "data" / "smarts_spot_population.csv", index=False)
    o.to_csv(HERE / "data" / "spot_population.csv", index=False)
    g = o.groupby("period").mean()
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
    grid = np.geomspace(0.1, 180, 50)
    for a, col, unit in ((ax[0], "spots_at_once", "spots present at once"), (ax[1], "covering_pct", "covering fraction (% of surface)")):
        a.scatter(s.true_period, s[col], s=7, color=GREY, alpha=0.6, label="SMARTS dev stars (from its recipe)")
        per = 1 if col == "spots_at_once" else g.covering_pct.mean() / g.spots_at_once.mean()
        a.plot(grid, old_count(grid) * per, color=BLUE, ls="--", label="our standard star, before")
        a.plot(g.index, g[col], "o-", color=ORANGE, label="our standard star, now")
        a.set(xscale="log", yscale="log", xlabel="rotation period (d)", ylabel=unit)
        a.legend(fontsize=8)
    act = s[(s.activity >= 2) & (s.incl > 0.7)]
    ax[2].scatter(act.true_period, 1e3 * act.amp, s=9, color=GREY)
    b = pd.cut(act.true_period, [0.1, 1, 3, 10, 30, 90, 180], include_lowest=True)
    med = act.groupby(b, observed=True)[["true_period", "amp"]].median()
    ax[2].plot(med.true_period, 1e3 * med.amp, "o-", color=BLUE, label="median")
    ax[2].set(xscale="log", yscale="log", xlabel="rotation period (d)", ylabel="measured amplitude (ppt)", title="SMARTS light curves, activity above 2")
    ax[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(HERE / "figures" / "fig_spot_population.png", dpi=120)
    print(g.round(3), "\n", s.groupby(pd.cut(s.true_period, [0, 1, 3, 10, 30, 90, 180]), observed=True)[["spots_at_once", "covering_pct"]].describe(percentiles=[.5, .9]).round(2).T)
    print((1e3 * med.amp).round(1), "share over 100% covered by period>30:", (s[s.true_period > 30].covering_pct > 100).mean(), (s.covering_pct > 100).mean())

    t, out = burn_in()
    fig, ax = plt.subplots(1, 2, figsize=(12, 4))
    for (k, y), c in zip(out.items(), (ORANGE, GREY, BLUE)):
        ax[0].plot(t, y, color=c, label={0: "no burn-in", 1: "1 decay time", 3: "3 decay times (what we use)"}[k])
    ax[0].set(xlabel="time (d)", ylabel="covering fraction (%)", title="Our 40 d standard star, mean of 40", ylim=(0, None))
    ax[0].legend(fontsize=8)
    s["decay_days"], s["ratio"] = s.true_period * s.tspot, s.amp_first2 / s.amp_last2
    act = s[(s.activity >= 2) & (s.incl > 0.7) & s.ratio.notna() & (s.true_period < 27)]
    ax[1].scatter(act.decay_days, act.ratio, s=12, color=GREY)
    b = pd.cut(act.decay_days, [0, 10, 30, 100, 300])
    q = act.groupby(b, observed=True).agg(x=("decay_days", "median"), med=("ratio", "median"), n=("ratio", "size"))
    ax[1].plot(q.x, q.med, "o-", color=BLUE, label="median")
    ax[1].axhline(1, color="k", lw=0.8, ls=":")
    ax[1].set(xscale="log", yscale="log", xlabel="spot decay time (d)", ylabel="amplitude, first 2 months / last 2 months",
              title="SMARTS, activity above 2, P < 27 d")
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(HERE / "figures" / "fig_burn_in.png", dpi=120)
    print({k: (v[0] / out[3].mean()).round(3) for k, v in out.items()}, {k: (v[-1] / out[3].mean()).round(3) for k, v in out.items()})
    print(q.round(2))


DESIGN = rnf.build_design()
if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "data" / "smarts_dev")
