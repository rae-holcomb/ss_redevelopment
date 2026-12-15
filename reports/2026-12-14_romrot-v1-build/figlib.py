"""Figures for the romrot_v1 build report. Everything comes from datasets/romrot_v1.csv, data/rehearsal.csv and the v0 report's
data/rehearsal.csv; light curves are regenerated from the table."""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "claude_files")]
import make_roman_rotators as mr  # noqa: E402
import make_romrot_v1 as v1  # noqa: E402

TYPES = ["F", "G", "K", "M", "active", "giant"]
TC = dict(zip(TYPES, plt.cm.tab10.colors))
MC = {17: "#1b4f9c", 19: "#2a9d8f", 21: "#e08a1e"}
OC = {"correct": "#2a9d8f", "diffrot": "#8ecae6", "half": "#e9c46a", "double": "#f4a261", "wrong": "#d1495b", "none": "0.75"}
V0_REHEARSAL = ROOT / "reports" / "2026-12-14_romrot-v0-build" / "data" / "rehearsal.csv"


def table():
    d = v1.load()
    for m in v1.MAGS:
        d[f"snr{m}"] = d.rvar_season_mmag * d[f"f_blend_m{m}"] / d[f"sigma_mmag_m{m}"]
    return d


def _save(fig, name):
    fig.savefig(HERE / "figures" / name, dpi=130, bbox_inches="tight")
    return fig


def fig_examples(ids=("romrot1-1010000", "romrot1-1015000", "romrot1-1019001")):
    d = table().set_index("star_id", drop=False)
    fig, ax = plt.subplots(len(ids), 3, figsize=(13, 2.5 * len(ids)), sharex=True, constrained_layout=True)
    for i, s in enumerate(ids):
        r = d.loc[s]
        sig0 = 1e3 * v1.romrot_signal(r)
        for j, m in enumerate(v1.MAGS):
            lc, a = v1.make_romrot(r, m), ax[i, j]
            a.plot(lc.time, 1e3 * lc.flux, ",", color="0.6")
            k = 40
            n = lc.flux.size // k * k
            a.plot(lc.time[:n].reshape(-1, k).mean(1), 1e3 * lc.flux[:n].reshape(-1, k).mean(1), ".", ms=3, color=MC[m], label="8 h means")
            sig = r[f"f_blend_m{m}"] * sig0
            a.plot(lc.time, sig - np.median(sig), "k-", lw=0.9, label="true signal")
            y = np.percentile(np.abs(1e3 * lc.flux), 99)
            a.set_ylim(-1.5 * y, 1.5 * y)
            a.set_title(f"{r.stype}, {r.P_eq:.1f} d, F146 {m}: own light {100 * r[f'f_blend_m{m}']:.0f}%, Rvar/σ {r[f'snr{m}']:.2f}", fontsize=9)
        ax[i, 0].set_ylabel(f"flux (ppt)\ndecay {r.decay_days:.0f} d, i={r.incl_deg:.0f}°", fontsize=8)
    ax[0, 0].legend(fontsize=7, loc="upper right")
    for a in ax[-1]:
        a.set_xlabel("time (d)")
    return _save(fig, "examples.png")


def trend_table():
    """Per type, slope (dex per dex of P) of season Rvar / target, area scale and spots present, reachable dev stars."""
    d = table()
    d = d[(d.eval_set == "dev") & ~d.beyond_reach]
    rows = []
    for st in TYPES:
        g = d[d.stype == st]
        x = np.log10(g.P_eq)
        rows.append(dict(stype=st, n=len(g),
                         target_slope=np.polyfit(x, np.log10(g.rvar_season_mmag), 1)[0],
                         long_over_season_median=float(np.median(g.rvar_long_mmag / g.rvar_season_mmag)),
                         area_scale_slope=np.polyfit(x, np.log10(g.area_scale), 1)[0],
                         spots_present_median=float(np.median(g.spots_present)),
                         spots_present_slope=np.polyfit(x, np.log10(g.spots_present), 1)[0],
                         set_in_days=float((g.lifetime_set_in == "days").mean())))
    return pd.DataFrame(rows).set_index("stype")


def fig_lifetime_amplitude():
    d = table()
    d = d[d.eval_set == "dev"]
    fig, ax = plt.subplots(2, 3, figsize=(15, 8), constrained_layout=True)
    P = np.geomspace(0.1, 150, 50)
    for st in TYPES:
        g = d[d.stype == st]
        days = g.lifetime_set_in == "days"
        ax[0, 0].loglog(g.P_eq[~days], g.decay_days[~days], ".", ms=3, color=TC[st], label=st)
        ax[0, 0].loglog(g.P_eq[days], g.decay_days[days], "x", ms=3, color=TC[st])
        ax[0, 1].semilogx(g.P_eq, g.decay_rot, ".", ms=3, color=TC[st])
        ax[0, 2].semilogx(g.P_eq, g.spots_present, ".", ms=3, color=TC[st])
        ax[1, 0].loglog(g.P_eq, g.rvar_season_mmag, ".", ms=3, color=TC[st])
        ax[1, 1].semilogx(g.P_eq, g.rvar_long_mmag / g.rvar_season_mmag, ".", ms=3, color=TC[st])
        ax[1, 2].loglog(g.P_eq, g.area_scale, ".", ms=3, color=TC[st])
    ax[0, 0].loglog(P, np.full_like(P, 2.0), "k:", lw=1, label="minimum growth 2 d")
    ax[0, 0].set(xlabel="P_eq (d)", ylabel="spot decay time (d)", title="Lifetime in days (x: set by the days floor)")
    ax[0, 0].legend(fontsize=7, ncol=2)
    ax[0, 1].set_yscale("log")
    ax[0, 1].set(xlabel="P_eq (d)", ylabel="decay time / P_eq", title="Lifetime in rotations")
    ax[0, 2].axhline(v1.ss.SPOTS_AT_ONCE, color="k", ls=":", lw=1, label=f"SPOTS_AT_ONCE = {v1.ss.SPOTS_AT_ONCE:g}")
    ax[0, 2].set(xlabel="P_eq (d)", ylabel="effective spots present", title="Spots present at once (no growth with P)")
    ax[0, 2].legend(fontsize=7)
    ax[1, 0].set(xlabel="P_eq (d)", ylabel="Rvar of the season, noise-free (mmag)", title="Amplitude in F146")
    ax[1, 1].axhline(1, color="k", ls=":", lw=1)
    ax[1, 1].axvline(35.5, color="0.6", ls=":", lw=1)
    ax[1, 1].set_yscale("log")
    ax[1, 1].set(xlabel="P_eq (d)", ylabel="long-run Rvar / season Rvar", title="Amplitude a long baseline would show")
    ax[1, 2].set(xlabel="P_eq (d)", ylabel="area scale", title="Spot-area scale that reaches the target")
    return _save(fig, "lifetime_amplitude.png")


def _window(d):
    return np.array([mr.active_band_period_range(*x) for x in d[["P_eq", "shear", "minlat", "maxlat"]].to_numpy()])


def achievable_stats():
    d = table()
    d = d[(d.eval_set == "dev") & ~d.beyond_reach]
    w = _window(d)
    out = {}
    for c in ("p_best_achievable", "p_season_noisefree", "p_visible"):
        p = d[c]
        off = (p / d.P_eq - 1).abs() > 0.1
        out[c] = dict(n=int(p.notna().sum()), off_P_eq=off[p.notna()].mean(),
                      off_window=(off & ((p < w[:, 0]) | (p > w[:, 1])))[p.notna()].mean(), no_peak=int(p.isna().sum()))
    return pd.DataFrame(out).T


def fig_achievable():
    d = table()
    d = d[(d.eval_set == "dev") & ~d.beyond_reach]
    fig, ax = plt.subplots(1, 3, figsize=(16, 4), sharey=True, constrained_layout=True)
    for a, c, t in zip(ax, ("p_best_achievable", "p_season_noisefree", "p_visible"),
                       ("Long noise-free run, same spots", "Own 71-d season, noise-free (ACF)", "Visible-spot period (season)")):
        for st in TYPES:
            g = d[d.stype == st]
            a.semilogx(g.P_eq, 100 * (g[c] / g.P_eq - 1), ".", ms=3, color=TC[st], label=st)
        a.axhspan(-10, 10, color="0.9", zorder=0)
        a.set(xlabel="P_eq (d)", title=t, ylim=(-60, 60))
    ax[0].set_ylabel("period − P_eq (%)")
    ax[0].legend(fontsize=8, ncol=3)
    return _save(fig, "achievable.png")


def rehearsal(path=HERE / "data" / "rehearsal.csv"):
    r = pd.read_csv(path)
    r["final_outcome"] = r.final_outcome.fillna("none")
    r["seed"] = r.star_id.str.split("-").str[-1].astype(int)
    return r


def fig_rehearsal():
    r = rehearsal()
    d = table().set_index("seed")
    r["snr"] = d.loc[r.seed, "rvar_season_mmag"].to_numpy() * r.meta_f_blend / r.meta_sigma_mmag
    fig, ax = plt.subplots(1, 3, figsize=(14, 4), sharey=True, constrained_layout=True)
    for a, m in zip(ax, v1.MAGS):
        g = r[r.meta_f146 == m]
        for o, c in OC.items():
            x = g[g.final_outcome == o]
            if len(x):
                a.loglog(x.true_period, x.snr, "o", ms=6, color=c, mec="k", mew=0.4, label=f"{o} ({len(x)})")
        a.axvline(35.5, color="0.6", ls=":")
        a.axhline(0.7, color="#d1495b", ls="--", lw=0.8)
        a.set(xlabel="P_eq (d)", title=f"F146 {m} (n={len(g)})")
        a.legend(fontsize=7)
    ax[0].set_ylabel("diluted season Rvar / σ per point")
    return _save(fig, "rehearsal.png")


def compare_v0_v1():
    """Outcome counts per magnitude in the two rehearsals (same seeds), and the paired success transition."""
    a, b = rehearsal(V0_REHEARSAL), rehearsal()
    k = lambda r: r.final_outcome  # noqa: E731
    counts = pd.concat({"v0": a.assign(o=k(a)).groupby(["meta_f146", "o"]).size(),
                        "v1": b.assign(o=k(b)).groupby(["meta_f146", "o"]).size()}, axis=1).fillna(0).astype(int)
    m = a.assign(o0=k(a))[["seed", "meta_f146", "o0", "true_period"]].merge(b.assign(o1=k(b))[["seed", "meta_f146", "o1"]], on=["seed", "meta_f146"])
    ok = lambda o: o.isin(["correct", "diffrot"])  # noqa: E731
    m["pair"] = np.select([ok(m.o0) & ok(m.o1), ok(m.o0), ok(m.o1)], ["both", "v0 only", "v1 only"], "neither")
    return counts, m


def fig_v0_v1():
    counts, m = compare_v0_v1()
    fig, ax = plt.subplots(1, 2, figsize=(14, 4), constrained_layout=True)
    outs = [o for o in OC if o in counts.index.get_level_values(1)]
    x = 0
    ticks = []
    for mag in v1.MAGS:
        for ver in ("v0", "v1"):
            bottom = 0
            for o in outs:
                n = counts[ver].get((mag, o), 0)
                ax[0].bar(x, n, bottom=bottom, color=OC[o], label=o if x == 0 else None, edgecolor="k", lw=0.3)
                bottom += n
            ticks.append((x, f"{ver}\nF146 {mag}"))
            x += 1
        x += 0.6
    ax[0].set_xticks([t for t, _ in ticks], [s for _, s in ticks], fontsize=8)
    ax[0].set(ylabel="star-seasons", title="Rehearsal outcomes, same 150 star-seasons (v0 GP spots vs v1 physical spots)")
    ax[0].legend(fontsize=7, ncol=3)
    pc = {"both": "#2a9d8f", "v1 only": "#1b4f9c", "v0 only": "#d1495b", "neither": "0.8"}
    for p, c in pc.items():
        g = m[m.pair == p]
        ax[1].scatter(g.true_period, g.meta_f146 + np.random.default_rng(0).uniform(-0.6, 0.6, len(g)), s=18, color=c,
                      edgecolor="k", lw=0.3, label=f"{p} ({len(g)})")
    ax[1].set_xscale("log")
    ax[1].axvline(35.5, color="0.6", ls=":")
    ax[1].set_yticks(list(v1.MAGS))
    ax[1].set(xlabel="P_eq (d)", ylabel="F146", title="Which version succeeded (correct or diffrot), star by star")
    ax[1].legend(fontsize=7, ncol=2)
    return _save(fig, "v0_v1.png")


def _acf(x):
    x = x - x.mean()
    f = np.fft.rfft(x, 2 * x.size)
    return np.fft.irfft(f * np.conj(f))[:x.size] / np.arange(x.size, 0, -1)


FAILURES = (("romrot1-1022000", 17), ("romrot1-1013001", 17), ("romrot1-1007000", 19))  # strong giant declined; M declined; the one wrong


def fig_failures(cases=FAILURES):
    d, r = table().set_index("star_id", drop=False), rehearsal()
    fig, ax = plt.subplots(len(cases), 2, figsize=(13, 2.7 * len(cases)), constrained_layout=True, squeeze=False)
    for i, (s, m) in enumerate(cases):
        row = d.loc[s]
        q = r[(r.star_id == s) & (r.meta_f146 == m)].iloc[0]
        lc = v1.make_romrot(row, m)
        n = lc.flux.size // 10 * 10
        ax[i, 0].plot(lc.time[:n].reshape(-1, 10).mean(1), 1e3 * lc.flux[:n].reshape(-1, 10).mean(1), "-", lw=0.6, color=MC[m])
        sig = 1e3 * row[f"f_blend_m{m}"] * v1.romrot_signal(row)
        ax[i, 0].plot(lc.time, sig - np.median(sig), "k-", lw=0.8)
        ans = "declined" if q.final_outcome == "none" else f"answered {q.final_period:.2f} d ({q.final_outcome})"
        ax[i, 0].set_title(f"{s}: {row.stype}, F146 {m}, P_eq {row.P_eq:.2f} d, decay {row.decay_days:.0f} d ({row.decay_rot:.1f} rot), {ans}", fontsize=9)
        ax[i, 0].set_ylabel("flux (ppt, 2 h means)")
        a = _acf(lc.flux)
        a0 = _acf(sig)
        hi = int(min(5 * row.P_eq, 60) / mr.CADENCE_DAYS)
        lag = np.arange(1, hi) * mr.CADENCE_DAYS
        ax[i, 1].plot(lag, a[1:hi] / a[0], "k-", lw=0.9, label="ACF")
        ax[i, 1].plot(lag, a0[1:hi] / a0[0], "-", color="0.6", lw=0.8, label="ACF, noise-free")
        lo, hi_ = mr.active_band_period_range(row.P_eq, row.shear, row.minlat, row.maxlat)
        ax[i, 1].axvspan(lo, hi_, color="#2a9d8f", alpha=0.2, label="spot-band window")
        for v, c, lab in ((row.P_eq, "#1b4f9c", "P_eq"), (q.final_period, "#d1495b", "answer")):
            if np.isfinite(v):
                ax[i, 1].axvline(v, color=c, ls="--", lw=1, label=lab)
        ax[i, 1].set_ylabel("ACF")
        ax[i, 1].legend(fontsize=7, loc="upper right")
    ax[-1, 0].set_xlabel("time (d)")
    ax[-1, 1].set_xlabel("lag (d)")
    return _save(fig, "failures.png")


ALL = [fig_examples, fig_lifetime_amplitude, fig_achievable, fig_rehearsal, fig_failures, fig_v0_v1]
if __name__ == "__main__":
    for f in ALL:
        f()
    pd.set_option("display.width", 200)
    print(trend_table().round(3).to_string())
    print(achievable_stats().round(3).to_string())
    d = table()
    d = d[d.eval_set == "dev"]
    print(d.groupby("stype")[["snr17", "snr19", "snr21"]].agg(lambda x: (x > 0.7).mean()).round(2))
    counts, m = compare_v0_v1()
    print(counts.unstack(0).to_string())
    print(m.groupby(["meta_f146", "pair"]).size().unstack(fill_value=0))
