"""Figures for the noise-free build report, from data/rehearsal_per_run.csv plus re-simulated light curves (no pipeline runs)."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "tools")]
import determinism  # noqa: E402

determinism.pin_blas_threads()
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import run_noise_free as rnf  # noqa: E402
from acf_utils import compute_acf  # noqa: E402

BLUE, ORANGE, GREY = "#2a6f97", "#c2571a", "#9aa5ab"
DATA = pd.read_csv(HERE / "data" / "rehearsal_per_run.csv", dtype={"stage": str})
STARS = {s["sim_id"]: s for s in rnf.build_design()}


def light_curve(sim_id, ld=False):
    """Re-simulate a star's full-year light curve: (time, flux in ppt)."""
    star = STARS[sim_id]
    t, f = rnf.observe(star, dict(view="full", noise=0.0, limb_darkening=ld), *rnf.simulate(star))
    return t, 1e3 * f


def save(fig, name):
    fig.tight_layout()
    fig.savefig(HERE / "figures" / name, dpi=120)
    return fig


def answer_text(r):
    if pd.isna(r.final_period):
        return "declined"
    if pd.notna(r.harmonic):
        return f"answer {r.final_period:.3g} d (P/{int(r.harmonic)})"
    return f"answer {r.final_period:.3g} d ({r.err_visible_pct:+.1f}%)"


def fig_gallery():
    """Stage B: every hand-placed pattern, light curve and ACF, with the pipeline's answer."""
    b = DATA[DATA.stage == "B"].set_index("setting").loc[list(rnf.PATTERNS)].reset_index()
    fig, axes = plt.subplots(5, 4, figsize=(15, 12), gridspec_kw=dict(width_ratios=[1.5, 1, 1.5, 1]))
    for i, r in b.iterrows():
        row, col = i % 5, 2 * (i // 5)
        t, f = light_curve(r.sim_id)
        lags, acf = compute_acf(t, f)
        a, c = axes[row, col], axes[row, col + 1]
        span = (0.4 * 356 - 2 * r.period, 0.4 * 356 + 4 * r.period) if r.setting == "one_dying" else (0, min(8 * r.period, 356))
        m = (t >= span[0]) & (t <= span[1])
        a.plot((t[m] - span[0]) / r.period, f[m], color=BLUE, lw=1)
        good = pd.isna(r.final_period) or abs(r.err_visible_pct) < 10
        a.set_title(f"{r.setting.replace('_', ' ')}, P = {r.period:g} d: {answer_text(r)}", fontsize=9,
                    color="k" if good else ORANGE)
        m = lags <= min(5 * r.period, lags[-1])
        c.plot(lags[m] / r.period, acf[m], color="k", lw=1)
        for n in range(1, 6):
            c.axvline(n, color=GREY, lw=0.7, ls=":")
        if pd.notna(r.final_period):
            c.axvline(r.final_period / r.period, color=ORANGE, lw=1.5)
        c.set_xlim(0, 5)
        c.set_ylim(-1.05, 1.1)
        if row == 4:
            a.set_xlabel("time (rotations)")
            c.set_xlabel("ACF lag (rotations)")
        if col == 0:
            a.set_ylabel("flux (ppt)")
    return save(fig, "fig_pattern_gallery.png")


def fig_limb_darkening():
    """The same star with and without limb darkening."""
    sid = "A_P5_standard_r00"
    d = DATA[(DATA.sim_id == sid) & (DATA["view"] == "full") & (DATA.noise == 0)]
    p = {ld: g.final_period.iloc[0] for ld, g in d.groupby("limb_darkening")}
    fig, ax = plt.subplots(figsize=(10, 3.4))
    for ld, c in ((False, BLUE), (True, ORANGE)):
        t, f = light_curve(sid, ld)
        m = t < 60
        ax.plot(t[m], f[m], color=c, lw=1.2, label=f"limb darkening {'on' if ld else 'off'}: fitted period {p[ld]:.3f} d")
    ax.set(xlabel="time (days)", ylabel="flux (ppt)", title="Same spots, standard star, P = 5 d")
    ax.legend(fontsize=8)
    return save(fig, "fig_limb_darkening.png")


def fig_views():
    """Two stars through every coverage pattern, baseline and noise level."""
    sids = ["A_P5_standard_r00", "A_P0.3_shear=0.3_r00"]
    fig, axes = plt.subplots(1, 2, figsize=(12, 6), sharey=True)
    for ax, sid in zip(axes, sids):
        d = DATA[(DATA.sim_id == sid) & (~DATA.limb_darkening)].reset_index(drop=True)
        names = [f"noise {x.noise:g} of signal" if x.noise > 0 else x.view_name for x in d.itertuples()]
        lo, hi = 100 * (d.p_visible_lo / d.p_visible - 1), 100 * (d.p_visible_hi / d.p_visible - 1)
        ax.barh(d.index, hi - lo, left=lo, height=0.7, color="#d5dee3", label="visible spot periods (middle 90%)")
        ax.scatter(d.err_visible_pct, d.index, color=ORANGE, zorder=3, s=28, label="answer")
        no = d.final_period.isna()
        ax.scatter(np.zeros(no.sum()), d.index[no], marker="x", color="k", zorder=3, label="declined")
        ax.axvline(0, color="k", lw=0.8, ls=":")
        ax.set_yticks(d.index, names)
        ax.set(xlabel="difference from the visible-spot period (%)", title=f"P = {d.period[0]:g} d, shear {d.shear[0]:+g}")
    axes[0].invert_yaxis()
    axes[0].set_xlim(-11, 9)
    axes[1].set_xlim(-11, 9)
    axes[0].legend(fontsize=8, loc="upper left")
    return save(fig, "fig_views.png")


def fig_long_period():
    """ACFs of the 40 d stars."""
    sids = ["A_P40_shear=0_r00", "A_P40_decay_rot=1_r00", "B_P40_same_longitude_r0"]
    fig, axes = plt.subplots(len(sids), 2, figsize=(12, 7), gridspec_kw=dict(width_ratios=[1.4, 1]))
    for (a, c), sid in zip(axes, sids):
        r = DATA[(DATA.sim_id == sid) & (DATA.stage.isin(["A", "B"]))].iloc[0]
        t, f = light_curve(sid)
        lags, acf = compute_acf(t, f)
        a.plot(t, f, color=BLUE, lw=1)
        a.set(ylabel="flux (ppt)", title=f"{r.setting.replace('_', ' ')}: {answer_text(r)}; about {r.spots_present:.0f} spots at once")
        c.plot(lags, acf, color="k", lw=1)
        for n in range(1, 6):
            c.axvline(n * r.p_visible, color=GREY, lw=0.8, ls=":")
        c.axhline(0, color=GREY, lw=0.5)
        c.set(title="ACF (dotted: multiples of the visible-spot period)")
    axes[-1, 0].set_xlabel("time (days)")
    axes[-1, 1].set_xlabel("lag (days)")
    return save(fig, "fig_long_period.png")


def fig_trend():
    """One declined 40 d star before and after removing a cubic, and the tally for 8 stars per period."""
    d = pd.read_csv(HERE / "data" / "trend_check.csv")
    t, f = light_curve("A_P40_standard_r03")
    x, ok = (t - t.mean()) / np.ptp(t), np.isfinite(f)
    g = f - np.polyval(np.polyfit(x[ok], f[ok], 3), x)
    p3 = d[(d.period == 40) & (d.rep == 3)].set_index("version").final_period
    said = {v: "declined" if pd.isna(p3[v]) else f"{p3[v]:.1f} d" for v in p3.index}
    fig, (a, c, b) = plt.subplots(1, 3, figsize=(14, 3.8), gridspec_kw=dict(width_ratios=[1.4, 1, 0.9]))
    for y, col, lab in ((f, BLUE, f"as is: {said['as is']}"), (g, ORANGE, f"cubic removed: {said['cubic removed']}")):
        a.plot(t, y, color=col, lw=1, label=lab)
        lags, acf = compute_acf(t, y)
        c.plot(lags, acf, color=col, lw=1.2)
    for n in range(1, 6):
        c.axvline(40 * n, color=GREY, lw=0.8, ls=":")
    c.axhline(0, color=GREY, lw=0.5)
    a.legend(fontsize=8)
    a.set(xlabel="time (days)", ylabel="flux (ppt)", title="One 40 d star")
    c.set(xlabel="lag (days)", title="Its ACF (dotted: multiples of 40 d)")
    n = d[d.outcome == "correct"].groupby(["period", "version"]).size().unstack(fill_value=0)
    for j, (v, col) in enumerate((("as is", BLUE), ("line removed", GREY), ("cubic removed", ORANGE))):
        b.bar(np.arange(2) + 0.27 * (j - 1), n[v], width=0.25, color=col, label=v)
    b.set_xticks([0, 1], ["P = 15 d", "P = 40 d"])
    b.set(ylabel="stars recovered (of 8)", title="Eight stars per period", ylim=(0, 11))
    b.legend(fontsize=8, ncols=3, loc="upper center", columnspacing=0.8, handlelength=1)
    return save(fig, "fig_trend.png")


def fig_ls_grid():
    """Height of the periodogram peak at the true period, coarse vs fine frequency grid."""
    d = DATA[DATA.p_visible.notna() & (DATA["view"].str.startswith(("full", "sectors")))]
    fig, ax = plt.subplots(figsize=(5.5, 4.6))
    r = d.ls_power_P_spp1 / d.ls_power_P_spp5
    ax.scatter(d.ls_power_P_spp5, r, s=22, color=BLUE, alpha=0.7)
    ax.axhline(1, color="k", lw=0.8, ls=":")
    ax.set(xscale="log", xlabel="peak power near the true period, fine grid", ylabel="coarse grid / fine grid",
           title=f"Coarse grid keeps {100 * r.median():.0f}% of the peak (median)", ylim=(0, 1.08))
    return save(fig, "fig_ls_grid.png")


if __name__ == "__main__":
    for f in (fig_gallery, fig_limb_darkening, fig_views, fig_long_period, fig_trend, fig_ls_grid):
        f()
    a = DATA
    print(a.groupby("stage").size().to_dict(), "errors", a.error.notna().sum())
    print(a.groupby("stage").outcome_visible.value_counts().unstack(fill_value=0))
    print(a[a.harmonic.notna()][["sim_id", "harmonic", "final_period"]])
    print(a[(a["view"] == "full") & (a.noise == 0) & (a.model == "butterpy")].groupby("period").spots_present.describe().round(1))
    ok = a[a["view"].str.startswith(("full", "sectors")) & a.p_visible.notna()]
    r = ok.ls_power_P_spp1 / ok.ls_power_P_spp5
    print("LS ratio", r.describe().round(3).to_dict())
    print("top-10 hit coarse/fine:", ok.ls_top10_spp1.isin(["correct", "diffrot"]).sum(), ok.ls_top10_spp5.isin(["correct", "diffrot"]).sum(), len(ok))
    print("cost: sim s/star", a.drop_duplicates("sim_id").sim_seconds.sum(), "run s", a.run_seconds.sum())
    print(a.groupby(a["view"].str.split(":").str[0]).run_seconds.mean())
