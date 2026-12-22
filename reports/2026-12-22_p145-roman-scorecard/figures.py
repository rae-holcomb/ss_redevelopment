"""P145: every number and figure of the report, from data/stars.csv.gz (written by prepare.py).

Run `python figures.py` for all of it, or import and call one function per figure (the notebook does this). Numbers go to data/summary.json.
"""
import json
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

FIG, DATA = HERE / "figures", HERE / "data"
P_MAX, SEASON_HALF = 24.847, 35.5
MAGS, SUCCESS = (17, 19, 21), ("correct", "diffrot")
MAG_COL = {17: "#257de0", 19: "#f47230", 21: "#00b894"}
STAGES = ["right", "declined", "chosen wrongly", "lost in fitting", "never proposed"]
STAGE_LABEL = {"right": "right period reported", "declined": "right period fitted, but nothing reported", "chosen wrongly": "right period fitted, another reported",
               "lost in fitting": "right period proposed, lost before or in the fit", "never proposed": "right period never proposed"}
STAGE_COL = dict(zip(STAGES, ("#257de0", "#f47230", "#6a4ce2", "#f2a600", "#c9c9c9")))
P_EDGES = [0.1, 0.3, 1, 3, 10, P_MAX, SEASON_HALF, 200.1]
P_LABELS = ["0.1-0.3", "0.3-1", "1-3", "3-10", "10-24.8", "24.8-35.5", "35.5-200"]
SNR_EDGES = [0, .1, .3, 1, 3, 10, 1e4]
SNR_LABELS = ["<0.1", "0.1-0.3", "0.3-1", "1-3", "3-10", ">10"]
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e8e8e8", "axes.axisbelow": True,
                     "font.size": 9.5, "axes.titlesize": 10.5, "figure.dpi": 100})


def load():
    T = pd.read_csv(DATA / "stars.csv.gz")
    T["success"] = T.outcome.isin(SUCCESS)
    T["pbin"] = pd.cut(T.P_true, P_EDGES, labels=P_LABELS, include_lowest=True)
    T["sbin"] = pd.cut(T.snr, SNR_EDGES, labels=SNR_LABELS)
    T["reach"] = T.group == "P <= 24.8 d"
    T["abs_shear"] = T["shear"].abs()
    # spread of rotation periods over the spot band, in percent: what shear does to this star
    T["band_pct"] = 100 * (T.P_hi / T.P_lo - 1)
    T["season_rot"] = 71.0 / T.P_true
    return T


def wilson(k, n):
    k, n, z = np.asarray(k, float), np.asarray(n, float), 1.96
    with np.errstate(all="ignore"):
        p = k / n
        c, h = (p + z * z / 2 / n) / (1 + z * z / n), z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n)
    return p, np.clip(p - (c - h), 0, None), np.clip(c + h - p, 0, None)


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{name}.png", dpi=130, bbox_inches="tight")
    return fig


def fig_recovered(T):
    fig, ax = plt.subplots(1, 3, figsize=(15, 5.2), sharey=True)
    groups = [("correct", ("correct",), "#257de0", "o"), ("inside the star's own latitude range (diffrot)", ("diffrot",), "#f47230", "^"),
              ("wrong, half or double", ("wrong", "half", "double"), "#191919", "X")]
    x = np.array([.08, 220])
    for a, m in zip(ax, MAGS):
        g = T[T.mag == m]
        for k, ls in ((1, "-"), (.5, ":"), (2, ":")):
            a.plot(x, k * x, color="#999999", lw=1, ls=ls, zorder=1)
        for lab, outs, c, mk in groups:
            s = g[g.outcome.isin(outs)]
            a.scatter(s.P_true, s.P_found, s=16 if mk != "X" else 42, color=c, marker=mk, lw=.4, edgecolor="white", label=f"{lab}: {len(s)}", zorder=3 if mk == "X" else 2)
        a.axvline(P_MAX, color="#666666", lw=1, ls="--")
        a.axhline(P_MAX, color="#666666", lw=1, ls="--")
        a.set(xscale="log", yscale="log", xlim=x, ylim=(.045, 400), xlabel="true period (d)", title=f"F146 = {m}: {g.P_found.notna().sum()} of {len(g)} stars get a period")
        a.legend(loc="upper left", fontsize=8.5, framealpha=.95)
    ax[0].set_ylabel("reported period (d)")
    fig.suptitle("Reported against true period, all dev stars (dashed: longest searchable period, 24.8 d; dotted: half and double)", y=1.0)
    fig.tight_layout()
    return save(fig, "recovered_vs_true")


def fig_success(T):
    fig, ax = plt.subplots(1, 2, figsize=(14, 4.6), sharey=True)
    for a, outs, ttl in ((ax[0], ("correct",), "Correct (within 10% of the equatorial period)"), (ax[1], SUCCESS, "Correct or inside the star's own latitude range")):
        for i, m in enumerate(MAGS):
            g = T[T.mag == m].groupby("pbin", observed=False)
            n, k = g.size(), g.outcome.apply(lambda s: s.isin(outs).sum())
            p, lo, hi = wilson(k, n)
            a.errorbar(np.arange(7) + .12 * (i - 1), p, [lo, hi], marker="o", ms=7, lw=2, capsize=2, color=MAG_COL[m], label=f"F146 = {m}")
        a.axvspan(4.5, 6.5, color="#f0f0f0", zorder=0)
        a.text(5.5, .93, "beyond the longest\nsearchable period", ha="center", va="top", color="#666666")
        a.set(xticks=range(7), title=ttl, xlabel="true period (d)", ylim=(0, 1))
        a.set_xticklabels([f"{b}\nn={c}" for b, c in zip(P_LABELS, n)])
    ax[0].set_ylabel("fraction of stars (95% interval)")
    ax[0].legend(loc="upper right", bbox_to_anchor=(.7, 1))
    fig.tight_layout()
    return save(fig, "success_by_period")


def fig_stages(T):
    R = T[T.reach]
    fig, ax = plt.subplots(2, 3, figsize=(15, 8), sharey=True)
    for row, (col, labs, xl) in enumerate((("pbin", P_LABELS[:5], "true period (d)"), ("sbin", SNR_LABELS, "diluted season amplitude / noise per point"))):
        for a, m in zip(ax[row], MAGS):
            g = R[R.mag == m]
            c = pd.crosstab(g[col].astype(str), g.stage).reindex(index=labs, columns=STAGES, fill_value=0)
            f, n = c.div(c.sum(axis=1), axis=0), c.sum(axis=1)
            b = np.zeros(len(labs))
            for s in STAGES:
                a.bar(range(len(labs)), f[s], bottom=b, color=STAGE_COL[s], width=.78, edgecolor="white", lw=1.5, label=STAGE_LABEL[s])
                for i, v in enumerate(f[s]):
                    if v >= .05:
                        a.text(i, b[i] + v / 2, f"{c[s].iloc[i]}", ha="center", va="center", fontsize=8.5, color="#191919" if s not in ("right", "chosen wrongly") else "white")
                b += f[s].to_numpy()
            a.set(xticks=range(len(labs)), xlabel=xl, title=f"F146 = {m}" if row == 0 else "", ylim=(0, 1))
            a.set_xticklabels([f"{l}\nn={k}" for l, k in zip(labs, n)])
            a.grid(False)
        ax[row, 0].set_ylabel("fraction of stars")
    h, l = ax[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=3, bbox_to_anchor=(.5, 1.065), frameon=False)
    fig.tight_layout()
    return save(fig, "loss_by_stage")


def fig_luck(T):
    """Is the right period in a failed star's candidate list a detection, or luck?"""
    R = T[T.reach & ~T.success]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4), sharey=True)
    for a, m in zip(ax, MAGS):
        g = R[R.mag == m].groupby("sbin", observed=False)
        n = g.size()
        p, lo, hi = wilson(g.fitted.sum(), n)
        a.errorbar(range(6), p, [lo, hi], marker="o", ms=8, lw=2, capsize=3, color="#257de0", label="has a fitted candidate at a right period")
        a.plot(range(6), g.chance_side.mean(), marker="s", ms=7, lw=2, ls="--", color="#f47230", label="by luck: same star, equal windows either side")
        a.plot(range(6), g.chance_fit.mean(), marker="^", ms=7, lw=2, ls=":", color="#00b894", label="by luck: truth of other stars")
        a.set(xticks=range(6), ylim=(0, 1), xlabel="diluted season amplitude / noise per point", title=f"F146 = {m}, stars without a right answer")
        a.set_xticklabels([f"{l}\nn={k}" for l, k in zip(SNR_LABELS, n)])
    ax[0].set_ylabel("fraction of failed stars")
    ax[0].legend(fontsize=8.5, loc="lower right")
    fig.tight_layout()
    return save(fig, "right_by_luck")


DRIVERS = [("snr", "amplitude / noise per point", True, None), ("decay_rot", "spot decay time (rotations)", True, "visible"),
           ("abs_shear", "|shear|", False, "visible"), ("band_pct", "period spread over the spot latitudes (%)", False, "visible"),
           ("incl_deg", "inclination (deg)", False, "visible"),
           ("spots_at_once", "spots at once", True, "visible"), ("f_blend", "star's share of the light", False, "all"), ("P_true", "true period (d)", True, "visible")]


def fig_drivers(T):
    R = T[T.reach]
    fig, ax = plt.subplots(2, 4, figsize=(16, 7.4), sharey=True)
    for a, (c, lab, log, sel) in zip(ax.flat, DRIVERS):
        for m in MAGS:
            g = R[(R.mag == m) & ((R.snr > 3) if sel == "visible" else True)]
            q = np.unique(np.quantile(g[c], np.linspace(0, 1, 9 if c == "snr" else 7)))
            b = pd.cut(g[c], q, include_lowest=True)
            s = g.groupby(b, observed=False)
            p, lo, hi = wilson(s.success.sum(), s.size())
            a.errorbar(s[c].median(), p, [lo, hi], marker="o", ms=6, lw=2, capsize=2, color=MAG_COL[m], label=f"F146 = {m}")
        a.set(xlabel=lab, ylim=(0, 1), title="all stars" if sel != "visible" else "amplitude / noise > 3")
        if log:
            a.set_xscale("log")
    for a in ax[:, 0]:
        a.set_ylabel("fraction with a right period")
    ax[0, 0].legend(loc="upper left")
    fig.suptitle("What decides success, periods up to 24.8 d (equal-count bins, 95% intervals)")
    fig.tight_layout()
    return save(fig, "drivers")


MODEL = [("log_snr", "amplitude / noise (log)"), ("log_decay", "spot decay, rotations (log)"), ("log_P", "period (log)"), ("band_pct", "period spread over spot latitudes"),
         ("incl_deg", "inclination"), ("log_spots", "spots at once (log)"), ("f_blend", "star's share of the light")]


def model(T, n_boot=200):
    """Logistic regression of success on standardised parameters, one per magnitude, stars with amplitude/noise > 3 and all stars.

    Coefficients are per standard deviation, holding the others fixed. Intervals: star bootstrap."""
    from sklearn.linear_model import LogisticRegression
    R = T[T.reach].assign(log_snr=lambda d: np.log10(d.snr.clip(1e-3)), log_decay=lambda d: np.log10(d.decay_rot), log_P=lambda d: np.log10(d.P_true),
                          log_spots=lambda d: np.log10(d.spots_at_once))
    cols, rows, rng = [c for c, _ in MODEL], [], np.random.default_rng(0)
    for sel, g0 in (("visible", R[R.snr > 3]), ("all", R)):
        for m in MAGS:
            g = g0[g0.mag == m]
            X, y = ((g[cols] - g[cols].mean()) / g[cols].std()).to_numpy(), g.success.to_numpy()
            fit = lambda i: LogisticRegression(C=1e4, max_iter=500).fit(X[i], y[i]).coef_[0]  # noqa: E731
            c0, bs = fit(np.arange(len(g))), np.array([fit(rng.integers(0, len(g), len(g))) for _ in range(n_boot)])
            for c, v, lo, hi in zip(cols, c0, *np.percentile(bs, [2.5, 97.5], axis=0)):
                rows.append(dict(sample=sel, mag=m, n=len(g), term=c, coef=v, lo=lo, hi=hi))
    M = pd.DataFrame(rows)
    M.to_csv(DATA / "driver_model.csv", index=False, float_format="%.4f")
    return M


def fig_model(M, T):
    fig, ax = plt.subplots(1, 3, figsize=(17, 4.6), gridspec_kw=dict(width_ratios=(1, 1, 1.05)))
    for a, sel, ttl in ((ax[0], "all", "All stars"), (ax[1], "visible", "Amplitude / noise > 3 only")):
        for i, m in enumerate(MAGS):
            g = M[(M["sample"] == sel) & (M.mag == m)]
            a.errorbar(g.coef, np.arange(len(g)) + .2 * (i - 1), xerr=[g.coef - g.lo, g.hi - g.coef], fmt="o", ms=6, capsize=2, color=MAG_COL[m], label=f"F146 = {m} (n={g.n.iloc[0]})")
        a.axvline(0, color="#666666", lw=1)
        a.set(yticks=range(len(MODEL)), title=ttl, xlabel="change in log-odds of success per standard deviation")
        a.set_yticklabels([l for _, l in MODEL] if a is ax[0] else [])
        a.invert_yaxis()
        a.legend(fontsize=8.5)
    ax[0].set_ylim(len(MODEL) - .5, -.5); ax[1].set_ylim(len(MODEL) - .5, -.5)
    C = confounding(T)
    im = ax[2].imshow(C, vmin=-1, vmax=1, cmap="RdBu_r")
    for i in range(len(C)):
        for j in range(len(C)):
            ax[2].text(j, i, f"{C.iloc[i, j]:.2f}", ha="center", va="center", fontsize=8.5, color="white" if abs(C.iloc[i, j]) > .6 else "#191919")
    names = [c.replace("_", " ") for c in C]
    ax[2].set(xticks=range(len(C)), yticks=range(len(C)), title="Rank correlation of the parameters, F146 = 17")
    ax[2].set_xticklabels(names, rotation=40, ha="right"); ax[2].set_yticklabels(names); ax[2].grid(False)
    fig.colorbar(im, ax=ax[2], shrink=.8)
    fig.tight_layout()
    return save(fig, "driver_model")


def confounding(T):
    c = ["snr", "decay_rot", "P_true", "band_pct", "incl_deg", "spots_at_once", "f_blend"]
    return T[T.reach & (T.mag == 17)][c].corr(method="spearman")


def fig_beyond(T):
    B = T[~T.reach & T.P_found.notna()]
    fig, ax = plt.subplots(1, 2, figsize=(14, 4.6), gridspec_kw=dict(width_ratios=(1, 1.5)))
    for i, m in enumerate(MAGS):
        for j, grp in enumerate(("P <= 24.8 d", "24.8-35.5 d", "P > 35.5 d")):
            g = T[(T.mag == m) & (T.group == grp)]
            k = (g.P_found.notna() & ~g.success).sum()
            p, lo, hi = wilson(k, len(g))
            ax[0].bar(j + .27 * (i - 1), 100 * p, .25, color=MAG_COL[m], label=f"F146 = {m}" if j == 0 else None)
            ax[0].errorbar(j + .27 * (i - 1), 100 * p, [[100 * lo], [100 * hi]], color="#191919", capsize=2, lw=1)
            ax[0].text(j + .27 * (i - 1), 100 * (p + hi) + .1, f"{k}/{len(g)}", ha="center", va="bottom", fontsize=7)
    ax[0].set(xticks=range(3), ylabel="stars given a false period (%)", title="False periods (wrong, half, double)")
    ax[0].set_xticklabels(["P up to 24.8 d", "24.8-35.5 d", "35.5-200 d"]); ax[0].legend(loc="upper left")
    x = np.array([20, 220])
    ax[1].plot(x, x, color="#999999", lw=1); ax[1].plot(x, x / 2, color="#999999", lw=1, ls=":")
    for m in MAGS:
        g = B[B.mag == m]
        for ok, mk in ((False, "X"), (True, "o")):
            s = g[g.success == ok]
            ax[1].scatter(s.P_true, s.P_found, s=60, marker=mk, color=MAG_COL[m], edgecolor="white", lw=.5, label=f"F146 = {m}, {'right' if ok else 'false'} ({len(s)})", alpha=.9)
    ax[1].axhline(P_MAX, color="#666666", ls="--", lw=1)
    ax[1].set(xscale="log", yscale="log", xlim=x, xlabel="true period (d)", ylabel="reported period (d)", title="Every period reported for a star beyond 24.8 d (solid: equal, dotted: half)")
    ax[1].set_ylim(.045, 1500)
    ax[1].set(xticks=[25, 50, 100, 200], xticklabels=["25", "50", "100", "200"]); ax[1].minorticks_off()
    ax[1].legend(fontsize=8.5, ncol=2, loc="upper left")
    fig.tight_layout()
    return save(fig, "beyond_reach")


DECAY_EDGES = [.3, 1, 2, 5, 15, 50, 3001]
DECAY_LABELS = ["0.3-1", "1-2", "2-5", "5-15", "15-50", "50-3000"]


def fig_decay_period(T):
    """Spot decay (in rotations) and period are tied together by the set's design; this separates them."""
    V = T[T.reach & (T.snr > 3)]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4), sharey=True)
    for a, m in zip(ax, MAGS):
        g = V[V.mag == m]
        s = g.groupby([pd.cut(g.decay_rot, DECAY_EDGES, labels=DECAY_LABELS), "pbin"], observed=False).success.agg(["sum", "size"]).unstack()
        k, n = s["sum"][P_LABELS[:5]], s["size"][P_LABELS[:5]]
        im = a.imshow((k / n.where(n > 0)).to_numpy(float), cmap="Blues", vmin=0, vmax=1, aspect="auto", origin="lower")
        for i in range(6):
            for j in range(5):
                if n.iloc[i, j]:
                    a.text(j, i, f"{k.iloc[i, j]:.0f}/{n.iloc[i, j]:.0f}", ha="center", va="center", fontsize=8.5, color="white" if k.iloc[i, j] / n.iloc[i, j] > .6 else "#191919")
        a.set(xticks=range(5), xticklabels=P_LABELS[:5], yticks=range(6), yticklabels=DECAY_LABELS, xlabel="true period (d)", title=f"F146 = {m}, amplitude / noise > 3")
        a.grid(False)
    ax[0].set_ylabel("spot decay time (rotations)")
    fig.colorbar(im, ax=ax, label="fraction with a right period", shrink=.9)
    return save(fig, "decay_vs_period")


def fig_false(T):
    import make_romrot_v2a as gen
    from acf_utils import compute_acf
    A = T[T.P_found.notna()]
    fig, ax = plt.subplots(1, 3, figsize=(16.5, 4.5))
    e = np.geomspace(.045, 25, 24)
    ax[0].hist([A[A.success].P_found, A[~A.success].P_found], e, stacked=True, color=["#257de0", "#f47230"], edgecolor="white", lw=.8, label=[f"right ({A.success.sum()})", f"false ({(~A.success).sum()})"])
    ax[0].axvline(.1, color="#666666", ls="--", lw=1)
    ax[0].set(xscale="log", xlabel="reported period (d)", ylabel="periods reported, three magnitudes together", title="Where the false periods are (dashed: shortest true period)")
    ax[0].legend()
    b = A[~A.success & (A.P_found < .35)]
    ax[1].scatter(b.snr, b.P_true, s=30, color="#f47230", edgecolor="white", lw=.5)
    ax[1].set(xscale="log", yscale="log", xlabel="diluted season amplitude / noise per point", ylabel="true period (d)", title=f"The {len(b)} false periods below 0.35 d: true period")
    r = pick_gallery(T)[-1][2]
    row = dict(gen.load().set_index("star_id").loc[r.star_id].to_dict(), star_id=r.star_id)
    lc = gen.make_romrot(row, int(r.mag))
    lags, acf = compute_acf(lc.time, lc.flux)
    k = (lags > 0) & (lags < 12.5 * r.P_found)
    ax[2].plot(lags[k], acf[k], color="#191919", lw=1.2, marker="o", ms=3)
    for j in range(1, 13):
        ax[2].axvline(j * r.P_found, color="#f47230", lw=1, ls="--", label=f"multiples of the reported {r.P_found:.3g} d" if j == 1 else None)
    ax[2].set(xlabel="lag (d)", ylabel="autocorrelation", title=f"Example: true period {r.P_true:.3g} d, F146 = {int(r.mag)}")
    ax[2].legend(fontsize=8.5)
    fig.tight_layout()
    return save(fig, "false_periods")


def pick_gallery(T):
    """Five failure modes at F146 = 19 (P <= 24.8 d) by fixed rules: the star with the median amplitude/noise of each group."""
    g = T[T.reach & (T.mag == 19)]
    rules = [("Signal hidden in the noise", g[(g.stage == "never proposed") & (g.snr < .3)]),
             ("Clear signal, spots live under 2 rotations", g[(g.stage == "declined") & (g.snr > 3) & (g.decay_rot < 2)]),
             ("Clear signal, spots live 2+ rotations, declined", g[(g.stage == "declined") & (g.snr > 3) & (g.decay_rot >= 2)]),
             ("Clear signal, right period not among the fitted candidates", g[g.stage.isin(["never proposed", "lost in fitting"]) & (g.snr > 3)]),
             ("Wrong period reported", g[g.outcome.isin(["wrong", "half", "double"])])]
    out = []
    for name, s in rules:
        if len(s):
            s = s.sort_values(["snr", "star_id"])
            out.append((name, len(s), s.iloc[len(s) // 2]))
    return out


def fig_gallery(T):
    import make_romrot_v2a as gen
    from acf_utils import compute_acf
    man = gen.load().set_index("star_id")
    picks = pick_gallery(T)
    fig, ax = plt.subplots(len(picks), 2, figsize=(16, 2.7 * len(picks)), gridspec_kw=dict(width_ratios=(1.7, 1)))
    for (name, n, r), (a, b) in zip(picks, ax):
        row = dict(man.loc[r.star_id].to_dict(), star_id=r.star_id)
        lc = gen.make_romrot(row, int(r.mag))
        t = lc.time - lc.time[0]
        a.plot(t, 1e3 * lc.flux, ".", ms=1.5, color="#9c9c9c", rasterized=True)
        sig = 1e3 * r.f_blend * gen.romrot_signal(row)
        a.plot(t, sig - np.nanmedian(sig) + np.nanmedian(1e3 * lc.flux), color="#257de0", lw=1.3)   # flux is median-normalised
        lo, hi = np.nanpercentile(1e3 * lc.flux, [.3, 99.7])
        a.set(ylim=(lo - .15 * (hi - lo), hi + .15 * (hi - lo)), ylabel="flux (ppt)")
        a.set_title(f"{name} ({n} stars at F146 = 19). P = {r.P_true:.3g} d, amplitude/noise {r.snr:.2g}, decay {r.decay_rot:.2g} rotations, period spread {r.band_pct:.0f}%",
                    loc="left", fontsize=9.5)
        lags, acf = compute_acf(lc.time, lc.flux)
        b.plot(lags, acf, color="#191919", lw=1)
        b.axvspan(r.P_lo, r.P_hi, color="#257de0", alpha=.25, lw=0)
        b.axvline(r.P_true, color="#257de0", lw=1.6, label="true period (band: spot latitudes)")
        if np.isfinite(r.P_found):
            b.axvline(r.P_found, color="#ec4647", lw=1.6, ls="--", label=f"reported, {r.P_found:.3g} d")
        b.set(xlim=(0, min(lags[-1], max(6 * r.P_true, 2 * np.nan_to_num(r.P_found)))), ylabel="autocorrelation")
        far = acf[lags > .3 * r.P_true]
        b.set_ylim(min(-.1, 1.15 * np.nanmin(far)), max(.1, 1.3 * np.nanmax(far)))
        b.legend(fontsize=8, loc="upper right")
    ax[-1, 0].set_xlabel("time (d)"); ax[-1, 1].set_xlabel("lag (d)")
    fig.tight_layout()
    return save(fig, "gallery")


def summary(T):
    S = {}
    for (grp, m), g in T.groupby(["group", "mag"]):
        lost = g[~g.success]
        d = dict(n=len(g), outcome={k: int((g.outcome == k).sum()) for k in ("correct", "diffrot", "half", "double", "wrong", "none")},
                 success=int(g.success.sum()), stage={k: int((g.stage == k).sum()) for k in STAGES},
                 lost_with_right_candidate=int(lost.fitted.sum()), by_luck_side=float(lost.chance_side.sum()), by_luck_other=float(lost.chance_fit.sum()))
        # excess over luck among failed stars, summed over amplitude/noise bins: n * (observed - luck) / (1 - luck)
        ex = {}
        for k in ("chance_side", "chance_fit"):
            tot = 0.
            for _, s in lost.groupby("sbin", observed=True):
                q = s[k].mean()
                tot += max(0., len(s) * (s.fitted.mean() - q) / (1 - q)) if q < 1 else 0.
            ex[k] = tot
        d["excess_over_luck"] = ex
        d["success_rate"], d["correct_rate"] = float(g.success.mean()), float((g.outcome == "correct").mean())
        d["ceiling"] = dict(all_right_candidates=float((g.success | g.fitted).mean()), minus_luck_side=(d["success"] + ex["chance_side"]) / len(g),
                            minus_luck_other=(d["success"] + ex["chance_fit"]) / len(g))
        d["lost_by_snr"] = {k: int(v) for k, v in zip(("<0.3", "0.3-1", ">1"), np.histogram(lost.snr, [0, .3, 1, 1e9])[0])}
        d["lost_snr_gt1_decay_lt5"] = int(((lost.snr > 1) & (lost.decay_rot < 5)).sum())
        false = g[g.P_found.notna() & ~g.success]
        d["false"] = dict(n=len(false), below_0p35d=int((false.P_found < .35).sum()), rate=len(false) / len(g))
        dec = g[(g.stage == "declined") & (g.snr > .3)]
        d["declined_right_snr_gt0p3"] = dict(n=len(dec), failed_check=dec.blocked_by.str.split(";").explode().value_counts().to_dict(),
                                             right_has_lowest_redchi=float((dec.right_rank_redchi == 1).mean()) if len(dec) else None)
        d["by_pbin"] = {str(b): dict(n=len(s), **{k: int((s.outcome == k).sum()) for k in ("correct", "diffrot", "half", "double", "wrong", "none")})
                        for b, s in g.groupby("pbin", observed=True)}
        d["by_snr"] = {str(b): dict(n=len(s), success=int(s.success.sum()), lost=int((~s.success).sum()), lost_fitted=int((s.fitted & ~s.success).sum()),
                                    luck_side=float(s[~s.success].chance_side.mean()), luck_other=float(s[~s.success].chance_fit.mean()))
                       for b, s in g.groupby("sbin", observed=True)}
        S[f"{grp} | m{m}"] = d
    (DATA / "summary.json").write_text(json.dumps(S, indent=1))
    return S


if __name__ == "__main__":
    plt.switch_backend("Agg")
    T = load()
    summary(T)
    for f in (fig_recovered, fig_success, fig_stages, fig_luck, fig_drivers, fig_decay_period, fig_beyond, fig_false, fig_gallery):
        plt.close(f(T))
    plt.close(fig_model(model(T), T))
