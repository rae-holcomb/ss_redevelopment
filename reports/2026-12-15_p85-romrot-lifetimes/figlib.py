"""Figures for the P85 report, from data/ and the committed romrot tables. Run from the repo root:
    /opt/anaconda3/envs/ss_openblas/bin/python reports/2026-12-15_p85-romrot-lifetimes/figlib.py
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "tools")]
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import spot_sim as ss  # noqa: E402

DATA, FIG = HERE / "data", HERE / "figures"
TYPES = ["F", "G", "K", "M", "active", "giant"]
TCOL = dict(F="#c2185b", G="#1f77b4", K="#2ca02c", M="#d62728", active="#ff7f0e", giant="#7f3fbf")
OUTCOMES = ["correct", "diffrot", "half", "double", "wrong", "none"]
OCOL = dict(correct="#2ca02c", diffrot="#98df8a", half="#ff7f0e", double="#ffbb78", wrong="#d62728", none="#bbbbbb")
FAILURES = [(1025001, 17), (1016001, 17), (1010000, 17)]  # few-spot giant, few-spot M dwarf, 31-spot K (README)
V0_TAU_P = dict(F=(1, 4), G=(2, 8), K=(3, 12), M=(5, 20), active=(2, 20), giant=(1, 5))


def mapping():
    return pd.read_csv(DATA / "mapping.csv")


def _model_curve(P, grow_rule="v1", shear=0.0, minlat=0.0, maxlat=0.0, x=None):
    x = np.geomspace(0.3, 30, 40) if x is None else x
    g = {"v1": lambda d: max(2.0, d / 5), "2d": lambda d: 2.0, "half": lambda d: max(2.0, d / 2),
         "equal": lambda d: max(2.0, d)}[grow_rule]
    return x, np.array([ss.predicted_tau_acf(P, P * xi, g(P * xi), shear, minlat, maxlat) / P for xi in x])


def fig_mapping(d=None):
    """tau_ACF / P against decay / P (grid A), coloured by period, with the semi-analytic prediction; and in days."""
    d = mapping() if d is None else d
    a = d[d.grid == "A_period"]
    Ps = sorted(a.P.unique())
    cm = plt.get_cmap("viridis")
    col = {P: cm(i / (len(Ps) - 1)) for i, P in enumerate(Ps)}
    fig, ax = plt.subplots(1, 3, figsize=(17, 5.2))
    for P in Ps:
        s = a[a.P == P]
        ax[0].scatter(s.decay_rot, s.tau_long / P, s=14, color=col[P], label=f"P = {P:g} d")
        x, y = _model_curve(P)
        ax[0].plot(x, y, color=col[P], lw=1)
        ax[1].scatter(s.decay_days, s.tau_long, s=14, color=col[P])
        ok = s.tau_season_med.notna()
        ax[2].errorbar(s.tau_long[ok] / P, s.tau_season_med[ok] / P,
                       yerr=[(s.tau_season_med - s.tau_season_lo)[ok] / P, (s.tau_season_hi - s.tau_season_med)[ok] / P],
                       fmt="o", ms=3, color=col[P], alpha=0.6, lw=0.6)
    for k in range(3):
        ax[k].set_xscale("log")
        ax[k].set_yscale("log")
    lim = [0.1, 3e3]
    ax[0].plot(lim, lim, "k:", lw=1, label="tau_ACF = decay")
    ax[0].set(xlim=(0.2, 40), ylim=(0.1, 3e3), xlabel="spot decay time / P (rotations)", ylabel="tau_ACF / P (rotations)",
              title="Long run, 20 spots, growth max(2 d, decay/5), no shear\n(points: simulation; lines: prediction)")
    ax[0].legend(fontsize=8, loc="upper left")
    ax[1].plot([0.1, 3e3], [0.1, 3e3], "k:", lw=1)
    ax[1].set(xlabel="spot decay time (days)", ylabel="tau_ACF (days)", title="Same, in days")
    ax[2].plot(lim, lim, "k:", lw=1)
    ax[2].set(xlim=(0.1, 3e3), ylim=(0.05, 3e3), xlabel="tau_ACF / P, long run", ylabel="tau_ACF / P, 71-d seasons (median, min-max of 5)",
              title="71-d season vs long run (P <= 35.5 d)")
    fig.tight_layout()
    fig.savefig(FIG / "mapping.png", dpi=110)
    plt.close(fig)


def fig_shear_growth(d=None):
    """Shear (grid B) and growth (grid C) against the base mapping, with predictions."""
    d = mapping() if d is None else d
    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    b = pd.concat([d[d.grid == "B_shear"], d[(d.grid == "A_period") & (d.P == 10)]])
    cm = plt.get_cmap("plasma")
    for i, sh in enumerate(sorted(b.shear.unique())):
        s = b[b.shear == sh]
        c = cm(i / 5)
        ax[0].scatter(s.decay_rot, s.tau_long / 10, s=14, color=c, label=f"shear {sh:g}")
        x, y = _model_curve(10.0, shear=sh, minlat=float(s.minlat.median()), maxlat=float(s.maxlat.median()))
        ax[0].plot(x, y, color=c, lw=1)
        pred = np.array([ss.predicted_tau_acf(10, r.decay_days, r.grow_days, sh, r.minlat, r.maxlat) for r in s.itertuples()])
        ax[1].scatter(pred / 10, s.tau_long / 10, s=14, color=c)
    ax[0].set(title="P = 10 d: shear (lines: prediction for the median band)", xlabel="decay / P", ylabel="tau_ACF / P")
    ax[1].plot([0.1, 1e3], [0.1, 1e3], "k:")
    ax[1].set(title="Prediction with each star's own shear and band", xlabel="predicted tau_ACF / P", ylabel="simulated tau_ACF / P")
    ax[1].scatter([], [], color="k", s=14, label="colours as left")
    c = pd.concat([d[d.grid == "C_growth"], d[(d.grid == "A_period") & d.P.isin([10, 40])]])
    for i, (g, ls) in enumerate([("v1", "-"), ("2d", "--"), ("half", "-."), ("equal", ":")]):
        for P, m in ((10.0, "o"), (40.0, "s")):
            s = c[(c.grow_rule == g) & (c.P == P)]
            ax[2].scatter(s.decay_rot, s.tau_long / P, s=14, marker=m, color=f"C{i}",
                          label=f"growth {g}" if P == 10 else None)
        x, y = _model_curve(10.0, grow_rule=g)
        ax[2].plot(x, y, ls=ls, color=f"C{i}", lw=1)
    ax[2].set(title="Growth rule (o: P = 10 d, s: 40 d)", xlabel="decay / P", ylabel="tau_ACF / P")
    for a_ in ax:
        a_.set_xscale("log")
        a_.set_yscale("log")
        a_.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "shear_growth.png", dpi=110)
    plt.close(fig)


def fig_spotcount(d=None):
    """tau_ACF and light-curve shape against the number of spots present at once (grid D + A), with example light curves."""
    d = mapping() if d is None else d
    s = pd.concat([d[d.grid == "D_count"], d[(d.grid == "A_period") & d.P.isin([1.0, 10.0]) & d.decay_rot.isin([0.5, 1, 2, 3, 5, 10, 20])]])
    fig = plt.figure(figsize=(17, 10))
    gs = fig.add_gridspec(3, 3)
    ns = sorted(s.spots_at_once.unique())
    cm = plt.get_cmap("cividis")
    ax0 = fig.add_subplot(gs[0, 0])
    for i, n in enumerate(ns):
        t = s[(s.spots_at_once == n) & (s.P == 10)]
        g = t.groupby("decay_rot").tau_long.median() / 10
        ax0.plot(g.index, g.values, "o-", color=cm(i / (len(ns) - 1)), label=f"{n:g} spots", ms=4)
    x, y = _model_curve(10.0)
    ax0.plot(x, y, "k:", lw=1, label="prediction (any count)")
    ax0.set(xscale="log", yscale="log", xlabel="decay / P", ylabel="tau_ACF / P (median of 3)", title="P = 10 d: tau_ACF vs spot count")
    ax0.legend(fontsize=8)
    ax1 = fig.add_subplot(gs[0, 1])
    ref = s[s.spots_at_once == 20].groupby(["P", "decay_rot"]).tau_long.median()
    s = s.assign(ratio=[r.tau_long / ref.get((r.P, r.decay_rot), np.nan) for r in s.itertuples()])
    for P, m in ((1.0, "o"), (10.0, "s"), (30.0, "^")):
        t = s[s.P == P]
        ax1.scatter(t.spots_at_once * np.exp(np.random.default_rng(0).normal(0, 0.05, len(t))), t.ratio, marker=m, s=12,
                    c=np.log10(t.decay_rot), cmap="viridis", label=f"P = {P:g} d")
    ax1.axhline(1, color="k", lw=0.8)
    ax1.set(xscale="log", yscale="log", xlabel="spots present at once", ylabel="tau_ACF / median at 20 spots",
            title="tau_ACF relative to 20 spots (colour: log decay/P)")
    ax1.legend(fontsize=8)
    ax2 = fig.add_subplot(gs[0, 2])
    for col, lab, mk in (("harm2", "power at 2f / power at f", "o"), ("bA", "Giles B / A (ACF interpulse)", "s")):
        t = s.assign(bA=s.b_long / s.a_long)
        g = t[t.decay_rot.isin([1, 3, 10])].groupby("spots_at_once")[col]
        ax2.errorbar(g.median().index, g.median().values, yerr=[g.median() - g.quantile(0.16), g.quantile(0.84) - g.median()],
                     marker=mk, capsize=3, label=lab)
    ax2.set(xscale="log", xlabel="spots present at once", ylabel="median (16-84%)", title="Harmonic content (decay 1, 3, 10 rot)")
    ax2.legend(fontsize=8)
    lc = pd.read_csv(DATA / "examples_count.csv")
    acf = pd.read_csv(DATA / "examples_count_acf.csv")
    for i, n in enumerate((3, 20, 100)):
        a = fig.add_subplot(gs[1, i])
        a.plot(lc.t, lc[f"flux_n{n}"], lw=0.7, color="k")
        a.set(title=f"{n} spots present at once (P = 10 d, decay 3 rot, Rvar 10 mmag)", xlabel="days", ylabel="flux (mmag-ish ppt)")
        b = fig.add_subplot(gs[2, i])
        b.plot(acf.lag, acf[f"acf_n{n}"], color="k", lw=1)
        r = ss.fit_giles_acf(acf[f"acf_n{n}"].to_numpy()[: int(25 / 0.02) + 1], 0.02, 10.0)
        if r["ok"]:
            b.plot(acf.lag[acf.lag <= 25], ss.giles_acf_model(acf.lag[acf.lag <= 25], r["tau_acf"], r["p_acf"], r["a"], r["b"], r["y0"]),
                   "r--", lw=1, label=f"Giles fit: tau {r['tau_acf']:.0f} d, B/A {r['b'] / r['a']:.2f}")
        for k in range(1, 4):
            b.axvline(10 * k, color="0.7", lw=0.6)
        b.set(xlabel="lag (days)", ylabel="season ACF", ylim=(-1, 1.05))
        b.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "spotcount.png", dpi=105)
    plt.close(fig)


def fig_priors():
    """Per-type tau priors: Giles Fig. 5 digitised vs v0's range; decay times in v1 and v1b; target vs realised tau_ACF."""
    import make_romrot_v1 as v1
    import make_romrot_v1b as v1b
    g = pd.read_csv(DATA / "giles_fig5_digitised.csv")
    a, b = v1.load(), v1b.load()
    fig, ax = plt.subplots(1, 3, figsize=(18, 5.5))
    for i, st in enumerate(TYPES):
        lo, hi = V0_TAU_P[st]
        ax[0].plot([i, i], [lo, hi], color=TCOL[st], lw=8, alpha=0.4, label="v0/v1 prior (target in v1b)" if i == 0 else None)
        for P, dx, mk in ((10, -0.18, "o"), (20, 0.18, "s")):
            r = g[(g.stype == st) & (g.sample_P_days == P)]
            if len(r):
                r = r.iloc[0]
                ax[0].errorbar(i + dx, r.rot_p50, yerr=[[r.rot_p50 - r.rot_p16], [r.rot_p84 - r.rot_p50]], fmt=mk, color="k",
                               capsize=3, label=f"Giles Fig. 5, P = {P} d (16/50/84%)" if i == 0 else None)
        for k, (df, dx, lab) in enumerate(((a, -0.2, "v1"), (b, 0.2, "v1b"))):
            v = df[df.stype == st].decay_rot
            parts = ax[1].violinplot([np.log10(v)], positions=[i + dx], widths=0.35, showmedians=True)
            for pc in parts["bodies"]:
                pc.set_facecolor(TCOL[st] if k else "0.6")
            for key in ("cbars", "cmins", "cmaxes", "cmedians"):
                parts[key].set_color("k")
            if i == 0:
                ax[1].plot([], [], color="0.6" if not k else TCOL["F"], lw=6, label=lab + (" (grey, left)" if not k else " (type colour, right)"))
        s = b[(b.stype == st) & (b.eval_set == "dev")]
        ax[2].scatter(s.tau_acf_target_rot, s.tau_acf_long_days / s.P_eq, s=4, color=TCOL[st], alpha=0.5, label=st)
    ax[0].set(yscale="log", xticks=range(6), xticklabels=TYPES, ylabel="tau_ACF / P (rotations)",
              title="ACF e-folding lifetimes: Giles+2017 Fig. 5 (digitised) vs our prior")
    ax[0].legend(fontsize=8)
    ax[1].set(xticks=range(6), xticklabels=TYPES, ylabel="log10 spot decay time / P", title="Spot decay time per type: v1 (grey) vs v1b")
    ax[1].legend(fontsize=8)
    ax[2].plot([0.5, 3e3], [0.5, 3e3], "k:")
    ax[2].set(xscale="log", yscale="log", xlabel="target tau_ACF / P", ylabel="realised tau_ACF / P (long run)",
              title="v1b: target vs realised (dev stars; above the line: days floor)")
    ax[2].legend(fontsize=8, markerscale=3)
    fig.tight_layout()
    fig.savefig(FIG / "priors.png", dpi=110)
    plt.close(fig)


def fig_floor():
    """What the 3-20 d decay floor means in tau_ACF for fast rotators, and which stars it sets in v1b."""
    import make_romrot_v1b as v1b
    b = v1b.load()
    fig, ax = plt.subplots(1, 2, figsize=(13, 5))
    P = np.geomspace(0.1, 12, 40)
    for fl, ls in ((3, "-"), (7.7, "--"), (20, ":")):
        y = [ss.predicted_tau_acf(p, fl, max(2, fl / 5)) / p for p in P]
        ax[0].plot(P, y, "k", ls=ls, label=f"decay floor {fl:g} d")
    for st in ("M", "active", "F", "giant"):
        lo, hi = V0_TAU_P[st]
        ax[0].fill_between(P, lo, hi, color=TCOL[st], alpha=0.12, label=f"{st} target {lo}-{hi} rot")
    ax[0].set(xscale="log", yscale="log", xlabel="P (days)", ylabel="tau_ACF / P implied by the floor (no shear)",
              title="The days floor in ACF terms")
    ax[0].legend(fontsize=7)
    for st in TYPES:
        s = b[b.stype == st]
        fl = s.lifetime_set_in == "days"
        ax[1].scatter(s.P_eq[~fl], (s.tau_acf_long_days / s.tau_acf_target_days)[~fl], s=4, color=TCOL[st], alpha=0.4)
        ax[1].scatter(s.P_eq[fl], (s.tau_acf_long_days / s.tau_acf_target_days)[fl], s=10, marker="x", color=TCOL[st],
                      label=f"{st} ({fl.mean():.0%} floored)")
    ax[1].axhline(1, color="k", lw=0.8)
    ax[1].set(xscale="log", yscale="log", xlabel="P (days)", ylabel="realised / target tau_ACF (long run)",
              title="v1b: x = decay set by the days floor")
    ax[1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(FIG / "floor.png", dpi=110)
    plt.close(fig)


def rehearsals():
    """The three rehearsals on the same 150 star-seasons, keyed by (seed, F146)."""
    out = {}
    for v, path in (("v0", ROOT / "reports/2026-12-14_romrot-v0-build/data/rehearsal.csv"),
                    ("v1", ROOT / "reports/2026-12-14_romrot-v1-build/data/rehearsal.csv"),
                    ("v1b", DATA / "rehearsal.csv")):
        r = pd.read_csv(path)
        r["seed"] = r.star_id.str.split("-").str[1].astype(int)
        r["success"] = r.final_outcome.isin(["correct", "diffrot"])
        out[v] = r.set_index(["seed", "meta_f146"])
    return out


def fig_rehearsal():
    rh = rehearsals()
    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    for i, m in enumerate((17, 19, 21)):
        bottom = np.zeros(3)
        for o in OUTCOMES:
            h = np.array([(rh[v].xs(m, level=1).final_outcome == o).sum() for v in ("v0", "v1", "v1b")])
            ax[0].bar(np.arange(3) + 4 * i, h, bottom=bottom, color=OCOL[o], label=o if i == 0 else None)
            bottom += h
    ax[0].set(xticks=[0, 1, 2, 4, 5, 6, 8, 9, 10], xticklabels=["v0", "v1", "v1b"] * 3, ylabel="star-seasons (of 50)",
              title="Outcomes at F146 = 17 | 19 | 21")
    ax[0].legend(fontsize=8)
    j = rh["v1"].join(rh["v1b"], lsuffix="_1", rsuffix="_b").join(rh["v0"][["success"]].rename(columns={"success": "success_0"}))
    for st in TYPES:
        s = j[j.meta_stype_1 == st]
        x = s.meta_decay_rot_1
        y = s.meta_decay_rot_b
        c = np.where(s.success_b & ~s.success_1, "#2ca02c", np.where(~s.success_b & s.success_1, "#d62728", "0.7"))
        ax[1].scatter(x, y, c=c, s=18, marker="o" if st not in ("M", "giant") else ("s" if st == "M" else "^"))
    ax[1].plot([0.5, 500], [0.5, 500], "k:")
    ax[1].set(xscale="log", yscale="log", xlabel="v1 decay / P", ylabel="v1b decay / P",
              title="Per star-season: green = gained in v1b, red = lost (s: M, ^: giant)")
    key = j.success_0.astype(int).astype(str) + j.success_1.astype(int).astype(str) + j.success_b.astype(int).astype(str)
    counts = key.value_counts().reindex(["111", "011", "101", "110", "001", "010", "100", "000"], fill_value=0)
    ax[2].bar(range(len(counts)), counts.values, color="C0")
    ax[2].set(xticks=range(len(counts)), xticklabels=[f"v0 {k[0]}\nv1 {k[1]}\nv1b {k[2]}" for k in counts.index],
              ylabel="star-seasons", title="Success (1) pattern across versions")
    for k, v in enumerate(counts.values):
        ax[2].text(k, v + 0.5, str(v), ha="center")
    fig.tight_layout()
    fig.savefig(FIG / "rehearsal.png", dpi=110)
    plt.close(fig)
    return j


def fig_failures(seeds_mags):
    """Light curve and ACF (noisy and noise-free) of chosen v1b failures, with Giles fits."""
    import make_romrot_v1b as v1b
    import make_roman_rotators as mr
    b = v1b.load().set_index("seed")
    rh = rehearsals()["v1b"]
    fig, ax = plt.subplots(len(seeds_mags), 2, figsize=(16, 3.6 * len(seeds_mags)))
    for k, (seed, m) in enumerate(seeds_mags):
        r = b.loc[seed].to_dict() | {"seed": seed}
        lc = v1b.make_romrot(r, m)
        sig = v1b.romrot_signal(r, lc.time) * r[f"f_blend_m{m}"]
        P = r["P_eq"]
        ax[k, 0].plot(lc.time, lc.flux * 1000, ",", color="0.5")
        ax[k, 0].plot(lc.time, sig * 1000, "k", lw=0.8)
        o = rh.loc[(seed, m)]
        ax[k, 0].set(title=f"{r['stype']}, P = {P:.2f} d, decay {r['decay_rot']:.1f} rot ({r['lifetime_set_in']}), target tau_ACF "
                           f"{r['tau_acf_target_rot']:.1f} rot, F146 {m}: {o.final_outcome} ({o.final_period:.2f} d)",
                     xlabel="days", ylabel="ppt")
        lagmax = min(35.5, 4 * P)
        nl = int(lagmax / mr.CADENCE_DAYS)
        lag = np.arange(nl + 1) * mr.CADENCE_DAYS
        for x, c, lab in ((lc.flux, "0.5", "with noise"), (sig, "k", "noise-free")):
            a = ss.acf_even(x, nl)
            ax[k, 1].plot(lag, a, color=c, lw=1, label=lab)
        a = ss.acf_even(sig, nl)
        f = ss.fit_giles_acf(a[: int(min(2.5 * P, lagmax) / mr.CADENCE_DAYS) + 1], mr.CADENCE_DAYS, P)
        if f["ok"]:
            ll = lag[lag <= min(2.5 * P, lagmax)]
            ax[k, 1].plot(ll, ss.giles_acf_model(ll, f["tau_acf"], f["p_acf"], f["a"], f["b"], f["y0"]), "r--",
                          label=f"Giles fit (season): tau {f['tau_acf'] / P:.1f} rot")
        for q in range(1, int(lagmax / P) + 1):
            ax[k, 1].axvline(q * P, color="C0", lw=0.6)
        if np.isfinite(o.final_period):
            ax[k, 1].axvline(o.final_period, color="C3", lw=1.2, ls=":", label="answer")
        ax[k, 1].set(xlabel="lag (days)", ylabel="ACF", title="ACF (blue lines: multiples of P_eq)")
        ax[k, 1].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "failures.png", dpi=100)
    plt.close(fig)


def fig_realised_v0_v1():
    """Realised tau_ACF of the rehearsal stars in v0 (GP) and v1 (spots) against the nominal lifetime."""
    r = pd.read_csv(DATA / "realised_v0_v1.csv")
    fig, ax = plt.subplots(1, 2, figsize=(12, 5))
    for st in TYPES:
        s = r[r.stype == st]
        ax[0].scatter(s.tau_rot_nominal, s.tau_acf_v0_long / s.P_eq, color=TCOL[st], s=18, label=st)
        ax[1].scatter(s.tau_rot_nominal, s.tau_acf_v1_long / s.P_eq, color=TCOL[st], s=18,
                      marker="o")
        fl = s.decay_rot_v1 > s.tau_rot_nominal * 1.001
        ax[1].scatter(s.tau_rot_nominal[fl], s.tau_acf_v1_long[fl] / s.P_eq[fl], color="k", marker="x", s=30)
    for a_, t in zip(ax, ("v0 (GP, tau = SHO envelope)", "v1 (spots, tau used as area decay; x floor)")):
        a_.plot([0.5, 3e3], [0.5, 3e3], "k:")
        a_.set(xscale="log", yscale="log", xlabel="nominal lifetime (rotations)", ylabel="realised tau_ACF / P (long run)", title=t)
    ax[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "realised_v0_v1.png", dpi=110)
    plt.close(fig)


def fig_counts():
    """v1b spot count (drawn and realised) against period, per type; and the rehearsal outcome against count."""
    import make_romrot_v1b as v1b
    b = v1b.load()
    rh = rehearsals()["v1b"].reset_index()
    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    for st in TYPES:
        s = b[b.stype == st]
        ax[0].scatter(s.P_eq, s.spots_at_once, s=3, color=TCOL[st], alpha=0.5, label=st)
        ax[1].scatter(s.spots_at_once, s.spots_mean_season, s=3, color=TCOL[st], alpha=0.5)
    ax[0].set(xscale="log", yscale="log", xlabel="P_eq (days)", ylabel="spots present at once (drawn)",
              title=f"v1b: count vs period (corr. of logs {np.corrcoef(np.log(b.P_eq), np.log(b.spots_at_once))[0, 1]:+.3f})")
    ax[0].legend(fontsize=8, markerscale=4)
    ax[1].plot([3, 100], [3, 100], "k:")
    ax[1].set(xscale="log", yscale="log", xlabel="drawn", ylabel="realised mean over the season", title="Drawn vs realised count")
    rh["nbin"] = pd.cut(rh.meta_spots_at_once, [3, 6, 12, 25, 50, 100], include_lowest=True)
    t = rh.groupby("nbin", observed=False).final_outcome.value_counts().unstack(fill_value=0).reindex(columns=OUTCOMES, fill_value=0)
    bottom = np.zeros(len(t))
    for o in OUTCOMES:
        ax[2].bar(range(len(t)), t[o].values, bottom=bottom, color=OCOL[o], label=o)
        bottom += t[o].values
    ax[2].set(xticks=range(len(t)), xticklabels=[str(i) for i in t.index], xlabel="spots at once",
              ylabel="star-seasons", title="v1b rehearsal outcome by spot count")
    ax[2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG / "counts.png", dpi=110)
    plt.close(fig)


if __name__ == "__main__":
    which = sys.argv[1:] or ["mapping", "shear_growth", "spotcount", "priors", "floor", "rehearsal", "realised", "counts", "failures"]
    d = mapping()
    if "mapping" in which:
        fig_mapping(d)
    if "shear_growth" in which:
        fig_shear_growth(d)
    if "spotcount" in which:
        fig_spotcount(d)
    if "priors" in which:
        fig_priors()
    if "floor" in which:
        fig_floor()
    if "rehearsal" in which:
        fig_rehearsal()
    if "realised" in which:
        fig_realised_v0_v1()
    if "counts" in which:
        fig_counts()
    if "failures" in which:
        fig_failures(FAILURES)
