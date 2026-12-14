"""Figures for the P64 report. `--collect` refreshes the small tables in data/ (needs data/tess_validation, runs/)."""
import json
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "claude_files"))
import determinism  # noqa: E402

determinism.pin_blas_threads()
import matplotlib  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

DATA, FIG = HERE / "data", HERE / "figures"
RK = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment/runs/ranker_p62/base")
LCS = RK.parents[1] / "p64_examples"  # validation light curves stay out of the repo (Rae)
LO, HI = 12.5, 16.5  # days: band around TESS's ~13.7 d orbit (chosen after seeing the answers: descriptive only)
EX = [("TIC48505823", "non-rotator dwarf, QLP"), ("TIC279915634", "non-rotator dwarf, QLP"),
      ("TIC271041138", "NGC 6811 rotator, QLP"), ("TIC175262180", "Praesepe rotator, SPOC")]
C = dict(correct="#3B7A57", half="#9DB4C0", double="#5C7C8A", wrong="#C8553D", none="#DDDDDD")


def collect():
    """SMARTS answers, example light curves, and pairwise correlations between unrelated QLP stars."""
    from acf_utils import compute_acf
    from tess_lc import load_tess_star
    thr = json.loads((RK / "thresholds.json").read_text())["rules"]["head_perbin_p0.85"]
    keep = []
    for s in ("dev_medium", "dev_medium_b"):
        t = pd.read_csv(RK / f"dev_top1_{s}_fullyear.csv")
        t = t[t.is_rotator & (t.score_v1 >= t.top_bin.map(thr).astype(float))]
        keep.append(t[["star_id", "true_period", "top_period", "top_outcome"]].assign(set=s))
    pd.concat(keep).to_csv(DATA / "smarts_answers.csv", index=False)
    idx = pd.read_csv(ROOT / "data/tess_validation/files_index.csv")
    d = pd.read_csv(DATA / "per_star.csv").drop_duplicates("star_id").set_index("star_id")

    def lc(sid):
        f = idx[(idx.tic == d.loc[sid, "noise_tic"]) & (idx["product"] == d.loc[sid, "product"])]
        return load_tess_star([str(ROOT / "data/tess_validation" / p) for p in f.relpath])
    LCS.mkdir(parents=True, exist_ok=True)
    parts, acfs = [], []
    for sid, _ in EX:
        x = lc(sid)
        parts.append(pd.DataFrame(dict(star_id=sid, time=x.time + x.meta["t0_btjd"], flux=x.flux)).dropna())
        lag, acf = compute_acf(x.time, x.flux)
        acfs.append(pd.DataFrame(dict(star_id=sid, lag=lag, acf=acf))[lag <= 60])
    pd.concat(parts).to_csv(LCS / "example_lcs.csv.gz", index=False, float_format="%.6g")
    pd.concat(acfs).to_csv(LCS / "example_acfs.csv.gz", index=False, float_format="%.5g")
    # shared systematics: do unrelated QLP dwarfs vary together?
    g = d[(d["product"] == "qlp") & d.source.isin(["Kepler-field", "kepler_dwarf_nodetect", "kepler_rc_quiet"]) & d.error.isna()]
    ser = {}
    for sid in g.index:
        x = lc(sid)
        b = np.floor((x.time + x.meta["t0_btjd"]) * 2) / 2  # 12 h bins on a common clock
        ser[sid] = pd.Series(x.flux).groupby(b).median()
    M = pd.DataFrame(ser)
    r = M.corr(method="spearman", min_periods=100)
    bad = g.ranker_period.between(LO, HI) & ~g.ranker_outcome.eq("correct")
    rows = []
    for i, a in enumerate(g.index):
        for b in g.index[i + 1:]:
            if np.isfinite(r.loc[a, b]):
                rows.append(dict(a=a, b=b, r=r.loc[a, b], group={2: "both answered at 12.5-16.5 d", 1: "one", 0: "neither"}[int(bad[a]) + int(bad[b])]))
    pd.DataFrame(rows).to_csv(DATA / "pair_corr.csv", index=False, float_format="%.4f")


def fig_outcomes():
    """Outcome counts, hand vs ranker, by product and flux; plus false positives on non-rotators."""
    d = pd.read_csv(DATA / "per_star.csv")
    fig, axs = plt.subplots(1, 2, figsize=(12, 3.9), gridspec_kw=dict(width_ratios=[1.7, 1]))
    grp = [("PDCSAP, SPOC", d[d.set == "pdcsap"]), ("SAP, SPOC", d[(d.set == "sap") & (d["product"] == "spoc")]),
           ("SAP, QLP only", d[(d.set == "sap") & (d["product"] == "qlp")])]
    y, lab = 0, []
    for name, g in grp:
        for who in ("hand", "ranker"):
            left = 0
            for k in ("correct", "half", "double", "wrong", "none"):
                v = int(g[f"{who}_outcome"].eq(k).sum())
                axs[0].barh(y, v / len(g), left=left, color=C[k], label=k if y == 0 else None)
                if v / len(g) > 0.03:
                    axs[0].text(left + v / len(g) / 2, y, v, ha="center", va="center", fontsize=8)
                left += v / len(g)
            lab.append(f"{name} (n={len(g)}): {who}")
            y += 1
        y += 0.4
    pos = [0, 1, 2.4, 3.4, 4.8, 5.8]
    axs[0].set_yticks(pos, lab, fontsize=8)
    axs[0].invert_yaxis()
    axs[0].set_xlabel("fraction of rotators (numbers = stars)")
    axs[0].legend(ncol=5, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, 1.13), frameon=False)
    n = d[d.set.eq("sap_neg") & d.error.isna()]
    gs = [("dwarf\nQLP", n[(n.star_type == "dwarf") & (n["product"] == "qlp")]), ("dwarf\nSPOC", n[(n.star_type == "dwarf") & (n["product"] == "spoc")]),
          ("red clump\nall", n[n.star_type == "rc_giant"]), ("white dwarf\nall", n[n.star_type == "white_dwarf"])]
    for j, (who, c) in enumerate((("hand", "#4C78A8"), ("ranker", "#E1812C"))):
        v = [g[f"{who}_period"].notna().sum() for _, g in gs]
        b = axs[1].bar(np.arange(4) + (j - .5) * .38, [a / len(g) for a, (_, g) in zip(v, gs)], .36, color=c, label=who)
        axs[1].bar_label(b, [f"{a}/{len(g)}" for a, (_, g) in zip(v, gs)], fontsize=8)
    axs[1].set_xticks(range(4), [k for k, _ in gs], fontsize=8)
    axs[1].set_ylabel("non-rotators given a period"); axs[1].margins(y=.12); axs[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(FIG / "outcomes.png", dpi=150); return fig


def fig_periods():
    """Reported period distributions: SMARTS vs real, right and wrong answers."""
    s = pd.read_csv(DATA / "smarts_answers.csv"); d = pd.read_csv(DATA / "per_star.csv")
    r = d[d.set.isin(["sap", "sap_neg", "sap_eu"]) & d.ranker_period.notna()]
    e = np.geomspace(0.1, 180, 34)
    fig, axs = plt.subplots(3, 1, figsize=(8, 6.5), sharex=True)
    rows = [("SMARTS dev sets, full-year", s.top_period, s.top_outcome.isin(["correct", "diffrot"])),
            ("Real TESS, SAP, SPOC", *[r[r["product"] == "spoc"][c] for c in ("ranker_period", "ranker_outcome")]),
            ("Real TESS, SAP, QLP only", *[r[r["product"] == "qlp"][c] for c in ("ranker_period", "ranker_outcome")])]
    for ax, (t, p, o) in zip(axs, rows):
        ok = o if o.dtype == bool else o.eq("correct")
        ax.hist([p[ok], p[~ok]], bins=e, stacked=True, color=[C["correct"], C["wrong"]], label=["right", "not right"])
        ax.axvspan(LO, HI, color="0.85", zorder=0); ax.set_title(f"{t} ({len(p)} answers)", fontsize=9, loc="left"); ax.set_ylabel("stars")
    axs[0].legend(fontsize=8); axs[-1].set_xscale("log"); axs[-1].set_xlabel("period the ranker reports (d); grey = 12.5-16.5 d")
    fig.tight_layout(); fig.savefig(FIG / "periods.png", dpi=150); return fig


def fig_scores():
    """Decline-model score of top picks on real TESS against the frozen cutoffs."""
    d = pd.read_csv(DATA / "per_star.csv"); d = d[d.set.isin(["sap", "sap_neg"]) & d.top_period.notna()]
    thr = json.loads((RK / "thresholds.json").read_text())["rules"]["head_perbin_p0.85"]
    bins = ["<1d", "1-3d", "3-10d", "10-30d", ">30d"]; rng = np.random.default_rng(0)
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    for ax, pr in zip(axs, ("spoc", "qlp")):
        for i, b in enumerate(bins):
            g = d[(d["product"] == pr) & (d.top_bin == b)]; ok = g.top_outcome.eq("correct") & g.is_rotator
            for m, x, c in ((ok, -.17, C["correct"]), (~ok, .17, C["wrong"])):
                ax.plot(i + x + rng.uniform(-.1, .1, m.sum()), g.score_v1[m], "o", ms=3.5, color=c, alpha=.7)
            ax.hlines(float(thr[b]), i - .4, i + .4, color="k", lw=1.2)
        ax.set_xticks(range(5), bins); ax.set_title(f"{pr.upper()} (green right, red not right)", fontsize=9); ax.set_xlabel("period bin of the top pick")
    axs[0].set_ylabel("decline-model score"); fig.tight_layout(); fig.savefig(FIG / "scores.png", dpi=150); return fig


def fig_examples():
    """Light curves and ACFs of four false 13-15 d answers."""
    L, A = pd.read_csv(LCS / "example_lcs.csv.gz"), pd.read_csv(LCS / "example_acfs.csv.gz")
    d = pd.read_csv(DATA / "per_star.csv"); d = d[d.set != "pdcsap"].set_index("star_id")
    fig, axs = plt.subplots(len(EX), 2, figsize=(12, 9), gridspec_kw=dict(width_ratios=[2, 1]))
    for (sid, name), (a, b) in zip(EX, axs):
        x = L[L.star_id == sid]; t = x.time.to_numpy()
        t0 = t[0]
        big = np.flatnonzero(np.diff(t) > 20)                       # start of the longest run of consecutive sectors
        st = np.r_[0, big + 1]; en = np.r_[big, len(t) - 1]; k = np.argmax(t[en] - t[st]); t0 = t[st[k]]
        m = (t >= t0) & (t < t0 + 85); a.plot(t[m], 100 * x.flux[m], ".", ms=2, color="#333")
        q = t[m]
        for g in np.flatnonzero(np.diff(q) > 0.6):
            a.axvspan(q[g], q[g + 1], color="#E1812C", alpha=.25)
        r = d.loc[sid]; tp = "none" if not r.is_rotator else f"{r.true_period:.2f} d"
        a.set_title(f"{sid} ({name}): truth {tp}, ranker says {r.ranker_period:.1f} d", fontsize=9, loc="left"); a.set_ylabel("flux (%)")
        c = A[A.star_id == sid]; b.plot(c.lag, c.acf, color="#333", lw=1)
        for n in range(1, int(60 // r.ranker_period) + 1):
            b.axvline(n * r.ranker_period, color=C["wrong"], lw=.8, ls="--")
        b.set_ylabel("ACF")
    axs[-1, 0].set_xlabel("time (BTJD); orange = data gaps"); axs[-1, 1].set_xlabel("lag (d); red = multiples of the reported period")
    fig.tight_layout(); fig.savefig(FIG / "examples.png", dpi=150); return fig


def fig_shared():
    """Pairwise correlation of unrelated QLP stars in the Kepler field."""
    p = pd.read_csv(DATA / "pair_corr.csv"); fig, ax = plt.subplots(figsize=(6.5, 3.6))
    for k, c in (("both answered at 12.5-16.5 d", C["wrong"]), ("neither", "#4C78A8")):
        g = p[p.group == k]; ax.hist(g.r, bins=np.linspace(-1, 1, 41), density=True, histtype="step", lw=1.8, color=c, label=f"{k} ({len(g)} pairs, median {g.r.median():.2f})")
    ax.axvline(0, color="0.6", lw=.8); ax.set(xlabel="correlation between two different stars (12 h bins)", ylabel="density"); ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout(); fig.savefig(FIG / "shared.png", dpi=150); return fig


if __name__ == "__main__":
    matplotlib.use("Agg")
    if "--collect" in sys.argv:
        collect()
    for f in (fig_outcomes, fig_periods, fig_scores, fig_examples, fig_shared):
        f()
    print(pd.read_csv(DATA / "pair_corr.csv").groupby("group").r.describe().round(3).to_string())
