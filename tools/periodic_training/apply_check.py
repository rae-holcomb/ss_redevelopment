#!/usr/bin/env python3
"""P171: turn the label check into a proposed list, and draw its two figures. Rerun after check_labels.py.

Adds to datasets/proposed/p142_label_check.csv: `by_eye` (reason a failing star was accepted after looking at its folded light curve), `final`, and `role_checked`
(main / spare / dropped / hold). A failing main star is replaced by the next passing spare of its class, same period bin first. Red giants that fail are `hold`:
there are no passing spares, and Rae decides about them. The approved list itself is not changed.   Usage: python tools/periodic_training/apply_check.py <report folder>
"""
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

import check_labels as k

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

BY_EYE = {341705713: "wide eclipses, clear in the raw light curve; the 1.5 d running median removed them", 27397122: "one shallow narrow eclipse, clear when folded",
          391260918: "clear 27.8 d pulsation over 4 cycles", 156067195: "both narrow eclipses reach about 4%; measured ratio 0.78 is at the limit"}


def main(rep: Path) -> None:
    s = pd.read_csv(k.REPO / "datasets/proposed/p142_training_vars.csv").set_index("tic")
    d = pd.read_csv(k.OUT).drop(columns=["by_eye", "final", "role_checked"], errors="ignore")
    d["by_eye"] = d.tic.map(BY_EYE).where(d.verdict != "ok")
    d["final"] = d.verdict.where(d.by_eye.isna(), "ok")
    good, role = d.final == "ok", d.role.copy()
    role[~good] = np.where(d.cls[~good] == "SR", "hold", "dropped")
    order = d.tic.map(s.spare_order)
    for i in d.index[(role == "dropped") & (d.role == "main")]:
        c = d[(role == "spare") & (d.cls == d.cls[i])]
        if len(c):
            role[c.assign(other=c.bin != d.bin[i], o=order[c.index]).sort_values(["other", "o"]).index[0]] = "main"
    d["role_checked"] = role
    d.to_csv(k.OUT, index=False)
    print(pd.crosstab([d.cls, d.role], d.final).to_string(), pd.crosstab(d.cls, d.role_checked).to_string(), role.value_counts().to_dict(), sep="\n")
    print("main stars dropped", int(((d.role == "main") & (role == "dropped")).sum()), "| spares used", int(((d.role == "spare") & (role == "main")).sum()))

    order = ["EB_unequal", "EB_near_equal", "EB_contact", "GDOR", "SPB", "DSCT", "RRab", "RRc", "DCEP", "T2CEP", "SR"]
    t = pd.crosstab(d.cls, d.final).reindex(order)
    fig, ax = plt.subplots(figsize=(8, 4.2))
    left = np.zeros(len(t))
    for v, c in (("ok", "#6cc5b0"), ("label", "#efb118"), ("not visible", "#ff725c")):
        ax.barh(t.index, t[v], left=left, color=c, label={"ok": "label confirmed", "label": "visible, label wrong", "not visible": "no repeating signal at the label"}[v])
        left += t[v].to_numpy()
    for i, (a, n) in enumerate(zip(t.ok, left)):
        ax.text(n + 2, i, f"{a} of {int(n)}", va="center", fontsize=8)
    ax.invert_yaxis()
    ax.set(xlabel="stars, spares included", xlim=(0, 230))
    ax.legend(fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(rep / "figures/label_check.png", dpi=140)

    f, dd = pd.read_csv(k.DATA / "files_index.csv"), d.set_index("tic")
    show = [(164458426, "confirmed: 1% eclipse"), (359290174, "confirmed: narrow, unequal"), (95418661, "dropped: called unequal, but equal"), (41742546, "dropped: called near-equal, but unequal"),
            (299156852, "dropped: contact, unequal minima"), (137051608, "dropped: stronger period at 0.131 d"), (229500456, "confirmed: red giant"), (232612431, "on hold: red giant, no fixed period")]
    fig, axs = plt.subplots(2, 4, figsize=(15, 6))
    for ax, (tic, text) in zip(axs.flat, show):
        r = s.loc[tic]
        t_, y, q = k.load(f[f.tic == tic], "SAP_FLUX", r.cls == "SR")
        t_, y = k.prepare(t_, y, q, r.P_cat, r.cls in ("EB_unequal", "EB_near_equal"))
        ax.plot((t_ / dd.sap_P[tic]) % 1, 100 * y, ".k", ms=1.5)
        ax.set_ylim(100 * np.percentile(y, 0.05), 100 * np.percentile(y, 99.9))
        ax.set_title(f"{text}\nTIC {tic}, folded on {r.P_cat:.4g} d", fontsize=9)
    for ax in axs[1]:
        ax.set_xlabel("phase")
    for ax in axs[:, 0]:
        ax.set_ylabel("flux change (%)")
    fig.tight_layout()
    fig.savefig(rep / "figures/label_examples.png", dpi=120)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
