"""The second signal in TESS beside the same period in Kepler, one row per star (P174, Kepler check).

Usage: python tools/two_signals/kepler_show.py <output png> <tic> [<tic> ...]
"""
import sys

import search as s
import kepler_check as kc
import numpy as np
import pandas as pd
import show  # matplotlib settings
from show import BLUE, INK, MUTED, ORANGE, cleaned, folded, plt


def main(out, tics):
    d = pd.read_csv(s.RUN / "kepler_check.csv").set_index("tic")
    J = {r["tic"]: r for r, _ in kc.jobs()}
    fig, axes = plt.subplots(len(tics), 3, figsize=(11, 2.2 * len(tics)), squeeze=False, gridspec_kw=dict(width_ratios=[1.7, 1, 1]))
    for ax, tic in zip(axes, tics):
        r, j = d.loc[tic], J[tic]
        both = (("TESS", s.load(j["path"], r.flux), r.p1_tess, r.p2_tess, r.amp2_tess, ORANGE), ("Kepler", kc.pieces(j["files"], r.flux), r.p1_kepler, r.p2_kepler, r.amp2_kepler, BLUE))
        lim = []
        for a, (name, x, p1, p2, amp, c) in zip(ax[1:], both):
            S = s.share(*s.spectra(x, [p1]))
            ax[0].plot(s.PER, np.where(S > 0, 100 * S, np.nan), color=c, lw=.9, label=name)
            folded(a, cleaned(x, [p1], p2), p2, c)
            lim.append(a.get_ylim())
            a.set(title=f"{name}: {p2:.3f} d, {100 * amp:.3f}%", xlabel="Phase")
        for a in ax[1:]:
            a.set_ylim(lim[0])  # TESS range in both, so the strengths compare by eye
        ax[1].set_ylabel("Flux (%)")
        ax[0].axvline(r.p2_tess, color=MUTED, lw=1, ls=":")
        ax[0].set(xscale="log", yscale="log", xlim=(.1, 13), ylim=(1e-3, 100), xlabel="Period (d)", ylabel="Variation explained (%)",
                  title=f"TIC {tic}: main {r.p1_kepler:.1f} d removed; {r.verdict} in Kepler")
        ax[0].set_xticks([.1, .3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
    axes[-1, 0].legend(frameon=False, loc="lower left", ncol=2)
    fig.tight_layout()
    fig.savefig(out, dpi=130)


if __name__ == "__main__":
    main(sys.argv[1], [int(x) for x in sys.argv[2:]])
