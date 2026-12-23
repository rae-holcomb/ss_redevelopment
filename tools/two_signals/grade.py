"""Is a second signal a peak of its own, or the top of a broad hump of leftovers? (P174 stage 2, PROTOCOL.md amendment 2)

Usage: python tools/two_signals/grade.py <folder>   -> <folder>/grades.csv: separate cases of both fluxes, and the quiet stars' false alarms
"""
import json
import sys
from pathlib import Path

import search as s
import numpy as np
import pandas as pd

CLEAR = 3.0


def isolation(S, per, p, span):
    """S at p over the 90th percentile of S within a factor 2 in period, leaving out the peak itself (1.5/span in frequency)."""
    around = (s.ratio(per, p) <= 2) & (np.abs(1 / per - 1 / p) > 1.5 / span)
    at = np.abs(1 / per - 1 / p) <= 0.5 / span
    return float(S[at].max() / np.percentile(S[around], 90))


def main(folder):
    k = json.load(open(folder / "limit.json"))
    stars = pd.concat([s.rotators(), s.quiet_table().assign(source="quiet")])[["tic", "source", "Tmag", "path"]]
    out = []
    for fl in s.FLUXES:
        d = pd.read_csv(folder / f"peaks_{fl}.csv.gz")
        d = d[d.cls.eq("separate") & (d.S >= k[fl]) & (d.n_repeat >= 2) & (d.cycles >= 3)].merge(stars, on="tic", validate="m:1")
        for r in d.itertuples():
            x = s.load(r.path, fl)
            S = s.share(*s.spectra(x, [r.p1])) / s.levels(fl, r.Tmag, len(x), r.tic)[0]
            out.append(dict(tic=r.tic, source=r.source, set=r.set, flux=fl, p1=r.p1, p2=r.p2, S=r.S, n=r.n, n_repeat=r.n_repeat, isolation=isolation(S, s.PER, r.p2, r.span)))
    g = pd.DataFrame(out)
    g["clear"] = g.isolation >= CLEAR
    g.to_csv(folder / "grades.csv", index=False, float_format="%.6g")
    print(g.groupby(["flux", "set"]).clear.agg(["sum", "size"]))
    return g


if __name__ == "__main__":
    main(Path(sys.argv[1]))
