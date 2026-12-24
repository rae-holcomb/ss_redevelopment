"""What would pixels cost for the cases the check leaves open, and how many real fast rotators in crowded fields could test it next? (P180). Downloads nothing.

Usage: python tools/neighbour_check/price.py <report data folder>   -> price.csv, fast_field.json
"""
import json
import sys
from pathlib import Path

import cases as c
import numpy as np
import pandas as pd

import neighbour_check as nc

sys.path.insert(0, str(c.HERE.parent / "lc_pilot"))
import price as pr  # noqa: E402

ERA = lambda s: "30min" if s < 27 else "10min" if s < 56 else "200s"  # noqa: E731
SIZE = 15  # pixels: the light-curve files use 11, and a source can sit just outside

if __name__ == "__main__":
    out = Path(sys.argv[1])
    d = pd.read_csv(out / "graded.csv")
    # a cutout is wanted where the check found no named true source, or could not decide a wrong answer
    miss = d[(d.group == "neighbour") & ~d.check.isin([nc.NEIGHBOUR])].assign(why="missed neighbour")
    wide = d[(d.group == "neighbour") & d.check.eq(nc.NEIGHBOUR) & ((d.n_named > 5) | ~d.true_named.eq(True))].assign(why="caught, source not settled")
    rest = d[d.group.isin(["other short", "wrong, 1 d or longer"]) & d.check.eq(nc.UNDECIDED) & (d.score > -9)].assign(why="wrong answer, undecided")
    w = pd.concat([miss, wide, rest])
    I = pd.concat([pd.read_csv(c.MAIN / r / "files_index.csv").assign(root=r) for r in ("data/p147", "data/p140")]).drop_duplicates(["tic", "sector"])
    have = pd.concat([pd.read_json(f, lines=True) for f in sorted(c.MAIN.glob("data/*/cutouts/log.jsonl"))]).tic
    rows = []
    for r in w.itertuples():
        s = sorted(I[I.tic == r.tic].sector)
        for k in s:
            rows.append(dict(tic=r.tic, why=r.why, sector=k, era=ERA(k), on_disk=r.tic in set(have)))
    p = pd.DataFrame(rows)
    f = SIZE**2 / 50**2
    p["mb"] = p.era.map(pr.MEASURED.mb) * f
    p["s_upper"] = p.era.map(pr.MEASURED.s)  # time of a 50x50 cutout: the server's fixed cost doesn't shrink with the size
    p.to_csv(out / "price.csv", index=False, float_format="%.3g")
    g = p.groupby("why").agg(stars=("tic", "nunique"), star_sectors=("tic", "size"), mb=("mb", "sum"), minutes_at_most=("s_upper", lambda x: x.sum() / 60), on_disk=("on_disk", "sum"))
    g.loc["all"] = [p.tic.nunique(), len(p), p.mb.sum(), p.s_upper.sum() / 60, p.on_disk.sum()]
    e = p.sort_values("mb").drop_duplicates(["tic", "why"])
    print(g.round(1).to_string(), "\n", "two cheapest sectors per star:", round(p.sort_values("mb").groupby("tic").head(2).mb.sum(), 1), "MB,", len(p.sort_values("mb").groupby("tic").head(2)), "star-sectors")
    g.reset_index().to_csv(out / "price_summary.csv", index=False, float_format="%.4g")
    # real fast rotators in the crowded Kepler field, period measured by Kepler (4 arcsec pixels)
    K = {n: pd.read_csv(c.MAIN / f"data/p140/catalog_cache/{h}.csv") for n, h in (("McQuillan 2014", "7763b4eb3fad5eb1"), ("Santos 2021", "d6c032f0fef5a6fe"), ("Santos 2019", "55ee1e18e9af58c2"))}
    s = pd.concat([K["Santos 2021"], K["Santos 2019"]]).drop_duplicates("KIC")
    m = K["McQuillan 2014"].set_index("KIC").Prot
    q = s[(s.Prot >= 0.1) & (s.Prot < 1)].copy()
    q["agrees"] = np.abs(q.KIC.map(m) / q.Prot - 1) < 0.03
    a = q[q.Kpmag < 14]
    res = dict(santos_below_1d=len(q), brighter_than_Kp14=len(a), same_in_mcquillan=int(a.agrees.sum()), brighter_than_Kp13p5=int((q.Kpmag < 13.5).sum()), columns=[x for x in s.columns if x.lower().startswith(("fl", "flag"))])
    for x in ("flag1", "Fl1", "KCat"):
        if x in a:
            res[x] = {str(k): int(v) for k, v in a[x].value_counts(dropna=False).items()}
    json.dump(res, open(out / "fast_field.json", "w"), indent=1)
    print(res)
