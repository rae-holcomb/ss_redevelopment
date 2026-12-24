"""One outcome per signal from the frozen limits, saved first; then the answer key is opened and the outcomes are graded (P180; PROTOCOL.md, sections 6 and 7).

Usage: python tools/neighbour_check/outcomes.py <report data folder>    -> outcomes.csv, graded.csv, summary.json
"""
import json
import pickle
import sys
from pathlib import Path

import cases as c
import numpy as np
import pandas as pd

import neighbour_check as nc

LIMITS = json.loads((c.HERE / "limits.json").read_text())["limits"]
CHEAP = {k: LIMITS[k] for k in ("sigma", "shift_pixels", "bkg_share")}


def flagged(f: dict) -> dict:
    """The saved numbers with the flag that the frozen limits give (same rule as nc.cheap_flags)."""
    if "shift" not in f:
        return f
    off = f["shift"] > CHEAP["shift_pixels"] and f["shift"] > CHEAP["sigma"] * f["shift_err"]
    bg = CHEAP["bkg_share"] < f["bkg_share"] < nc.MAX_SHARE and f["bkg_share"] > CHEAP["sigma"] * f["bkg_share_err"]
    return dict(f, flag="off the star" if off else "background light" if bg else "no sign")


def outcome(x: dict) -> dict:
    f, t, k = flagged(x["flags"]), x["table"], x["case"]
    v = nc.verdict(f, t, LIMITS["score"], x["complete"])
    alone = nc.verdict(f)  # without any catalogue
    d = dict({n: k[n] for n in ("star_id", "tic", "period", "P_known", "outcome", "signal", "group", "set", "field", "source", "Tmag", "contratio")}, flag=f["flag"], check=v["outcome"], why=v["why"], check_without_catalogue=alone["outcome"],
             n_sectors=len(x["measured"]), **{n: f.get(n, np.nan) for n in ("shift", "shift_err", "bkg_share", "bkg_share_err", "east", "north")})
    if len(t):
        o = t.iloc[1:]
        d.update(size=x["size"], score=nc.off_star_score(t), n_listed=len(o), n_able=int(o.able.sum()), complete=x["complete"], own_misfit=t.misfit[0] / t.n_numbers[0], n_named=len(v["sources"]) if v["outcome"] == nc.NEIGHBOUR else 0,
                 named=str(int(t.source_id[v["sources"][0]])) if v["outcome"] == nc.NEIGHBOUR else "")
    return d


# ---------------------------------------------------------------- the answer key, opened after outcomes.csv is written
def key() -> pd.DataFrame:
    """True source of every known neighbour case: position, G, distance. From P164 (short periods) and P174 (second signals)."""
    a = pd.read_csv(c.KEY)
    a = a[a.cause.eq("neighbour") & a["sample"].eq("known")][["tic", "n_east", "n_north", "sep", "neighbour_G", "grade", "bp_rp"]].assign(source_id=np.nan)
    b = pd.read_csv(c.MAIN / "runs/p174/neighbours.csv")[["tic", "source_id", "sep", "G"]].rename(columns=dict(G="neighbour_G")).assign(sep=lambda x: 3600 * x.sep, grade="shown")
    b["source_id"] = b.source_id.astype(str)
    return pd.concat([a, b[~b.tic.isin(a.tic)]], ignore_index=True)


def grade(d: pd.DataFrame, r: list) -> pd.DataFrame:
    k = key().set_index("tic")
    out = []
    for i, x in zip(d.index, r):
        if d.group[i] != "neighbour":
            continue
        t, true = x["table"], k.loc[d.tic[i]]
        cd = np.cos(np.radians(x["case"]["dec"]))
        e, n = 3600 * (t.ra - x["case"]["ra"]) * cd, 3600 * (t.dec - x["case"]["dec"])
        if isinstance(true.source_id, str):
            hit = t.index[t.source_id.astype(str) == true.source_id]
        else:
            q = np.hypot(e - true.n_east, n - true.n_north)
            near = t[(q < 4) & (t.index > 0)]
            hit = [(near.g_mag - true.neighbour_G).abs().idxmin()] if len(near) else []
        o = t.iloc[1:]
        o = o[o.able]
        row = dict(row=i, true_sep=true.sep, true_G=true.neighbour_G, key_grade=true.grade, true_listed=len(hit) > 0)
        if len(hit):
            h = hit[0]
            row.update(true_source=str(int(t.source_id[h])), true_able=bool(t.able[h]), true_need=t.need[h], true_net=t.net[h], true_misfit=t.misfit[h] / t.n_numbers[h], place_by_misfit=int((o.misfit < t.misfit[h]).sum()) + 1, place_by_need=int((o.need < t.need[h]).sum()) + 1,
                       true_named=d.check[i] == nc.NEIGHBOUR and h in nc.verdict(flagged(x["flags"]), t, LIMITS["score"])["sources"], named_first=d.named[i] == str(int(t.source_id[h])))
        out.append(row)
    return d.join(pd.DataFrame(out).set_index("row"))


def wilson(k, n):
    if not n:
        return [None, None]
    z, p = 1.96, k / n
    m, h = (p + z * z / 2 / n) / (1 + z * z / n), z * np.sqrt(p * (1 - p) / n + z * z / 4 / n / n) / (1 + z * z / n)
    return [round(m - h, 3), round(m + h, 3)]


def main(folder: Path) -> None:
    r = pickle.load(open(c.RUN / "dev.pkl", "rb")) + pickle.load(open(c.RUN / "judge.pkl", "rb"))
    d = pd.DataFrame([outcome(x) for x in r])
    folder.mkdir(parents=True, exist_ok=True)
    d.to_csv(folder / "outcomes.csv", index=False, float_format="%.6g")
    g = grade(d, r)
    g.to_csv(folder / "graded.csv", index=False, float_format="%.6g")
    off = (nc.NEIGHBOUR, nc.NO_SOURCE)
    S = {}
    for (s, gr, sig), x in g.groupby(["set", "group", "signal"]):
        q = dict(signals=len(x), cheap_flags=int(x.flag.isin(["off the star", "background light"]).sum()), geometry=int((x.score > LIMITS["score"]).sum()), either=int(x.check.isin(off).sum()), outcomes=x.check.value_counts().to_dict())
        if gr == "neighbour":
            q.update(true_among_named=int(x.true_named.eq(True).sum()), true_named_first=int(x.named_first.eq(True).sum()), median_named=float(x.n_named[x.n_named > 0].median()))
        for k in ("cheap_flags", "geometry", "either"):
            q[k + "_range"] = wilson(q[k], len(x))
        S[f"{s} | {gr} | {sig}"] = q
    json.dump(S, open(folder / "summary.json", "w"), indent=1)
    for k, v in S.items():
        print(k, v)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
    d = pd.read_csv(Path(sys.argv[1]) / "graded.csv")
    pd.set_option("display.width", 260)
    print(d[d.group == "neighbour"][["tic", "set", "period", "size", "n_sectors", "flag", "score", "check", "n_able", "n_named", "true_sep", "true_G", "true_listed", "true_able", "true_need", "true_net", "true_misfit", "own_misfit", "place_by_misfit", "place_by_need", "true_named", "named_first"]].round(4).to_string())
    print(d[(d.group != "neighbour") & (d.check.isin([nc.NEIGHBOUR, nc.NO_SOURCE]) | ~d.group.isin(["right"]))][["tic", "set", "field", "group", "signal", "period", "P_known", "size", "n_sectors", "shift", "bkg_share", "score", "check", "n_able", "own_misfit"]].round(4).to_string())
