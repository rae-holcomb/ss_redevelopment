#!/usr/bin/env python3
"""P136: count quiet stars that gain a period from the frozen second look. Limit fixed in DESIGN.md: 0.1% of the quiet stars.

Uses the SPOC sectors kept by the P113 v2 recheck. Group "quiet" is judged; group "box_dips" (removed by that screen for dips) is reported only.
`prepare` links the light curves on Data_Vault into the layout run_stars.py reads and writes the star list. Star IDs stay in gitignored data/.
`summary` writes the counts and the measurements of every gained period, without star IDs.
Usage: quiet_check.py prepare <classes.csv> <workdir>;  then run_stars.py --stars <workdir>/stars.csv --root <workdir>/lc --out <workdir>/rows.jsonl;
then quiet_check.py summary <workdir> <report data dir>
"""
import json
import sys
from pathlib import Path

import pandas as pd

ROOTS = [Path("/Volumes/Data_Vault/p102_quiet_noise"), Path("/Volumes/Data_Vault/p113_spoc_topup")]


def prepare(classes: str, work: str) -> None:
    if not Path("/Volumes/Data_Vault").exists():
        sys.exit("plug in the Data_Vault drive")
    c, w = pd.read_csv(classes, low_memory=False), Path(work)
    dips = c.lc_reasons.fillna("").str.contains("lc_box_dips")
    c = c[c.lc_class.eq("quiet") | dips]
    ix = pd.concat([pd.read_csv(r / "files_index.csv").assign(root=str(r)) for r in ROOTS])
    ix = ix[ix["product"].eq("spoc") & ix.tic.isin(c.tic) & ix.status.isin(["done", "skipped"])].drop_duplicates("filename")
    keep = {t: set(json.loads(s)) for t, s in zip(c.tic, c.sectors)}
    n = 0
    for r in ix.itertuples():
        if r.sector in keep[r.tic]:
            d = w / "lc" / "spoc" / f"TIC{r.tic}"
            d.mkdir(parents=True, exist_ok=True)
            if not (d / r.filename).is_symlink():
                (d / r.filename).symlink_to(Path(r.root) / r.relpath)
            n += 1
    s = pd.DataFrame(dict(star_id="TIC" + c.tic.astype(str), product="spoc", split=dips[c.index].map({True: "box_dips", False: "quiet"}), n_sectors=[len(keep[t]) for t in c.tic]))
    s = s.sample(frac=1, random_state=0)
    s.to_csv(w / "stars.csv", index=False)
    print(s.split.value_counts().to_dict(), f"{n} files linked of {s.n_sectors.sum()} expected; {ix.size_bytes.sum()/1e9:.1f} GB")


def summary(work: str, out: str) -> None:
    sys.path[:0] = [str(Path(__file__).resolve().parents[2] / "claude_files")]
    import eclipse_look as el
    s = pd.read_csv(f"{work}/stars.csv").set_index("star_id")
    rows, n, g = [json.loads(x) for x in open(f"{work}/rows.jsonl")], [], []
    for r in rows:
        q = s.loc[r["star_id"]]
        P, m = el.decide(r["looks"], r["p_max"]) if not r["error"] and r["final_period"] is None else (None, None)
        n.append(dict(group=q.split, error=bool(r["error"]), pipeline_period=not r["error"] and r["final_period"] is not None, gained=P is not None, n_sectors=q.n_sectors))
        if P is not None:
            g.append(dict(group=q.split, n_sectors=q.n_sectors, reported=P, **m))
    n = pd.DataFrame(n)
    t = n.groupby("group").agg(stars=("error", "size"), load_errors=("error", "sum"), pipeline_period=("pipeline_period", "sum"), gained=("gained", "sum"))
    t["gained_percent"] = 100 * t.gained / (t.stars - t.load_errors)
    t.to_csv(f"{out}/quiet_summary.csv")
    g = pd.DataFrame(g)
    g.to_csv(f"{out}/quiet_gained.csv", index=False)
    print(t.to_string(), n.groupby(["group", pd.cut(n.n_sectors, [0, 1, 2, 5, 13, 99])], observed=True).gained.agg(["size", "sum"]), sep="\n")
    if len(g):
        print(g.sort_values("snr")[["group", "n_sectors", "reported", "depth", "snr", "n_eclipses", "bump_ratio"]].round(4).to_string())
    print({r["error"] for r in rows if r["error"]})


if __name__ == "__main__":
    dict(prepare=prepare, summary=summary)[sys.argv[1]](*sys.argv[2:4])
