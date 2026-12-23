"""Count Kepler rotators not used so far, from the catalogue copies already on disk (no download, no light curve read). -> data/fresh_counts.csv, fresh_sizes.json

Usage: python fresh_stars.py. Kepler stars are matched to TIC only at a later, approved step, so overlaps are removed here by KIC where known.
"""
import glob
import json
import os
import sys
from pathlib import Path

MAIN = Path("/Users/raeholcomb/Documents/GitHub/ss_redevelopment")
os.environ["P27_CACHE"] = str(MAIN / "data/p140/catalog_cache")
HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[1] / "tools/spoc_training"), str(HERE.parents[1] / "tools/validation_set")]
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import kepler_stars as ks  # noqa: E402
import vo  # noqa: E402


def refuse(*a, **k):
    raise SystemExit("not in the cache: this script must not download")


vo._post = vo.urllib.request.urlopen = refuse
EDGES = [0, 1, 3, 5, 8, 12, 16, 24, 40, 100]
m = vo.vizier_table("J/ApJS/211/24/table1")
a, b = vo.vizier_table("J/ApJS/244/21/table3"), vo.vizier_table("J/ApJS/255/17/table1")
s = pd.concat([a[["KIC", "Prot", "Kpmag", "Fl1"]].rename(columns=dict(Fl1="flag1")), b[["KIC", "Prot", "Kpmag", "flag1"]]]).drop_duplicates("KIC")
d = m.merge(s, on="KIC", suffixes=("", "_santos"))
d["flagged"] = pd.to_numeric(d.flag1, errors="coerce").fillna(0).ne(0)
d = d[(d.Prot_santos.astype(float) / d.Prot.astype(float)).between(1 / 1.1, 1.1) & (d.Kpmag < 14)]
t = pd.concat([pd.DataFrame(json.load(open(f))["data"]) for f in glob.glob(str(MAIN / "data/p140/catalog_cache/*.json")) if "KIC" in open(f).read(4000)])
t["KIC"] = pd.to_numeric(t.KIC, errors="coerce")
tic = t.dropna(subset=["KIC"]).drop_duplicates("KIC").set_index("KIC")
used = set(pd.read_csv(ks.HERE / "kepler_stars.csv").KIC)
v = pd.concat([pd.read_csv(ks.ROOT / f"datasets/tess_validation_{x}.csv", usecols=["tic"]) for x in ("v0", "v1")])  # both splits, IDs only, to exclude
val = set(v.tic.astype(int))
d["tic"] = d.KIC.map(pd.to_numeric(tic.ID))
known = d.tic.notna()
print(f"{len(d)} stars agree in both catalogues with Kp < 14; {int(known.sum())} have a TIC number in the cache")
d["used"] = d.KIC.isin(used) | d.tic.isin(val)
d["contam_ok"] = d.KIC.map(pd.to_numeric(tic.contratio, errors="coerce")) < 0.2
d["mag_ok"] = d.KIC.map(pd.to_numeric(tic.Tmag, errors="coerce")).between(8, 13.5)
rate = float((d.contam_ok & d.mag_ok)[known].mean())
d["bin"] = pd.cut(d.Prot, EDGES, right=False, labels=[f"{x}-{y}" for x, y in zip(EDGES, EDGES[1:])])
out = []
for k, g in d[~d.used].groupby("bin", observed=False):
    out.append(dict(period_d=k, unflagged=int((~g.flagged).sum()), flagged=int(g.flagged.sum()), unflagged_strong=int((~g.flagged & g.Rper.ge(3000)).sum()), unflagged_weak=int((~g.flagged & g.Rper.lt(3000)).sum())))
out = pd.DataFrame(out)
out.to_csv(HERE / "data/fresh_counts.csv", index=False)
i = pd.read_csv(MAIN / "data/p140/files_index.csv")
n = i.groupby("tic").size()
z = dict(brightness_and_contamination_pass=rate, mb_per_file=float(i.size_bytes.mean() / 1e6), files_per_star_with_2_or_more_sectors=float(n.mean()), mb_per_star=float(i.size_bytes.sum() / 1e6 / len(n)))
(HERE / "data/fresh_sizes.json").write_text(json.dumps(z, indent=1))
print(out.to_string()), print(z)

# cluster stars with periods from K2 or the ground (P27's source table, already in the repository), without every validation star
r = pd.read_csv(ks.ROOT / "reports/2026-11-12_validation-set-scoping/data/rotators_all.csv", low_memory=False)
r = r[~r.cluster.isin(["Kepler-field"]) & r.tess_independent.astype(bool) & r.tic.notna()]
r = r[~r.tic.astype("int64").isin(val) & r.Tmag.between(8, 13.5) & (r.contratio < 0.2)].drop_duplicates("tic")
r["bin"] = pd.cut(r.prot, EDGES, right=False, labels=[f"{x}-{y}" for x, y in zip(EDGES, EDGES[1:])])
q = r.groupby(["cluster", "bin"], observed=False).size().unstack()
q.to_csv(HERE / "data/fresh_clusters.csv")
print(q.to_string()), print(q.sum().to_dict())
