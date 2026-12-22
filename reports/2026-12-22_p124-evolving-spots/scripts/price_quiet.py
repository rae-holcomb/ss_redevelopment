"""Price of a larger false-period check: stars available, download from the pilot's measured sizes, and what each sample size can tell. Downloads nothing.
Writes data/price.csv and data/precision.csv."""
import json
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools" / "lc_pilot"))
import select_stars as S  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import beta  # noqa: E402

D = Path(__file__).resolve().parents[1] / "data"
K = S.K
p = pd.read_csv(ROOT / "datasets" / "proposed" / "p102_noise_pool_v3_1.csv.gz")
p = p[p.lc_class.isin(["quiet", "systematic_common_mode"]) & (p.catalog_class == "quiet")]
p = p[~p.tic.isin(K.forbidden_tics()) & ~p.tic.isin(pd.read_csv(S.OUTFILE).tic)]
sec = p.sectors.astype(str).map(lambda s: {int(x) for x in s.strip("[]").split(",") if x.strip().isdigit()})
eras = {e: (a, b) for e, (a, b, _) in S.ERAS.items()}
for e, (a, b) in eras.items():
    p[e] = [K.longest_run([x for x in s if a <= x <= b]) >= 4 for s in sec]
rng = {"Tmag 11.5-13.5 (as in the pilot)": p.Tmag.between(11.5, 13.5), "Tmag 10-15": p.Tmag.between(10, 15)}
avail = {k: {**{e: int(p[m][e].sum()) for e in eras}, "any era": int(p[m][list(eras)].any(axis=1).sum())} for k, m in rng.items()}
print("quiet stars with 4+ consecutive sectors, not used before:", json.dumps(avail, indent=1))

c = pd.read_json(K.OUT.parent / "cutouts" / "log.jsonl", lines=True).drop_duplicates(["tic", "sector", "size"], keep="last")
c = c[c["size"] == 50]
one = c.groupby("era").agg(mb=("mb", "mean"), seconds=("seconds", "mean"), n=("mb", "size"))
print(one.round(1))
gb = 4 * one.mb / 1e3
hours = 4 * one.seconds / 3 / 3600                                        # three streams, as in the pilot
rows = []
for name, mix in (("100 stars, eras equal", dict.fromkeys(eras, 100 / 3)), ("200 stars, eras equal", dict.fromkeys(eras, 200 / 3)), ("300 stars, eras equal", dict.fromkeys(eras, 100)),
                  ("200 stars, 30-min and 10-min eras only", {"30min": 100, "10min": 100}), ("200 stars, 30-min era only", {"30min": 200})):
    rows.append(dict(plan=name, stars=round(sum(mix.values())), gb=sum(v * gb[e] for e, v in mix.items()), hours=sum(v * hours[e] for e, v in mix.items())))
pd.DataFrame(rows).to_csv(D / "price.csv", index=False, float_format="%.3g")
print(pd.DataFrame(rows).round(1).to_string())

ci = lambda k, n: (0.0 if k == 0 else 100 * beta.ppf(0.025, k, n - k + 1), 100 * beta.ppf(0.975, k + 1, n - k))  # noqa: E731  (exact binomial)
rows = [dict(stars=n, true_rate=r, expected=round(n * r / 100), lo=ci(round(n * r / 100), n)[0], hi=ci(round(n * r / 100), n)[1]) for n in (15, 100, 200, 300) for r in (0, 2, 7, 15)]
pd.DataFrame(rows).to_csv(D / "precision.csv", index=False, float_format="%.3g")
print(pd.DataFrame(rows).round(1).to_string())
json.dump(avail, open(D / "available.json", "w"), indent=1)
