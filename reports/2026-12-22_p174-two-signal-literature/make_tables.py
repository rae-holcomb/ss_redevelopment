"""Published tables -> small summary tables in data/ (no light curve is read).

Downloads the published tables (about 12 MB) from the CfA VizieR mirror into --cache, and reads the project's
copy of the TARS catalogue (Boyle et al. 2026, Table 2). Run from the repo root:
    $PY reports/2026-12-22_p174-two-signal-literature/make_tables.py --cache <folder> --tars <tars_table_2.csv.zip>
"""
import argparse
import json
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

OUT = Path(__file__).parent / "data"
URL = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source={}&-out.max=unlimited&-out.all"
CATS = {"reinhold13": "J/A+A/560/A4", "santos19": "J/ApJS/244/21/table5", "fetherolf23": "J/ApJS/268/4/table2",
        "pleiades": "J/AJ/152/114/table2", "praesepe": "J/ApJ/839/92/table1", "usco": "J/AJ/155/196/table1",
        "taurus": "J/AJ/159/273/table2", "ucl_lcc": "J/AJ/164/80/table2"}
# first four periods, colour, "multiple periods", "well separated" and "close" columns of each cluster table
CLUSTERS = {"pleiades": (("Prot", "Per2", "Per3", "Per4"), "(V-K)0", "P", "resd", "resc"),
            "praesepe": (("PPer", "SPer", "TPer", "QPer"), "V-Ks", "S/M", "Res", "Close"),
            "usco": (("Per1", "Per2", "Per3", "Per4"), "(V-Ks)0", "Multi", "RDist", "RClose"),
            "taurus": (("P1", "P2", "P3", "P4"), "(V-Ks)0", "mult", "distp", "closep"),
            "ucl_lcc": (("Per1", "Per2", "Per3", "Per4"), "V-K0", "multi-Per", "Dist-r", "peak-r")}


def read(cache, key):
    path = cache / f"{key}.tsv"
    if not path.exists():
        urllib.request.urlretrieve(URL.format(CATS[key]), path)
    rows = [line.rstrip("\n").split("\t") for line in open(path) if line.strip() and not line.startswith("#")]
    head = rows[0]
    df = pd.DataFrame([r + [""] * (len(head) - len(r)) for r in rows[1:]], columns=head)
    return df[df.recno.str.strip().str.isdigit()].apply(lambda c: c.str.strip())


def num(s):
    return pd.to_numeric(s, errors="coerce")


def ratio(a, b):
    """Longer period over shorter period, so always >= 1."""
    return np.maximum(a / b, b / a)


def rate(study, label, k, n):
    ci = binomtest(int(k), int(n)).proportion_ci(method="wilson")
    return dict(study=study, definition=label, k=int(k), n=int(n), rate=k / n, lo=ci.low, hi=ci.high)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--tars", type=Path, required=True)
    a = ap.parse_args()
    a.cache.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(exist_ok=True)
    rates, pairs, facts = [], [], {}

    r13 = read(a.cache, "reinhold13")
    p1, p2 = num(r13.P1), num(r13.P2)
    rates.append(rate("reinhold13", "any", p2.notna().sum(), len(r13)))
    pairs.append(pd.DataFrame(dict(study="reinhold13", p1=p1, p2=p2)).dropna())

    s19 = read(a.cache, "santos19")
    # VizieR's column labels are shifted for this table: by their ranges (days or ppm), the periods are in
    # Prot1, "Sph1", "Prot2" and the strengths in "Sph2", "Prot3", "Sph3".
    pairs.append(pd.DataFrame(dict(study="santos19", p1=num(s19.Prot1), p2=num(s19.Sph1))).dropna())
    facts["santos19_table5"] = dict(stars=len(s19), with_p2=int(num(s19.Sph1).notna().sum()))
    rates.append(rate("santos19", "separate", len(s19), 15910))  # 15,910 periodic stars: Sec. 4 of the paper

    f = read(a.cache, "fetherolf23")
    fp = pd.DataFrame(dict(study="fetherolf23", p1=num(f.P1), p2=num(f.P2), a1=num(f.A1), a2=num(f.A2)))
    r = ratio(fp.p1, fp.p2)
    fp["near2"] = (r / 2 - 1).abs() < 0.1
    pairs.append(fp[["study", "p1", "p2"]])
    s = fp.a2 / fp.a1
    facts["fetherolf23"] = dict(
        n=len(fp), frac_ratio_within_10pct_of_2=float(fp.near2.mean()),
        frac_ratio_within_3pct_of_2=float(((r / 2 - 1).abs() < 0.03).mean()), frac_p1_below_1d=float((fp.p1 < 1).mean()),
        frac_radius_above_3=float((num(f.Rs) > 3).mean()),
        strength_ratio_quantiles={str(q): float(s.quantile(q)) for q in (.05, .25, .5, .75, .95)})
    rates.append(rate("fetherolf23", "any", len(fp), 84046))  # 84,046 variables: abstract
    bins = np.arange(0, 1.3001, 0.05)
    pd.DataFrame(dict(lo=bins[:-1], hi=bins[1:], other=np.histogram(s[~fp.near2], bins)[0],
                      near2=np.histogram(s[fp.near2], bins)[0])).to_csv(OUT / "strength_ratio_fetherolf23.csv", index=False)

    colour = []
    for key, (pc, col, multi, dist, close) in CLUSTERS.items():
        d = read(a.cache, key)
        per = d[num(d[pc[0]]).notna()]
        rates.append(rate(key, "any", (per[multi] == "multi").sum(), len(per)))
        rates.append(rate(key, "separate", (per[dist] == "yes").sum(), len(per)))
        q = pd.DataFrame(dict(study=key, p1=num(d[pc[0]]), p2=num(d[pc[1]]))).dropna()
        pairs.append(q)
        colour.append(pd.DataFrame(dict(study=key, vk=num(per[col]), separate=per[dist] == "yes", close=per[close] == "yes")))
    # counts given in the papers' text only
    rates += [rate("douglas17", "separate", 67, 677), rate("rappaport14", "separate", 30, 178)]
    colour = pd.concat(colour).dropna()
    colour["bin"] = pd.cut(colour.vk, [0, 1.5, 2.5, 3.5, 4.5, 5.5, 9])
    colour["mission"] = np.where(colour.study == "ucl_lcc", "TESS", "K2")
    rows = []
    for (m, b), g in colour.groupby(["mission", "bin"], observed=True):
        for kind in ("separate", "close"):
            rows.append(dict(mission=m, vk_lo=b.left, vk_hi=b.right, **rate("clusters", kind, g[kind].sum(), len(g))))
    pd.DataFrame(rows).drop(columns="study").to_csv(OUT / "rate_by_colour.csv", index=False)

    pairs = pd.concat(pairs, ignore_index=True)
    pairs["ratio"] = ratio(pairs.p1, pairs.p2)
    edges = np.round(np.geomspace(1, 32, 41), 4)
    hist = pd.DataFrame(dict(lo=edges[:-1], hi=edges[1:]))
    summ = []
    for k, g in pairs.groupby("study"):
        hist[k] = np.histogram(g.ratio, edges)[0]
        summ.append(dict(study=k, n=len(g), **{f"q{int(100 * q):02d}": g.ratio.quantile(q) for q in (.05, .25, .5, .75, .95)},
                         frac_below_1p3=(g.ratio < 1.3).mean(), frac_within_3pct_of_2=((g.ratio / 2 - 1).abs() < .03).mean(),
                         frac_above_2p2=(g.ratio > 2.2).mean(), n_above_32=(g.ratio > 32).sum()))
    hist.to_csv(OUT / "period_ratio_hist.csv", index=False)
    pd.DataFrame(summ).to_csv(OUT / "period_ratio_summary.csv", index=False)

    use = ["ruwe", "non_single_star", "flag_possible_binary", "flag_multiple_periods", "final_n_contams", "n_secs", "Tmag",
           "adopted_period", "ra", "dec"]
    t = pd.read_csv(a.tars, usecols=use)
    clean = (t.ruwe <= 1.4) & (t.non_single_star == 0)
    e = t[clean].copy()
    e["peak"] = e.flag_possible_binary.astype(bool)
    facts["tars"] = dict(n=len(t), flag_multiple_periods=float(t.flag_multiple_periods.mean()), n_astrometrically_clean=len(e),
                         second_peak_rate_clean=float(e.peak.mean()), frac_with_possible_contaminant=float((t.final_n_contams > 0).mean()),
                         check_all_clean_count=int(((~t.flag_possible_binary.astype(bool)) & (~t.flag_multiple_periods.astype(bool))
                                                    & (t.final_n_contams == 0)).sum()))
    rates += [rate("tars", "any", t.flag_multiple_periods.sum(), len(t)), rate("tars", "separate", e.peak.sum(), len(e))]
    rows = []
    for name, col, b, sub in [("period", "adopted_period", [0, .5, 1, 2, 3, 5, 8, 12, 30], e.Tmag.between(11, 13) & (e.n_secs == 2)),
                              ("sectors", "n_secs", [0, 1, 2, 3, 5, 10, 200], e.Tmag.between(11, 13) & e.adopted_period.between(3, 8)),
                              ("Tmag", "Tmag", [8, 10, 11, 12, 13, 14, 15, 16.1], (e.n_secs == 2) & e.adopted_period.between(3, 8))]:
        g = e[sub]
        for iv, h in g.groupby(pd.cut(g[col], b), observed=True):
            rows.append(dict(split=name, bin_lo=iv.left, bin_hi=iv.right, **rate("tars", "separate", h.peak.sum(), len(h))))
    pd.DataFrame(rows).drop(columns=["study", "definition"]).to_csv(OUT / "tars_second_peak.csv", index=False)
    pd.DataFrame(rates).to_csv(OUT / "published_rates.csv", index=False)

    rows = []
    for n in (285, 480, 1000, 2000):
        for p in (0.02, 0.05, 0.10):
            rows.append(dict(what="rate", **rate("plan", "", round(n * p), n), true_rate=p))
    for n in (30, 50, 100):
        rows.append(dict(what="cause share", **rate("plan", "", round(n / 2), n), true_rate=0.5))
    pd.DataFrame(rows).drop(columns=["study", "definition"]).to_csv(OUT / "sample_size.csv", index=False)
    json.dump(facts, open(OUT / "facts.json", "w"), indent=1)


if __name__ == "__main__":
    main()
