"""Checks around the headline: (1) is the current version just silent? a known signal added to its corrected light curves; (2) reported periods against the TESS orbit;
(3) rates without stars whose aperture holds more foreign than own light; (4) up to which share of non-rotators the triple passes the rule; (5) contrast of false answers
against right ones from the spot test (exploratory); (6) example light curves. Writes data/silent_check.csv, orbit.csv, clean_rates.csv, shares.json, contrast.csv, examples.npz/csv."""
import json
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools" / "lc_pilot"))
import false_rates as FR  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

FP = FR.FP
D, T, M = FP.D, FP.T, FP.M
m, r, nb = pd.read_csv(D / "stars.csv"), pd.read_csv(D / "reported.csv"), pd.read_csv(D / "neighbours.csv")
v = pd.read_csv(D / "verify.csv")

# 1. added after the correction, so this tests noise and pipeline only, not what the correction removes
rows = []
for tic in m.tic:
    z = np.load(FP.BASE / "lc" / f"{tic}.npz")
    t, f, s = z["NP|t"], z["NP|f"].astype(float), z["NP|s"]
    for amp in (0.001, 0.0025, 0.005, 0.01):
        g = f + amp * np.sin(2 * np.pi * t / 10.0)
        p = T.answer([dict(sector=k, camera=0, ccd=0, time=t[s == k], flux=g[s == k]) for k in np.unique(s)])[0]
        rows.append(dict(tic=tic, amp=amp, found=p, right=np.isfinite(p) and abs(p / 10 - 1) < 0.1))
q = pd.DataFrame(rows)
q.to_csv(D / "silent_check.csv", index=False, float_format="%.5g")
print("current version, 10-d sinusoid added to the corrected light curve, % found:\n", (100 * q.groupby("amp").right.mean()).to_string())

# 2.
o = v[v.version == "triple"].copy()
o["multiple"] = o.found.map(lambda p: min((0.5, 1, 2), key=lambda k: abs(np.log(p / (k * 13.7)))))
o["off"] = o.found / (o.multiple * 13.7) - 1
o = o.merge(m[["tic", "era", "Tmag", "cone", "sectors"]], on="tic").merge(nb[["tic", "foreign_over_own"]], on="tic")
o["amp_ppt"] = 1e3 * o.amp_ours
o.drop(columns=["amps", "published", "amp_ours"]).to_csv(D / "orbit.csv", index=False, float_format="%.4g")
print(o[["tic", "found", "from_setting", "amp_ppt", "verdict", "multiple", "off", "era", "Tmag", "cone", "foreign_over_own"]].round(3).to_string())

# 3.
clean = set(nb[nb.foreign_over_own <= 1].tic)
c = [dict(version=k, k=int(g[g.tic.isin(clean)].verdict.isin(["false", "uncertain"]).sum()), n=len(clean)) for k, g in r.groupby("version")]
c = pd.DataFrame(c)
c[["lo", "hi"]] = [FR.binom_range(a, b) for a, b in zip(c.k, c.n)]
c.to_csv(D / "clean_rates.csv", index=False, float_format="%.3g")
print(c.round(3).to_string())

# 4.
ch, out = json.load(open(D / "choice.json")), {}
S = np.arange(0, 1, 0.001)
for what in ("not likely real", "false only"):
    for per, q2 in ch["recovery"].items():
        a, b = (np.array([FR.reliability(*q2[k], ch[what][f"false_{k}"], s) for s in S]) for k in ("current", "triple"))
        ok = b >= a - FR.MARGIN
        out[f"{what}, {per}"] = float(S[ok].max()) if ok.any() else None
json.dump(out, open(D / "shares.json", "w"), indent=1)
print("largest share without rotation at which the triple passes:", out)

# 5. contrast of the reported answer
raw = pd.read_csv(FR.P124.parent / "spots_answers.csv.gz")
K = ["tic", "period", "life", "pattern", "amp"]
w = raw[raw.setting.isin(["NP", "PO", "C"]) & (raw.kind == "spots") & (raw.period >= 7)].set_index([*K, "setting"])[["found", "contrast"]].unstack("setting")
op = pd.read_csv(FR.P124).query("option == 'triple' and kind == 'spots' and period >= 7").set_index(K)
j = op.join(pd.concat([w["found"].add_prefix("f_"), w["contrast"].add_prefix("c_")], axis=1))
F, C = j[["f_NP", "f_PO", "f_C"]].to_numpy(), j[["c_NP", "c_PO", "c_C"]].to_numpy()
near = np.abs(F / j.found.to_numpy()[:, None] - 1) <= FP.SAME
j["contrast"], j["agree"] = np.nanmax(np.where(near, C, -np.inf), axis=1), near.sum(1)
a = pd.read_csv(D / "answers.csv").pivot(index="tic", columns="setting", values=["found", "contrast"])
x = [dict(kind="quiet star", result=q3.verdict, contrast=max(a["contrast"][k][q3.tic] for k in ("NP", "PO", "C") if abs(a["found"][k][q3.tic] / q3.found - 1) <= FP.SAME),
          agree=sum(abs(a["found"][k][q3.tic] / q3.found - 1) <= FP.SAME for k in ("NP", "PO", "C"))) for q3 in o.itertuples()]
y = j[j.found.notna()].reset_index()[["result", "contrast", "agree", "life", "amp"]].assign(kind="spot test")
y = pd.concat([pd.DataFrame(x), y])
y.to_csv(D / "contrast.csv", index=False, float_format="%.4g")
print(y.groupby(["kind", "result"]).contrast.describe(percentiles=[.1, .5, .9]).round(3).to_string())
print(pd.crosstab([y.kind, y.result], y.agree).to_string())

# 6. the first star (in download order) near each multiple of the orbit
ex, npz = [], {}
o = o.set_index("tic").loc[[t for t in m.tic if t in set(o.tic)]].reset_index()
for k in (2, 1, 0.5):
    q4 = o[(o.multiple == k) & (o.off.abs() < 0.11)].iloc[0]
    z = np.load(FP.BASE / "lc" / f"{q4.tic}.npz")
    for lab, nm in (("plain", "plain"), ("current", "NP"), ("triple", q4.from_setting)):
        b = [M.bin_mean(z[f"{nm}|t"][z[f"{nm}|s"] == s], z[f"{nm}|f"][z[f"{nm}|s"] == s].astype(float), 0.25) for s in np.unique(z[f"{nm}|s"])]
        npz[f"{q4.tic}|{lab}|t"], npz[f"{q4.tic}|{lab}|f"] = (np.concatenate([e[i] for e in b]).astype(np.float32) for i in (0, 1))
        npz[f"{q4.tic}|{lab}|s"] = np.repeat(np.arange(len(b)), [len(e[0]) for e in b])
    ex.append(dict(tic=q4.tic, multiple=k, found=q4.found, setting=q4.from_setting, verdict=q4.verdict))
np.savez_compressed(D / "examples.npz", **npz)
pd.DataFrame(ex).to_csv(D / "examples.csv", index=False, float_format="%.5g")
