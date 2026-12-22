"""Light curves of signals the reference recovers and the triple does not. First match in a fixed order on a star not used yet, no hand picking. Writes data/examples.npz and examples.csv."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools" / "lc_pilot"))
import spots_unpopular as U  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import spots_compare as C  # noqa: E402

o = pd.read_csv(C.D / "options.csv.gz")
K = ["tic", "period", "life", "pattern", "amp"]
w = o[o.kind == "spots"].set_index([*K, "option"])[["result", "found"]].unstack("option")
r, f = w["result"], w["found"]
lost = r["reference"] == "success"
ix = r.index.to_frame()
pick = [("half the period", lost & (r["triple"] == "alias") & (f["triple"] < ix.period) & (ix.period == 20) & (ix.life == 4) & (ix.amp == 0.01)),
        ("no period", lost & (r["triple"] == "none") & (ix.period == 25) & (ix.life == 4) & (ix.amp == 0.01)),
        ("wrong period", lost & (r["triple"] == "wrong") & (ix.period >= 15) & (ix.amp == 0.01))]
m = pd.read_csv(U.T.E.S.OUTFILE).set_index("tic", drop=False)
out, rows = {}, []
for i, (what, mask) in enumerate(pick):
    used = [x["tic"] for x in rows]
    tic, P, L, j, a = next(x for x in r.index[mask.to_numpy()] if int(x[0]) not in used)
    s = m.loc[int(tic)]
    raw = [(k, *U.F.load(U.T.cutout(s.tic, k))) for k in map(int, s.sectors.split())]
    d, g = next(x for x in U.signals("spots", s.tic, min(t.min() for _, t, _ in raw), max(t.max() for _, t, _ in raw)) if (x[0]["period"], x[0]["life"], x[0]["pattern"]) == (P, L, j))
    sol = []
    for k, t, x in raw:
        z = np.load(U.T.E.BASE / "pilot" / "unpopular" / str(s.tic) / f"s{k:04d}_none.npz")
        sol.append((k, t, U.F.solve(t, x, float(z["row"]), float(z["col"]), s.Tmag, np.array([g(t)]), [U.SETTINGS["NP"], U.SETTINGS["PO"]])))
    for nm in ("signal", "NP", "PO"):
        lc = [dict(sector=k, camera=0, ccd=0, time=t, flux=1 + a * q["signals"][0] if nm == "signal" else U.F.version(q, U.F.name(U.SETTINGS[nm]), 0, a)) for k, t, q in sol]
        b = [U.M.bin_mean(z["time"], z["flux"], 0.25) for z in U.M.normalise(lc, False)]
        out[f"{i}|{nm}|t"], out[f"{i}|{nm}|f"] = (np.concatenate([z[n] for z in b]).astype(np.float32) for n in (0, 1))
        out[f"{i}|{nm}|s"] = np.repeat(np.arange(len(b)), [len(z[0]) for z in b])
    x = f.loc[(tic, P, L, j, a)]
    rows.append(dict(case=i, what=what, tic=int(tic), period=P, life=L, amp=a, reference=x["reference"], current=x["current"], triple=x["triple"]))
np.savez_compressed(C.D / "examples.npz", **out)
pd.DataFrame(rows).to_csv(C.D / "examples.csv", index=False, float_format="%.5g")
print(pd.DataFrame(rows).to_string())
