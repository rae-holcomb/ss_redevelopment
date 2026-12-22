"""Collect inject_unpopular.py's outputs (data/p112/inject in the main checkout) into data/injection_unpopular.csv and example curves."""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "tools" / "lc_pilot"), str(ROOT / "tools" / "quiet_stars"), str(ROOT / "claude_files")]
from determinism import pin_blas_threads  # noqa: E402

pin_blas_threads()
import catalogs as C  # noqa: E402
import measure as M  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

D = C.main_checkout() / "data" / "p112" / "inject"
rows, ex = [], {}
for f in sorted(D.glob("*_P*_ph*.npz")):
    m = re.match(r"s(\d+)_ap(\d)(poly)?_P", f.name)
    tag = f.name.split("_P")[0]
    b, z = np.load(D / f"{tag}_none.npz"), np.load(f)
    P, ph, A = (float(z[k]) for k in ("period", "phase", "amp"))
    sig = lambda t: M.slow_signal(t, P, A, ph)  # noqa: E731,B023
    one = lambda q, k: M.normalise([dict(sector=int(m[1]), time=q["time"], flux=q[k])], True)  # noqa: E731,B023
    tr = {k: M.transfer(one(z, k), one(b, k), sig)["within"] for k in ("raw", "cpm")}
    noise = M.p2p_noise(one(b, "cpm"))[0]
    rows.append(dict(sector=int(m[1]), aperture_px=int(m[2]), poly=bool(m[3]), period=P, phase=ph, amp=A, transfer_raw=tr["raw"], transfer_cpm=tr["cpm"],
                     kept=tr["cpm"] / tr["raw"], p2p_30min=noise["p2p_30min"], cadence_s=round(noise["cadence_s"])))
    if m[2] == "3" and P == 30 and abs(ph - 0.25) < 1e-6:
        dr = one(z, "raw")[0]["flux"] - one(b, "raw")[0]["flux"]
        dc = one(z, "cpm")[0]["flux"] - one(b, "cpm")[0]["flux"]
        tb = M.bin_mean(b["time"], b["time"], 0.25)[0]
        for k, v in (("raw", dr), ("cpm", dc), ("signal", sig(b["time"]))):
            ex[f"{tag}_{k}"] = M.bin_mean(b["time"], v, 0.25)[1]
        ex[f"{tag}_time"] = tb
pd.DataFrame(rows).round(5).to_csv(HERE / "data" / "injection_unpopular.csv", index=False)
np.savez_compressed(HERE / "data" / "injection_examples.npz", **ex)
print(len(rows), "runs")
