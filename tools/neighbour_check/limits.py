"""Set the three limits on the development half (P180; PROTOCOL.md, section 7).   Usage: python tools/neighbour_check/limits.py -> limits.json (commit it before measuring the judging half)"""
import json
import pickle

import cases as c
import numpy as np

import neighbour_check as nc

SIGMA = 3.0


def limit(wrong: np.ndarray, right: np.ndarray) -> tuple:
    """(limit, wrong caught, right caught) for "above the limit is suspicious": most wrong ones with at most one right one; the middle (log) of the widest such gap (P164's `labels.middle`, turned round)."""
    v = np.sort(np.r_[wrong, right])
    v = v[v > 0]
    best = []
    for lo, up in zip(v[:-1], v[1:]):
        m = float(np.sqrt(lo * up))
        w, r = int((wrong > m).sum()), int((right > m).sum())
        if r <= 1:
            best.append((w, -r, up / lo, m))
    w, r, _, m = max(best)
    return m, w, -r


def numbers(r: list) -> dict:
    """Per signal the three measures; a cheap measure below 3 sigma counts as zero."""
    out = {k: [] for k in ("shift_pixels", "bkg_share", "score")}
    for x in r:
        f = x["flags"]
        ok = "shift" in f
        out["shift_pixels"].append(f["shift"] * (f["shift"] > SIGMA * f["shift_err"]) if ok else 0.0)
        out["bkg_share"].append(f["bkg_share"] * (SIGMA * f["bkg_share_err"] < f["bkg_share"] < nc.MAX_SHARE) if ok else 0.0)
        out["score"].append(nc.off_star_score(x["table"]) if len(x["table"]) else 0.0)
    return {k: np.array(v) for k, v in out.items()}


if __name__ == "__main__":
    r = pickle.load(open(c.RUN / "dev.pkl", "rb"))
    g, m = np.array([x["case"]["group"] for x in r]), numbers(r)
    L, note = dict(sigma=SIGMA), {}
    for k, v in m.items():
        L[k], a, b = limit(v[g == "neighbour"], v[g == "right"]) if k != "bkg_share" else (0.5, int((v[g == "neighbour"] > 0.5).sum()), int((v[g == "right"] > 0.5).sum()))  # amendment 1
        note[k] = dict(neighbour_cases_caught=a, of=int((g == "neighbour").sum()), right_caught=b, right_of=int((g == "right").sum()), largest_right=float(v[g == "right"].max()))
        L[k] = float(f"{L[k]:.3g}")
    for k, v in m.items():
        print(k, "right:", np.round(np.sort(v[g == "right"])[::-1][:6], 3), "neighbour:", np.round(np.sort(v[g == "neighbour"])[::-1], 3))
    json.dump(dict(limits=L, development=note), open(c.HERE / "limits.json", "w"), indent=1)
    print(json.dumps(dict(limits=L, development=note), indent=1))
