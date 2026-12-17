"""P107 item 3: time two local reductions on 50x50 TESScut cutouts.

cpm_proxy : our numpy re-implementation of the causal-pixel-model core with the TARS settings (NOT the `unpopular`
            package, which is not installed): background = per-cadence median of the 300 faintest pixels; target = 1 pixel;
            100 predictor pixels of the most similar median brightness, >5 px from the target; ridge regression with
            regularisation 0.1 on median-normalised pixel light curves; 100 contiguous time segments, each predicted from a
            model trained on the other 99 (leave-one-segment-out).
ap_pca    : simple aperture photometry plus regression on 3 principal components of the faint-pixel light curves
            (the Claytor et al. 2024 / SMARTS-noise style recipe; our implementation).
"""
import os, sys, time, json, resource, glob
sys.path.insert(0, "/Users/raeholcomb/Documents/GitHub/ss_redevelopment/.claude/worktrees/p94-ranker-seed-avg-003108/claude_files")
import determinism
determinism.pin_blas_threads()
import numpy as np
from astropy.io import fits


def load(path):
    with fits.open(path) as h:
        d = h[1].data
        t = np.asarray(d["TIME"], float)
        f = np.asarray(d["FLUX"], np.float64)
        q = np.asarray(d["QUALITY"])
    ok = np.isfinite(t) & (q == 0) & np.isfinite(f).all(axis=(1, 2))
    return t[ok], f[ok]


def cpm_proxy(t, cube, n_bkg=300, n_pred=100, excl=5, lam=0.1, n_seg=100):
    T, ny, nx = cube.shape
    pix = cube.reshape(T, -1)
    med = np.median(pix, axis=0)
    faint = np.argsort(med)[:n_bkg]
    bkg = np.median(pix[:, faint], axis=1)
    pix = pix - bkg[:, None]
    med = np.median(pix, axis=0)
    yy, xx = np.indices((ny, nx))
    cy, cx = ny // 2, nx // 2
    tgt = cy * nx + cx
    far = (np.abs(yy - cy) > excl) | (np.abs(xx - cx) > excl)
    cand = np.where(far.ravel() & (med > 0))[0]
    pred = cand[np.argsort(np.abs(med[cand] - med[tgt]))[:n_pred]]
    X = pix[:, pred] / med[pred] - 1.0
    y = pix[:, tgt] / med[tgt] - 1.0
    seg = np.array_split(np.arange(T), n_seg)
    XtX = X.T @ X
    Xty = X.T @ y
    model = np.empty(T)
    I = lam * np.eye(n_pred)
    for s in seg:
        Xs = X[s]
        w = np.linalg.solve(XtX - Xs.T @ Xs + I, Xty - Xs.T @ y[s])
        model[s] = Xs @ w
    return y - model


def cpm_naive(t, cube, **kw):
    """Same as cpm_proxy but refits X^T X from scratch for every segment (as a straightforward implementation would)."""
    T, ny, nx = cube.shape
    pix = cube.reshape(T, -1)
    med = np.median(pix, axis=0)
    faint = np.argsort(med)[:300]
    bkg = np.median(pix[:, faint], axis=1)
    pix = pix - bkg[:, None]
    med = np.median(pix, axis=0)
    yy, xx = np.indices((ny, nx)); cy, cx = ny // 2, nx // 2; tgt = cy * nx + cx
    far = (np.abs(yy - cy) > 5) | (np.abs(xx - cx) > 5)
    cand = np.where(far.ravel() & (med > 0))[0]
    pred = cand[np.argsort(np.abs(med[cand] - med[tgt]))[:100]]
    X = pix[:, pred] / med[pred] - 1.0
    y = pix[:, tgt] / med[tgt] - 1.0
    model = np.empty(T)
    for s in np.array_split(np.arange(T), 100):
        m = np.ones(T, bool); m[s] = False
        Xt = X[m]
        w = np.linalg.solve(Xt.T @ Xt + 0.1 * np.eye(100), Xt.T @ y[m])
        model[s] = X[s] @ w
    return y - model


def ap_pca(t, cube, n_bkg=300, n_pc=3, r_ap=1.5):
    T, ny, nx = cube.shape
    pix = cube.reshape(T, -1)
    med = np.median(pix, axis=0)
    faint = np.argsort(med)[:n_bkg]
    bkg = np.median(pix[:, faint], axis=1)
    yy, xx = np.indices((ny, nx)); cy, cx = ny // 2, nx // 2
    ap = (np.hypot(yy - cy, xx - cx) <= r_ap).ravel()
    sap = (pix[:, ap] - bkg[:, None]).sum(axis=1)
    B = pix[:, faint] / np.median(pix[:, faint], axis=0) - 1.0
    B = B - B.mean(axis=0)
    U, S, Vt = np.linalg.svd(B, full_matrices=False)
    A = np.column_stack([np.ones(T), U[:, :n_pc]])
    y = sap / np.median(sap) - 1.0
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return y - A[:, 1:] @ coef[1:], y


if __name__ == "__main__":
    out = []
    for path in sorted(glob.glob(sys.argv[1] + "/s*/*.fits")):
        t0 = time.perf_counter(); t, cube = load(path); t_load = time.perf_counter() - t0
        rec = dict(file=os.path.basename(path), n_cad=int(t.size), cadence_min=float(np.median(np.diff(t)) * 1440),
                   mb=os.path.getsize(path) / 1e6, t_load=t_load)
        for name, fn in [("cpm_proxy", cpm_proxy), ("cpm_naive", cpm_naive), ("ap_pca", ap_pca)]:
            ts = []
            for _ in range(3):
                a = time.perf_counter(); r = fn(t, cube); ts.append(time.perf_counter() - a)
            rec[name] = float(np.median(ts))
        rec["maxrss_mb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6  # bytes on macOS
        out.append(rec); print(json.dumps(rec), flush=True)
        np.savez(path.replace(".fits", "_reduced.npz"), t=t, cpm=cpm_proxy(t, cube), ap=ap_pca(t, cube)[0], sap=ap_pca(t, cube)[1])
    json.dump(out, open(sys.argv[1] + "/reduce_bench.json", "w"), indent=1)
