"""P126 (env ss_lcpipe): our TessPRF against the independent TESS_PRF package (Bell & Higgins 2022), read from its source file. Usage: prf_package_check.py PRF_PY"""
import importlib.util
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "claude_files"))
import pixel_injection as P  # noqa: E402

spec = importlib.util.spec_from_file_location("tess_prf_pkg", sys.argv[1])
pkg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pkg)
rng, worst, tot = np.random.default_rng(0), [], []
for _ in range(60):
    sec, cam, ccd = int(rng.choice([2, 30])), int(rng.integers(1, 5)), int(rng.integers(1, 5))
    corner, (r, c) = (rng.uniform(5, 2000), rng.uniform(50, 2050)), rng.uniform(5, 9, 2)
    ours = P.TessPRF(sec, cam, ccd, corner)((15, 15), r, c)
    d = str(ROOT / "data/tess_prf" / ("start_s0001" if sec < 4 else "start_s0004")) + "/"
    theirs = pkg.TESS_PRF(cam, ccd, sec, corner[1] + c, corner[0] + r, localdatadir=d).locate(c, r, (15, 15))
    worst.append(np.abs(ours - theirs).max())
    tot.append(np.abs(ours - theirs.T).max())
print(f"60 random places: largest pixel difference {max(worst):.2e} of the star's light (transposed: median {np.median(tot):.2e})")
