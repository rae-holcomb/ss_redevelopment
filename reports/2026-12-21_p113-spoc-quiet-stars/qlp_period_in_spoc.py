"""P113: stars that fail on QLP as periodic but pass on SPOC. Is the QLP period in their SPOC light curves?

For each such star, the S/N (``noise_pool.snr_at``) at pool v3.1's QLP period in every SPOC sector, PDCSAP and SAP. "Found" is
the neighbour-leak rule: S/N >= 8 in >= 30% of the sectors. Reads ~550 SPOC files (one process, about 2 min).
Writes ``data/qlp_period_in_spoc.csv``. Run from the repo root (nice -n 15), drive mounted.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "claude_files"))
sys.path.insert(0, str(REPO / "tools" / "quiet_stars"))
import determinism  # noqa: E402

determinism.pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import noise_pool as npl  # noqa: E402
import spoc_list as sl  # noqa: E402
from bulk_checks import SPOC_KEY  # noqa: E402
from lc_checks import load_star  # noqa: E402
from pilot import BULK_ROOT  # noqa: E402


def main():
    if not BULK_ROOT.exists():
        sys.exit("plug in the Data_Vault drive")
    f = pd.read_csv(sl.LIST_OUT, low_memory=False)
    f = f[f.passed & f.pipeline_v3_1.eq("qlp") & f.class_v3_1.eq("periodic_low_amplitude")]
    old = pd.read_csv(sl.PROPOSED / "p102_noise_pool_v3_1.csv.gz", low_memory=False).set_index("tic")
    idx = pd.read_csv(BULK_ROOT / "files_index.csv")
    idx = idx[idx["product"].eq("spoc")]
    out = []
    for r in f.itertuples():
        L, P = load_star(idx[idx.tic.eq(r.tic)], BULK_ROOT), old.P_persist[r.tic]
        rec = dict(tic=r.tic, qlp_period=P, qlp_snr=old.snr_persist[r.tic], n_spoc=r.n_sectors_used,
                   n_qlp=old.n_sectors_used[r.tic])
        for k, key in (("pdcsap", SPOC_KEY), ("sap", ("spoc", "SAP_FLUX"))):
            s = np.array([npl.snr_at(t, y, P) for _, t, y, _ in L.get(key, [])])
            s = s[np.isfinite(s)]
            rec.update({f"{k}_snr_max": s.max() if s.size else np.nan, f"{k}_frac": (s >= 8).mean() if s.size else np.nan})
        out.append(rec)
    d = pd.DataFrame(out)
    d.to_csv(HERE / "data" / "qlp_period_in_spoc.csv", index=False, float_format="%.4g")
    print(len(d), "stars; found in PDCSAP", int((d.pdcsap_frac >= 0.3).sum()), "; in SAP", int((d.sap_frac >= 0.3).sum()),
          "; in either", int(((d.pdcsap_frac >= 0.3) | (d.sap_frac >= 0.3)).sum()))


if __name__ == "__main__":
    main()
