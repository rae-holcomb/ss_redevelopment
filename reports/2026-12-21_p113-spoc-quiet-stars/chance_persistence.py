"""P113 control: how often does the persistence test reject a star by chance, as a function of its number of sectors?

``noise_pool.persistent_periodicity`` asks for S/N >= 12 at one frequency in any two sectors. More sectors give more pairs, so
the chance of a match grows. Control: "stars" made of N PDCSAP sectors taken from N **different** stars (each from another
cone and another sector) that passed the recheck. No astrophysical period can be shared, so every detection is a chance
match of noise and residual systematics. Each star is tested with that rule and with the 30%-of-sectors rule (``*_30`` columns). The source stars passed the test themselves, so the rates are slightly low.

Reads one file per source star (one process) and caches the S/N spectra's inputs under ``<main checkout>/data/p113``.
Writes ``data/chance_persistence.csv``. Run from the repo root (nice -n 15), drive mounted for the first run.
"""
import pickle
import sys
from concurrent.futures import ProcessPoolExecutor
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

CACHE = sl.DATA / "p113" / "chance_sectors.pkl"
N_SRC, NS, N_TRIAL, SEED = 300, (2, 3, 5, 9, 16, 32), 150, 113


def source_sectors() -> list:
    if CACHE.exists():
        return pickle.loads(CACHE.read_bytes())
    import tess_lc
    from pilot import BULK_ROOT
    if not BULK_ROOT.exists():
        sys.exit("plug in the Data_Vault drive")
    f = pd.read_csv(sl.LIST_OUT, low_memory=False)
    f = f[f.passed]
    idx = pd.read_csv(BULK_ROOT / "files_index.csv")
    idx = idx[idx["product"].eq("spoc") & idx.filename.str.endswith("_lc.fits") & idx.tic.isin(f.tic)]
    idx = idx.merge(f[["tic", "cone"]], on="tic").sample(frac=1, random_state=SEED).drop_duplicates("tic").head(N_SRC)
    out = []
    for r in idx.itertuples():
        d = tess_lc.load_tess_sector(BULK_ROOT / r.relpath, flux_column="PDCSAP_FLUX")
        if d["time"].size > 200:
            out.append((int(r.cone), int(r.sector), d["time"], d["flux"]))
    CACHE.with_suffix(".tmp").write_bytes(pickle.dumps(out))
    CACHE.with_suffix(".tmp").replace(CACHE)
    return out


def trial(segs):
    p = npl.persistent_periodicity(segs, snr_min=12.0)
    q = npl.persistent_periodicity(segs, snr_min=12.0, min_frac=0.3)
    return p["persistent"], p["P_persist"], p["snr_persist"], p["n_seg_above"], q["persistent"], q["snr_persist"]


def main():
    src = source_sectors()
    rng = np.random.default_rng(SEED)
    jobs = []
    for n in NS:
        for _ in range(N_TRIAL):
            pick, cones, secs = [], set(), set()
            for k in rng.permutation(len(src)):
                c, s, t, y = src[k]
                if c not in cones and s not in secs:
                    pick.append((t, y))
                    cones.add(c)
                    secs.add(s)
                if len(pick) == n:
                    break
            jobs.append((n, pick))
    with ProcessPoolExecutor(6, initializer=determinism.init_worker) as ex:
        res = list(ex.map(trial, [j[1] for j in jobs], chunksize=5))
    d = pd.DataFrame([(j[0], len(j[1]), *r) for j, r in zip(jobs, res)],
                     columns=["n_sectors", "n_used", "persistent", "P_persist", "snr_persist", "n_seg_above", "persistent_30", "snr_persist_30"])
    d.to_csv(HERE / "data" / "chance_persistence.csv", index=False)
    print(len(src), "source sectors")
    print(d.groupby("n_sectors").agg(n=("persistent", "size"), chance=("persistent", "mean"), chance_30=("persistent_30", "mean"), P=("P_persist", "median")))


if __name__ == "__main__":
    main()
