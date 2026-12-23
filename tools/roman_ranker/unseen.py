"""Star types the Roman rankers have never seen (NOISE_PLAN.md, section 5): a small descriptive check, white noise, F146 17 / 19 / 21.

    python tools/roman_ranker/unseen.py [--wg6]     # -> runs/roman_ranker_noise_v0/answers_unseen.csv.gz

Always: fast rotators, 0.03-0.1 d, from the romrot_v2a recipe. Then simple simulated pulsators and eclipsing binaries, or with --wg6 the
development stars of the WG6 Roman-cadence set (season 1), whose files are on Data_Vault (about 300, read in place).
"""
from __future__ import annotations

import argparse
import sys
import time
from functools import partial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import stress as st  # noqa: E402  pins BLAS threads before numpy
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

bd, nz, tr = st.bd, st.nz, st.tr
v2a, mr, sc = bd.v2a, nz.mr, bd.bft.sc
SEED_FAST, SEED_SIM, N_FAST, N_SIM = 24_000_000, 25_000_000, 60, 40
SIM = {"RRab": (0.4, 0.8), "RRc": (0.2, 0.4), "delta Scuti": (0.04, 0.2), "Cepheid": (1, 20), "contact binary": (0.25, 0.8), "detached binary": (0.5, 20)}


def fast_row(j: int) -> dict:
    v2a.P_RANGE, v2a.SEED = (0.03, 0.1), dict(v2a.SEED, fast=SEED_FAST)   # this process only
    return v2a.full_row(("fast", j, N_FAST))


def sim_flux(kind: str, P: float, t, rng) -> np.ndarray:
    """Relative flux - 1 before dilution. Crude shapes with typical amplitudes."""
    ph = (t / P + rng.uniform()) % 1
    if kind == "delta Scuti":     # two independent modes
        return 0.02 * np.cos(2 * np.pi * ph) + 0.008 * np.cos(2 * np.pi * t / (P * rng.uniform(0.6, 0.9)) + 1)
    if kind in ("RRab", "Cepheid"):   # fast rise, slow decline
        return 0.15 * np.where(ph < 0.2, -1 + 10 * ph, 1 - 2.5 * (ph - 0.2))
    if kind == "RRc":
        return 0.1 * np.cos(2 * np.pi * ph)
    d2 = rng.uniform(0.3, 0.95)   # secondary / primary depth
    if kind == "contact binary":
        return -0.1 * (1 + np.cos(4 * np.pi * ph)) * np.where(np.abs(ph - 0.5) < 0.25, d2, 1.0)
    w = 0.02 + 0.02 * rng.uniform()
    return -0.2 * np.exp(-0.5 * (np.minimum(ph, 1 - ph) / w) ** 2) - 0.2 * d2 * np.exp(-0.5 * ((ph - 0.5) / w) ** 2)


def sim_task(kind: str, j: int, m: int) -> dict:
    seed = SEED_SIM + 1000 * list(SIM).index(kind) + j
    rng = np.random.default_rng([seed, 0])
    P = SIM[kind][0] * (SIM[kind][1] / SIM[kind][0]) ** ((j + rng.uniform()) / N_SIM)
    sigma, blend = float(mr.noise_mmag(m, 10 ** rng.normal(0, mr.SIGMA_STAR_SCATTER_DEX))), mr.blend_fraction(m, mr.neighbour_flux(rng))
    t = v2a.season_grid()
    f = (1 + blend * sim_flux(kind, P, t, np.random.default_rng([seed, 1]))) * 10 ** (-0.4e-3 * np.random.default_rng([seed, 2, m]).normal(0, sigma, t.size))
    lc = mr.RomanRotator(time=t, flux=f / np.median(f) - 1, true_period=P, star_id=f"{kind.replace(' ', '')}-{seed}-m{m}",
                         params=dict(period=P, period_range=None, f146=m, seed=seed, sectors=[1], n_sectors=1, mission=sc.ROMAN.name))
    return dict(kind="synthetic", lc=lc, star_id=lc.star_id, context=dict(noise_tic=seed, label_source="unseen", kind=kind, mag=m))


def fast_task(job: tuple, outdir: str) -> dict:
    row, m = job
    lc = nz.light_curve(row, m, "white_v0")
    lc.star_id += f"-m{m}"
    lc.params["mission"] = sc.ROMAN.name
    return score(dict(kind="synthetic", lc=lc, star_id=lc.star_id, context=dict(noise_tic=int(row["seed"]), label_source="unseen", kind="fast rotator", mag=m)), outdir)


def score(task: dict, outdir: str) -> dict:
    return bd.bft.build_one_star(task, outdir, sc.DEFAULT_PIPELINE_METHODS, bd.bft.ev.REL_TOL)


def sim_job(job: tuple, outdir: str) -> dict:
    return score(sim_task(*job), outdir)


WG6_PICK = {"ECL": 50, "ELL": 50, "RRLYR": 50, "DSCT": 50, "T2CEP": 50, "CEP": 19, "HB": 30}   # stars per class, at most


def wg6_rows() -> pd.DataFrame:
    """Development stars, improved noise, season 1, catalogue period up to 24.8 d; a seeded random pick per class."""
    m = pd.read_csv(sc.WG6_MANIFEST, low_memory=False)
    m = m[(m.eval_set == "dev") & (m.season == 1) & (m.variant == "improved") & (m.P_true <= tr.P_MAX)]
    return pd.concat([g.sample(min(n, len(g)), random_state=0) for k, n in WG6_PICK.items() for g in [m[m.cls == k]]])


def wg6_tasks() -> list:
    """Reads only the picked members, in this one process and into memory; nothing is extracted. Periods are the catalogue's (orbital for binaries)."""
    from wg6 import load_wg6_roman, resampled_root
    root, out = resampled_root(), []
    if not root.is_dir():
        raise SystemExit(f"{root} not found: plug in the Data_Vault drive, or run without --wg6")
    for i, r in enumerate(wg6_rows().sort_values(["zip", "member"]).itertuples()):
        w = load_wg6_roman(str(root / r.zip), r.member, band="F146", season=1, true_period=float(r.P_true))
        lc = mr.RomanRotator(time=w.time, flux=w.flux, true_period=float(r.P_true), star_id=str(r.star_id),
                             params=dict(period=float(r.P_true), period_range=None, f146=w.meta["median_mag"], sectors=[1], n_sectors=1, mission=sc.ROMAN.name))
        out.append(dict(kind="synthetic", lc=lc, star_id=lc.star_id, context=dict(noise_tic=i, label_source="unseen", kind=r.cls, mag=w.meta["median_mag"])))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--wg6", action="store_true")
    ap.add_argument("--n-workers", type=int, default=6)
    a = ap.parse_args(argv)
    from concurrent.futures import ProcessPoolExecutor
    where = st.NEW / "tables" / "unseen"
    with ProcessPoolExecutor(a.n_workers, initializer=st.tr.determinism.init_worker) as ex:
        rows = list(ex.map(fast_row, range(N_FAST)))
    bd.run([(r, m) for r in rows for m in bd.MAGS], lambda j: f"{j[0]['star_id']}-m{j[1]}", fast_task, where / "fast", a.n_workers)
    if a.wg6:
        t0 = time.time()
        jobs = wg6_tasks()
        print(f"read {len(jobs)} WG6 stars in {time.time() - t0:.0f} s; the drive is not used after this", flush=True)
        bd.run(jobs, lambda t: t["star_id"], score, where / "wg6", a.n_workers)
    else:
        bd.run([(k, j, m) for k in SIM for j in range(N_SIM) for m in bd.MAGS],
               lambda j: f"{j[0].replace(' ', '')}-{SEED_SIM + 1000 * list(SIM).index(j[0]) + j[1]}-m{j[2]}", sim_job, where / "sim", a.n_workers)
    R, out = st.rankers(), []
    for d in ("fast", "wg6" if a.wg6 else "sim"):
        c, s = tr.rm.load_table(str(where / d))
        c, s = c.sort_values(["star_id", "cand_index"], kind="mergesort").reset_index(drop=True), s.sort_values("star_id").reset_index(drop=True)
        s["base"], s["snr"], s["decay_rot"] = s.star_id, np.inf, np.nan
        have = set(c.star_id[c.relevance >= 1])
        for name, (models, cols, lim) in R.items():
            t = tr.answers(models, c, s, cols).assign(ranker=name, kind=s.set_index("star_id").kind.loc[s.star_id].to_numpy())
            t["right_in_list"] = t.star_id.isin(have)
            for k in ("main", "strict"):
                t[f"told_{k}"] = t.conf > lim["working"].get(k, lim["working"]["main"])
            out.append(t)
    d = pd.concat(out, ignore_index=True)
    d.to_csv(st.NEW / "answers_unseen.csv.gz", **st.KEEP)
    print(d.assign(o=np.where(d.told_main, d.choice_outcome, "none")).groupby(["kind", "ranker", "o"]).size().unstack(fill_value=0).to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
