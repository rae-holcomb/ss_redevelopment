"""Realised tau_ACF (Giles+2017 Eq. 2, fit to lag 2.5 P) of the romrot_v0 and romrot_v1 stars used in the rehearsal.

The 150 rehearsal star-seasons are 50 stars (seeds) at three magnitudes; noise does not enter here, so each seed is measured
once per version: v0 on a long noise-free GP draw (make_roman_rotators.romrot_signal), v1 on its long spot run
(make_romrot_v1.spots / raw_flux), both >= 150 rotations at P / 60 sampling. Also the season itself (lag cap 35.5 d).
Writes data/realised_v0_v1.csv. A few minutes at 3 workers.
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "tools")]
import determinism  # noqa: E402

if __name__ == "__main__":
    determinism.pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import make_roman_rotators as mr  # noqa: E402
import make_romrot_v1 as v1  # noqa: E402
import spot_sim as ss  # noqa: E402

REH = ROOT / "reports" / "2026-12-14_romrot-v1-build" / "data" / "rehearsal.csv"


def measure(seed):
    r1 = v1.load().set_index("seed").loc[seed].to_dict() | {"seed": seed}
    r0 = mr.load_romrot().set_index("seed").loc[seed].to_dict() | {"seed": seed}
    P = float(r1["P_eq"])
    out = dict(seed=seed, stype=r1["stype"], P_eq=P, tau_rot_nominal=r1["tau_rot_drawn"], decay_rot_v1=r1["decay_rot"],
               shear=r1["shear"])
    dt = P / 60
    L = max(150 * P, 15 * float(r1["decay_days"]), 365.0)
    t = np.arange(int(L / dt)) * dt
    f1 = v1.raw_flux(r1, v1.spots(r1, L), t)
    out["tau_acf_v1_long"] = ss.acf_efold_time(f1, dt, P)["tau_acf"]
    L0 = max(150 * P, 15 * float(r0["tau_spot_days"]), 365.0)
    t0 = np.arange(int(L0 / dt)) * dt
    f0 = mr.romrot_signal(r0, t0)
    out["tau_acf_v0_long"] = ss.acf_efold_time(f0, dt, P)["tau_acf"]
    ts = v1.season_grid()
    if P <= 35.5:
        out["tau_acf_v1_season"] = ss.acf_efold_time(v1.raw_flux(r1, v1.spots(r1), ts), mr.CADENCE_DAYS, P, max_lag_days=35.5)["tau_acf"]
        out["tau_acf_v0_season"] = ss.acf_efold_time(mr.romrot_signal(r0, ts), mr.CADENCE_DAYS, P, max_lag_days=35.5)["tau_acf"]
    return out


if __name__ == "__main__":
    reh = pd.read_csv(REH)
    seeds = sorted({int(s.split("-")[1]) for s in reh.star_id})
    with ProcessPoolExecutor(3, initializer=determinism.init_worker) as ex:
        rows = list(ex.map(measure, seeds))
    pd.DataFrame(rows).to_csv(HERE / "data" / "realised_v0_v1.csv", index=False)
    print(pd.DataFrame(rows).describe().T)
