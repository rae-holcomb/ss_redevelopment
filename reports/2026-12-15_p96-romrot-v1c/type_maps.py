"""Surface maps of one romrot_v1c star per type (dev, rotations mode, P 10-23 d, spot count nearest 20), at mid-season (t = 35.5 d).
Equirectangular (longitude x latitude); each spot is drawn as a circle of the angular radius that gives its surface area
(spot_sim.covering_fraction convention: area/(4*contrast) of the sphere, times the star's area_scale), so circles are stretched at high latitude.
Longitude = lon0 + 360 deg * f(lat) * t, with f the differentially rotating frequency. Writes figures/type_maps.png."""
import sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path[:0] = [str(ROOT / "claude_files"), str(ROOT / "tools")]
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import make_romrot_v1c as c
import spot_sim as ss

M = c.load()
R = M[(M.lifetime_mode == "rotations") & (M.eval_set == "dev") & (M.P_eq > 10) & (M.P_eq <= 23)]
T = 35.5
fig, axs = plt.subplots(2, 3, figsize=(15, 7.5))
for ax, st in zip(axs.flat, ["F", "G", "K", "M", "active", "giant"]):
    s = R[R.stype == st]
    row = s.iloc[(np.log(s.spots_at_once / 20)).abs().argsort().iloc[0]].to_dict()
    sp = c.spots(row)
    t = np.array([T])
    freq = ss.spot_frequency(np.radians(sp.lat) if np.abs(sp.lat).max() > np.pi / 2 + 1e-9 else sp.lat, row["P_eq"], row["shear"])
    lat_rad = sp.lat if np.abs(sp.lat).max() <= np.pi / 2 + 1e-9 else np.radians(sp.lat)
    lon = (np.degrees(sp.lon0 + 2 * np.pi * freq * T) + 180) % 360 - 180
    ax.set_facecolor("#f4d27a")
    n = 0
    for k in range(len(sp)):
        a = float(sp.area_at(k, t)[0]) * row["area_scale"] / (4 * ss.SPOT_CONTRAST)
        if a < 1e-7:
            continue
        r = np.degrees(np.arccos(np.clip(1 - 2 * a, -1, 1)))
        n += 1
        ax.add_patch(plt.Circle((lon[k], np.degrees(lat_rad[k])), max(r, 0.6), color="k", alpha=.75, lw=0))
    ax.set(xlim=(-180, 180), ylim=(-90, 90), aspect="equal", xticks=range(-180, 181, 90), yticks=range(-90, 91, 30))
    cov = ss.covering_fraction(sp, t)[0] * row["area_scale"]
    ax.set_title(f"{st}: P={row['P_eq']:.1f} d, shear={row['shear']:.2f}, {n} spots visible (drawn {row['spots_at_once']:.0f})\n"
                 f"Rvar={row['rvar_f146_mmag']:.1f} mmag, coverage now {100*cov:.1f}%, decay {row['decay_rot']:.1f} P", fontsize=9)
    print(st, row["star_id"], "lat range", np.degrees(lat_rad).min().round(1), np.degrees(lat_rad).max().round(1), "peak cov", row["covering_peak"])
fig.supxlabel("longitude (deg)"); fig.supylabel("latitude (deg)")
fig.tight_layout(); fig.savefig(HERE / "figures" / "type_maps.png", dpi=120)
