"""Surface maps of simulated stars, for checking by eye. Drawn from the same SpotSets the experiment uses. ~1 min.

Spots are drawn as circles at 3x their true radius (9x the area), assuming a contrast of spot_sim.SPOT_CONTRAST, because
most are too small to see at true size. Titles give the true covering fraction and the number of spots, where a partly faded spot counts as a fraction. Maps are in the frame that rotates
with the equator.
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
import run_noise_free as rnf  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ss = rnf.ss
STAR, SPOT, BLUE, ORANGE = "#f7d9a0", "#3a1d0f", "#2a6f97", "#c2571a"
EXAGGERATE = 3.0
DESIGN = {s["sim_id"]: s for s in rnf.build_design()}
LAT, LON = np.meshgrid(np.radians(np.linspace(-90, 90, 361)), np.radians(np.linspace(-180, 180, 721)), indexing="ij")


def darkness(spots, t, lat, lon, period, shear, rotating_frame=True, exaggerate=EXAGGERATE):
    """True where an (enlarged) spot covers the point (lat, lon) at time t."""
    dark = np.zeros(np.shape(lat), bool)
    freq = ss.spot_frequency(spots.lat, period, shear) - (1 / period if rotating_frame else 0)
    for k in range(len(spots)):
        a = spots.area_at(k, t)
        if a < 1e-6:  # under a tenth of the median spot's radius
            continue
        radius = (exaggerate * np.sqrt(a / ss.SPOT_CONTRAST) if exaggerate != 1 else  # small-spot radius, or the exact cap
                  np.arccos(1 - 2 * a / (4 * ss.SPOT_CONTRAST)))
        phi = spots.lon0[k] + 2 * np.pi * freq[k] * t
        dark |= (np.sin(lat) * np.sin(spots.lat[k]) + np.cos(lat) * np.cos(spots.lat[k]) * np.cos(lon - phi)) > np.cos(radius)
    return dark


def draw_map(ax, spots, t, period, shear, title, exaggerate=EXAGGERATE):
    d = darkness(spots, t, LAT, LON, period, shear, exaggerate=exaggerate)
    ax.pcolormesh(LON, LAT, d, cmap=plt.matplotlib.colors.ListedColormap([STAR, SPOT]), vmin=0, vmax=1, shading="nearest", rasterized=True)
    ax.grid(alpha=0.25, lw=0.5)
    ax.set_xticklabels([]), ax.set_yticklabels([])
    ax.set_title(title, fontsize=9)


def draw_disk(ax, spots, t, period, shear, incl, exaggerate=EXAGGERATE):
    """The star as seen from Earth at time t (rotation axis vertical, tipped by the inclination)."""
    y, x = np.mgrid[1:-1:301j, -1:1:301j]
    r2, i = x ** 2 + y ** 2, np.radians(incl)
    z = np.sqrt(np.clip(1 - r2, 0, None))
    lat = np.arcsin(np.clip(y * np.sin(i) + z * np.cos(i), -1, 1))
    lon = np.arctan2(x, z * np.sin(i) - y * np.cos(i))
    img = np.where(r2 > 1, np.nan, darkness(spots, t, lat, lon, period, shear, rotating_frame=False, exaggerate=exaggerate).astype(float))
    ax.imshow(img, cmap=plt.matplotlib.colors.ListedColormap([STAR, SPOT]), vmin=0, vmax=1, extent=(-1, 1, -1, 1))
    ax.add_patch(plt.Circle((0, 0), 1, fill=False, color="k", lw=0.8))
    ax.axis("off")


def star_spots(sim_id):
    star = DESIGN[sim_id]
    return star, rnf.simulate(dict(star, runs=star["runs"][:1]))[3]


def stats(spots, t):
    n = sum(spots.area_at(k, t) / spots.area[k] for k in range(len(spots)))  # a half-grown spot counts as half
    return f"{n:.0f} spots, {100 * ss.covering_fraction(spots, np.array([t]))[0]:.2g}% covered"


def fig_before_after():
    fig, axes = plt.subplots(2, 5, figsize=(18, 5), subplot_kw=dict(projection="mollweide"))
    for j, P in enumerate(rnf.PERIODS):
        star, now = star_spots(f"A_P{P:g}_standard_r00")
        decay = 5 * P
        old = 0.871 * 0.5 * np.sqrt(np.pi) * (decay + ss.smarts_growth_days(P, 5))
        before = ss.butterpy_spots(P, 10 * P, star["seed"], 0.1, 5.0, spots_at_once=old)
        for ax, sp, name in ((axes[0, j], before, "before"), (axes[1, j], now, "now")):
            draw_map(ax, sp, 5 * P, P, 0.1, f"P = {P:g} d, {name}\n{stats(sp, 5 * P)}")
    fig.tight_layout()
    fig.savefig(HERE / "figures" / "fig_maps_before_after.png", dpi=110)


def fig_rotation():
    """For each period: the view from Earth at four phases, the map now and 2 and 10 rotations later, and the light curve."""
    fig = plt.figure(figsize=(19, 13))
    gs = fig.add_gridspec(5, 8, width_ratios=[1, 1, 1, 1, 2, 2, 2, 3], hspace=0.35, wspace=0.08)
    for i, P in enumerate(rnf.PERIODS):
        star, sp = star_spots(f"A_P{P:g}_standard_r01")
        incl, shear, t0 = star["incl_deg"], star["shear"], 2 * P
        for j, ph in enumerate((0, 0.25, 0.5, 0.75)):
            ax = fig.add_subplot(gs[i, j])
            draw_disk(ax, sp, t0 + ph * P, P, shear, incl)
            ax.set_title((f"P = {P:g} d: " if j == 0 else "") + f"phase {ph:g}", fontsize=9)
        for j, n in enumerate((0, 2, 10)):
            ax = fig.add_subplot(gs[i, 4 + j], projection="mollweide")
            draw_map(ax, sp, t0 + n * P, P, shear, f"{'start' if n == 0 else f'{n} rotations later'}\n{stats(sp, t0 + n * P)}")
        ax = fig.add_subplot(gs[i, 7])
        t = np.linspace(t0, t0 + 10 * P, 1500)
        ax.plot((t - t0) / P, 1e3 * ss.spot_flux(sp, t, P, shear, incl), color=BLUE, lw=1.2)
        for ph in (0, 0.25, 0.5, 0.75):
            ax.axvline(ph, color=ORANGE, lw=0.6)
        ax.yaxis.tick_right()
        ax.yaxis.set_label_position("right")
        ax.set_ylabel("flux (ppt)")
        ax.set_xlim(0, 10)
    ax.set_xlabel("rotations since start")
    fig.savefig(HERE / "figures" / "fig_maps_by_period.png", dpi=100, bbox_inches="tight")


def fig_settings():
    """The settings that change where or how many spots there are, at P = 5 d."""
    names = [("spots_at_once=2", "2 spots at once"), ("standard", "standard: 20"), ("spots_at_once=60", "60 spots"),
             ("spots_at_once=200", "200 spots"), ("lat_band=0-20", "latitudes 0-20°"), ("lat_band=40-70", "latitudes 40-70°"),
             ("decay_rot=0.5", "decay 0.5 rotations"), ("decay_rot=10", "decay 10 rotations")]
    fig, axes = plt.subplots(2, 4, figsize=(16, 5.5), subplot_kw=dict(projection="mollweide"))
    for ax, (setting, label) in zip(axes.flat, names):
        star, sp = star_spots(f"A_P5_{setting}_r00")
        draw_map(ax, sp, 100.0, 5.0, star["shear"], f"{label}\n{stats(sp, 100.0)}")
    fig.tight_layout()
    fig.savefig(HERE / "figures" / "fig_maps_settings.png", dpi=110)


def fig_mdwarf():
    """Stage G, the M-dwarf-like stars, at P = 5 d and true spot size: map, disk as seen, and 60 days of light curve."""
    labels = {"many_small": "many small spots", "giant_polar": "giant polar spot + small spots",
              "high_latitude": "high-latitude band"}
    fig = plt.figure(figsize=(16, 9.5))
    gs = fig.add_gridspec(3, 3, width_ratios=[2, 1, 3], hspace=0.35, wspace=0.28)
    t = np.arange(0, 60, 0.02)
    for row, pat in enumerate(rnf.MDWARF_PATTERNS):
        star = DESIGN[f"G_P5_{pat}_r00"]
        sp, incl = rnf.mdwarf_spots(star, 366.0)
        draw_map(fig.add_subplot(gs[row, 0], projection="mollweide"), sp, 100.0, 5.0, star["shear"],
                 f"{labels[pat]} (true size)\n{stats(sp, 100.0)}", exaggerate=1)
        ax = fig.add_subplot(gs[row, 1])
        draw_disk(ax, sp, 100.0, 5.0, star["shear"], incl, exaggerate=1)
        ax.set_title(f"seen at inclination {incl:.0f}°", fontsize=9)
        ax = fig.add_subplot(gs[row, 2])
        f = ss.spot_flux(sp, 100.0 + t, 5.0, star["shear"], incl)
        ax.plot(t, 1e3 * (f - f.mean()), color=BLUE, lw=0.8)
        ax.set_ylabel("flux (ppt)")
        ax.set_title(f"peak-to-peak {1e3 * np.ptp(f):.1f} ppt", fontsize=9)
    ax.set_xlabel("days")
    fig.suptitle("Stage G, M-dwarf-like stars at P = 5 d (spots at true size; overlaps counted twice)", y=0.995)
    fig.savefig(HERE / "figures" / "fig_maps_mdwarf.png", dpi=100, bbox_inches="tight")


if __name__ == "__main__":
    if sys.argv[1:] == ["mdwarf"]:
        fig_mdwarf()
        sys.exit()
    fig_before_after()
    fig_rotation()
    fig_settings()
    fig_mdwarf()
