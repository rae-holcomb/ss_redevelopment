"""Unit tests for claude_files/noise_pool.py (P102 quiet-star selection). No data, no network."""
import numpy as np
import pytest

import noise_pool as npl


def test_tess_cycle_and_cadence():
    assert [npl.tess_cycle(s) for s in (1, 13, 14, 39, 40, 55, 56, 96, 97, 111)] == [1, 1, 2, 3, 4, 4, 5, 7, 8, 8]
    assert [npl.tess_ffi_cadence_s(s) for s in (1, 26, 27, 55, 56, 100)] == [1800, 1800, 600, 600, 200, 200]
    with pytest.raises(ValueError):
        npl.tess_cycle(0)


def test_longest_run_and_signature():
    assert npl.longest_run([]) == 0
    assert npl.longest_run([1, 2, 3, 7, 8]) == 3
    assert npl.longest_run([5, 5, 6]) == 2
    sig = npl.coverage_signature([1, 2, 3, 27, 28, 61])
    assert sig["n_sectors"] == 6 and sig["n_years"] == 3 and sig["longest_run"] == 3
    assert sig["cadence_mix"] == "200+600+1800" and sig["years"] == "1-3-5"
    assert npl.coverage_class(sig) == "multiyear"
    assert npl.coverage_class(npl.coverage_signature([61])) == "single_sector"
    assert npl.coverage_class(npl.coverage_signature(list(range(1, 14)) + list(range(27, 40)) + [61, 62])) \
        == "cvz_multiyear"
    assert npl.coverage_class(npl.coverage_signature([])) == "none"
    # survey-agnostic: custom year/cadence maps
    sig2 = npl.coverage_signature([1, 2, 5], year_of=lambda v: 1 + v // 4, cadence_of=lambda v: 900)
    assert sig2["n_years"] == 2 and sig2["cadence_mix"] == "900"


def test_sky_cell_labels():
    c = npl.sky_cell([0.0, -85.0, 40.0, 7.0], [5.0, -30.0, 60.0, -15.0])
    assert list(c) == ["ecl00-06_N_plane", "cvz78-90_S_high", "ecl30-54_N_high", "ecl06-30_N_mid"]


def test_allocate_floor_proportional_and_caps():
    pop = {"a": 1000, "b": 100, "c": 1, "d": 0}
    n = npl.allocate(pop, 100, floor=5)
    assert "d" not in n and sum(n.values()) == 100
    assert n["c"] >= 5 and n["b"] >= 5 and n["a"] > n["b"]
    capped = npl.allocate(pop, 100, floor=5, available={"a": 1000, "b": 100, "c": 2})
    assert capped["c"] == 2 and sum(capped.values()) == 100


def test_restore_weights_reproduce_population():
    pop = {"a": 900, "b": 100}
    drawn = {"a": 50, "b": 50}
    w = npl.restore_weights(pop, drawn)
    wa, wb = w["a"] * 50, w["b"] * 50
    assert wa / (wa + wb) == pytest.approx(0.9)
    assert (w["a"] * 50 + w["b"] * 50) / 100 == pytest.approx(1.0)


def _sector_lc(rng, n_sec=2, cadence_d=1 / 48, noise=1e-3, period=None, amp=0.0, ramp=0.0):
    ts, ys = [], []
    for s in range(n_sec):
        t0 = s * 60.0
        for orb in range(2):
            t = t0 + orb * 13.7 + np.arange(0, 12.5, cadence_d)
            y = rng.normal(0, noise, t.size) + ramp * np.exp(-(t - t.min()) / 1.0)
            if period:
                y += amp * np.sin(2 * np.pi * t / period)
            ts.append(t)
            ys.append(y)
    return np.concatenate(ts), np.concatenate(ys)


def test_persistent_periodicity_catches_weak_coherent_signal():
    rng = np.random.default_rng(1)
    # 300 ppm sinusoid at 0.6 d in 1000 ppm white noise plus orbit ramps (the T20 misses' regime)
    t, y = _sector_lc(rng, period=0.6, amp=3e-4, ramp=2e-3)
    segs = npl.star_segments(t, y)
    assert len(segs) == 2
    r = npl.persistent_periodicity(segs, snr_min=12)
    assert r["persistent"] and abs(r["P_persist"] / 0.6 - 1) < 0.01
    assert r["amp_persist"] == pytest.approx(3e-4, rel=0.3)


def test_persistent_periodicity_white_noise_is_not_persistent():
    rng = np.random.default_rng(2)
    t, y = _sector_lc(rng)
    r = npl.persistent_periodicity(npl.star_segments(t, y), snr_min=12)
    assert not r["persistent"] and np.isfinite(r["P_ref"]) and np.isfinite(r["snr_ref"])


def test_signal_in_one_segment_only_is_not_persistent():
    rng = np.random.default_rng(3)
    t, y = _sector_lc(rng)
    first = t < 30
    y[first] += 2e-3 * np.sin(2 * np.pi * t[first] / 1.3)
    r = npl.persistent_periodicity(npl.star_segments(t, y), snr_min=12)
    assert not r["persistent"]
    assert abs(r["P_ref"] / 1.3 - 1) < 0.02 and r["snr_ref"] > 12  # recorded as the star's strongest weak peak


def test_star_segments_single_sector_uses_orbits():
    rng = np.random.default_rng(4)
    t, y = _sector_lc(rng, n_sec=1)
    segs = npl.star_segments(t, y)
    assert len(segs) == 2 and all(len(s[0]) > 500 for s in segs)


def test_box_dip_search_finds_eclipses():
    rng = np.random.default_rng(5)
    t = np.arange(0, 27, 1 / 144)
    y = rng.normal(0, 5e-4, t.size)
    y[((t % 2.3) < 0.08)] -= 5e-3
    r = npl.box_dip_search(t, y)
    assert abs(r["bls_period"] / 2.3 - 1) < 0.01 or abs(r["bls_period"] / 1.15 - 1) < 0.01
    assert r["bls_depth_snr"] > 12 and r["bls_n_events"] >= 5
    quiet = npl.box_dip_search(t, rng.normal(0, 5e-4, t.size))
    assert quiet["bls_depth_snr"] < 12


def test_flare_search_counts_events():
    rng = np.random.default_rng(6)
    t = np.arange(0, 20, 1 / 144)
    y = rng.normal(0, 1e-3, t.size)
    for t0 in (3, 8, 15):
        k = np.searchsorted(t, t0)
        y[k:k + 4] += np.array([2e-2, 1e-2, 6e-3, 5e-3])
    r = npl.flare_search(t, y)
    assert r["n_flares"] == 3 and r["flare_rate_per_day"] == pytest.approx(3 / 20, rel=0.05)
    assert npl.flare_search(t, rng.normal(0, 1e-3, t.size))["n_flares"] <= 1


def test_excess_rms_flags_noisy_star():
    rng = np.random.default_rng(7)
    mag = rng.uniform(8, 15, 300)
    rms = 1e-4 * 10 ** (0.3 * (mag - 8)) * rng.lognormal(0, 0.1, 300)
    rms[0] *= 10
    r = npl.excess_rms(rms, mag)
    assert r[0] > 5 and np.median(r[1:]) == pytest.approx(1, abs=0.1)
    g = np.repeat([0, 1], 150)
    assert np.isfinite(npl.excess_rms(rms, mag, g)).all()


def test_shares_neighbour_signal():
    P = npl.Peak
    nb = [P(13.7, .1, 20, 1e-3, 27), P(13.9, .1, 15, 1e-3, 27), P(2.0, .1, 30, 1e-3, 27), None]
    r = npl.shares_neighbour_signal(13.8, nb)
    assert r["n_neighbours"] == 3 and r["n_neighbours_sharing"] == 2 and r["common_mode"]
    assert not npl.shares_neighbour_signal(5.0, nb)["common_mode"]
    assert not npl.shares_neighbour_signal(13.8, nb[:1])["common_mode"]  # too few neighbours


def test_catalog_class_precedence():
    assert npl.catalog_class({"known_rotator": True, "variable_neighbour": True})[0] == "variable"
    c, why = npl.catalog_class({"variable_neighbour": True, "giant": True, "high_ruwe": False})
    assert c == "contaminated_neighbour" and why == "giant;variable_neighbour"
    assert npl.catalog_class({"giant": True, "near_lmc": True}) == ("quiet", "giant;near_lmc")


def test_lc_class_rules():
    th = npl.LCThresholds()
    base = dict(persistent=False, common_mode=False, excess_rms=1.0, bls_depth_snr=3, bls_n_events=1,
                flare_rate_per_day=0.0)
    assert npl.lc_class("quiet", "", base)[0] == "quiet"
    assert npl.lc_class("variable", "vsx_variable", base) == ("variable", "vsx_variable")
    assert npl.lc_class("quiet", "", {**base, "persistent": True, "amp_persist": 3e-4})[0] == "periodic_low_amplitude"
    assert npl.lc_class("quiet", "", {**base, "persistent": True, "amp_persist": 0.05})[0] == "variable"
    c, why = npl.lc_class("quiet", "", {**base, "persistent": True, "amp_persist": 3e-4, "common_mode": True})
    assert c == "systematic_common_mode" and "lc_common_mode" in why
    assert npl.lc_class("contaminated_neighbour", "variable_neighbour", base)[0] == "contaminated_neighbour"
    assert npl.lc_class("quiet", "", {**base, "bls_depth_snr": 30, "bls_n_events": 3})[0] == "variable"
    assert npl.lc_class("quiet", "", {**base, "flare_rate_per_day": 1.0})[0] == "variable"
    assert npl.lc_class("quiet", "", {**base, "excess_rms": th.excess_rms + 1})[0] == "variable"
    assert set(npl.NOISE_POOL_CLASSES) <= set(npl.CLASSES)


def test_snr_at_and_common_mode_from_snr():
    rng = np.random.default_rng(8)
    t = np.arange(0, 25, 1 / 48)
    sig = 2e-3 * np.sin(2 * np.pi * t / 2.0)
    with_sig = [npl.snr_at(t, rng.normal(0, 1e-3, t.size) + sig, 2.0) for _ in range(3)]
    without = [npl.snr_at(t, rng.normal(0, 1e-3, t.size), 2.0) for _ in range(3)]
    assert min(with_sig) > 20 and max(without) < 8
    assert np.isnan(npl.snr_at(t, sig, 20.0))  # beyond half the span
    assert npl.common_mode_from_snr(with_sig + without[:1])["common_mode"]
    r = npl.common_mode_from_snr(without + [np.nan])
    assert r["n_neighbours"] == 3 and not r["common_mode"]


def test_stratified_draw_floor_and_weights():
    strata = np.array(["common"] * 900 + ["rare"] * 30 + ["tiny"] * 3, dtype=object)
    w = np.ones(strata.size)
    sel, rw = npl.stratified_draw(strata, w, n_total=100, floor=10, seed=1)
    assert sel.sum() == 100
    assert (sel & (strata == "rare")).sum() >= 10 and (sel & (strata == "tiny")).sum() == 3
    assert np.isnan(rw[~sel]).all() and np.nanmean(rw) == pytest.approx(1.0)
    # weighted counts restore the population mix
    frac_rare = rw[sel & (strata == "rare")].sum() / rw[sel].sum()
    assert frac_rare == pytest.approx(30 / 933, rel=1e-6)
    sel2, _ = npl.stratified_draw(strata, w, n_total=100, floor=10, seed=1)
    assert (sel == sel2).all()


def test_coverage_stratum_splits_200s_only():
    assert npl.coverage_stratum(npl.coverage_signature([70])) == "single_sector_200s"
    assert npl.coverage_stratum(npl.coverage_signature([20])) == "single_sector"
    assert npl.coverage_stratum(npl.coverage_signature([70, 71])) == "single_year_multi_200s"


def test_box_dip_search_red_noise_is_symmetric():
    rng = np.random.default_rng(9)
    t = np.arange(0, 27, 1 / 144)
    red = np.convolve(rng.normal(0, 1e-3, t.size + 60), np.ones(60) / 60 ** 0.5, mode="valid")[: t.size]
    r = npl.box_dip_search(t, red)
    assert r["bls_dip_to_bump"] < 2.0
    y = red * 0.2 + rng.normal(0, 3e-4, t.size)
    y[((t % 3.1) < 0.1)] -= 6e-3
    assert npl.box_dip_search(t, y)["bls_dip_to_bump"] > 2.0


def test_pick_groups_whole_groups_reaching_n_min():
    sizes = {c: n for c, n in zip(range(50), np.random.default_rng(0).integers(2, 40, 50))}
    sel = npl.pick_groups(sizes, 200, seed=1)
    tot = sum(sizes[c] for c in sel)
    assert tot >= 200 and tot - max(sizes[c] for c in sel) < 200 + max(sizes.values())
    assert sel == npl.pick_groups(sizes, 200, seed=1) and sel != npl.pick_groups(sizes, 200, seed=2)
    assert npl.pick_groups(sizes, None, seed=1) == list(range(50))
    assert npl.pick_groups(sizes, 10 ** 6, seed=1) == list(range(50))


def test_persistent_periodicity_counts_segments_above():
    rng = np.random.default_rng(3)
    segs = []
    for k in range(6):
        t = np.arange(0, 13, 1 / 48) + 30 * k
        amp = 3e-3 if k < 4 else 0.0  # signal in 4 of 6 segments
        segs.append((t, amp * np.sin(2 * np.pi * t / 1.7) + rng.normal(0, 1e-3, t.size)))
    r = npl.persistent_periodicity(segs)
    assert r["persistent"] and r["P_persist"] == pytest.approx(1.7, rel=0.08)  # grid + the +-2-bin maximum filter
    assert r["n_seg_above"] == 4


def test_choose_pipeline_one_per_star():
    assert npl.choose_pipeline({"spoc": [1, 2, 3], "qlp": [1, 2, 3]}) == "spoc"
    assert npl.choose_pipeline({"spoc": [1, 2], "qlp": [1, 2, 3]}) == "qlp"  # SPOC missing in one sector -> QLP
    assert npl.choose_pipeline({"spoc": [], "qlp": [5]}) == "qlp"
    assert npl.choose_pipeline({"spoc": [1, 2, 3], "qlp": [1]}) == "spoc"
    assert npl.choose_pipeline({"spoc": [1], "qlp": []}) == "spoc"  # no QLP at all: keep what exists
    assert npl.choose_pipeline({}) == "none"


def test_neighbour_leak_and_eclipsing_class():
    assert npl.is_eclipsing_class("ECL") and npl.is_eclipsing_class("EW|ELL") and npl.is_eclipsing_class("E")
    assert not npl.is_eclipsing_class("RRAB") and not npl.is_eclipsing_class("ROT")
    rng = np.random.default_rng(11)
    t = np.arange(0, 25, 1 / 48)
    segs = [(t, rng.normal(0, 1e-3, t.size) + 2e-3 * np.sin(4 * np.pi * t / 1.6)) for _ in range(3)]  # peak at P/2
    r = npl.neighbour_leak(segs, [("a", 3.7, False), ("eb", 1.6, True)])
    assert r["nb_leak"] and r["nb_leak_id"] == "eb" and r["n_nb_var_tested"] == 2
    r = npl.neighbour_leak(segs, [("eb_as_other", 1.6, False)])  # P itself not in the light curve
    assert not r["nb_leak"]
    assert not npl.neighbour_leak(segs, [("long", 100.0, False)])["nb_leak"]  # untestable period


def test_shared_noise_and_class():
    ex = [3.5, 2.5, 2.2, 2.1, 1.0, 3.5, 1.0, 1.0, 1.0, 1.0]
    cone = [1] * 5 + [2] * 5
    sh = npl.shared_noise(ex, cone, [10] * 10)
    assert sh[0] and not sh[5] and not sh[1]  # cone 1: 3 of 4 others >= 2; cone 2: none
    base = dict(persistent=False, common_mode=False, excess_rms=1.0, bls_depth_snr=3, bls_n_events=1,
                flare_rate_per_day=0.0, noise_common_mode=True)
    c, why = npl.lc_class("quiet", "", base)
    assert c == "systematic_common_mode" and "lc_shared_noise" in why


def test_cap_class_share_with_floor():
    groups = ["a"] * 10 + ["b"] * 12
    classes = (["quiet"] * 4 + ["scm"] * 5 + ["variable"]
               + ["quiet"] * 1 + ["scm"] * 11)
    m = npl.cap_class_share(groups, classes, "scm", ("quiet", "scm"), max_share=1 / 3, floor=0, seed=1)
    g, c = np.array(groups), np.array(classes)
    assert not m[c == "variable"].any() and m[c == "quiet"].all()
    assert (m & (g == "a") & (c == "scm")).sum() == 2      # 1/3 share: 2 scm with 4 quiet
    assert (m & (g == "b") & (c == "scm")).sum() == 0      # 1 quiet -> 0.5, floors to 0
    m2 = npl.cap_class_share(groups, classes, "scm", ("quiet", "scm"), max_share=1 / 3, floor=6, seed=1)
    assert (m2 & (g == "b")).sum() == 6 and (m2 & (g == "a")).sum() == 6
    m3 = npl.cap_class_share(groups, classes, "scm", ("quiet", "scm"), max_share=1 / 3, floor=6, seed=1)
    assert (m2 == m3).all()                                 # seeded
    with pytest.raises(ValueError):
        npl.cap_class_share(groups, classes, "scm", ("quiet",), max_share=1.0)


def test_cap_class_share_per_group():
    groups = ["a"] * 9 + ["b"] * 12
    classes = ["quiet"] * 4 + ["scm"] * 5 + ["quiet"] * 3 + ["scm"] * 9
    g, c = np.array(groups), np.array(classes)
    m = npl.cap_class_share(groups, classes, "scm", ("quiet", "scm"), {"b": 0.5, "default": 1 / 3}, seed=3)
    assert (m & (g == "a") & (c == "scm")).sum() == 2      # default 1/3: 4 quiet -> 2
    assert (m & (g == "b") & (c == "scm")).sum() == 3      # 1/2: 3 quiet -> 3
    with pytest.raises(KeyError):
        npl.cap_class_share(groups, classes, "scm", ("quiet", "scm"), {"b": 0.5})


def test_spread_draw_even_cells_and_cone_cap():
    rng = np.random.default_rng(0)
    n = 600
    bins = np.where(np.arange(n) < 40, "thin", "thick")
    cells = np.array(["c%d" % (i % 4) for i in range(n)])
    cells[40:400] = "c0"                     # thick bin dominated by one cell
    cones = rng.integers(0, 60, n)
    m = npl.spread_draw(bins, cells, cones, n_per_bin=30, cone_cap=2, seed=5)
    assert (m & (bins == "thin")).sum() == 30 and (m & (bins == "thick")).sum() == 30
    per_cell = {cl: int((m & (bins == "thick") & (cells == cl)).sum()) for cl in set(cells)}
    assert max(per_cell.values()) - min(per_cell.values()) <= 1   # round-robin: even over cells
    assert np.bincount(cones[m]).max() <= 2
    assert (m == npl.spread_draw(bins, cells, cones, 30, 2, seed=5)).all()
    few = npl.spread_draw(bins, cells, cones, n_per_bin=1000, cone_cap=100, seed=5)
    assert (few == np.ones(n, bool)).all()                       # takes everything when short


def test_spread_draw_priority_weights_and_cone_caps():
    n = 400
    bins = np.array(["x"] * n)
    cells = np.array(["c%d" % (i % 4) for i in range(n)])
    cones = np.arange(n) // 4                      # 100 cones of 4
    pri = np.zeros(n, bool)
    pri[:20] = True
    heavy = (np.arange(n) // 4) % 2 == 0           # mixed within every cell
    w = np.where(heavy, 10.0, 1.0)
    m = npl.spread_draw(bins, cells, cones, n_per_bin=100, cone_cap=4, seed=2, priority=pri, weights=w)
    assert m[pri].all()                                            # every priority star first
    rest = m & ~pri
    assert rest[heavy].sum() > 2 * rest[~heavy].sum()                   # weight 10 favoured
    m2 = npl.spread_draw(bins, cells, cones, n_per_bin=100, cone_cap={0: 1, "default": 4}, seed=2)
    assert (m2 & (cones == 0)).sum() <= 1
    with pytest.raises(ValueError):
        npl.spread_draw(bins, cells, cones, 10, 4, weights=np.zeros(n))


def test_spread_draw_min_per_cell_beats_a_plentiful_priority_tier():
    n = 300
    bins = np.array(["x"] * n)
    cells = np.array(["polar"] * 200 + ["c%d" % (i % 5) for i in range(100)])
    cones = np.arange(n)
    pri = cells == "polar"                         # only the polar cell has many-sector stars
    m = npl.spread_draw(bins, cells, cones, n_per_bin=30, cone_cap=1, seed=1, priority=pri)
    assert set(cells[m]) == {"polar"}
    m = npl.spread_draw(bins, cells, cones, n_per_bin=30, cone_cap=1, seed=1, priority=pri, min_per_cell=2)
    assert m.sum() == 30 and all((m & (cells == "c%d" % j)).sum() == 2 for j in range(5))
