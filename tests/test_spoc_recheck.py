"""P113: the SPOC-only option of ``tools/quiet_stars/bulk_checks.py`` (synthetic light curves, no drive)."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "quiet_stars"))
import bulk_checks as bc  # noqa: E402
import noise_pool as npl  # noqa: E402

PARS = dict(persist_snr=12.0, cm_snr=8.0, cm_frac=0.3, max_nb=12)
SPOC, SPOC_SAP, QLP = ("spoc", "PDCSAP_FLUX"), ("spoc", "SAP_FLUX"), ("qlp", "SAP_FLUX")


def _sector(rng, sec, period=None, amp=0.0):
    t = 1000 + 27.4 * sec + np.arange(0, 26, 1 / 48)
    y = rng.normal(0, 1e-3, t.size)
    if period:
        y = y + amp * np.sin(2 * np.pi * t / period)
    return sec, t, y, 1800.0


def _stars(n):
    return pd.DataFrame(dict(tic=np.arange(1, n + 1), cone=7, cell="c", cov_stratum="multiyear", Tmag=10 + 0.1 * np.arange(n),
                             restore_weight=1.0, catalog_class="quiet", catalog_reasons=""))


def _no_pairs():
    return pd.DataFrame(dict(tic=[], nb_period=[], nb_id=[], nb_class=[]))


def test_pipeline_keys_spoc_ignores_missing_sectors():
    L = {SPOC: [(1, 0, 0, 0)], QLP: [(1, 0, 0, 0), (2, 0, 0, 0)]}
    assert bc.pipeline_keys(L)[0] == "qlp"  # v3 rule: SPOC lacks sector 2
    assert bc.pipeline_keys(L, "spoc")[:3] == ("spoc", SPOC, SPOC_SAP)
    assert bc.pipeline_keys({QLP: L[QLP]}, "spoc")[0] == "none"


def test_spoc_neighbours_source():
    rng = np.random.default_rng(0)
    stars = _stars(6)
    x = [_sector(rng, 1)]
    lcs = {1: {SPOC: x}, 2: {SPOC: x}, 3: {SPOC: x}, 4: {SPOC: x}, 5: {QLP: x}, 6: {SPOC: [_sector(rng, 2)]}}
    s = next(stars.itertuples())
    nbs, src, n = bc.spoc_neighbours(stars, s, lcs, {1}, 12, 3)
    assert (src, n, sorted(b[2] for b in nbs)) == ("spoc", 3, [2, 3, 4])  # star 6 shares no sector, star 5 is QLP
    nbs, src, n = bc.spoc_neighbours(stars, s, lcs, {1}, 12, 4)
    assert (src, n, sorted(b[2] for b in nbs)) == ("mixed", 3, [2, 3, 4, 5])
    nbs, src, n = bc.spoc_neighbours(stars.iloc[:1], s, lcs, {1}, 12, 3)
    assert (nbs, src, n) == ([], "none", 0)


@pytest.mark.slow
def test_run_cone_spoc_uses_spoc_neighbours_for_common_mode():
    """Star 1's PDCSAP signal is shared by the QLP neighbours but not by the SPOC ones: real for the SPOC-only test when
    there are enough SPOC neighbours, common mode under the fallback. Its own QLP sector is never used."""
    rng = np.random.default_rng(1)
    stars = _stars(12)
    sig = dict(period=3.1, amp=3e-3)
    lcs = {1: {SPOC: [_sector(rng, k, **sig) for k in (1, 2)], SPOC_SAP: [_sector(rng, k, **sig) for k in (1, 2)]}}
    for t in (2, 3, 4):
        lcs[t] = {SPOC: [_sector(rng, k) for k in (1, 2)]}
    for t in range(5, 13):
        lcs[t] = {QLP: [_sector(rng, k, **sig) for k in (1, 2)]}
    out = {}
    for min_nb in (3, 4):
        rows, recs = bc.run_cone(7, stars[stars.tic.eq(1)], None, None, dict(PARS, pipeline="spoc", min_spoc_nb=min_nb),
                                 _no_pairs(), lcs, stars)
        out[min_nb] = recs[0]
        assert {r["product"] for r in rows} == {"spoc"} and len(recs) == 1
    assert out[3]["persistent"] and abs(out[3]["P_persist"] / 3.1 - 1) < 0.05
    assert (out[3]["cm_nb_source"], out[3]["common_mode"], out[3]["n_nb_spoc"]) == ("spoc", False, 3)
    assert (out[4]["cm_nb_source"], out[4]["common_mode"]) == ("mixed", True)
    d = json.loads(out[4]["cm_detail"])
    assert len(d) == out[4]["n_neighbours"] and {x[1] for x in d} == {"spoc", "qlp"}


def test_load_cone_spoc_reads_qlp_only_where_needed(monkeypatch):
    rng = np.random.default_rng(2)
    read = []

    def fake(idx, root):
        out = {}
        for r in idx.itertuples():
            read.append((int(r.tic), r.product, int(r.sector)))
            out.setdefault(SPOC if r.product == "spoc" else QLP, []).append(_sector(rng, int(r.sector)))
        return out
    monkeypatch.setattr(bc, "load_star", fake)
    # stars 1-4 share SPOC sector 1; star 1 also has a QLP-only sector 2; stars 5 and 6 are QLP only
    idx = pd.DataFrame([(1, "spoc", 1), (2, "spoc", 1), (3, "spoc", 1), (4, "spoc", 1), (1, "qlp", 2),
                        (5, "qlp", 1), (5, "qlp", 2), (6, "qlp", 1)], columns=["tic", "product", "sector"])
    lcs = bc.load_cone_spoc([1, 2, 3, 4], _stars(7), idx, None, dict(min_spoc_nb=3))
    assert {p for _, p, _ in read} == {"spoc"} and lcs[5] == {} and lcs[7] == {}
    read.clear()
    lcs = bc.load_cone_spoc([1, 2, 3, 4], _stars(7), idx, None, dict(min_spoc_nb=4))
    assert sorted(x for x in read if x[1] == "qlp") == [(5, "qlp", 1), (6, "qlp", 1)]  # only the needed sector
    assert QLP not in lcs[1]


def test_spoc_stars_uses_v31_classes_and_spoc_coverage():
    stars = _stars(3)
    idx = pd.DataFrame([(1, "spoc", 5), (1, "qlp", 5), (1, "qlp", 60), (2, "qlp", 5), (3, "spoc", 5), (3, "spoc", 60)],
                       columns=["tic", "product", "sector"])
    cl = pd.DataFrame(dict(tic=[1, 2, 3], catalog_class=["variable", "quiet", "quiet"], catalog_reasons=["x", "", ""]))
    s = bc.spoc_stars(stars, idx, cl).set_index("tic")
    assert list(s.index) == [1, 3]
    assert s.catalog_class[1] == "variable" and s.cov_stratum[1] == "single_sector" and s.cov_stratum_any[1] == "multiyear"
    assert s.cov_stratum[3] == "multiyear"
    with pytest.raises(ValueError):
        bc.spoc_stars(stars, idx, cl.iloc[:1])


def test_topup_candidates_and_sizes():
    import spoc_list as sl
    c = pd.DataFrame(dict(tic=[1, 2, 3, 4, 5], ra=0.0, dec=0.0, Tmag=11.0, Teff=5000.0, cone=1, cell="c",
                          catalog_class=["quiet", "quiet", "variable", "contaminated_neighbour", "quiet"], catalog_reasons="",
                          n_spoc=[4, 5, 6, 13, 2],
                          sectors_spoc=[json.dumps(x) for x in ([1, 2, 3, 60], [1] * 5, [1] * 6, list(range(14, 27)), [1, 2])]))
    t = sl.topup_candidates(c, drawn=[2], min_sectors=4)
    assert list(t.tic) == [4, 1]  # most sectors first; drawn, variable and short stars left out
    assert t.set_index("tic").mb[1] == round(3 * sl.FILE_MB[1800] + sl.FILE_MB[200], 2)
    s = sl.size_table(t, cuts=(4, 13)).set_index("min_spoc_sectors")
    assert list(s.stars) == [2, 1] and s.files[4] == 17


def test_add_pool_caps_common_mode_and_keeps_weight():
    import spoc_list as sl
    f = pd.DataFrame(dict(cov_stratum="multiyear", restore_weight=1.0,
                          lc_class=["quiet"] * 10 + ["systematic_common_mode"] * 10 + ["variable"] * 5))
    p = sl.add_pool(f, weight="restore_weight")
    assert p.passed.sum() == 20 and p.in_pool.sum() == 15 and p.in_pool[:10].all() and not p.in_pool[20:].any()
    assert p.pool_weight[p.in_pool].mean() == pytest.approx(1.0) and (p.pool_weight[~p.in_pool] == 0).all()


def test_check_not_validation_refuses():
    import spoc_list as sl
    v = pd.read_csv(sl.REPO / "datasets" / "tess_validation_v1.csv", usecols=["tic"]).tic
    with pytest.raises(ValueError):
        sl.check_not_validation([int(v.iloc[0])])


# --- the 30% rule and the top-up (Rae, 2026-12-21) ---------------------------------------------------------------
def _segs(rng, n, with_signal, period=1.7, amp=2e-3):
    return [_sector(rng, k, *((period, amp) if k < with_signal else ()))[1:3] for k in range(n)]


def test_min_frac_needs_the_period_in_enough_sectors():
    import noise_pool as npl
    rng = np.random.default_rng(3)
    few, many = _segs(rng, 10, 2), _segs(rng, 10, 4)
    assert npl.persistent_periodicity(few)["persistent"]
    assert not npl.persistent_periodicity(few, min_frac=0.3)["persistent"]
    r = npl.persistent_periodicity(many, min_frac=0.3)
    assert r["persistent"] and abs(r["P_persist"] / 1.7 - 1) < 0.05 and r["n_seg_above"] >= 3


def test_min_frac_finds_a_weaker_period_behind_a_strong_two_sector_one():
    """The saved n_seg_above of the any-two rule cannot show this: its best period is in 2 of 10 sectors only."""
    import noise_pool as npl
    rng = np.random.default_rng(4)
    segs = []
    for k, (t, y) in enumerate(_segs(rng, 10, 10, period=1.7, amp=1e-3)):
        segs.append((t, y + (6e-3 * np.sin(2 * np.pi * t / 0.43) if k < 2 else 0)))
    old = npl.persistent_periodicity(segs)
    assert abs(old["P_persist"] / 0.43 - 1) < 0.05
    new = npl.persistent_periodicity(segs, min_frac=0.3)
    assert new["persistent"] and abs(new["P_persist"] / 1.7 - 1) < 0.05


def test_min_frac_changes_nothing_up_to_six_segments():
    import noise_pool as npl
    rng = np.random.default_rng(5)
    for n in (2, 3, 6):
        s = _segs(rng, n, 1)
        assert npl.persistent_periodicity(s) == npl.persistent_periodicity(s, min_frac=0.3)


def test_v2_options_need_spoc_mode():
    for extra in (["--topup"], ["--persist-min-frac", "0.3"]):
        with pytest.raises(SystemExit):
            bc.main(["--all", *extra])


def test_sap_sharing_uses_neighbour_sap_flux():
    rng = np.random.default_rng(6)
    sig = dict(period=6.8, amp=5e-3)
    lcs = {2: {SPOC: [_sector(rng, 1)], SPOC_SAP: [_sector(rng, 1, **sig), _sector(rng, 2, **sig)]},
           3: {SPOC: [_sector(rng, 1)], SPOC_SAP: [_sector(rng, 1, **sig)]}}
    nbs = [(-1, 0.1, t, lcs[t][SPOC]) for t in (2, 3)]
    r = bc.sap_sharing(nbs, lcs, dict(persistent=True, P_persist=6.8, P_ref=1.0), PARS)
    assert r["sap_common_mode"] and r["sap_n_neighbours"] == 2  # star 2's sector 2 is not shared
    assert not bc.sap_sharing(nbs, lcs, dict(persistent=True, P_persist=0.61, P_ref=1.0), PARS)["sap_common_mode"]


def test_topup_plan_takes_light_curves_only_and_stops_at_the_limit(tmp_path):
    import spoc_topup as st
    u = "mast:HLSP/tess-spoc/s00{0}/target/hlsp_tess-spoc_tess_phot_1-s00{0}_tess_v1_{1}.fits"
    p = pd.DataFrame(dict(tic=[1, 1, 1, 2], provenance=["TESS-SPOC", "TESS-SPOC", "QLP", "TESS-SPOC"], sector=[60, 69, 60, 60],
                          dataURL=[u.format(60, "lc"), u.format(69, "dvt"), "mast:HLSP/qlp/x_llc.fits", u.format(61, "lc")]))
    plan, n_bad = st.plan(p, [1])
    assert (len(plan), n_bad, list(plan.sector)) == (1, 1, [60])
    f = st.capped(lambda uri, dest: dest.write_bytes(b"x" * 10), max_bytes=15)
    f("a", tmp_path / "a")
    f("b", tmp_path / "b")
    with pytest.raises(SystemExit):
        f("c", tmp_path / "c")


def test_topup_star_is_not_its_own_neighbour():
    import spoc_topup as st
    p = pd.DataFrame(dict(tic=[1, 1, 2], source=["gaia", "gaia", "vsx"],
                          nb_id=["5796809783378203392", "5796809783370000000", "V1 Ori"]))
    stars = pd.DataFrame(dict(tic=[1, 2], gaia_dr3=[5796809783378203392.0, np.nan]))
    assert list(st.drop_self_pairs(p, stars).nb_id) == ["5796809783370000000", "V1 Ori"]


def test_dropped_stars_stay_in_the_table_but_do_not_pass():
    import spoc_list as sl
    f = pd.DataFrame(dict(cov_stratum="multiyear", sky_weight=2.0, lc_class=["quiet"] * 4, drop_reason=[None, None, sl.DROP_QLP, None]))
    p = sl.add_pool(f)
    assert len(p) == 4 and list(p.passed) == [True, True, False, True] and list(p.in_pool) == list(p.passed)
    assert p.pool_weight[2] == 0


def test_sky_weights_add_up_to_the_catalogue():
    """4+ sectors: every eligible star is listed, so the cone weight. Fewer: the draw's weight, scaled to the eligible total."""
    import spoc_list as sl
    c = pd.DataFrame(dict(tic=range(1, 9), weight=[10.0] * 4 + [30.0] * 4, n_spoc=[1, 1, 5, 5, 1, 1, 6, 6],
                          catalog_class=["quiet"] * 7 + ["variable"]))
    # P102 drew 1, 3 (cone weight 10) and 5, 7 (30); restore weights have mean 1 and reproduce the 4:9 population
    rw = pd.Series({1: 40.0, 3: 40.0, 5: 45.0, 7: 45.0}) / 42.5
    tics = [1, 3, 4, 5, 7]
    w = sl.sky_weights(tics, (rw.reindex(tics).values, rw.sum()), c)
    assert list(w[1:3]) == [10.0, 10.0] and w[4] == 30.0
    assert w[0] == pytest.approx(130 * 40 / 170) and np.isfinite(w).all()


def test_added_stars_do_not_move_the_noise_reference():
    rng = np.random.default_rng(3)
    mag = rng.uniform(8, 14, 300)
    rms = 1e-4 * 10 ** (0.2 * (mag - 8)) * rng.lognormal(0, 0.1, 300)
    alone = npl.excess_rms(rms, mag)
    more_mag = rng.uniform(8, 14, 300)
    more = 0.5e-4 * 10 ** (0.2 * (more_mag - 8))
    both, m = np.r_[rms, more], np.r_[mag, more_mag]
    is_ref = np.arange(600) < 300
    assert np.array_equal(npl.excess_rms(both, m, fit_on=is_ref)[:300], alone)
    assert not np.allclose(npl.excess_rms(both, m)[:300], alone)
    assert np.allclose(npl.excess_rms(both, m, fit_on=is_ref)[300:], 0.5, atol=0.05)


def test_qlp_drop_reason_depends_on_the_test_and_the_qlp_class():
    import spoc_list as sl
    test = pd.Series(["found", "found", "not_found", "no_qlp_on_disk", None])
    cls = pd.Series(["periodic_low_amplitude", "variable", "variable", None, None])
    got = sl.qlp_drop_reason(test, cls)
    assert list(got[:2]) == ["qlp_period_in_spoc", "qlp_variable_period_in_spoc"]
    assert got[2:].isna().all()


def test_eclipsing_binary_dropped_by_hand_is_not_in_the_list():
    import spoc_list as sl
    d = pd.read_csv(sl.LIST_OUT, low_memory=False).set_index("tic")
    for tic, why in sl.DROP_BY_HAND.items():
        assert d.drop_reason[tic] == why and not d.passed[tic] and not d.in_pool[tic] and d.pool_weight[tic] == 0
