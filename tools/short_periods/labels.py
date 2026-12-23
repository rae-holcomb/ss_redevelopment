"""Cause of every short period from the saved tests, the limits set on the development stars, and what each way of handling them gains and loses (P164; PROTOCOL.md).

Usage: python tools/short_periods/labels.py <report data folder>    -> per_star.csv, giants.csv, handling.csv, real_fast.csv, headline.json there
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "claude_files"))
import determinism  # noqa: E402

determinism.pin_blas_threads()
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ORDER = ["Kepler EB", "Gaia DR3", "ZTF", "VSX"]  # best epoch first
FAR = 80.0  # arcsec: roughly where an aperture ends and the background pixels begin
PIX = 21.0


def timing(e: pd.DataFrame) -> pd.DataFrame:
    """Per star: mean lateness of the dips in cycles, and how well the sectors agree, from the best catalogue."""
    out = []
    for i, g in e.groupby("star_id"):
        name = next(n for n in ORDER if (g.catalogue == n).any())
        g = g[g.catalogue.eq(name)]
        if name == "VSX":
            g = g[g.P_orb.eq(g.P_orb.iloc[0])]
        z = (g.wave_sigma * np.exp(2j * np.pi * g.late)).sum() / g.wave_sigma.sum()
        out.append(dict(star_id=i, epoch_from=name, late=float(np.angle(z) / 2 / np.pi), sectors_agree=float(abs(z))))
    return pd.DataFrame(out)


def label(r) -> tuple:
    """(cause, grade, tests that count) of one star; rules in PROTOCOL.md with its amendments."""
    if r.right is True:
        return "rotation", "published period", ""
    tests = []
    if isinstance(r.neighbour, str):
        tests.append("same period as a neighbour" if r.match_by == "period" else "same further frequency as a neighbour")
        sense = 0.0 if r.sep <= FAR else 0.5
        if np.isfinite(r.late) and r.sectors_agree > 0.8 and abs((r.late - sense + 0.5) % 1 - 0.5) <= 0.1:
            tests.append("dips on time" if sense == 0 else "upside down, on time")
    if r.off_sigma > 4 and r.dist > PIX / 2:
        tests.append("light off the star")
    if r.in_kepler == "gone":
        tests.append("gone in Kepler")
    if r.bkg_share > 0.5 and r.bkg_share / r.bkg_share_err > 4 and r.bkg_share < 3:
        tests.append("made by the background correction")
    systematic = abs(r.bkg_share / r.bkg_share_err) > 4 and abs(r.bkg_share) >= 3  # a much larger wave in the background than in the star
    if systematic:
        return ("unknown", "tests disagree", "; ".join(tests + ["follows the background"])) if tests else ("systematic", "likely", "follows the background")
    if tests:
        return "neighbour", "shown" if len(tests) > 1 else "likely", "; ".join(tests)
    if isinstance(r.published_as, str):
        return "second star's rotation" if r.published_as.startswith("second") else "published period in doubt", "likely", r.published_as
    if r.R_tic > 5:
        return "pulsation", "hint only", "red giant"
    return "unknown", "", ""


# K2 tables, read on 2026-12-23 through VizieR: Douglas et al. 2019 table 3 (Prot1, Prot2, ProtP, adopted P), Rebull et al. 2016b table 2 (Prot, Per2)
PUBLISHED = {"TIC436640602": "second period of Douglas et al. 2019 (0.43 d beside 7.49 d)", "TIC440694910": "second period of Rebull et al. 2016 (0.3702 d beside 0.4722 d)",
             "TIC456892137": "K2 period of Douglas et al. 2019 (0.90 d); the adopted 8.8 d is an older ground-based one"}


def middle(wrong, right) -> tuple:
    """(limit, wrong caught, right caught) for "below the limit is suspicious": most wrong ones with at most one right one; the middle (log) of the widest range that does so."""
    v = np.sort(np.r_[wrong, right])
    best = []
    for a, b in zip(v[:-1], v[1:]):
        m = np.sqrt(a * b)
        w, r = int((wrong < m).sum()), int((right < m).sum())
        if r <= 1:
            best.append((w, -r, b / a, m))
    w, r, _, m = max(best)
    return float(m), w, -r


def table() -> pd.DataFrame:
    s = pd.read_csv(RUN / "stars.csv")
    s["right"] = s.right.map({True: True, False: False, "True": True, "False": False})
    for f in ("measures", "gaia"):
        s = s.merge(pd.read_csv(RUN / f"{f}.csv"), on="star_id", validate="1:1")
    s = s.merge(timing(pd.read_csv(RUN / "eclipse_times.csv")), on="star_id", how="left")
    s = s.merge(pd.read_csv(RUN / "kepler.csv")[["tic", "size_kepler", "ratio", "in_kepler"]].rename(columns=dict(ratio="kepler_over_tess")), on="tic", how="left")
    M = pd.read_csv(RUN / "matches.csv")
    M = M[~M.table.eq("TARS") & M.possible & (M.sep <= 180)]
    M["order"] = M.table.map({n: i for i, n in enumerate(ORDER)}).fillna(9)
    m = M.sort_values(["order", "sep"]).drop_duplicates("star_id").assign(match_by="period")
    # through a further frequency (amendment 3)
    V, more = pd.read_csv(RUN / "variables.csv"), []
    for r in s[~s.star_id.isin(m.star_id) & s.further.notna() & ~s.right.eq(True)].itertuples():
        v = V[(V.star_id == r.star_id) & ~V.itself & (V.sep <= 180) & (V.table != "TARS")]
        for p in [float(x.split()[0]) for x in r.further.split(";")]:
            k = v[np.abs(v.period / p - 1) < 0.002]
            if len(k):
                more.append(k.iloc[[0]].assign(match_by="further frequency", mismatch=k.period.iloc[0] / p - 1, factor=1.0))
                break
    m = pd.concat([m] + more)
    s = s.merge(m[["star_id", "name", "table", "kind", "period", "sep", "factor", "mismatch", "match_by", "G", "mag", "east", "north"]].rename(columns=dict(name="neighbour", table="neighbour_from", period="neighbour_period", G="neighbour_G", mag="neighbour_mag", east="n_east", north="n_north")), on="star_id", how="left")
    s["shift_angle"] = np.degrees(np.abs(np.angle((s.east + 1j * s.north) * np.conj(s.n_east + 1j * s.n_north))))
    o = pd.read_csv(RUN / "offsets.csv").groupby("star_id")[["east", "north"]].median()
    s["typical_shift"] = np.hypot(o.east, o.north).reindex(s.star_id).to_numpy()
    c = pd.read_csv(MAIN / "data/p102/candidates.csv.gz", usecols=["tic", "Rad", "Teff"]).drop_duplicates("tic").set_index("tic")
    s["R_tic"], s["T_tic"] = c.Rad.reindex(s.tic).to_numpy(), c.Teff.reindex(s.tic).to_numpy()
    s["P_giant"] = expected(s.R_tic, s.T_tic)
    s["published_as"] = s.star_id.map(PUBLISHED)
    s[["cause", "grade", "tests"]] = [label(r) for r in s.itertuples()]
    return s


def expected(R, T, M=1.2):
    """Period (d) of strongest oscillation of a giant: nu_max = 3090 microHz M / R^2 / sqrt(T / 5777)."""
    return np.where(np.asarray(R) > 5, 1e6 / (3090 * M / np.asarray(R) ** 2 / np.sqrt(np.asarray(T) / 5777)) / 86400, np.nan)


def giants() -> pd.DataFrame:
    """Every quiet star that the rule gives a period, training and set-aside, with its size."""
    w = S.scored("train")["wide"]
    a = S.tf.report(w[w.index.str.endswith("_s0")], S.LIMITS)
    st = S.tf.tr.table("sap")[1].set_index("star_id")
    q = pd.read_csv(MAIN / "runs/p151/quiet_set_aside_periods.csv")
    d = pd.concat([pd.DataFrame(dict(tic=st.noise_tic.reindex(a.index).astype(int), P=a.period, pool="training")), pd.DataFrame(dict(tic=q.star_id.str[3:].astype(int), P=q["agree or strong"], pool="set aside"))], ignore_index=True)
    c = pd.read_csv(MAIN / "data/p102/candidates.csv.gz", usecols=["tic", "Rad", "Teff", "Tmag", "lumclass"]).drop_duplicates("tic").set_index("tic")
    d = d.join(c, on="tic")
    d["giant"] = d.Rad > 5
    d["P_giant"] = expected(d.Rad, d.Teff)
    return d


def real_fast(limit: float) -> pd.DataFrame:
    """Published wave sizes (5-95% range, %) of stars with periods below 1 d in the general field: how many would the limit call suspicious?"""
    m = pd.read_csv(MAIN / "data/p140/catalog_cache/7763b4eb3fad5eb1.csv")[["KIC", "Teff", "Prot", "Rper"]]
    a, b = pd.read_csv(MAIN / "data/p140/catalog_cache/d6c032f0fef5a6fe.csv"), pd.read_csv(MAIN / "data/p140/catalog_cache/55ee1e18e9af58c2.csv")
    f = pd.concat([a[["KIC", "flag1"]], b[["KIC", "Fl1"]].rename(columns=dict(Fl1="flag1"))]).drop_duplicates("KIC").set_index("KIC").flag1
    m["binary_or_pulsator"] = pd.to_numeric(f.reindex(m.KIC), errors="coerce").fillna(0).ne(0).to_numpy()
    m["listed"] = m.KIC.isin(f.index)
    t = pd.read_csv(MAIN / "data/p107/tars_table_2.csv.zip", usecols=["adopted_period", "median_amplitude", "teff"])
    out = []
    for name, x, size in (("Kepler, McQuillan 2014", m, m.Rper / 1e4), ("Kepler, also in Santos, not flagged as binary or pulsator", m[m.listed & ~m.binary_or_pulsator], m.Rper / 1e4), ("TESS, TARS", t.rename(columns=dict(adopted_period="Prot", teff="Teff")), 1.975 * t.median_amplitude)):
        for cool, k in (("all", x.Prot < 1), ("cooler than 5500 K", (x.Prot < 1) & (x.Teff < 5500)), ("5500 K and hotter", (x.Prot < 1) & (x.Teff >= 5500))):
            y = size.reindex(x.index)[k].dropna()
            out.append(dict(catalogue=name, stars=cool, n=len(y), median_size_pct=y.median(), share_below_limit=float((y < 100 * limit).mean())))
    return pd.DataFrame(out)


def main(out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    s = table()
    k, dev = s["sample"].eq("known"), s["set"].eq("dev")
    wrong, right = s.right.eq(False), s.right.eq(True)
    size, nw, nr = middle(s.size_pdcsap[dev & wrong].to_numpy(), s.size_pdcsap[dev & right].to_numpy())
    missed = dev & wrong & (s.size_pdcsap >= size)
    # shift: suspicious above the limit; the middle between the right development stars and the missed wrong ones
    top = float(s.typical_shift[dev & right].max())
    shift = float(np.sqrt(top * s.typical_shift[missed].min())) if missed.any() and s.typical_shift[missed].min() > top else np.nan
    s["small"], s["shifted"] = s.size_pdcsap < size, s.typical_shift > shift
    s["suspicious"] = s.small | s.shifted
    look = pd.read_csv(RUN / "second_look.csv")
    for v in ("drop", "clean"):
        x = look[look.version.eq(v)].set_index("star_id")
        s[f"P_second_{v}"], s[f"outcome_second_{v}"] = x.P_second.reindex(s.star_id).to_numpy(), x.outcome_second.reindex(s.star_id).to_numpy()
    cols = ["star_id", "tic", "sample", "set", "field", "source", "right", "P", "P_fit", "P_known", "agreement", "cause", "grade", "tests", "size_pdcsap", "size_sap", "size_known_pdcsap", "typical_shift", "small", "shifted", "suspicious", "steady", "steady_by_chance", "h2", "n_further", "further",
            "east", "north", "dist", "dist_err", "off_sigma", "bkg_share", "bkg_share_err", "neighbour", "neighbour_from", "kind", "neighbour_period", "factor", "mismatch", "match_by", "sep", "neighbour_G", "n_east", "n_north", "shift_angle", "epoch_from", "late", "sectors_agree", "in_kepler", "kepler_over_tess",
            "published_as", "P_second_drop", "outcome_second_drop", "P_second_clean", "outcome_second_clean", "Tmag", "G", "bp_rp", "M_G", "ruwe", "nss", "teff_gaia", "contratio", "R_tic", "P_giant", "n_used"]
    s.sort_values(["sample", "right", "set", "P"])[cols].to_csv(out / "per_star.csv", index=False, float_format="%.6g")

    g = giants()
    g.dropna(subset=["P"]).sort_values("P").to_csv(out / "giants.csv", index=False, float_format="%.6g")
    fast = real_fast(size)
    fast.to_csv(out / "real_fast.csv", index=False, float_format="%.4g")

    # ways to handle them: all reported periods of the rule, right and wrong
    rows = []
    for w in ("dev", "judge"):
        r = S.scored(w)["wide"]
        a = S.tf.report(r, S.LIMITS)
        R0, W0 = int(a.outcome.isin(["correct", "diffrot"]).sum()), int(a.period.notna().sum() - a.outcome.isin(["correct", "diffrot"]).sum())
        x = s[k & s["set"].eq(w)]
        f = x[x.suspicious]
        fr, fw = int(f.right.eq(True).sum()), int(f.right.eq(False).sum())
        rows.append(dict(set=w, way="as now", right=R0, wrong=W0, flagged_right=int(x.right.eq(True).sum()), flagged_wrong=int(x.right.eq(False).sum())))
        rows.append(dict(set=w, way="better flag", right=R0, wrong=W0, flagged_right=fr, flagged_wrong=fw))
        for v in ("drop", "clean"):
            y = f[f"outcome_second_{v}"]
            good, bad = int(y.isin(["correct", "diffrot"]).sum()), int((~y.isin(["correct", "diffrot", "none"])).sum())
            rows.append(dict(set=w, way=f"second look ({v}) for suspicious ones, short period dropped", right=R0 - fr + good, wrong=W0 - fw + bad, flagged_right=0, flagged_wrong=0, found_right=good, found_wrong=bad))
    H = pd.DataFrame(rows)
    H.to_csv(out / "handling.csv", index=False)

    q = look[look["set"].isin(["quiet", "training"])]
    n = lambda c: int(c.sum())  # noqa: E731
    kep = k & s.field.eq("Kepler")
    pools = {p: (int(x.giant.sum()), len(x)) for p, x in g.groupby("pool")}
    sg = g[g.P < 1]
    head = {
        "periods below 1 d on the 570": [n(k & right), n(k)],
        "causes of the wrong ones": s[k & wrong].groupby(["field", "cause", "grade"]).size().rename("n").reset_index().to_dict("records"),
        "causes on the quiet stars": s[~k].groupby(["cause", "grade"]).size().rename("n").reset_index().to_dict("records"),
        "Kepler stars whose wave comes from a neighbour": [n(kep & s.cause.eq("neighbour")), n(kep)], "of these shown by two tests": n(kep & s.cause.eq("neighbour") & s.grade.eq("shown")),
        "gone in Kepler": [n(s.in_kepler.eq("gone")), n(s.in_kepler.notna())], "Kepler over TESS, largest and median": [float(s.kepler_over_tess.max()), float(s.kepler_over_tess.median())],
        "neighbour matches against chance": json.load(open(RUN / "chance.json")),
        "neighbour kinds": s[k & s.neighbour.notna() & s.cause.eq("neighbour")].groupby("factor").size().to_dict(),
        "size limit": size, "size limit catches (dev)": [nw, nr], "shift limit arcsec": shift,
        "flag, wrong and right caught": {w: dict(size_only=[n(k & s["set"].eq(w) & wrong & s.small), n(k & s["set"].eq(w) & right & s.small)], both=[n(k & s["set"].eq(w) & wrong & s.suspicious), n(k & s["set"].eq(w) & right & s.suspicious)], of=[n(k & s["set"].eq(w) & wrong), n(k & s["set"].eq(w) & right)]) for w in ("dev", "judge")},
        "catalogue match within 0.2%, wrong and right": {w: [n(k & s["set"].eq(w) & wrong & s.match_by.eq("period") & s.mismatch.abs().le(0.002)), n(k & s["set"].eq(w) & right & s.match_by.eq("period") & s.mismatch.abs().le(0.002))] for w in ("dev", "judge")},
        "quiet stars caught": [n(~k & s.suspicious), n(~k)],
        "largest shift of a right star, arcsec (all, mean position)": float(s.dist[right].max()), "largest background share among right ones": float(s.bkg_share[right].abs().max()),
        "known rotation among the candidates of the wrong ones": None,
        "second look on quiet stars, new false periods": {v: [n(q.version.eq(v) & q.P_second.notna()), n(q.version.eq(v))] for v in ("drop", "clean")},
        "giants among quiet stars": pools, "giants among quiet stars with a period below 1 d": [int(sg.giant.sum()), len(sg)],
        "giants with a longer false period": [int((g.giant & (g.P >= 1)).sum()), int((g.P >= 1).sum())],
        "giants within a factor 2 of the expected period": [int((sg.giant & ((sg.P / sg.P_giant).between(0.5, 2))).sum()), int(sg.giant.sum())],
    }
    c = []
    for w in ("dev", "judge"):
        m = S.scored(w)["measured"]
        ids = s.star_id[k & wrong & s["set"].eq(w)]
        c += [int(m[(m.star_id == i)].outcome.isin(["correct", "diffrot"]).any()) for i in ids]
    head["known rotation among the candidates of the wrong ones"] = [sum(c), len(c)]
    json.dump(head, open(out / "headline.json", "w"), indent=1)
    print(json.dumps(head, indent=1))
    print(H.to_string(), "\n", fast.to_string())
    print(s[~s.right.eq(True)].sort_values(["sample", "set", "P"])[["star_id", "set", "field", "P_fit", "cause", "grade", "tests", "size_pdcsap", "typical_shift", "suspicious", "sep", "mismatch", "late", "shift_angle", "P_giant"]].round(4).to_string())
    print(s[right][["star_id", "typical_shift", "suspicious"]].sort_values("typical_shift").tail(4).to_string())


if __name__ == "__main__":
    import sp_stars as S  # here, not above: it loads modules called "train" and "pilot", which other tools also have

    RUN, MAIN = S.RUN, S.MAIN
    main(Path(sys.argv[1]))
