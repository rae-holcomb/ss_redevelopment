"""Tables of the second-signal report from runs/p174 (main checkout): copies the results and adds the graded summary."""
import shutil
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools" / "two_signals"))
import search as s  # noqa: E402
from rates import rate  # noqa: E402

R, D = s.RUN, HERE / "data"


def main():
    D.mkdir(exist_ok=True)
    for f in ("rates.csv", "false_alarms.csv", "limit.json", "grades.csv", "hints.csv", "kepler_check.csv", "kepler_chance.csv", "k2_recovery.csv", "k2_lookup.csv", "neighbours.csv"):
        shutil.copy(R / f, D / f)
    for f in ("rates.csv", "false_alarms.csv"):
        shutil.copy(R / "first_rules" / f, D / f"first_rules_{f}")
    c = ["tic", "source", "set", "pdcsap_p1", "pdcsap_p1_visible", "pdcsap_separate", "pdcsap_p2_separate", "pdcsap_S_separate", "pdcsap_amp1", "pdcsap_amp2_separate"]
    pd.read_csv(R / "first_rules" / "known_rotators.csv")[c].to_csv(D / "first_rules_known_rotators.csv", index=False)
    k = pd.read_csv(R / "known_rotators.csv")
    k[c].to_csv(D / "known_rotators.csv", index=False)
    h, g = pd.read_csv(R / "hints.csv"), pd.read_csv(R / "grades.csv")
    g = g[(g.flux == "pdcsap") & g.set.isin(["fresh_dev", "kepler195"])]
    named = set(h.tic[h.gaia_hint | h.neighbour_hint])
    m = k[k.pdcsap_n >= 2].merge(g[["tic", "isolation", "clear"]], on="tic", how="left")
    m["clear"] = m.clear.eq(True)
    m["any"] = m.pdcsap_separate.eq(True)
    m["named"] = m.tic.isin(named)
    rows = []
    for lab, q in (("all", m), ("Kepler field", m[m.source == "Kepler"]), ("clusters", m[m.source != "Kepler"]), ("main period visible", m[m.pdcsap_p1_visible == True])):  # noqa: E712
        for what, z in (("every case", q["any"]), ("clear", q.clear), ("clear, neighbour named", q.clear & q.named), ("clear, no neighbour named", q.clear & ~q.named)):
            rows.append(dict(stars=lab) | rate(what, z.sum(), len(q)))
    t = pd.DataFrame(rows)
    t.to_csv(D / "summary.csv", index=False, float_format="%.4g")
    print(t.round(4).to_string(index=False))
    z = m[m.clear].assign(period_ratio=lambda x: x.pdcsap_p2_separate / x.pdcsap_p1, strength_ratio=lambda x: x.pdcsap_amp2_separate / x.pdcsap_amp1)
    z[["tic", "source", "pdcsap_p1", "pdcsap_p1_visible", "pdcsap_p2_separate", "isolation", "named", "period_ratio", "strength_ratio"]].to_csv(D / "clear_cases.csv", index=False, float_format="%.4g")
    print(z[~z.named][["tic", "source", "pdcsap_p1", "pdcsap_p1_visible", "pdcsap_p2_separate", "isolation", "period_ratio", "strength_ratio"]].round(3).to_string(index=False))
    print("Kepler stars among all cases", (h.source == "Kepler").sum(), "of", len(h), "| unnamed clear Kepler", (z[~z.named].source == "Kepler").sum())

    q = pd.read_csv(R / "kepler_check.csv")
    a = pd.read_csv(R / "grades.csv")
    q["clear"] = [bool(a[(a.tic == t) & (a.flux == f)].clear.any()) for t, f in zip(q.tic, q.flux)]
    q["named"] = q.tic.isin(named)
    q.to_csv(D / "kepler_check.csv", index=False, float_format="%.6g")
    print(pd.crosstab([q.flux, q.clear, q.named], q.verdict))
    print("on the star itself, at most:", rate("Kepler field, stays", 0, int((m.source == "Kepler").sum())))
    ctl = q[q.isolation1_kepler.notna()]
    print("control: main period present in", (ctl.isolation1_kepler >= 3).sum(), "of", len(ctl), "| median amplitude ratio", round((ctl.amp1_kepler / ctl.amp1_tess).median(), 2))

    k2 = pd.read_csv(R / "k2_recovery.csv").query("flux == 'pdcsap'")
    rows = [rate(lab, int(q.found.sum()), len(q)) | dict(present=int(q.present.sum()), another_period=int(q.other.sum()), clear=int((q.found & q.clear).sum()))
            for lab, q in (("like the rotators", k2[k2.like_rotators]), ("Tmag below 13.5", k2[k2.Tmag < 13.5]), ("fainter", k2[k2.Tmag >= 13.5]), ("all", k2))]
    pd.DataFrame(rows).to_csv(D / "k2_summary.csv", index=False, float_format="%.4g")
    print(pd.DataFrame(rows).round(3).to_string())


if __name__ == "__main__":
    main()
