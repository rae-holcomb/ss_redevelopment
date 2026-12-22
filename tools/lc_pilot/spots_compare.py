"""P124: combine the answers, count outcomes and apply the choice rule fixed in PROTOCOL.md. Writes data/options.csv.gz, counts.csv, differences.csv, false.csv."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.append(str(Path(__file__).resolve().parents[2] / "claude_files"))
import pick_unpopular as K  # noqa: E402

D = Path(__file__).resolve().parents[2] / "reports" / "2026-12-22_p124-evolving-spots" / "data"
KEY = ["kind", "tic", "period", "life", "pattern", "amp"]
OPTIONS = {"current": (("NP",), None), "both current": (("NP", "PO"), "strongest"), "A": (("A",), None), "A + B": (("A", "B"), "strongest"),
           "triple": (("NP", "PO", "C"), "vote"), "A + D": (("A", "D"), "strongest"), "reference": (("ref",), None), "reference, levels kept": (("ref_levels",), None)}
SHEAR, LATS = 0.2, (10.0, 40.0)


def options(a: pd.DataFrame) -> pd.DataFrame:
    """One row per signal and option. ``result``: success (correct, or within the spots' latitude band), alias (half or double), wrong, none, false."""
    import evaluation as ev
    a = a.assign(life=a.life.fillna(-1))
    w = a.set_index([*KEY, "setting"])[["found", "contrast"]].unstack("setting")
    ix = w.index.to_frame(index=False)
    out = []
    for name, (v, rule) in OPTIONS.items():
        F, Q = w["found"][list(v)].to_numpy(), w["contrast"][list(v)].to_numpy()
        p = np.array([K.combine(list(zip(f, q)), rule) for f, q in zip(F, Q)]) if rule else F[:, 0]
        o = []
        for x, P, kind in zip(p, ix.period, ix.kind):
            if P == 0:
                o.append("none" if np.isnan(x) else "false")
            else:
                c = ev.classify_period(None if np.isnan(x) else x, P, period_range=ev.active_band_period_range(P, SHEAR, *LATS) if kind == "spots" else None)
                o.append({"correct": "success", "diffrot": "success", "half": "alias", "double": "alias"}.get(c, c))
        out.append(ix.assign(option=name, found=p, result=o))
    return pd.concat(out, ignore_index=True)


def diff(o: pd.DataFrame, a: str, b: str, n: int = 4000) -> dict:
    """Success and reported-but-not-success (alias + wrong) of option a minus b, in % of the signals; 95% range from resampling stars."""
    r = {}
    for tag, hit in (("success", ("success",)), ("not_right", ("alias", "wrong"))):
        g = o.result.isin(hit).groupby([o.option, o.tic]).mean().unstack() * 100
        d = (g.loc[a] - g.loc[b]).to_numpy()
        draws = np.random.default_rng(0).integers(0, d.size, (n, d.size))
        r |= {tag: d.mean(), f"{tag}_lo": np.percentile(d[draws].mean(1), 2.5), f"{tag}_hi": np.percentile(d[draws].mean(1), 97.5)}
    return r


def choose(slow: pd.DataFrame, fast: pd.DataFrame) -> tuple:
    """The rule of PROTOCOL.md. Start from A + B; change only if another option is clearly better."""
    def safe(x):                                                         # 1 and 3 d: not clearly fewer successes than the current version
        return diff(fast, x, "current")["success_hi"] >= 0
    why, pick = [], "A + B"
    ab = diff(slow, "A + B", "current")
    if not (ab["success_lo"] > 0 and safe("A + B")):
        pick = "current"
        why.append("A + B is not clearly better than the current version on spots, or loses fast rotators")
    better = []
    for x in ("triple", "A + D"):
        d = diff(slow, x, pick)
        if d["success_lo"] > 0 and d["not_right_lo"] <= 0 and safe(x):
            better.append((d["success"], x))
    if better:
        pick = max(better)[1]
        why.append(f"{pick} is clearly better")
    return pick, why


def main() -> None:
    split = pd.read_csv(K.D / "split.csv").set_index("tic").part
    a = pd.concat([pd.read_csv(D / "spots_answers.csv.gz"), pd.read_csv(D / "sinusoids_answers.csv").query("kind != 'none'")])
    o = options(a)
    o["part"] = o.tic.map(split)
    o.to_csv(D / "options.csv.gz", index=False, float_format="%.5g")
    s = o[o.kind != "none"]
    c = s.groupby(["kind", "part", "option", "period", "life", "amp"]).result.value_counts().unstack(fill_value=0)
    c.reset_index().to_csv(D / "counts.csv", index=False)
    f = o[o.kind == "none"]
    f.groupby("option").result.value_counts().unstack(fill_value=0).to_csv(D / "false.csv")
    f[f.result == "false"].to_csv(D / "false_list.csv", index=False)
    sp = s[s.kind == "spots"]
    slow, fast = sp[sp.period >= 7], sp[sp.period < 7]
    rows = []
    pairs = [("A + B", "current"), ("both current", "current"), ("A", "current"), ("triple", "current"), ("A + D", "current"), ("triple", "A + B"), ("A + D", "A + B"), ("A + D", "triple"),
             ("reference", "A + B")]
    for tag, t in (("spots 7-30 d", slow), ("spots 1-3 d", fast), ("spots 7-30 d, tuning stars", slow[slow.part == "tune"]), ("spots 7-30 d, held-out stars", slow[slow.part == "judge"]),
                   *((f"spots 7-30 d, lifetime {x:g}", slow[slow.life == x]) for x in sorted(slow.life.unique())), ("sinusoids 7-30 d", s[(s.kind == "sinusoid") & (s.period >= 7)])):
        rows += [dict(signals=tag, option=x, minus=y, **diff(t, x, y)) for x, y in pairs]
    pd.DataFrame(rows).to_csv(D / "differences.csv", index=False, float_format="%.4g")
    pick, why = choose(slow, fast)
    (D / "choice.txt").write_text(f"{pick}: {'; '.join(why) or 'no other option is clearly better'}\n")
    print((D / "choice.txt").read_text())


if __name__ == "__main__":
    main()
