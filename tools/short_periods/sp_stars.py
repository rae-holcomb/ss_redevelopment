"""The periods below 1 d that the working TESS method reports, rebuilt from its saved scores (P164; plan in PROTOCOL.md).

Usage: python tools/short_periods/sp_stars.py    -> runs/p164/stars.csv (main checkout)
"""
import json
import pickle
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "own_ranker"))
import two_flux as tf  # noqa: E402  pins BLAS threads before numpy
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

MAIN = tf.tm.pl.MAIN
RUN = MAIN / "runs" / "p164"
LIMITS = json.loads(tf.tm.FROZEN.read_text())["rule_limits"]["main"]


def scored(which: str) -> dict:
    """Saved scores with the ranks among quiet stars computed anew: the ones in the files are off by one (saved before P151's own fix)."""
    r, t = (pickle.load(open(MAIN / f"runs/p151/scored_{w}.pkl", "rb")) for w in (which, "train"))
    q = t["wide"][t["wide"].index.str.endswith("_s0")]
    for fl in tf.FL:
        r["wide"][f"{fl}_q"] = tf.quiet_rank(r["wide"][f"{fl}_conf"], q[f"{fl}_conf"])
    return r


def known() -> pd.DataFrame:
    """Every reported period below 1 d on the 570 fresh rotators. P: reported; P_known: published."""
    out = []
    for w in ("dev", "judge"):
        r = scored(w)
        a = tf.report(r["wide"], LIMITS).rename(columns=dict(period="P"))
        s = r["stars"].assign(star_id="TIC" + r["stars"].tic.astype(str)).set_index("star_id").rename(columns=dict(period="P_known", period_2="P_known_2"))
        assert a.index.equals(r["wide"].index) and set(a.index) == set(s.index)
        out.append(a[a.below_1d].join(s).join(r["wide"].filter(regex="_period$|_q$|_conf$")))
    d = pd.concat(out)
    assert set(d.outcome) == {"correct", "wrong"}
    return d.assign(sample="known", right=d.outcome.eq("correct"), field=np.where(d.source.eq("Kepler"), "Kepler", "cluster"))


def quiet() -> pd.DataFrame:
    """The same for the 770 quiet stars that were never used in training."""
    q = pd.read_csv(MAIN / "runs/p151/quiet_set_aside_periods.csv").set_index("star_id")
    q = q[q["agree or strong"] < 1]
    c = pd.read_csv(MAIN / "data/p102/candidates.csv.gz", low_memory=False).drop_duplicates("tic").set_index("tic")
    tic = q.index.str[3:].astype(int)
    return pd.DataFrame(dict(P=q["agree or strong"], agreement=q.flag.replace("none", "weak"), tic=tic, Tmag=c.Tmag.reindex(tic).to_numpy(), ra=c.ra.reindex(tic).to_numpy(), dec=c.dec.reindex(tic).to_numpy(),
                             source="quiet", set="quiet", sample="quiet", field="quiet"), index=q.index)


def table() -> pd.DataFrame:
    return pd.read_csv(RUN / "stars.csv").set_index("star_id")


if __name__ == "__main__":
    d = pd.concat([known(), quiet()]).rename_axis("star_id")
    n = d[d["sample"].eq("known")]
    assert (len(n), int(n.right.sum()), int(d["sample"].eq("quiet").sum())) == (52, 28, 7), "the counts of the P151 report"
    RUN.mkdir(parents=True, exist_ok=True)
    d.drop(columns=["below_1d", "bin", "group", "maybe_factor_2"]).to_csv(RUN / "stars.csv")
    print(n.groupby(["set", "field", "right"]).size().to_string())
    print(n.groupby(["agreement", "right"]).size().to_string())
