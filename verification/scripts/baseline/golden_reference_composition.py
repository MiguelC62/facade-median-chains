"""Does the composition of the consensus bias the reference? (Golden, measured planes; 15 Oct 2026)

7 of the 10 K40 separation models use the clear sky and the 10 come from 5 lineages (golden_measured_planes.py,
LINEAGES / CLEAR_SKY_USERS), so 28 of the 40 chains share one input. A shared bias is not an outlier: the plain
median follows it. golden_measured_planes.py writes, next to MEDIAN_K40 (R0), the variants
    R1 MEDIAN_K40_LIN    one vote per lineage (median of the 20 lineage x family medians)
    R2 MEDIAN_K40_CS50   weighted median, 50 % weight on the clear-sky chains, 50 % on the others
    R3 MEDIAN_K40_DROP_* K40 median without one lineage -> composition band (min / max over the 5)
and ranks the chains against R0, R1 and R2 (consensus_test, column "reference").

Outputs (<dir>/composition/):
    reference_performance.csv   per run / resolution / surface / subset and reference: dE, rMAE (% of measured;
                                mean, min, max over years), Spearman of its ranking vs the measured ranking (mean
                                over years), share of years in which the chain it ranks first uses the clear sky,
                                and the R3 band of dE (mean over years of the min / max over the dropped lineages)
    clear_sky_sensitivity.csv   with --pair A B (default nsrdb1h nsrdb1h_nsrdbcs: McClear -> NSRDB clear sky, the
                                only change between the runs): change of dE (percentage points) of each reference
                                next to the median change of the clear-sky chains, of the other chains and of all
                                K40 chains; pull = change of the reference / median change of the clear-sky chains
                                (1: follows them fully; 0: does not move). Mean over years.
Criterion: a variant is preferred if it moves clearly less with the clear sky (pull) and does not lose on energy
(|dE|) nor on Spearman with respect to R0.

Example (from Utah_Index\\scripts\\baseline):  & $PY golden_reference_composition.py   [--albedo measured]
"""
import argparse
import glob
import re
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
LAB = {"optima_norte": "roof", "vertical_sur": "south", "vertical_este": "east", "vertical_oeste": "west",
       "vertical_norte": "north"}
K40_SEP = ["BRL", "engerer2", "starke1", "starke3", "DIRINDEX", "Paulescu1", "yang4", "yang5", "DISC", "DIRINT"]
K40_FAM = ["muneer", "perez", "hdkr", "bugler"]
CLEAR_SKY_USERS = ["engerer2", "yang4", "yang5", "starke1", "starke3", "Paulescu1", "DIRINDEX"]
REFS = {"MEDIAN_K40": "R0_K40", "MEDIAN_K40_LIN": "R1_lineage", "MEDIAN_K40_CS50": "R2_cs50"}
KEY = ["run", "resolution", "surface", "subset"]


def load(pattern, tag):
    fr = []
    for f in sorted(glob.glob(pattern)):
        if not re.fullmatch(r".*_\d{4}" + tag + r"\.csv", os.path.basename(f)):
            continue
        d = pd.read_csv(f)
        d["year"] = int(os.path.basename(f).split("_")[2][:4])
        fr.append(d)
    if not fr:
        raise SystemExit(f"no files {pattern}")
    d = pd.concat(fr)
    if "spearman" in d.columns and "reference" not in d.columns:
        d["reference"] = "MEDIAN_K40"
    d["surface"] = d["surface"].map(LAB)
    return d


def performance(r, t):
    if not r["sep"].isin(["MEDIAN_K40_LIN", "MEDIAN_K40_CS50"]).any():
        raise SystemExit("no MEDIAN_K40_LIN / CS50 rows: rerun golden_measured_planes.py (run_golden_all.ps1 -Only planes)")
    x = r[r["sep"].isin(list(REFS))]
    p = x.groupby(KEY + ["sep"]).agg(dE=("dE", "mean"), dE_min=("dE", "min"), dE_max=("dE", "max"),
                                     rMAE=("rMAE", "mean"), years=("year", "nunique")).reset_index()
    t = t.assign(first_cs=t["first_by_consensus"].str.split("_").str[0].isin(CLEAR_SKY_USERS))
    s = t.groupby(KEY + ["reference"]).agg(spearman=("spearman", "mean"), spearman_min=("spearman", "min"),
                                           first_uses_clear_sky=("first_cs", "mean")).reset_index()
    p = p.merge(s.rename(columns={"reference": "sep"}), on=KEY + ["sep"], how="left")
    dr = r[r["sep"].str.startswith("MEDIAN_K40_DROP_")]
    band = dr.groupby(KEY + ["year"])["dE"].agg(["min", "max"]).groupby(KEY).mean()
    band.columns = ["R3_band_dE_min", "R3_band_dE_max"]
    p = p.merge(band.reset_index(), on=KEY, how="left")
    p.insert(4, "reference", p.pop("sep").map(REFS))
    return p


def sensitivity(r, a, b):
    x = r[r["run"].isin([a, b])]
    if x["run"].nunique() < 2:
        return None
    w = x.pivot_table(index=["resolution", "surface", "subset", "year", "sep", "fam"], columns="run", values="dE")
    w = (w[b] - w[a]).rename("d").reset_index()
    rows = []
    for k, g in w.groupby(["resolution", "surface", "subset", "year"]):
        ch = g[g["sep"].isin(K40_SEP) & g["fam"].isin(K40_FAM)]
        if len(ch) < 40:
            continue
        cs = ch["sep"].isin(CLEAR_SKY_USERS)
        d_cs, d_no = ch.loc[cs, "d"].median(), ch.loc[~cs, "d"].median()
        row = dict(zip(["resolution", "surface", "subset", "year"], k), d_clear_sky_chains=d_cs,
                   d_other_chains=d_no, d_all_K40=ch["d"].median())
        for sep, lab in REFS.items():
            v = g.loc[g["sep"] == sep, "d"]
            row[f"d_{lab}"] = v.iloc[0] if len(v) else np.nan
            row[f"pull_{lab}"] = row[f"d_{lab}"] / d_cs if abs(d_cs) > 0.05 else np.nan
        dr = g[g["sep"].str.startswith("MEDIAN_K40_DROP_")]["d"]
        row["d_R3_min"], row["d_R3_max"] = (dr.min(), dr.max()) if len(dr) else (np.nan, np.nan)
        rows.append(row)
    s = pd.DataFrame(rows)
    s = s.groupby(["resolution", "surface", "subset"]).mean(numeric_only=True).drop(columns="year").reset_index()
    s.insert(0, "pair", f"{a} -> {b}")
    return s


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=os.path.join(ROOT, "results", "golden_measured_planes"))
    ap.add_argument("--albedo", default="pipeline", choices=["pipeline", "measured", "nsrdb", "nsrdbf"])
    ap.add_argument("--pair", nargs=2, default=["nsrdb1h", "nsrdb1h_nsrdbcs"], metavar=("A", "B"))
    a = ap.parse_args()
    tag = {"pipeline": "", "measured": "_measalb", "nsrdb": "_nsrdbalb", "nsrdbf": "_nsrdbfalb"}[a.albedo]
    out = os.path.join(a.dir, "composition")
    os.makedirs(out, exist_ok=True)
    r = load(os.path.join(a.dir, "measured_planes_20*.csv"), tag)
    t = load(os.path.join(a.dir, "consensus_test_20*.csv"), tag)
    p = performance(r, t)
    p.round(3).to_csv(os.path.join(out, f"reference_performance{tag}.csv"), index=False)
    pd.set_option("display.width", 200)
    q = p[p["subset"] == "all"].pivot_table(index=["run", "resolution", "surface"], columns="reference",
                                            values=["dE", "spearman"])
    print("Annual energy error dE (%) and Spearman vs measured ranking, mean over years")
    print(q.round(2).to_string())
    s = sensitivity(r, *a.pair)
    if s is None:
        print(f"clear-sky sensitivity: runs {a.pair} not both present (run_golden_all.ps1 -Only nsrdbcs, then planes)")
    else:
        s.round(3).to_csv(os.path.join(out, f"clear_sky_sensitivity{tag}.csv"), index=False)
        cols = ["surface", "subset", "d_clear_sky_chains", "d_other_chains", "d_R0_K40", "d_R1_lineage", "d_R2_cs50",
                "d_R3_min", "d_R3_max"]
        print(f"\nChange of dE (points), {a.pair[0]} -> {a.pair[1]}, annual")
        print(s[s["subset"] == "all"][cols].round(2).to_string(index=False))
    print(f"-> {out}")


if __name__ == "__main__":
    main()
