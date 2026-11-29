"""Multi-year summary of the consensus test at Golden (outputs of golden_measured_planes.py).

Writes to results/golden_measured_planes/:
    summary_rank_agreement.csv  Spearman between the consensus ranking and the measured ranking (paper method,
                                analisis.evaluar), mean / min / max over years, by run, resolution, surface, subset
    summary_closest_chain.csv   the chain ranked first by the consensus: its measured rank, rMAE and rMBE next to
                                the consensus median, the typical chain and the best chain (mean over years)
    summary_versions.csv        rMAE and energy error dE (mean, min, max over years) of selected versions: K40 and
                                ALL medians, the paper-favoured chains, Yang4-Perez, transposition only, and (NSRDB
                                run) NSRDB's own DHI with Perez / HDKR
    summary_monthly.csv         month by month (needs measured_planes with month=MM subsets): dE of each version (mean
                                over years), Spearman of the rankings and the bias of the closest chain vs the median
Albedo: pipeline (files without _measalb); --albedo measured uses the *_measalb files.

Example (from Utah_Index\\scripts\\baseline):  & $PY golden_consensus_summary.py
"""
import argparse
import glob
import re
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
LAB = {"optima_norte": "roof", "vertical_sur": "south", "vertical_este": "east", "vertical_oeste": "west",
       "vertical_norte": "north"}
VERSIONS = {"median_K40": ("MEDIAN_K40", "consensus"), "median_ALL": ("MEDIAN_ALL", "consensus"),
            "median_K40_LIN": ("MEDIAN_K40_LIN", "consensus"), "median_K40_CS50": ("MEDIAN_K40_CS50", "consensus"),
            "starke1_hdkr": ("starke1", "hdkr"), "yang5_hdkr": ("yang5", "hdkr"), "yang4_perez": ("yang4", "perez"),
            "transposition_only_perez": ("measured", "perez"), "NSRDB_DHI_perez": ("NSRDB", "perez"),
            "NSRDB_DHI_hdkr": ("NSRDB", "hdkr")}


def load(pattern, tag):
    fr = []
    for f in sorted(glob.glob(pattern)):
        if not re.fullmatch(r".*_\d{4}" + tag + r"\.csv", os.path.basename(f)):
            continue
        d = pd.read_csv(f)
        d["year"] = int(os.path.basename(f).split("_")[2][:4])
        fr.append(d)
    d = pd.concat(fr)
    if "reference" not in d.columns and "spearman" in d.columns:     # files written before 15 Oct 2026 (evening)
        d["reference"] = "MEDIAN_K40"
    d["surface"] = d["surface"].map(LAB)
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", default=os.path.join(ROOT, "results", "golden_measured_planes"))
    ap.add_argument("--albedo", default="pipeline", choices=["pipeline", "measured", "nsrdb", "nsrdbf"])
    a = ap.parse_args()
    tag = {"pipeline": "", "measured": "_measalb", "nsrdb": "_nsrdbalb", "nsrdbf": "_nsrdbfalb"}[a.albedo]
    t = load(os.path.join(a.dir, "consensus_test_20*.csv"), tag)
    key = ["run", "resolution", "surface", "subset"]
    t = t[t["reference"] == "MEDIAN_K40"]          # paper reference; variants: golden_reference_composition.py
    s = t.groupby(key)["spearman"].agg(["mean", "min", "max", "count"]).reset_index()
    s.round(3).to_csv(os.path.join(a.dir, f"summary_rank_agreement{tag}.csv"), index=False)
    c = t.assign(dB=(t["its_rMBE_meas"] - t["consensus_rMBE_meas"]).abs()).groupby(key).agg(
        first_by_consensus=("first_by_consensus", lambda x: x.value_counts().index[0]),
        its_rank_meas_median=("its_rank_meas", "median"), its_rMAE=("its_rMAE_meas", "mean"),
        its_rMBE=("its_rMBE_meas", "mean"), consensus_rMAE=("consensus_rMAE_meas", "mean"),
        consensus_rMBE=("consensus_rMBE_meas", "mean"), max_abs_rMBE_diff=("dB", "max"),
        consensus_rank_median=("consensus_rank_among_chains", "median"),
        typical_chain_rMAE=("median_chain_rMAE_meas", "mean"), best_chain_rMAE=("best_rMAE_meas", "mean")).reset_index()
    c.round(3).to_csv(os.path.join(a.dir, f"summary_closest_chain{tag}.csv"), index=False)
    r = load(os.path.join(a.dir, "measured_planes_20*.csv"), tag)
    rows = []
    for name, (sep, fam) in VERSIONS.items():
        x = r[(r["sep"] == sep) & (r["fam"] == fam)]
        if x.empty:
            continue
        g = x.groupby(key).agg(rMAE=("rMAE", "mean"), dE=("dE", "mean"), dE_min=("dE", "min"), dE_max=("dE", "max"),
                               years=("year", "nunique")).reset_index()
        g.insert(0, "version", name)
        rows.append(g)
    v = pd.concat(rows)
    v.round(3).to_csv(os.path.join(a.dir, f"summary_versions{tag}.csv"), index=False)
    # monthly view: does the annual statement hold month by month? (subsets month=01..12)
    mon = v[v["subset"].str.startswith("month=")]
    if not mon.empty:
        cm = c[c["subset"].str.startswith("month=")][key + ["max_abs_rMBE_diff", "its_rMBE", "consensus_rMBE"]]
        sm = s[s["subset"].str.startswith("month=")][key + ["mean"]].rename(columns={"mean": "spearman_mean"})
        mm = mon.pivot_table(index=key, columns="version", values="dE").reset_index()
        mm = mm.merge(sm, on=key, how="left").merge(cm, on=key, how="left")
        mm.round(3).to_csv(os.path.join(a.dir, f"summary_monthly{tag}.csv"), index=False)
    p = s[s["subset"].isin(["all", "DJF", "JJA"])].pivot_table(index=["run", "resolution", "subset"], columns="surface",
                                                                 values="mean")
    print("Spearman consensus ranking vs measured ranking (mean over years)")
    print(p[[c for c in LAB.values() if c in p.columns]].round(2).to_string())
    print(f"-> {a.dir}/summary_*{tag}.csv")


if __name__ == "__main__":
    main()
