"""Where does the consensus median sit among the 40 chains? Golden measured planes 2018-2023, by plane and season.

For the manuscript figure on the median as reference for ANNUAL and SEASONAL energy. Reads the per-chain energy
errors already computed by golden_measured_planes.py (results/golden_measured_planes/measured_planes_<year>.csv):
dE (%) of every separation x transposition chain against the MEASURED plane, per year, plane and subset.
Population: the K40 chains (10 separation models x 4 transposition families of the manuscript). Reference: the
per-time-step median of the K40 chains (MEDIAN_K40). Three input cases: measured GHI 1 min (baseline_1min), measured
GHI hourly (bms1h), NSRDB hourly (nsrdb1h_nsrdbcs = the Utah case).

Outputs (results/golden_measured_planes/median_position/):
  by_year.csv      per input, plane, subset, year: median dE, K40 dE quantiles, best / worst |dE|, rank of the median
                   by |dE| among the 41 (1 = closest to the measurement), same for hourly rMAE
  summary.csv      mean over the 6 years + the out-of-sample test: the chain that was best (smallest |dE|) in one
                   year, applied to the other five years (what a site study that picks 'the best chain' gets), vs the
                   median in the same years
  median_vs_transposition_only.csv  the median's dE split into the transposition alone (measured GHI and DHI,
                   median of the 4 K40 families) and what separation (+ satellite input) adds
Example (from Utah_Index\\scripts\\baseline):  & $PY golden_median_position.py
"""
import argparse
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
K40_SEP = ["BRL", "engerer2", "starke1", "starke3", "yang4", "yang5", "Paulescu1", "DIRINDEX", "DISC", "DIRINT"]
K40_FAM = ["muneer", "perez", "hdkr", "bugler"]
CASES = {"measured GHI, 1 min": ("baseline_1min", "1min"), "measured GHI, hourly": ("bms1h", "1h_input"),
         "NSRDB hourly (Utah case)": ("nsrdb1h_nsrdbcs", "1h_input")}
PLANES = {"optima_norte": "roof 40 S", "vertical_sur": "south vertical", "vertical_este": "east vertical",
          "vertical_oeste": "west vertical"}
SUBSETS = ["all", "DJF", "JJA", "snow"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default=ROOT)
    ap.add_argument("--years", nargs="+", type=int, default=[2018, 2019, 2020, 2021, 2022, 2023])
    a = ap.parse_args()
    src = os.path.join(a.root, "results", "golden_measured_planes")
    out = os.path.join(src, "median_position")
    os.makedirs(out, exist_ok=True)
    D = pd.concat([pd.read_csv(os.path.join(src, f"measured_planes_{y}.csv")).assign(year=y) for y in a.years])
    D["chain"] = D["sep"] + "_" + D["fam"]
    rows = []
    for case, (run, res) in CASES.items():
        for pl, pname in PLANES.items():
            for sub in SUBSETS:
                for y in a.years:
                    g = D[(D["run"] == run) & (D["resolution"] == res) & (D["surface"] == pl) & (D["subset"] == sub)
                          & (D["year"] == y)]
                    k = g[(g["level"] == "chain") & g["sep"].isin(K40_SEP) & g["fam"].isin(K40_FAM)]
                    m = g[(g["fam"] == "consensus") & (g["sep"] == "MEDIAN_K40")]
                    if len(k) < 30 or m.empty:
                        continue
                    md, mr = float(m["dE"].iloc[0]), float(m["rMAE"].iloc[0])
                    ad = np.abs(k["dE"].to_numpy())
                    rows.append(dict(case=case, plane=pname, subset=sub, year=y, n_chains=len(k), median_dE=md,
                                     k40_min=k["dE"].min(), k40_p25=k["dE"].quantile(0.25),
                                     k40_p50=k["dE"].quantile(0.5), k40_p75=k["dE"].quantile(0.75),
                                     k40_max=k["dE"].max(), best_abs_dE=ad.min(), worst_abs_dE=ad.max(),
                                     best_chain=k.loc[k["dE"].abs().idxmin(), "chain"],
                                     median_rank_abs_dE=1 + int((ad < abs(md)).sum()),
                                     median_rMAE=mr, best_rMAE=k["rMAE"].min(),
                                     median_rank_rMAE=1 + int((k["rMAE"].to_numpy() < mr).sum())))
    Y = pd.DataFrame(rows)
    Y.round(3).to_csv(os.path.join(out, "by_year.csv"), index=False)
    # out of sample: best chain of year y used in the other years
    srows = []
    for (case, pname, sub), g in Y.groupby(["case", "plane", "subset"], sort=False):
        oos_chain, oos_med = [], []
        for y in g["year"]:
            bc = g.loc[g["year"] == y, "best_chain"].iloc[0]
            for y2 in g["year"]:
                if y2 == y:
                    continue
                run, res = CASES[case]
                pl = [k for k, v in PLANES.items() if v == pname][0]
                x = D[(D["run"] == run) & (D["resolution"] == res) & (D["surface"] == pl) & (D["subset"] == sub)
                      & (D["year"] == y2) & (D["chain"] == bc) & (D["level"] == "chain")]
                if len(x):
                    oos_chain.append(abs(float(x["dE"].iloc[0])))
                    oos_med.append(abs(float(g.loc[g["year"] == y2, "median_dE"].iloc[0])))
        srows.append(dict(case=case, plane=pname, subset=sub, years=len(g),
                          median_dE_mean=g["median_dE"].mean(), median_dE_min=g["median_dE"].min(),
                          median_dE_max=g["median_dE"].max(), k40_p25_mean=g["k40_p25"].mean(),
                          k40_p75_mean=g["k40_p75"].mean(), k40_min_mean=g["k40_min"].mean(),
                          k40_max_mean=g["k40_max"].mean(), best_abs_dE_mean=g["best_abs_dE"].mean(),
                          worst_abs_dE_mean=g["worst_abs_dE"].mean(),
                          median_rank_abs_dE_mean=g["median_rank_abs_dE"].mean(),
                          median_rank_abs_dE_worst=g["median_rank_abs_dE"].max(),
                          median_rank_rMAE_mean=g["median_rank_rMAE"].mean(),
                          best_chain_changes=g["best_chain"].nunique(),
                          oos_best_chain_abs_dE=np.mean(oos_chain) if oos_chain else np.nan,
                          oos_median_abs_dE=np.mean(oos_med) if oos_med else np.nan))
    S = pd.DataFrame(srows)
    S.round(3).to_csv(os.path.join(out, "summary.csv"), index=False)
    # decomposition: median error = transposition alone (measured components; median of the 4 K40 families)
    # + what the separation adds (median - transposition alone); the satellite input adds the rest (NSRDB case)
    T = D[(D["level"] == "transposition") & (D["sep"] == "measured") & (D["run"] == "baseline_1min")
          & (D["resolution"] == "1min")]
    M = D[(D["fam"] == "consensus") & (D["sep"] == "MEDIAN_K40")]
    drows = []
    for case, (run, res) in CASES.items():
        for pl, pname in PLANES.items():
            for sub in SUBSETS:
                m = M[(M["run"] == run) & (M["resolution"] == res) & (M["surface"] == pl) & (M["subset"] == sub)] \
                    .groupby("year")["dE"].first()
                t = T[(T["surface"] == pl) & (T["subset"] == sub)].groupby(["year", "fam"])["dE"].first().unstack()
                tf = t[K40_FAM].median(axis=1)
                drows.append(dict(case=case, plane=pname, subset=sub, median_dE=m.mean(),
                                  transposition_only_dE=tf.mean(), added_by_separation_and_input=(m - tf).mean(),
                                  added_sd_over_years=(m - tf).std()))
    pd.DataFrame(drows).round(3).to_csv(os.path.join(out, "median_vs_transposition_only.csv"), index=False)
    pd.set_option("display.width", 250)
    print(S[["case", "plane", "subset", "median_dE_mean", "median_dE_min", "median_dE_max", "k40_min_mean",
             "k40_max_mean", "best_abs_dE_mean", "worst_abs_dE_mean", "median_rank_abs_dE_mean",
             "median_rank_rMAE_mean", "best_chain_changes", "oos_best_chain_abs_dE", "oos_median_abs_dE"]]
          .round(2).to_string(index=False))
    print(f"-> {out}")


if __name__ == "__main__":
    main()
