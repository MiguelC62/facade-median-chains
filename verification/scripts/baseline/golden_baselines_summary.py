"""Summary of golden_baselines.py (C2, C3) + single-chain baselines from golden_measured_planes (1 min, MODIS albedo).
Means over the six years. Output: results/golden_baselines/summary_C2.csv, summary_C3.csv, rank_histogram.csv"""
import glob, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import site_slc as S
R = os.path.join(S.ROOT, "results")
rd = lambda p: pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(R, "golden_baselines", p)))])
sub = rd("subsets_20??.csv")
SURF = ["optima_norte", "vertical_sur", "vertical_este", "vertical_oeste"]
rows = []
for sup in SURF:
    s = sub[sub.surface == sup]
    r = dict(surface=sup, K40_median=s[s.ensemble == "K40_median"].nMAE.mean(), K40_mean=s[s.ensemble == "K40_mean"].nMAE.mean(),
             K40_median_dE=s[s.ensemble == "K40_median"].dE.mean(), K40_mean_dE=s[s.ensemble == "K40_mean"].dE.mean())
    k40y = s[s.ensemble == "K40_median"].set_index("year").nMAE
    for n in (4, 8, 12, 20):
        t = s[(s.ensemble == "random_median") & (s.n == n)]
        yr = t.groupby("year").nMAE
        r[f"n{n}_med"] = yr.median().mean(); r[f"n{n}_p90"] = yr.quantile(.9).mean()
        r[f"n{n}_worse_pct"] = 100 * np.mean(t.nMAE.to_numpy() > k40y.reindex(t.year).to_numpy())
    rows.append(r)
c2 = pd.DataFrame(rows).set_index("surface")
mp = pd.concat([pd.read_csv(f).assign(year=int(f[-8:-4])) for f in sorted(glob.glob(os.path.join(R, "golden_measured_planes", "measured_planes_20??.csv")))])
mp = mp[(mp.resolution == "1min") & (mp.subset == "all") & (mp.level == "chain")]
for ch in ("yang4_perez", "yang5_perez", "engerer2_perez", "yang5_hdkr", "DIRINT_perez"):
    m, f = ch.rsplit("_", 1)
    t = mp[(mp.sep == m) & (mp.fam == f)].groupby("surface")[["rMAE", "dE"]].mean()
    c2[ch] = t["rMAE"].reindex(c2.index); c2[ch + "_dE"] = t["dE"].reindex(c2.index)
c2.round(2).to_csv(os.path.join(R, "golden_baselines", "summary_C2.csv"))
sc = rd("daily_scores_20??.csv")
c3 = sc.groupby("surface")[["days", "cov_range", "cov_p10_90", "cov_iqr", "crps_ens", "mae_median", "spread_sd", "spread_skill_corr", "mean_daily_meas"]].mean()
c3["crps_pct"] = 100 * c3.crps_ens / c3.mean_daily_meas; c3["mae_median_pct"] = 100 * c3.mae_median / c3.mean_daily_meas
c3["sd_pct"] = 100 * c3.spread_sd / c3.mean_daily_meas
for k in ("cov_range", "cov_p10_90", "cov_iqr"): c3[k] *= 100
c3.round(3).to_csv(os.path.join(R, "golden_baselines", "summary_C3.csv"))
rk = rd("daily_rank_20??.csv").groupby(["surface", "rank"]).days.sum().unstack(0).fillna(0).astype(int)
rk.to_csv(os.path.join(R, "golden_baselines", "rank_histogram.csv"))
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
print(c2.round(2).T.to_string()); print(); print(c3.round(2).to_string()); print()
tot = rk.sum()
print("share of days with measurement below all chains (rank 0) / above all (rank 40) / in lowest 4 / highest 4 ranks (%):")
print(pd.DataFrame({"below_all": 100 * rk.loc[0] / tot, "above_all": 100 * rk.loc[40] / tot,
                    "ranks_0_3": 100 * rk.loc[0:3].sum() / tot, "ranks_37_40": 100 * rk.loc[37:40].sum() / tot}).round(1).to_string())
