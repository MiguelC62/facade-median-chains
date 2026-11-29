"""Summary of golden_offset_test.py: Table-5 quantities (median of the six years) for the base (raw vertical PSPs,
results/golden_measured_planes, 1 min, MODIS albedo) and the offset-corrected variant (night; the fixed10 bound of golden_offset_test.py is not used in the article).
Output: results/golden_offset/summary_offset.csv"""
import glob, os, re, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import site_slc as S
from plane_reference import K40_SEP, K40_FAM
R = os.path.join(S.ROOT, "results")
K40 = {f"{m}_{f}" for m in K40_SEP for f in K40_FAM}
def files(kind, variant):
    if variant == "base":
        fs = [f for f in glob.glob(os.path.join(R, "golden_measured_planes", f"{kind}_20??.csv"))]
    else:
        fs = glob.glob(os.path.join(R, "golden_offset", f"{kind}_20??_{variant}.csv"))
    out = []
    for f in sorted(fs):
        d = pd.read_csv(f); d["year"] = int(re.search(r"_(20\d\d)", os.path.basename(f)).group(1))
        if "resolution" in d: d = d[d["resolution"] == "1min"]
        if "reference" in d: d = d[d["reference"] == "MEDIAN_K40"]
        out.append(d)
    return pd.concat(out)
rows = []
for v in ("base", "night"):
    mp, ct, rk = files("measured_planes", v), files("consensus_test", v), files("consensus_rankings", v)
    mp = mp[mp["subset"] == "all"]; ct = ct[ct["subset"] == "all"]; rk = rk[rk["subset"] == "all"]
    for (sup, y), g in mp.groupby(["surface", "year"]):
        ch = g[(g["level"] == "chain")].copy(); ch["name"] = ch["sep"] + "_" + ch["fam"]; ch = ch[ch["name"].isin(K40)]
        med = g[g["sep"] == "MEDIAN_K40"].iloc[0]
        t = ct[(ct["surface"] == sup) & (ct["year"] == y)].iloc[0]
        r = rk[(rk["surface"] == sup) & (rk["year"] == y)]
        c0 = r.set_index("chain").loc[t["first_by_consensus"]]
        ymean = 100 * c0["MAE_meas"] / t["its_rMAE_meas"]
        perez = ch[ch["fam"] == "perez"]
        tr = g[g["level"] == "transposition"].set_index("fam")["rMAE"]
        rows.append(dict(variant=v, surface=sup, year=y, med_nMAE=med["rMAE"], med_dE=med["dE"],
                         med_pos=int((ch["rMAE"] < med["rMAE"]).sum()) + 1, chains_less_acc=int((ch["rMAE"] > med["rMAE"]).sum()),
                         chains_nMAE_med=ch["rMAE"].median(), chains_nMAE_min=ch["rMAE"].min(), chains_nMAE_max=ch["rMAE"].max(),
                         perez_chains_nMAE=perez["rMAE"].median(), best_chain=ch.sort_values("rMAE").iloc[0]["name"],
                         spearman=t["spearman"], error_ratio=t["consensus_rMAE_meas"] / (100 * r["MAE_cons"].median() / ymean),
                         chains_below=100 * (ch["dE"] < 0).mean(), transp_perez=tr.get("perez", np.nan), transp_hdkr=tr.get("hdkr", np.nan)))
d = pd.DataFrame(rows)
d.round(3).to_csv(os.path.join(R, "golden_offset", "summary_offset_by_year.csv"), index=False)
agg = d.groupby(["surface", "variant"]).agg(med_nMAE=("med_nMAE", "median"), med_dE=("med_dE", "median"), med_pos=("med_pos", "median"),
      chains_less_acc=("chains_less_acc", "median"), chains_nMAE_med=("chains_nMAE_med", "median"), perez_chains=("perez_chains_nMAE", "median"),
      spearman=("spearman", "median"), sp_min=("spearman", "min"), sp_max=("spearman", "max"), error_ratio=("error_ratio", "median"),
      chains_below=("chains_below", "median"), transp_perez=("transp_perez", "median"), transp_hdkr=("transp_hdkr", "median"),
      best=("best_chain", lambda s: s.value_counts().index[0]))
agg.round(2).to_csv(os.path.join(R, "golden_offset", "summary_offset.csv"))
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print(agg.round(2).to_string())

# coverage of the measured energy by the 40 chains (range, P10-P90, IQR), per year, and means over years
cov = []
for v in ("base", "night"):
    mp = files("measured_planes", v); mp = mp[mp["subset"] == "all"]
    for (sup, y), g in mp.groupby(["surface", "year"]):
        ch = g[g["level"] == "chain"].copy(); ch["name"] = ch["sep"] + "_" + ch["fam"]; e = ch[ch["name"].isin(K40)]["dE"]
        q = e.quantile([0, .1, .25, .75, .9, 1]).to_numpy()
        cov.append(dict(variant=v, surface=sup, year=y, in_range=q[0] <= 0 <= q[5], in_p10_90=q[1] <= 0 <= q[4], in_iqr=q[2] <= 0 <= q[3]))
cv = pd.DataFrame(cov).groupby(["surface", "variant"])[["in_range", "in_p10_90", "in_iqr"]].sum()
cv.to_csv(os.path.join(R, "golden_offset", "summary_offset_coverage.csv"))
mean_tab = d.groupby(["surface", "variant"]).agg(med_nMAE=("med_nMAE", "mean"), med_dE=("med_dE", "mean"), med_pos=("med_pos", "median"),
      chains_less_acc=("chains_less_acc", "median"), spearman=("spearman", "mean"), sp_min=("spearman", "min"), sp_max=("spearman", "max"),
      perez_chains=("perez_chains_nMAE", "mean"), chains_nMAE_med=("chains_nMAE_med", "mean"), transp_perez=("transp_perez", "mean"),
      transp_hdkr=("transp_hdkr", "mean"), error_ratio=("error_ratio", "mean"))
mean_tab = mean_tab.join(cv)
mean_tab.round(2).to_csv(os.path.join(R, "golden_offset", "summary_offset_table5.csv"))
print(mean_tab.round(2).to_string())
