"""Separation step of the baseline run vs measured SOLRAD DHI (new evaluation; the paper had no
measured diffuse). Reads results/baseline_slc/<year>/_trabajo/ and writes, per run folder:

    separation_vs_measured_DHI.csv   rMBE, rMAE, rRMSE (%) of Dh_<model>, at 1 min and 1 h, by season
    qc_counts.csv                    minutes kept at each step

All models are scored on the same minutes (valid for every model).
Measured-DHI quality control (minute): all three SOLRAD flags 0; BSRN physically possible limits;
closure |GHI - (DHI + DNI cosZ)| <= max(8 % GHI, 15 W m-2) for GHI >= 50. The modelled side is the
pipeline's own valid minutes (mask_solar and Dh not NaN). Hourly values: mean of the minutes valid on
both sides; an hour is kept when more than 75 % of its minutes with sun are valid (as in the paper).

Example:  & $PY evaluate_baseline.py --years 2023
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import site_slc as S  # noqa: E402

SEASON = {12: "DJF", 1: "DJF", 2: "DJF", 3: "MAM", 4: "MAM", 5: "MAM",
          6: "JJA", 7: "JJA", 8: "JJA", 9: "SON", 10: "SON", 11: "SON"}


def metrics(mod, ref):
    e = mod - ref
    m = ref.mean()
    return dict(n=len(ref), mean_meas=m, rMBE=100 * e.mean() / m, rMAE=100 * e.abs().mean() / m,
                rRMSE=100 * np.sqrt((e ** 2).mean()) / m)


def evaluate(run):
    tr = os.path.join(run, "_trabajo")
    se = pd.read_parquet(os.path.join(tr, f"serie_{S.STATION}_produccion.parquet"))
    me = pd.read_parquet(os.path.join(tr, "solrad_measured.parquet"))
    ex_path = os.path.join(tr, f"extra_separation_{S.STATION}.parquet")
    ex = pd.read_parquet(ex_path) if os.path.exists(ex_path) else None   # added models (extra_separation.py)
    for x in [se, me] + ([ex] if ex is not None else []):
        x["Tm_utc"] = pd.to_datetime(x["Tm_utc"], utc=True).astype("datetime64[ns, UTC]")
    d = se.merge(me, on="Tm_utc", how="left")
    models = [c[3:] for c in se.columns if c.startswith("Dh_")]
    paper = set(models)
    if ex is not None:
        d = d.merge(ex[["Tm_utc"] + [c for c in ex.columns if c.startswith("Dh_")]], on="Tm_utc", how="left")
        models += [c[3:] for c in ex.columns if c.startswith("Dh_")]
    q = {"series_rows": len(d)}
    mu = d["cosZ"].clip(lower=0)
    s0 = d["Ion"]
    ok = d["mask_solar"].astype(bool); q["mask_solar"] = int(ok.sum())
    ok &= (d[["ghi_flag", "dni_flag", "dhi_flag"]].fillna(1) == 0).all(axis=1); q["flags_0"] = int(ok.sum())
    ok &= d["dhi"].between(-4, 0.95 * s0 * mu ** 1.2 + 50) & d["dni"].between(-4, s0); q["bsrn_ppl"] = int(ok.sum())
    clo = ((d["ghi"] - d["dhi"] - d["dni"] * mu).abs() <= np.maximum(0.08 * d["ghi"], 15)) | (d["ghi"] < 50)
    ok &= clo; q["closure"] = int(ok.sum())
    rows = []
    loc = pd.DatetimeIndex(d["Tm_utc"]).tz_convert(S.LOCAL_TZ)
    d["season"] = pd.Series(loc.month, index=d.index).map(SEASON)
    d["hour"] = pd.DatetimeIndex(d["Tm_utc"]).floor("h")
    common = ok & d[["Dh_" + m for m in models]].notna().all(axis=1)   # same minutes for every model
    q["all_models_valid"] = int(common.sum())
    for m in models:
        x = d.loc[common]
        for grp, g in [("all", x)] + list(x.groupby("season")):
            rows.append(dict(model=m, source="paper" if m in paper else "added", resolution="1min", subset=grp, **metrics(g["Dh_" + m], g["dhi"])))
        sun = d.groupby("hour")["mask_solar"].sum()
        nv = x.groupby("hour").size()
        keep = nv[nv > 0.75 * sun.reindex(nv.index)].index
        h = x[x["hour"].isin(keep)].groupby("hour").agg(mod=("Dh_" + m, "mean"), ref=("dhi", "mean"),
                                                        season=("season", "first"))
        for grp, g in [("all", h)] + list(h.groupby("season")):
            rows.append(dict(model=m, source="paper" if m in paper else "added", resolution="1h", subset=grp, **metrics(g["mod"], g["ref"])))
    res = pd.DataFrame(rows).round(3)
    res.to_csv(os.path.join(run, "separation_vs_measured_DHI.csv"), index=False)
    pd.Series(q).to_csv(os.path.join(run, "qc_counts.csv"), header=["minutes"])
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--years", nargs="+", type=int, required=True)
    ap.add_argument("--out", default=S.BASELINE_OUT)
    a = ap.parse_args()
    for y in a.years:
        r = evaluate(os.path.join(a.out, str(y)))
        t = r[r["subset"] == "all"].pivot(index=["model", "source"], columns="resolution", values="rMAE").sort_values("1min")
        print(f"[{y}] DHI rMAE (%) vs SOLRAD:\n{t}")


if __name__ == "__main__":
    main()
