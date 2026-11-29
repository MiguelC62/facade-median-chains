"""Effect of each ablation on the separation step, against the baseline, on the SAME minutes.

Each run folder (<run>/<year>/_trabajo) has serie_SLC_produccion.parquet and, optionally,
extra_separation_SLC.parquet. Minutes are scored only where the measured DHI passes QC (as in
evaluate_baseline.py) AND every model has a value in every run, so a factor that removes minutes
(e.g. Rayleigh "invalidar", Ineichen in the 1.5 x clear-sky GHI filter) cannot look better just by
dropping hard minutes. Minutes lost by each run are reported separately.

Output: <out>/ablation_effects_<year>.csv  (model, run, rMBE, rMAE, delta vs baseline, by season)

Example:
    & $PY compare_ablations.py --year 2023 --runs baseline=..\\..\\results\\baseline_slc ^
        rayleigh_invalidar=..\\..\\results\\abl_rayleigh_invalidar ...
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import site_slc as S  # noqa: E402

SEASON = {12: "DJF", 1: "DJF", 2: "DJF", 6: "JJA", 7: "JJA", 8: "JJA"}


def load(folder, year):
    tr = os.path.join(folder, str(year), "_trabajo")
    se = pd.read_parquet(os.path.join(tr, f"serie_{S.STATION}_produccion.parquet"))
    se = se[["Tm_utc", "mask_solar"] + [c for c in se.columns if c.startswith("Dh_")]]
    ex = os.path.join(tr, f"extra_separation_{S.STATION}.parquet")
    if os.path.exists(ex):
        e = pd.read_parquet(ex)
        se = se.merge(e[["Tm_utc"] + [c for c in e.columns if c.startswith("Dh_")]], on="Tm_utc", how="left")
    se["Tm_utc"] = pd.to_datetime(se["Tm_utc"], utc=True).astype("datetime64[ns, UTC]")
    return se.set_index("Tm_utc")


def measured_ok(folder, year):
    tr = os.path.join(folder, str(year), "_trabajo")
    me = pd.read_parquet(os.path.join(tr, "solrad_measured.parquet"))
    se = pd.read_parquet(os.path.join(tr, f"serie_{S.STATION}_produccion.parquet"), columns=["Tm_utc", "cosZ", "Ion"])
    for x in (me, se):
        x["Tm_utc"] = pd.to_datetime(x["Tm_utc"], utc=True).astype("datetime64[ns, UTC]")
    d = se.merge(me, on="Tm_utc").set_index("Tm_utc")
    mu, s0 = d["cosZ"].clip(lower=0), d["Ion"]
    ok = (d[["ghi_flag", "dni_flag", "dhi_flag"]].fillna(1) == 0).all(axis=1)
    ok &= d["dhi"].between(-4, 0.95 * s0 * mu ** 1.2 + 50) & d["dni"].between(-4, s0)
    ok &= ((d["ghi"] - d["dhi"] - d["dni"] * mu).abs() <= np.maximum(0.08 * d["ghi"], 15)) | (d["ghi"] < 50)
    return d.loc[ok, "dhi"]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--year", type=int, required=True)
    ap.add_argument("--runs", nargs="+", required=True, help="name=folder; the first one is the reference")
    ap.add_argument("--out", default=os.path.join(S.ROOT, "results"))
    a = ap.parse_args()
    runs = dict(r.split("=", 1) for r in a.runs)
    ref = list(runs)[0]
    dhi = measured_ok(runs[ref], a.year)
    data = {k: load(v, a.year) for k, v in runs.items()}
    models = [c[3:] for c in data[ref].columns if c.startswith("Dh_")]
    idx = dhi.index
    lost = {}
    for k, d in data.items():
        valid = d.reindex(dhi.index)
        good = valid["mask_solar"].fillna(False).astype(bool) & valid[[f"Dh_{m}" for m in models]].notna().all(axis=1)
        lost[k] = int((~good).sum())
        idx = idx[good.reindex(idx).to_numpy()]
    print(f"Common minutes: {len(idx)} (measured-QC minutes not valid in each run: {lost})")
    season = pd.Series(pd.DatetimeIndex(idx).tz_convert(S.LOCAL_TZ).month, index=idx).map(SEASON).fillna("other")
    ref_dhi = dhi.reindex(idx)
    rows = []
    for k, d in data.items():
        x = d.reindex(idx)
        for m in models:
            for sub, mask in [("all", slice(None)), ("DJF", season == "DJF"), ("JJA", season == "JJA")]:
                e = x[f"Dh_{m}"][mask] - ref_dhi[mask]
                mm = ref_dhi[mask].mean()
                rows.append(dict(model=m, run=k, subset=sub, n=int(e.size),
                                 rMBE=100 * e.mean() / mm, rMAE=100 * e.abs().mean() / mm))
    r = pd.DataFrame(rows)
    b = r[r["run"] == ref].set_index(["model", "subset"])[["rMBE", "rMAE"]]
    r = r.join(b.add_suffix("_ref"), on=["model", "subset"])
    r["d_rMAE"] = r["rMAE"] - r["rMAE_ref"]
    r["d_rMBE"] = r["rMBE"] - r["rMBE_ref"]
    os.makedirs(a.out, exist_ok=True)
    f = os.path.join(a.out, f"ablation_effects_{a.year}.csv")
    r.round(3).to_csv(f, index=False)
    t = r[r["subset"] == "all"].pivot(index="model", columns="run", values="rMAE")[list(runs)]
    print("rMAE (%) on common minutes:\n", t.sort_values(ref).round(2))
    print(f"-> {f}")


if __name__ == "__main__":
    main()
