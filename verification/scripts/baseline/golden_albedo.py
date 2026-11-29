"""Albedo for the Utah engine: which daily ground albedo per pixel? (Golden 2018-2023, phase E; 15 Oct 2026)

Compares, day by day, three albedo sources against the albedo measured at SRRL BMS (Albedo (CMP11), median of the
minutes with solar zenith < 70 deg and GHI > 100 W/m2), with BMS snow depth as the snow truth:
    pipeline   Albedo_MODIS of the pipeline series (MODIS MCD43A3 WSA, gaps interpolated, days without MODIS filled
               with 0.75 when the daily mean PVGIS-ERA5 T2m <= 3 C; same as the Utah engine today)
    nsrdb      NSRDB GOES v4 'albedo' (per 4-km pixel, daily, snow from IMS) - available per pixel with the GHI
    modis_raw  MODIS before any filling (days with a retrieval only)
Outputs (results/golden_albedo/): daily_albedo.csv (one row per day), summary.csv (bias, MAE by season and by
measured-snow class, snow-day detection hits / misses / false alarms with snow = measured albedo > 0.4).
Planes: golden_measured_planes.py --albedo nsrdb scores the chains with the NSRDB albedo (no pipeline rerun).

Example (from Utah_Index\\scripts\\baseline):  $env:UTAH_SITE = "golden"; & $PY golden_albedo.py
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
TZ = "America/Denver"
SNOW_ALB = 0.4


def bms_daily(year, root, cache):
    f = os.path.join(cache, f"bms_{year}.csv")
    if os.path.exists(f):
        return pd.read_csv(f, index_col=0, parse_dates=True)
    cols = ["time_utc", "Albedo (CMP11)", "Snow Depth [cm]", "Zenith Angle [degrees]", "Global CMP22 (vent/cor) [W/m^2]"]
    fr = []
    for fn in sorted(glob.glob(os.path.join(root, f"BMS_{year}-*.csv"))):
        d = pd.read_csv(fn, usecols=lambda c: c in cols)
        d.index = pd.to_datetime(d.pop("time_utc"), utc=True).dt.tz_convert(TZ)
        fr.append(d.apply(pd.to_numeric, errors="coerce"))
    d = pd.concat(fr)
    day = d.index.normalize().tz_localize(None)
    ok = (d["Zenith Angle [degrees]"] < 70) & (d["Global CMP22 (vent/cor) [W/m^2]"] > 100) & \
         d["Albedo (CMP11)"].between(0.01, 1.0)
    a = d["Albedo (CMP11)"].where(ok).groupby(day).agg(["median", "count"])
    out = pd.DataFrame({"measured": a["median"].where(a["count"] >= 30),
                        "snow_depth_cm": d["Snow Depth [cm]"].where(d["Snow Depth [cm]"].between(-5, 300))
                        .groupby(day).median()})
    out.index.name = "day"
    out.to_csv(f)
    return out


def pipeline_daily(year, run):
    s = pd.read_parquet(os.path.join(run, str(year), "_trabajo", "serie_GLD_produccion.parquet"),
                        columns=["Tm_utc", "Albedo_MODIS"])
    t = pd.to_datetime(s["Tm_utc"], utc=True).dt.tz_convert(TZ).dt.normalize().dt.tz_localize(None)
    return s.groupby(t.to_numpy())["Albedo_MODIS"].median()


def nsrdb_daily(year, folder):
    n = pd.read_csv(os.path.join(folder, f"nsrdb_aggregated_golden_{year}_60min.csv"), usecols=["time_utc", "albedo"])
    t = pd.to_datetime(n["time_utc"], utc=True).dt.tz_convert(TZ).dt.normalize().dt.tz_localize(None)
    return n.groupby(t.to_numpy())["albedo"].median()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--years", nargs="+", type=int, default=list(range(2018, 2024)))
    ap.add_argument("--bms", default=os.path.join(ROOT, "data", "midc", "BMS"))
    ap.add_argument("--run", default=os.path.join(ROOT, "results", "h_golden_nsrdb1h"))
    ap.add_argument("--nsrdb", default=os.path.join(ROOT, "data", "nsrdb", "golden"))
    ap.add_argument("--modis", default=os.path.join(ROOT, "data", "baseline_raw_golden", "albedo",
                                                    "modis_albedo_estaciones.csv"))
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "golden_albedo"))
    a = ap.parse_args()
    cache = os.path.join(a.out, "_cache")
    os.makedirs(cache, exist_ok=True)
    m = pd.read_csv(a.modis, parse_dates=["fecha"]).set_index("fecha")["Albedo_WSA"]
    fr = []
    for y in a.years:
        d = bms_daily(y, a.bms, cache)
        d["pipeline"] = pipeline_daily(y, a.run).reindex(d.index)
        d["nsrdb"] = nsrdb_daily(y, a.nsrdb).reindex(d.index)
        d["modis_raw"] = m.reindex(d.index)
        fr.append(d)
        print(f"{y}: {d['measured'].notna().sum()} days with measured albedo", flush=True)
    d = pd.concat(fr)
    d["season"] = d.index.month.map({12: "DJF", 1: "DJF", 2: "DJF", 3: "MAM", 4: "MAM", 5: "MAM", 6: "JJA", 7: "JJA",
                                     8: "JJA", 9: "SON", 10: "SON", 11: "SON"})
    d["snow_meas"] = np.where(d["measured"] > SNOW_ALB, "snow", "no_snow")
    d.round(4).to_csv(os.path.join(a.out, "daily_albedo.csv"))
    rows = []
    for src in ["pipeline", "nsrdb", "modis_raw"]:
        x = d[d["measured"].notna() & d[src].notna()]
        for grp, g in [("all", x)] + list(x.groupby("season")) + list(x.groupby("snow_meas")):
            e = g[src] - g["measured"]
            rows.append(dict(source=src, group=grp, days=len(g), mean_measured=g["measured"].mean(),
                             mean_source=g[src].mean(), bias=e.mean(), MAE=e.abs().mean(),
                             snow_hit=int(((g[src] > SNOW_ALB) & (g["measured"] > SNOW_ALB)).sum()),
                             snow_miss=int(((g[src] <= SNOW_ALB) & (g["measured"] > SNOW_ALB)).sum()),
                             false_snow=int(((g[src] > SNOW_ALB) & (g["measured"] <= SNOW_ALB)).sum())))
    s = pd.DataFrame(rows).round(3)
    s.to_csv(os.path.join(a.out, "summary.csv"), index=False)
    pd.set_option("display.width", 200)
    print(s.to_string(index=False))
    print(f"-> {a.out}")


if __name__ == "__main__":
    main()
