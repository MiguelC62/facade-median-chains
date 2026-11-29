"""Rebuilds the hourly meteorological file of MDZ (2023 PVGIS-ERA5 + 2024 ERA5) with the
PVGIS time convention and a consistent temperature source.

Problem of the previous file (`MDZ_..._2023_2024_completo.csv`, scripts_Utah/completar_PVGIS_MDZ_ERA5.R):
  * 2024 comes from a direct ERA5 download by the author (data-raw/datos_ERA5/MDZ_..._completo.csv, same
    values as ERA5_MDZ_2024_combinado.csv), whose temperature is 3.4 °C lower (r = 0.993) than the ERA5 of the
    station grid point (t2m of data/era5_raw) and 2.5 °C lower than the PVGIS/ERA5 relation of 2023.
    Origin (author's R script): ERA5 single levels, spatial mean of 4 cells (lat -32.75/-33.00;
    lon -69.00/-68.75; the western ones, in the foothills, colder) and wind = modulus of the mean u10/v10 vector
    (underestimates the speed). That is why v6 uses the cell nearest to the station (-33.00; -68.75) for T2m and wind.
Verified convention: PVGIS-ERA5 labels HH:30 the instantaneous ERA5 value of HH:00 (USH: difference
0.01 °C, r = 1.000). This file keeps that convention (label HH:30); the -30 min correction is
applied on reading (pipeline.PVGIS_DESFASE_MIN), the same for the 10 stations.

2024:
  T2m   = ERA5 t2m (nearest grid point, data/era5_raw/era5_grupo_cuyo_neuquen_2024.nc)
          + delta(month, hour) = 2023 mean of (PVGIS T2m - ERA5 t2m), to keep the PVGIS correction.
  WS10m = 2024 wind of the ERA5 downloaded by the author (data-raw/datos_ERA5/MDZ_..._2023_2024_completo.csv,
          labelled HH:00 -> HH:30 in the output); backup: ERA5_MDZ_2024_combinado.csv (same values);
          with --viento-nc <file.nc with u10/v10> ERA5 of the same grid point is used.
2023: PVGIS rows unchanged.
Output: data-raw/datos_PVGIS/horizontal/MDZ_-32.895_-68.873_E5_0deg_-179deg_2023_2024_v2.csv;
the previous file is moved to datos_PVGIS/horizontal/_historico/ (the pipeline requires a single MDZ_*.csv).
"""
import argparse, glob, os, shutil, sys
import numpy as np
import pandas as pd
import xarray as xr

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LAT, LON = -32.894739, -68.872784


def leer_pvgis_crudo(ruta):
    L = open(ruta, encoding="utf-8", errors="replace").read().splitlines()
    i = next(k for k, l in enumerate(L) if l.strip().startswith("time,"))
    f = next((k for k in range(i + 1, len(L)) if L[k].strip() == ""), len(L))
    x = pd.DataFrame([r.split(",") for r in L[i + 1:f]], columns=L[i].split(","))
    x["t"] = pd.to_datetime(x["time"], format="%Y%m%d:%H%M")
    return x


def era5_t2m(nc):
    ds = xr.open_dataset(nc)
    if "number" in ds.dims:
        ds = ds.squeeze("number", drop=True)
    p = ds.sel(latitude=LAT, longitude=LON, method="nearest")
    s = p["t2m"].to_series() - 273.15
    s.index = pd.DatetimeIndex(s.index)
    return s, float(p.latitude), float(p.longitude)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-raw", required=True)
    ap.add_argument("--viento-nc", default=None, help="ERA5 2024 NetCDF with u10 and v10 (optional)")
    a = ap.parse_args()
    hz = os.path.join(a.data_raw, "datos_PVGIS", "horizontal")
    viejo = glob.glob(os.path.join(hz, "MDZ_*_2023_2024_completo.csv"))
    nuevo = os.path.join(hz, "MDZ_-32.895_-68.873_E5_0deg_-179deg_2023_2024_v2.csv")
    fuente = viejo[0] if viejo else os.path.join(hz, "_historico", "MDZ_-32.895_-68.873_E5_0deg_-179deg_2023_2024_completo.csv")
    p = leer_pvgis_crudo(fuente)
    p23 = p[p.t.dt.year == 2023].copy()
    for c in ("T2m", "WS10m"):
        p23[c] = p23[c].astype(float)
    e23, la, lo = era5_t2m(os.path.join(RAIZ, "data", "era5_raw", "era5_grupo_cuyo_neuquen_2023.nc"))
    e24, _, _ = era5_t2m(os.path.join(RAIZ, "data", "era5_raw", "era5_grupo_cuyo_neuquen_2024.nc"))
    print(f"ERA5 grid point: {la:.2f}, {lo:.2f}")
    # 2023: PVGIS (label HH:30) versus ERA5 HH:00
    d = p23.set_index(p23.t - pd.Timedelta(minutes=30))["T2m"] - e23.reindex(p23.t - pd.Timedelta(minutes=30)).to_numpy()
    r = np.corrcoef(p23.T2m.to_numpy(), e23.reindex(p23.t - pd.Timedelta(minutes=30)).to_numpy())[0, 1]
    print(f"2023 PVGIS - ERA5: mean {d.mean():.2f} °C, std {d.std():.2f}, r = {r:.4f}")
    delta = d.groupby([d.index.month, d.index.hour]).mean()
    t24 = pd.date_range("2024-01-01 00:00", "2024-12-31 23:00", freq="h")
    T = e24.reindex(t24).to_numpy() + np.array([delta.get((m, h), d.mean()) for m, h in zip(t24.month, t24.hour)])
    if a.viento_nc:
        ds = xr.open_dataset(a.viento_nc)
        if "number" in ds.dims:
            ds = ds.squeeze("number", drop=True)
        q = ds.sel(latitude=LAT, longitude=LON, method="nearest")
        if "expver" in q.dims:
            q = q.max("expver")
        print(f"Viento: celda {float(q.latitude):.2f}, {float(q.longitude):.2f}")
        ws = np.hypot(q["u10"].to_series(), q["v10"].to_series())
        ws.index = pd.DatetimeIndex(ws.index)
        W = ws.reindex(t24).to_numpy()
        fuente_v = f"ERA5 u10/v10 ({os.path.basename(a.viento_nc)})"
    else:
        # author's direct ERA5 download (2024 labelled HH:00, instantaneous values);
        # same values as ERA5_MDZ_2024_combinado.csv (backup)
        fe = os.path.join(a.data_raw, "datos_ERA5", "MDZ_-32.895_-68.873_E5_0deg_-179deg_2023_2024_completo.csv")
        if os.path.exists(fe):
            c = pd.read_csv(fe)
            c.index = pd.to_datetime(c["time"].astype(str), format="%Y%m%d:%H%M")
            W = c["WS10m"].astype(float).reindex(t24).to_numpy()
            fuente_v = "ERA5 (datos_ERA5/" + os.path.basename(fe) + ")"
        else:
            c = pd.read_csv(os.path.join(hz, "ERA5_MDZ_2024_combinado.csv"))
            c.index = pd.to_datetime(c["tiempo"]).dt.tz_localize(None)
            W = c["wind_speed"].reindex(t24).to_numpy()
            fuente_v = "ERA5 (ERA5_MDZ_2024_combinado.csv)"
    # comparison with the previous file
    old24 = p[p.t.dt.year == 2024].set_index("t")["T2m"].astype(float)
    print(f"2024: new - previous T2m: mean {np.nanmean(T - old24.reindex(t24 + pd.Timedelta(minutes=30)).to_numpy()):.2f} °C; wind from {fuente_v}")
    n24 = pd.DataFrame({"time": (t24 + pd.Timedelta(minutes=30)).strftime("%Y%m%d:%H%M"), "Gb(i)": "", "Gd(i)": "", "Gr(i)": "",
                        "H_sun": "", "T2m": np.round(T, 2), "WS10m": np.round(W, 2), "Int": ""})
    cab = p23.drop(columns=["t"])
    cols = ["time", "Gb(i)", "Gd(i)", "Gr(i)", "H_sun", "T2m", "WS10m", "Int"]
    out = pd.concat([cab[cols], n24[cols]], ignore_index=True)
    if out["T2m"].isna().any() or out["WS10m"].isna().any():
        print("WARNING: missing values in T2m or WS10m", out[["T2m", "WS10m"]].isna().sum().to_dict())
    with open(nuevo, "w", encoding="utf-8", newline="\n") as f:
        f.write(f"Latitude (decimal degrees):\t{LAT}\nLongitude (decimal degrees):\t{LON}\nElevation (m):\t822\n"
                f"Radiation database:\tPVGIS-ERA5 (2023); 2024: ERA5 t2m punto {la:.2f},{lo:.2f} + delta mes-hora 2023, viento {fuente_v}\n"
                "Convención: rótulo HH:30 = valor instantáneo ERA5 de HH:00 (igual que PVGIS-ERA5)\n\n")
        out.to_csv(f, index=False)
        f.write("\n")
    print("Written:", nuevo, len(out), "rows")
    if viejo:
        os.makedirs(os.path.join(hz, "_historico"), exist_ok=True)
        shutil.move(viejo[0], os.path.join(hz, "_historico", os.path.basename(viejo[0])))
        print("Movido a _historico:", os.path.basename(viejo[0]))


if __name__ == "__main__":
    main()
