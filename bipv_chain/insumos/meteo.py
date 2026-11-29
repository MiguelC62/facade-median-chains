"""Meteorological inputs at 1 min: Ta and wind (PVGIS), RH (ERA5), PW, AOD, albedo.

Replica of PVGIS_meteo.R (leer_PVGIS_meteo, interpolar_T2m, asignar_WS10m),
ERA5_HR_PW_AOD.R (leer_ERA5_HR, interpolar_HR, calcular_PW,
calcular_AOD_desde_TL) and albedo_interpolacion.R (leer_MODIS_albedo,
completar_albedo, interpolar_albedo), with estimar_rho_suelo_heuristico()
of ChainPV_facadeV7.R.

All input series are in UTC. Interpolations are made against
Tm_utc (in legado_v7, Tm_utc are the local digits taken as UTC, as in
V7; in production, the true UTC time).
"""

import io
import numpy as np
import pandas as pd


def _seg(t):
    return pd.DatetimeIndex(t).tz_convert("UTC").as_unit("ns").asi8 / 1e9


def _approx(x, y, xo, regla=1):
    """R approx(), linear. rule 1: NA outside the range; rule 2: constant ends."""
    x, y, xo = (np.asarray(v, float) for v in (x, y, xo))
    out = np.interp(xo, x, y)
    if regla == 1:
        out[(xo < x[0]) | (xo > x[-1])] = np.nan
    return out


# ------------------------------------------------------------------- PVGIS
def leer_pvgis(ruta, desfase_min=0):
    """Hourly PVGIS series. desfase_min is added to the label: PVGIS-ERA5 labels HH:30 the
    instantaneous ERA5 value of HH:00 (checked against ERA5: USH 0.01 °C, r = 1.000), so
    production v6 uses desfase_min = -30 (pipeline.PVGIS_DESFASE_MIN). 0 = V7 convention (v1–v5)."""
    lineas = open(ruta, encoding="utf-8", errors="replace").read().splitlines()
    ini = next(i for i, l in enumerate(lineas) if l.strip().startswith("time,"))
    fin = next((i for i in range(ini + 1, len(lineas)) if lineas[i].strip() == ""), len(lineas))
    x = pd.read_csv(io.StringIO("\n".join(lineas[ini:fin])))
    x["Tm_PVGIS"] = pd.to_datetime(x["time"].astype(str), format="%Y%m%d:%H%M").dt.tz_localize("UTC")
    x["Tm_PVGIS"] = x["Tm_PVGIS"] + pd.Timedelta(minutes=desfase_min)
    x["T2m"] = pd.to_numeric(x["T2m"], errors="coerce")
    x["WS10m"] = pd.to_numeric(x["WS10m"], errors="coerce")
    m = x[["Tm_PVGIS", "T2m", "WS10m"]].sort_values("Tm_PVGIS", kind="stable")
    return m.drop_duplicates("Tm_PVGIS").reset_index(drop=True)


def interpolar_ta(tm_utc, pvgis):
    ok = pvgis["T2m"].notna()
    return _approx(_seg(pvgis.loc[ok, "Tm_PVGIS"]), pvgis.loc[ok, "T2m"], _seg(tm_utc), regla=1)


def asignar_viento(tm_utc, pvgis):
    """findInterval(): value of the last PVGIS record <= t (constant within the hour)."""
    i = np.searchsorted(_seg(pvgis["Tm_PVGIS"]), _seg(tm_utc), side="right")
    ws = pvgis["WS10m"].to_numpy(float)
    return np.where(i > 0, ws[np.maximum(i, 1) - 1], np.nan)


# -------------------------------------------------------------------- ERA5
def leer_era5_hr(ruta):
    m = pd.read_csv(ruta)
    m["Tm_ERA5"] = pd.to_datetime(m["Tm_ERA5"]).dt.tz_localize("UTC")
    return m


def interpolar_hr(tm_utc, era5):
    ok = era5["Tm_ERA5"].notna() & era5["RH"].notna()
    e = era5[ok]
    return np.clip(_approx(_seg(e["Tm_ERA5"]), e["RH"], _seg(tm_utc), regla=1), 0, 100)


def calcular_pw(ta, hr):
    """Gueymard (1994), as pvlib.atmosphere.gueymard94_pw (cm, floor 0.1)."""
    T = np.asarray(ta, float) + 273.15
    th = T / 273.15
    Hv = 0.4976 + 1.5265 * th + np.exp(13.6897 * th - 14.9188 * th ** 3)
    es = np.exp(22.330 - 49.140 * (100 / T) - 10.922 * (100 / T) ** 2 - 0.39015 * T / 100)
    pw = 0.1 * Hv * (216.7 * np.asarray(hr, float) / (100 * T) * es)
    return np.maximum(pw, 0.1)


def calcular_aod(TL, am_abs, pw):
    """Inverse of pvlib.atmosphere.kasten96_lt; AOD < 0 -> 0."""
    with np.errstate(invalid="ignore", divide="ignore"):
        am = np.asarray(am_abs, float)
        d_cda = -0.101 + 0.235 * am ** (-0.16)
        d_w = 0.112 * am ** (-0.55) * np.asarray(pw, float) ** 0.34
        aod = np.asarray(TL, float) / (9.4 + 0.9 * am) - d_cda - d_w
    return np.where(~np.isnan(aod) & (aod < 0), 0.0, aod)


# ------------------------------------------------------------------ albedo
def leer_modis(ruta):
    x = pd.read_csv(ruta)
    x["Fecha_MODIS"] = pd.to_datetime(x["fecha"], format="%Y-%m-%d")
    a = x[["nombre", "Fecha_MODIS", "Albedo_BSA", "Albedo_WSA"]].sort_values(["nombre", "Fecha_MODIS"], kind="stable")
    return a.drop_duplicates(["nombre", "Fecha_MODIS"]).reset_index(drop=True)


def completar_albedo(albedo, estacion, pvgis=None, banda="Albedo_WSA", lim_inf=0.10, lim_sup=0.95,
                     umbral_nieve_C=3, rho_nieve=0.75):
    """Complete daily series: linear interpolation of gaps, constant ends and
    (if pvgis is given) "hybrid" filling of the days without MODIS: daily mean T2m
    <= threshold -> rho_nieve. Final clipping to [lim_inf, lim_sup].
    Returns (DataFrame Fecha_MODIS/banda/fuente)."""
    sub = albedo[albedo["nombre"] == estacion].sort_values("Fecha_MODIS")
    if sub.empty:
        raise ValueError(f"No albedo for {estacion}")
    dias = pd.date_range(sub["Fecha_MODIS"].min(), sub["Fecha_MODIS"].max(), freq="D")
    v = sub.set_index("Fecha_MODIS")[banda].reindex(dias)
    hueco = v.isna().to_numpy()
    x = dias.asi8.astype(float)
    ok = ~hueco
    val = v.to_numpy(float).copy()
    if ok.sum() >= 2:
        dentro = hueco & (x > x[ok][0]) & (x < x[ok][-1])
        val[dentro] = np.interp(x[dentro], x[ok], val[ok])
    s = pd.Series(val).ffill().bfill().to_numpy()
    fuente = np.where(hueco, "interpolado", "MODIS").astype(object)
    if pvgis is not None and hueco.any():
        t = pvgis.assign(d=pvgis["Tm_PVGIS"].dt.tz_convert("UTC").dt.tz_localize(None).dt.normalize())
        tdia = t.groupby("d")["T2m"].mean().reindex(dias).to_numpy()
        nieve = ~np.isnan(tdia) & (tdia <= umbral_nieve_C)
        heur = np.where(nieve, rho_nieve, s)
        s = np.where(hueco, heur, s)
        fuente = np.where(hueco & nieve, "heuristico_nieve", fuente)
    s = np.clip(s, lim_inf, lim_sup)
    return pd.DataFrame({"Fecha_MODIS": dias, banda: s, "albedo_fuente": fuente})


def interpolar_albedo(tm_utc, serie, banda="Albedo_WSA"):
    t = (serie["Fecha_MODIS"] + pd.Timedelta(hours=12)).dt.tz_localize("UTC")
    return _approx(_seg(t), serie[banda], _seg(tm_utc), regla=2)


def fuente_albedo(tm_utc, serie):
    """Source of the nearest daily value (for the albedo_fuente column, D3b)."""
    d = pd.DatetimeIndex(tm_utc).tz_convert("UTC").tz_localize(None).normalize()
    f = serie.set_index("Fecha_MODIS")["albedo_fuente"].reindex(d)
    return f.fillna("extrapolado_borde").to_numpy()   # outside the MODIS range: value at the end
