"""Daily Linke turbidity from LinkeTurbidities.h5.

Replica of linke_turbidity.R (obtener_TL_mensual, interpolar_TL_diaria,
obtener_TL_localidad) and of its use in main_minutes_core(): TL per row =
daily TL of the UTC date of Tm; fallback 3.5 if missing.
"""

import numpy as np
import pandas as pd

TL_FALLBACK = 3.5

_MEDIOS_NORMAL = [15.5, 45.0, 74.5, 105.0, 135.5, 166.0, 196.5, 227.5, 258.0, 288.5, 319.0, 349.5]
_MEDIOS_BISIESTO = [15.5, 45.5, 75.5, 106.0, 136.5, 167.0, 197.5, 228.5, 259.0, 289.5, 320.0, 350.5]


def _indice(grados, coord):
    if coord == "latitude":
        imin, imax, outmax = 90, -90, 2160
    else:
        imin, imax, outmax = -180, 180, 4320
    escala = outmax / (imax - imin)
    centro = imin + 1 / escala / 2
    i0 = (grados - centro) * escala
    i0 = int(np.round(i0))   # R round(): half to even, like numpy
    if i0 < 0 or i0 >= outmax:
        raise ValueError(f"{coord} = {grados} out of range")
    return i0


def tl_mensual(ruta_h5, lat, lon):
    import h5py
    with h5py.File(ruta_h5, "r") as f:
        v = f["LinkeTurbidity"][_indice(lat, "latitude"), _indice(lon, "longitude"), :]
    return np.asarray(v, dtype=float) / 20.0


def interpolar_tl_diaria(fechas, tl_mes):
    fechas = pd.DatetimeIndex(fechas)
    anio = fechas.year.to_numpy()
    doy = fechas.dayofyear.to_numpy().astype(float)
    bis = (anio % 4 == 0) & ((anio % 100 != 0) | (anio % 400 == 0))
    y = np.concatenate([[tl_mes[11]], tl_mes, [tl_mes[0]]])
    xn = np.concatenate([[-15.5], _MEDIOS_NORMAL, [380.5]])
    xb = np.concatenate([[-15.5], _MEDIOS_BISIESTO, [381.5]])
    out = np.empty(len(doy))
    out[~bis] = np.interp(doy[~bis], xn, y)
    out[bis] = np.interp(doy[bis], xb, y)
    return out


def tl_por_fila(tm_utc, ruta_h5, lat, lon, tl_mes=None):
    """TL per row: daily TL of the UTC date of each instant (with fallback).

    tl_mes: 12 monthly values that replace the HDF5 climatology (adjusted-TL
    test); NaN months are filled by interpolation."""
    tm = pd.DatetimeIndex(tm_utc).tz_convert("UTC")
    fecha = tm.normalize().tz_localize(None)
    dias = pd.date_range(fecha.min(), fecha.max(), freq="D")
    if tl_mes is None:
        tl_mes = tl_mensual(ruta_h5, lat, lon)
    else:
        tl_mes = np.asarray(tl_mes, dtype=float)
        if np.isnan(tl_mes).any():   # circular interpolation of the months without data
            x = np.arange(12)
            ok = np.isfinite(tl_mes)
            tl_mes = np.interp(x, np.concatenate([x[ok] - 12, x[ok], x[ok] + 12]), np.tile(tl_mes[ok], 3))
    tabla = pd.Series(interpolar_tl_diaria(dias, tl_mes), index=dias)
    tl = tabla.reindex(fecha).to_numpy()
    return np.where(np.isfinite(tl), tl, TL_FALLBACK)
