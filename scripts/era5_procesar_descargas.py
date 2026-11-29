"""
Step 2 of the manual workflow: once the 3-4 .nc files have been downloaded
by hand from the CDS web site (one per group, see era5_mostrar_areas.py) and
saved as data/era5_raw/era5_grupo_<nombre>.nc, this script opens
each one, extracts the series of each station of the group (nearest grid
point) and computes RH with the Magnus formula from t2m/d2m.

It does not depend on cdsapi -- it only reads local files already downloaded.

Usage:
    python scripts/era5_procesar_descargas.py
"""

from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

# Must be the SAME dictionary used in era5_mostrar_areas.py
# (same groups, same stations, same years).
from era5_mostrar_areas import GRUPOS

OUTPUT_DIR = Path(__file__).parent.parent / "data" / "era5_raw"


def _colapsar_dimensiones_extra(ds):
    """
    The new CDS interface adds 'number' (ensemble member --
    the reanalysis has only 1) and sometimes 'expver' (final ERA5 vs.
    preliminary ERA5T, which appears when the request includes very recent months
    that do not have the final version yet). Neither exists
    in the old format -- they are removed here so as not to touch the
    rest of the function.
    """
    if "number" in ds.dims:
        ds = ds.squeeze("number", drop=True)

    if "expver" in ds.dims:
        if ds.sizes["expver"] > 1:
            # Merge final ERA5 + ERA5T: a value is filled from the
            # other where missing (combine_first), instead of keeping
            # a single version and losing rows.
            partes = [ds.sel(expver=e) for e in ds["expver"].values]
            ds_combinado = partes[0]
            for parte in partes[1:]:
                ds_combinado = ds_combinado.combine_first(parte)
            ds = ds_combinado
        else:
            ds = ds.squeeze("expver", drop=True)

    return ds


def _variable_tiempo(ds_o_punto):
    """
    Compatibility with the two names that CDS uses for the time
    axis depending on the interface version: 'time' (old format) or
    'valid_time' (new format).
    """
    if "time" in ds_o_punto.variables:
        return ds_o_punto["time"]
    if "valid_time" in ds_o_punto.variables:
        return ds_o_punto["valid_time"]
    raise KeyError(
        "Neither 'time' nor 'valid_time' found in the file -- "
        f"available variables: {list(ds_o_punto.variables)}"
    )


def calcular_RH_desde_ERA5(archivo_nc, lat, lon):
    """
    Opens the NetCDF, selects the grid point nearest to
    (lat, lon), and computes RH (%) with Magnus (Alduchov & Eskridge, 1996)
    from t2m/d2m (in Kelvin in ERA5 -- converted to
    °C here).
    """
    ds = xr.open_dataset(archivo_nc)
    ds = _colapsar_dimensiones_extra(ds)

    punto = ds.sel(latitude=lat, longitude=lon, method="nearest")

    t2m_C = punto["t2m"].values - 273.15
    d2m_C = punto["d2m"].values - 273.15

    RH = 100 * (
        np.exp((17.625 * d2m_C) / (243.04 + d2m_C))
        / np.exp((17.625 * t2m_C) / (243.04 + t2m_C))
    )
    RH = np.clip(RH, 0, 100)

    tiempos = pd.to_datetime(_variable_tiempo(punto).values)

    return pd.DataFrame({
        "Tm_ERA5": tiempos,
        "T2m_ERA5": t2m_C,
        "RH": RH,
    })


def resolver_archivo_grupo_anio(nombre_grupo, anio):
    """
    Returns the list of .nc files to open for (group, year):
    - if the file of the full year exists, that one only;
    - otherwise, looks for the two half-years (_S1, _S2) and returns both
      (they are concatenated in calcular_RH_desde_ERA5_multi);
    - if it finds neither, returns an empty list.
    """
    archivo_anual = OUTPUT_DIR / f"era5_grupo_{nombre_grupo}_{anio}.nc"
    if archivo_anual.exists():
        return [archivo_anual]

    semestres = [
        OUTPUT_DIR / f"era5_grupo_{nombre_grupo}_{anio}_S1.nc",
        OUTPUT_DIR / f"era5_grupo_{nombre_grupo}_{anio}_S2.nc",
    ]
    if all(s.exists() for s in semestres):
        return semestres

    return []


def calcular_RH_desde_ERA5_multi(archivos_nc, lat, lon):
    """
    Like calcular_RH_desde_ERA5, but accepts a list of 1 or 2
    files (full year, or the two half-years) and concatenates the
    result sorted by time.
    """
    partes = [calcular_RH_desde_ERA5(a, lat, lon) for a in archivos_nc]
    df = pd.concat(partes, ignore_index=True)
    return df.sort_values("Tm_ERA5").reset_index(drop=True)


def main():
    for nombre_grupo, grupo in GRUPOS.items():
        estaciones = grupo["estaciones"]

        for nombre_est, cfg in estaciones.items():
            partes_estacion = []

            for anio in cfg["anios"]:
                archivos = resolver_archivo_grupo_anio(nombre_grupo, anio)
                if not archivos:
                    print(f"⚠️ {nombre_est} ({anio}): missing "
                          f"era5_grupo_{nombre_grupo}_{anio}.nc (or its two "
                          f"half-years _S1/_S2) -- not downloaded yet, "
                          f"skipped for now.")
                    continue

                df_anio = calcular_RH_desde_ERA5_multi(archivos, cfg["lat"], cfg["lon"])
                df_anio = df_anio[df_anio["Tm_ERA5"].dt.year.astype(str) == anio]
                partes_estacion.append(df_anio)

            if not partes_estacion:
                continue

            df = pd.concat(partes_estacion, ignore_index=True)
            df = df.sort_values("Tm_ERA5").reset_index(drop=True)

            salida_csv = OUTPUT_DIR / f"era5_RH_{nombre_est}.csv"
            df.to_csv(salida_csv, index=False)
            print(f"{nombre_est} -> {salida_csv} "
                  f"({len(df)} rows, mean RH={df['RH'].mean():.1f}%)")


if __name__ == "__main__":
    main()