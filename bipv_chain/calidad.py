"""GHI quality filters (generar_archivo_datos() of V7, steps 3-5).

They are applied in this order and REMOVE rows:
  3. Hard physical filter: 0 <= Gh <= 1.5 * Ics
  4. BSRN PPL: -4 <= Gh <= 1.5 * cosZ^1.2 * Ion + 100
     BSRN ERL: -2 <= Gh <= 1.2 * cosZ^1.2 * Ion + 50
  5. Gh and Ioh not NA
cosZ without floor (cosine of the zenith); with the sun below the horizon cosZ^1.2 is NaN
and the row is dropped, as in data.table.
"""

import numpy as np
import pandas as pd


def filtros_ghi(df, devolver_conteo=False):
    """df with Gh, Ics, cosZ, Ion, Ioh. Returns the filtered df (and the count per filter)."""
    conteo = {"entrada": len(df)}
    gh = df["Gh"].to_numpy(float)

    m = (gh >= 0) & (gh <= 1.5 * df["Ics"].to_numpy(float))
    df = df[m]; conteo["tras_fisico_1.5Ics"] = len(df)

    with np.errstate(invalid="ignore"):
        c12 = df["cosZ"].to_numpy(float) ** 1.2
    gh = df["Gh"].to_numpy(float); ion = df["Ion"].to_numpy(float)
    m = (gh >= -4) & (gh <= 1.5 * c12 * ion + 100)
    df = df[m]; conteo["tras_BSRN_PPL"] = len(df)

    with np.errstate(invalid="ignore"):
        c12 = df["cosZ"].to_numpy(float) ** 1.2
    gh = df["Gh"].to_numpy(float); ion = df["Ion"].to_numpy(float)
    m = (gh >= -2) & (gh <= 1.2 * c12 * ion + 50)
    df = df[m]; conteo["tras_BSRN_ERL"] = len(df)

    df = df[df["Gh"].notna() & df["Ioh"].notna()]
    conteo["tras_NA"] = len(df)
    return (df, conteo) if devolver_conteo else df
