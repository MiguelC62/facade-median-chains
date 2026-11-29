"""Reading of the SMN date and conversion to UTC.

`SMN_total.csv` stores FECHA as text "2018-12-13T14:00:00Z". The digits
are Argentine LOCAL TIME (fixed UTC-3, no daylight saving since 2009);
the "Z" is a wrong label.

    modo="produccion": digits = local time UTC-3  -> Tm_utc = digits + 3 h
    modo="legado_v7" : digits taken as UTC        -> Tm_utc = digits
                       (what V7 actually does, through fread())
"""

import pandas as pd

from . import validar_modo

OFFSET_ARGENTINA_H = -3  # UTC-3 fijo


def parsear_fecha_smn(fecha_texto, modo="produccion"):
    """SMN FECHA text -> tz-aware DatetimeIndex in UTC."""
    validar_modo(modo)
    txt = (pd.Series(fecha_texto, dtype="string")
           .str.strip().str.replace("T", " ", n=1, regex=False)
           .str.replace(r"Z$", "", regex=True))
    ingenuo = pd.to_datetime(txt, format="%Y-%m-%d %H:%M:%S", errors="coerce")
    if modo == "legado_v7":
        return pd.DatetimeIndex(ingenuo).tz_localize("UTC")
    local = pd.DatetimeIndex(ingenuo).tz_localize(f"Etc/GMT{-OFFSET_ARGENTINA_H:+d}")
    return local.tz_convert("UTC")


def eliminar_filas_na(datos):
    """Replica of eliminar_filas_na() of V7: removes rows with FECHA NA and RAD <= 4.

    Rows with FECHA NA and RAD > 4 are kept (V7 only warns); afterwards
    generar_archivo_datos() rejects them because it requires Tm without NA.
    """
    rad = pd.to_numeric(datos["RAD"].astype(str).str.strip(), errors="coerce")
    eliminar = datos["FECHA"].isna() & (rad <= 4)
    out = datos.loc[~eliminar].copy()
    out["RAD"] = rad[~eliminar]
    return out


def leer_smn(ruta, modo="produccion", lugares=None):
    """Reads SMN_total.csv (FECHA, LUGAR, RAD) and returns Tm_utc, LUGAR, Gh."""
    df = pd.read_csv(ruta, dtype={"FECHA": "string", "LUGAR": "string"})
    if lugares is not None:
        df = df[df["LUGAR"].isin(lugares)]
    df = eliminar_filas_na(df)
    df["Tm_utc"] = parsear_fecha_smn(df["FECHA"], modo=modo)
    if df["Tm_utc"].isna().any():
        raise ValueError("Some FECHA values could not be converted (V7 stops in this case).")
    return df.rename(columns={"RAD": "Gh"})[["Tm_utc", "LUGAR", "Gh"]].reset_index(drop=True)
