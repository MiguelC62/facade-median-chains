"""Reading of the original SMN xlsx files (1-min GHI) into a clean series per station.

Each file has its own format. Everything is brought here to (t, RAD, fuente) with naive t in the
time convention of the file itself; the time zone is set afterwards (see ZONA).

Formats:
  "fhm"   FECHA + HORA + MINUTO (MINUTO may come as a real: it is rounded, not truncated)
  "fh"    FECHA_HORA (Excel date-time: rounded to the minute)
  "adh"   YEAR + JULIAN DAY + HOUR as HHMM (1..2400; 2400 = 00:00 of the next day)
"""
import datetime as dt
import os

import numpy as np
import pandas as pd
from python_calamine import CalamineWorkbook

# (folder, file, sheet, format, {source_column: role})
ARCHIVOS = {
    "BAR": [("BARILOCHE", "RAD GLOB BAR 2018.xlsx", "Hoja1", "fhm", {"FECHA": "F", "HORA": "H", "MINUTO": "M", "RAD": "RAD"}),
            ("BARILOCHE", "RAD GLOB BAR 2019.xlsx", "Hoja1", "fhm", {"FECHA": "F", "HORA": "H", "MINUTO": "M", "RAD": "RAD"})],
    "BSAS": [("BS AS", "RAD GLOB BS AS 2022.xlsx", "ANUAL", "fh", {"FECHA_HORA": "F", "IRRADIANCIA (W/m2)": "RAD"}),
             ("BS AS", "RAD GLOB BS AS 2023.xlsx", "ANUAL", "fhm", {"FECHA": "F", "HORA": "H", "MINUTO": "M", "RAD": "RAD"})],
    "CR": [("COMODORO RIVADAVIA", "RAD GLOB CR 2022.xlsx", "ANUAL", "fh", {"FECHA": "F", "RAD": "RAD"}),
           ("COMODORO RIVADAVIA", "RAD GLOB CR 2023.xlsx", "Hoja1", "fh", {"FECHA": "F", "RAD": "RAD"})],
    "LQ": [("LA QUIACA", "RAD GLOB LQ 2022.xlsx", "ANUAL", "adh", {"AÑO": "A", "DIA JULIANO": "D", "HORA": "H", "IRRADIANCIA (W/m2)": "RAD"}),
           ("LA QUIACA", "RAD GLOB LQ 2023.xlsx", "ANUAL", "adh", {"AÑO": "A", "DIA JULIANO": "D", "HORA": "H", "IRRADIANCIA (W/m2)": "RAD"})],
    "MDZ": [("MENDOZA", "RAD GLOB MDZ 2023.xlsx", "ANUAL", "adh", {"AÑO": "A", "DIA": "D", "HORA": "H", "IRRAD (W/m2)": "RAD"}),
            ("MENDOZA", "RAD GLOB MDZ 2024.xlsx", "ANUAL", "adh", {"AÑO": "A", "DIA": "D", "HORA": "H", "IRRAD (W/m2)": "RAD"})],
    "NQN": [("NEUQUEN", "RAD GLOB NQN 2018.xlsx", "Hoja1", "fhm", {"FECHA": "F", "HORA": "H", "MINUTO": "M", "RAD": "RAD"}),
            ("NEUQUEN", "RAD GLOB NQN 2019.xlsx", "Hoja1", "fhm", {"FECHA": "F", "HORA": "H", "MINUTO": "M", "RAD": "RAD"})],
    "PIL": [("PILAR CDBA", "RAD GLOB PIL 2022 SAVERNET.xlsx", "ANUAL", "fh", {"FECHA_HORA": "F", "RAD": "RAD"}),
            ("PILAR CDBA", "RAD GLOB PIL 2023 SAVERNET.xlsx", "ANUAL", "fh", {"FECHA_HORA": "F", "RAD": "RAD"})],
    "RGL": [("RIO GALLEGOS", "RAD GLOB RGL 2022.xlsx", "ANUAL", "fh", {"FECHA_HORA": "F", "RAD": "RAD"}),
            ("RIO GALLEGOS", "RAD GLOB RGL 2023.xlsx", "ANUAL", "fh", {"FECHA_HORA": "F", "RAD": "RAD"})],
    "TUC": [("TUCUMAN", "RAD GLOB TUC 2017.xlsx", "Hoja2", "fhm", {"FECHA ": "F", "HORA": "H", "MINUTO": "M", "IRRAD (W/m2)": "RAD"}),
            ("TUCUMAN", "RAD GLOB TUC 2018.xlsx", "Hoja1", "fhm", {"FECHA ": "F", "HORA": "H", "MINUTO": "M", "IRRAD (W/m2)": "RAD"})],
    "USH": [("USHUAHIA", "RAD GLOB USH 2022.xlsx", "ANUAL", "adh", {"AÑO": "A", "DIA JULIANO": "D", "HORA": "H", "IRRADIANCIA(W/m2)": "RAD"}),
            ("USHUAHIA", "RAD GLOB USH 2023.xlsx", "CR10", "adh", {"AÑO": "A", "DIA JULIANO": "D", "HORA": "H", "IRRADIANCIA(W/m2)": "RAD"}),
            ("USHUAHIA", "RAD GLOB USH 2023.xlsx", "CR1000", "fh", {"FECHA_HORA": "F", "GHI_W_m2": "RAD"})],
}


def _a_timestamp(v):
    if isinstance(v, dt.datetime):
        return pd.Timestamp(v)
    if isinstance(v, dt.date):
        return pd.Timestamp(v)
    return pd.NaT


def leer_hoja(ruta, hoja, formato, cols):
    d = CalamineWorkbook.from_path(ruta).get_sheet_by_name(hoja).to_python()
    enc = [str(c) for c in d[0]]
    idx = {rol: enc.index(c) for c, rol in cols.items()}
    filas = d[1:]
    x = pd.DataFrame({rol: [r[i] if i < len(r) else None for r in filas] for rol, i in idx.items()})
    x["RAD"] = pd.to_numeric(x["RAD"].replace("", np.nan), errors="coerce")
    if formato == "fhm":
        f = x["F"].map(_a_timestamp).dt.normalize()
        h = pd.to_numeric(x["H"], errors="coerce"); m = pd.to_numeric(x["M"], errors="coerce")
        x["t"] = f + pd.to_timedelta(h, unit="h") + pd.to_timedelta(np.round(m), unit="m")
        x["M_no_entero"] = (m - np.round(m)).abs() > 1e-6
        x["M_floor_distinto"] = np.floor(m) != np.round(m)
    elif formato == "fh":
        x["t"] = x["F"].map(_a_timestamp).dt.round("min")
    elif formato == "adh":
        a = pd.to_numeric(x["A"], errors="coerce"); dj = pd.to_numeric(x["D"], errors="coerce")
        hh = pd.to_numeric(x["H"], errors="coerce")
        base = pd.to_datetime(a.astype("Int64").astype(str) + "-01-01", errors="coerce")
        x["t"] = (base + pd.to_timedelta(dj - 1, unit="D") + pd.to_timedelta(hh // 100, unit="h")
                  + pd.to_timedelta(hh % 100, unit="m"))
        x["HHMM_invalido"] = ((hh % 100) >= 60) | (hh > 2400) | (hh < 0)
    x["fuente"] = f"{os.path.basename(ruta)}|{hoja}"
    x["fila_xlsx"] = np.arange(2, len(x) + 2)
    keep = ["t", "RAD", "fuente", "fila_xlsx"] + [c for c in ("M_no_entero", "M_floor_distinto", "HHMM_invalido") if c in x]
    return x[keep]


def leer_estacion(raiz, est):
    return pd.concat([leer_hoja(os.path.join(raiz, c, a), h, f, cols) for c, a, h, f, cols in ARCHIVOS[est]],
                     ignore_index=True)
