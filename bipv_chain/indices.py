"""Clearness and persistence indices (generar_archivo_datos() of V7, steps 6-7).

Replica of calc_kt, calc_ktp, indice_persistencia, kt_diario, kt_hora,
calc_Kcs and Dktc (ChainPV_facadeV7.R, l. 401-598), in the same order as V7:

  kt, ktp, psi -> psi := NA if kt or kt(next row) is NA
  -> kt_daily, kt_hora, Kcs  (on the rows that survived the filters)
  -> hard filter: rows with kt or psi NA are removed
  -> dKtc, Kde

Fidelity notes:
  * "Day" of psi and kt_daily = date of Tm in Buenos Aires time.
    In legado_v7, Tm are local digits taken as UTC, so that day
    ends at 03:00 local; in production, at local midnight.
  * psi uses the previous/next row within the day among the rows left
    after the filters, not the contiguous minute.
  * kt_hora groups by UTC hour of Tm.
  * The df must be sorted by Tm (V7 sorts in indice_persistencia and
    assigns back without re-sorting: this is only correct if the input is already sorted).
"""

import numpy as np
import pandas as pd

TZ_AR = "America/Argentina/Buenos_Aires"


def calc_kt(Gh, Ioh, Z):
    Gh, Ioh, Z = (np.asarray(x, float) for x in (Gh, Ioh, Z))
    ok = (Z < 85) & (Ioh > 20) & (Gh > 0) & (Gh <= 1.2 * Ioh)
    kt = np.full(len(Gh), np.nan)
    kt[ok] = np.clip(Gh[ok] / Ioh[ok], 0, 1)
    return kt


def calc_ktp(kt, AM):
    with np.errstate(invalid="ignore", divide="ignore"):
        f = 0.1 + 1.031 * np.exp(-1.4 / (0.9 + 9.4 / np.asarray(AM, float)))
        return np.maximum(0, np.minimum(np.asarray(kt, float) / f, 1.1))


def indice_persistencia(tm, kt):
    """psi: mean of the previous and next kt within the local day (edges: the neighbour)."""
    s = pd.DataFrame({"kt": np.asarray(kt, float)})
    s["dia"] = pd.DatetimeIndex(tm).tz_convert(TZ_AR).date
    ant = s.groupby("dia", sort=False)["kt"].shift(1).to_numpy()
    sig = s.groupby("dia", sort=False)["kt"].shift(-1).to_numpy()
    kt = s["kt"].to_numpy()
    val = ~np.isnan(kt)
    psi = np.full(len(kt), np.nan)
    mid = val & ~np.isnan(ant) & ~np.isnan(sig)
    ini = val & np.isnan(ant) & ~np.isnan(sig)
    fin = val & ~np.isnan(ant) & np.isnan(sig)
    psi[mid] = (ant[mid] + sig[mid]) / 2
    psi[ini] = sig[ini]
    psi[fin] = ant[fin]
    psi = np.minimum(np.maximum(psi, 0), 1.1)
    psi[~np.isfinite(psi)] = np.nan
    return psi


def kt_diario(tm, Gh, Ioh):
    d = pd.DataFrame({"Gh": np.asarray(Gh, float), "Ioh": np.asarray(Ioh, float)})
    d["dia"] = pd.DatetimeIndex(tm).tz_convert(TZ_AR).date
    gh = d["Gh"].where(d["Gh"] >= 0, 0.0).fillna(0.0)
    ioh = d["Ioh"].where(d["Ioh"] > 0, 0.0).fillna(0.0)
    sg = gh.groupby(d["dia"]).transform("sum")
    si = ioh.groupby(d["dia"]).transform("sum")
    k = np.where(si > 0, sg / si.where(si > 0), np.nan)
    return np.minimum(np.maximum(k, 0), 1.1)


def kt_hora(tm, Gh, Ioh):
    hora = pd.DatetimeIndex(tm).tz_convert("UTC").floor("h")
    d = pd.DataFrame({"Gh": np.asarray(Gh, float), "Ioh": np.asarray(Ioh, float), "h": hora})
    gh = d.groupby("h")["Gh"].transform("mean").to_numpy()
    ioh = d.groupby("h")["Ioh"].transform("mean").to_numpy()
    return np.minimum(np.maximum(gh / np.maximum(ioh, 1e-6), 0), 1)


def calc_Kcs(Gh, Ics, Z):
    Gh, Ics, Z = (np.asarray(x, float) for x in (Gh, Ics, Z))
    ok = (Z < 85) & (Ics > 0)
    k = np.full(len(Gh), np.nan)
    k[ok] = Gh[ok] / Ics[ok]
    k = np.maximum(k, 0)
    k[k > 1.5] = 1.5
    return k


def dktc_kde(Gh, Ioh, Ics, kt, umbral=0.015):
    Gh, Ioh, Ics, kt = (np.asarray(x, float) for x in (Gh, Ioh, Ics, kt))
    val = ~np.isnan(kt)
    dk = np.full(len(Gh), np.nan)
    kde = np.full(len(Gh), np.nan)
    dk[val] = Ics[val] / Ioh[val] - kt[val]
    nube = Gh - Ics
    nube[nube < umbral] = 0
    kde[val] = np.maximum(nube[val] / Gh[val], 0)
    return dk, kde


def indice_persistencia_minutos(tm, kt):
    """D10, production: psi with the contiguous minutes (t-1 min, t+1 min) of the same
    local day. If one neighbour is missing the other is used; if both are missing, NA."""
    tm = pd.DatetimeIndex(tm).tz_convert("UTC")
    s = pd.Series(np.asarray(kt, float), index=tm)
    ant = s.reindex(tm - pd.Timedelta(minutes=1)).to_numpy()
    sig = s.reindex(tm + pd.Timedelta(minutes=1)).to_numpy()
    dia = tm.tz_convert(TZ_AR).date
    dia_ant = (tm - pd.Timedelta(minutes=1)).tz_convert(TZ_AR).date
    dia_sig = (tm + pd.Timedelta(minutes=1)).tz_convert(TZ_AR).date
    ant = np.where(dia_ant == dia, ant, np.nan)
    sig = np.where(dia_sig == dia, sig, np.nan)
    kt = s.to_numpy()
    val = ~np.isnan(kt)
    psi = np.full(len(kt), np.nan)
    mid = val & ~np.isnan(ant) & ~np.isnan(sig)
    ini = val & np.isnan(ant) & ~np.isnan(sig)
    fin = val & ~np.isnan(ant) & np.isnan(sig)
    psi[mid] = (ant[mid] + sig[mid]) / 2
    psi[ini] = sig[ini]
    psi[fin] = ant[fin]
    psi = np.minimum(np.maximum(psi, 0), 1.1)
    psi[~np.isfinite(psi)] = np.nan
    return psi, sig


def calcular_indices(df, modo="legado_v7"):
    """df sorted by Tm_utc, already filtered (calidad.filtros_ghi). Returns df with
    kt, ktp, psi, kt_daily, kt_hora, Kcs, dKtc, Kde, after the V7 hard filter."""
    df = df.copy()
    tm = df["Tm_utc"]
    df["kt"] = calc_kt(df["Gh"], df["Ioh"], df["Z"])
    df["ktp"] = calc_ktp(df["kt"], df["AM"])
    kt = df["kt"].to_numpy()
    if modo == "legado_v7":
        psi = indice_persistencia(tm, df["kt"])
        kt_sig = np.append(kt[1:], np.nan)          # shift(kt, "lead") global (next row)
    else:                                           # D10: contiguous minutes
        psi, kt_sig = indice_persistencia_minutos(tm, kt)
    psi[np.isnan(kt) | np.isnan(kt_sig)] = np.nan
    df["psi"] = psi
    df["kt_daily"] = kt_diario(tm, df["Gh"], df["Ioh"])
    df["kt_hora"] = kt_hora(tm, df["Gh"], df["Ioh"])
    df["Kcs"] = calc_Kcs(df["Gh"], df["Ics"], df["Z"])
    df = df[df["kt"].notna() & df["psi"].notna()].copy()
    df["dKtc"], df["Kde"] = dktc_kde(df["Gh"], df["Ioh"], df["Ics"], df["kt"])
    return df
