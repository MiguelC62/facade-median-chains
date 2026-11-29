"""Hourly input for the paper pipeline (factor "resolution / GHI input" of the method rule).

Only what is tied to the 1-min step changes; models and coefficients stay as in the paper:
  H1  GHI: hourly mean, labelled at the middle of the clock hour (hh:30 UTC); solar geometry,
      Ion, AST, AM are computed at hh:30 by the pipeline.
        solrad1h: mean of the SOLRAD minutes with ghi_flag 0, hours with > 75 % valid minutes
                  (> 45 of 60), minutes labelled by their start (A2).
        nsrdb1h:  NSRDB GOES v4 aggregated 4 km hourly GHI (value stamped hh:30 = mean of the
                  clock hour, checked against SOLRAD).
  H2  Neighbours: psi (indices.indice_persistencia_minutos) and the DIRINT/DIRINDEX neighbours
      (separacion._vecinos) use t +/- 1 h instead of t +/- 1 min (same day rule).
  H3  Clear sky and AOD: hourly mean of the 1-min McClear (and McClear verbose AOD) files,
      labelled hh:30, in data/baseline_raw_1h/ (same layout as data/baseline_raw/).
      Option --clear-sky nsrdb (run_baseline.py): NSRDB's own clear sky at hh:30 instead
      (prepare_nsrdb_clearsky_raw, data/baseline_raw_1h_nsrdbcs); CAMS AOD unchanged.
  H5  A row is not dropped because the next hour is missing (pipeline rule kept at 1 min); psi
      then uses the previous hour only, as the pipeline already does at the day edges.
  H4  kt_hora equals kt and Kd_engerer2h equals Kd_engerer2 (one row per hour); Engerer2, Yang4,
      Yang5, Starke and the others keep their 1-min coefficients.
"""
import glob
import os
import shutil

import numpy as np
import pandas as pd

import site_slc as S

DATA_RAW_1H = S.DATA_RAW + "_1h"          # data/baseline_raw_1h (SLC), data/baseline_raw_golden_1h
STEP = pd.Timedelta(hours=1)

ADAPTATIONS_1H = {
    "H1_ghi": "Hourly mean GHI labelled hh:30 UTC; geometry at hh:30 (solrad1h: > 45 valid minutes; "
              "nsrdb1h: NSRDB aggregated 4 km).",
    "H2_neighbours": "psi and DIRINT/DIRINDEX neighbours at t +/- 1 h (pipeline uses t +/- 1 min).",
    "H3_clear_sky": "Hourly mean of 1-min McClear and McClear-verbose AOD, labelled hh:30.",
    "H5_last_hour": "Rows are not dropped when the next hour is missing (would drop the last daylight hour).",
    "H4_coefficients": "All models keep their 1-min coefficients; kt_hora = kt, Kd_engerer2h = Kd_engerer2.",
}


# ------------------------------------------------------------------ H2: neighbours
def enable_hourly_neighbours():
    from bipv_chain import indices as I
    from bipv_chain import separacion as SEP

    def psi_hourly(tm, kt):
        tm = pd.DatetimeIndex(tm).tz_convert("UTC")
        s = pd.Series(np.asarray(kt, float), index=tm)
        ant = s.reindex(tm - STEP).to_numpy()
        sig = s.reindex(tm + STEP).to_numpy()
        dia = tm.tz_convert(I.TZ_AR).date
        ant = np.where((tm - STEP).tz_convert(I.TZ_AR).date == dia, ant, np.nan)
        sig = np.where((tm + STEP).tz_convert(I.TZ_AR).date == dia, sig, np.nan)
        k = s.to_numpy()
        val = ~np.isnan(k)
        psi = np.full(len(k), np.nan)
        mid = val & ~np.isnan(ant) & ~np.isnan(sig)
        ini = val & np.isnan(ant) & ~np.isnan(sig)
        fin = val & ~np.isnan(ant) & np.isnan(sig)
        psi[mid] = (ant[mid] + sig[mid]) / 2
        psi[ini] = sig[ini]
        psi[fin] = ant[fin]
        psi = np.minimum(np.maximum(psi, 0), 1.1)
        psi[~np.isfinite(psi)] = np.nan
        # H5: the pipeline drops rows whose next step is missing (harmless at 1 min); at 1 h that
        # would drop the last daylight hour of every day, so only a missing current kt drops a row.
        return psi, np.where(np.isnan(sig), k, sig)

    def vecinos_hourly(kp, d, por_minuto):
        if not por_minuto:
            return np.append(kp[1:], np.nan), np.insert(kp[:-1], 0, np.nan)
        tm = pd.DatetimeIndex(d["Tm_utc"]).tz_convert("UTC")
        s = pd.Series(kp, index=tm)
        s = s[~s.index.duplicated()]
        return s.reindex(tm + STEP).to_numpy(), s.reindex(tm - STEP).to_numpy()

    I.indice_persistencia_minutos = psi_hourly
    SEP._vecinos = vecinos_hourly


# ------------------------------------------------------------------ H3: hourly inputs
def prepare_hourly_raw(src=S.DATA_RAW, dst=DATA_RAW_1H, redo=False):
    """Copies the non-minute inputs and writes hourly-mean McClear files (labelled hh:30)."""
    for sub in ("datos_SMN", "turbidez", "datos_PVGIS/horizontal", "datos_ERA5", "albedo"):
        os.makedirs(os.path.join(dst, sub), exist_ok=True)
        for f in glob.glob(os.path.join(src, sub, "*")):
            g = os.path.join(dst, sub, os.path.basename(f))
            # copy when missing, when --redo, or when the source changed (e.g. site parameters re-written by
            # prepare_baseline_inputs.py site): a stale copy would run the hourly models with old tp / kgc
            if os.path.isfile(f) and (redo or not os.path.exists(g) or os.path.getmtime(f) > os.path.getmtime(g)):
                shutil.copyfile(f, g)
    for sub in ("datos_CAMS", "datos_CAMS_verbose"):
        os.makedirs(os.path.join(dst, sub), exist_ok=True)
        for f in sorted(glob.glob(os.path.join(src, sub, "mcclear_*.csv"))):
            g = os.path.join(dst, sub, os.path.basename(f))
            if os.path.exists(g) and not redo:
                continue
            m = pd.read_csv(f, index_col=0, parse_dates=True)
            m.index = pd.DatetimeIndex(m.index).tz_convert("UTC")
            num = m.select_dtypes("number")
            h = num.groupby(num.index.floor("h")).mean()
            h.index = h.index + pd.Timedelta(minutes=30)
            h.index.name = None
            h.to_csv(g)
    return dst


def prepare_nsrdb_clearsky_raw(nsrdb_dir=None, src=None, redo=False):
    """Hourly data root whose clear sky is NSRDB's own (ghi_clear, dni_clear, dhi_clear at hh:30) instead of the
    hourly-mean McClear (option --clear-sky nsrdb of run_baseline.py; one change: everything else, including the
    CAMS AOD of datos_CAMS_verbose, is the same as in data/baseline_raw[_golden]_1h).

    The NSRDB values are written in the McClear file layout (datos_CAMS/mcclear_<STATION>_<YYYY-MM>.csv), so the
    pipeline reads them unchanged: ghi_clear, dni_clear, dhi_clear and bhi_clear = ghi_clear - dhi_clear (NSRDB
    closes dhi + dni cos Z = ghi to 1e-5). Data root: data/baseline_raw[_golden]_1h_nsrdbcs.
    This is the clear sky the Utah engine can use per pixel (McClear is not available per 4-km pixel)."""
    nsrdb_dir = nsrdb_dir or NSRDB_DIR
    src = src or prepare_hourly_raw(redo=redo)
    dst = src + "_nsrdbcs"
    for root, _, files in os.walk(src):
        rel = os.path.relpath(root, src)
        if rel.split(os.sep)[0] == "datos_CAMS":
            continue
        os.makedirs(os.path.join(dst, rel), exist_ok=True)
        for f in files:
            a, b = os.path.join(root, f), os.path.join(dst, rel, f)
            if redo or not os.path.exists(b) or os.path.getmtime(a) > os.path.getmtime(b):
                shutil.copyfile(a, b)
    out = os.path.join(dst, "datos_CAMS")
    os.makedirs(out, exist_ok=True)
    fs = sorted(glob.glob(os.path.join(nsrdb_dir, f"nsrdb_aggregated_{S.NSRDB_NAME}_*_60min.csv")))
    if not fs:
        raise FileNotFoundError(f"no NSRDB hourly files in {nsrdb_dir}")
    newest = max(os.path.getmtime(f) for f in fs)
    n = pd.concat([pd.read_csv(f, usecols=["time_utc", "ghi_clear", "dni_clear", "dhi_clear"]) for f in fs])
    n.index = pd.DatetimeIndex(pd.to_datetime(n.pop("time_utc"), utc=True))
    n = n[~n.index.duplicated()].sort_index()        # local-year files overlap at the UTC month edges
    if not (n.index.minute == 30).all():
        raise ValueError(f"{nsrdb_dir}: NSRDB hourly files not stamped at hh:30")
    n["bhi_clear"] = (n["ghi_clear"] - n["dhi_clear"]).clip(lower=0)
    n = n[["ghi_clear", "bhi_clear", "dhi_clear", "dni_clear"]]
    for mes, g in n.groupby(n.index.tz_convert(None).to_period("M")):
        h = os.path.join(out, f"mcclear_{S.STATION}_{mes}.csv")
        if redo or not os.path.exists(h) or newest > os.path.getmtime(h):
            g.to_csv(h)
    return dst


# ------------------------------------------------------------------ H1: hourly GHI
def solrad_hourly(minutes):
    """minutes: SOLRAD frame indexed by minute start (UTC) with ghi, ghi_flag."""
    ok = minutes["ghi"].notna() & (minutes["ghi_flag"].fillna(1) == 0)
    g = minutes.loc[ok, "ghi"]
    hour = g.index.floor("h")
    agg = g.groupby(hour).agg(["mean", "size"])
    agg = agg[agg["size"] > 45]
    return pd.Series(agg["mean"].to_numpy(), index=agg.index + pd.Timedelta(minutes=30))


NSRDB_DIR = os.path.join(S.ROOT, "data", "nsrdb", S.NSRDB_NAME)


def nsrdb_hourly(year, folder=NSRDB_DIR):
    """NSRDB aggregated hourly GHI for the local (MST) year, labelled hh:30 UTC."""
    fr = []
    for y in (year - 1, year, year + 1):
        f = os.path.join(folder, f"nsrdb_aggregated_{S.NSRDB_NAME}_{y}_60min.csv")
        if os.path.exists(f):
            fr.append(pd.read_csv(f, usecols=["time_utc", "ghi"]))
    n = pd.concat(fr)
    t = pd.to_datetime(n["time_utc"], utc=True)
    s = pd.Series(n["ghi"].to_numpy(float), index=pd.DatetimeIndex(t))
    s = s[~s.index.duplicated()].sort_index()
    if not (s.index.minute == 30).all():
        raise ValueError("NSRDB hourly file not stamped at hh:30")
    return s
