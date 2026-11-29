"""Baseline: the BIPV paper pipeline (bipv_chain, tag paper-v7, mode "produccion") run unchanged at
Salt Lake City with SOLRAD 1-min GHI (or Golden with SRRL BMS 1-min GHI when UTAH_SITE=golden, see
site_slc.py). Only the input adapters listed in site_slc.ADAPTATIONS differ
from the paper. The settings are the ones of the paper dataset v7:
    --modo-rayleigh recortar --cielo-despejado mcclear --aod cams --pvgis-desfase -30

Each local (MST) year is run in its own folder:
    results/baseline_slc/<year>/_trabajo/serie_SLC_produccion.parquet   (GHI, inputs, indices, Kd_*, Dh_*)
    results/baseline_slc/<year>/SLC/techo/optima_norte.parquet           (GTI, Gc, P per chain)
    results/baseline_slc/<year>/SLC/fachada/vertical_*.parquet
    results/baseline_slc/<year>/_trabajo/solrad_measured.parquet         (measured GHI/DNI/DHI + flags)
    results/baseline_slc/<year>/run_log.json                             (settings, adaptations, versions)

Example (from Utah_Index\\scripts\\baseline):
    & $PY run_baseline.py --years 2023                 # one year first
    & $PY run_baseline.py --years 2023 --only-series   # separation only (fast check)

Ablations (one factor at a time) reuse the same options as the paper generator, e.g.
    --rayleigh invalidar   or   --clear-sky ineichen   or   --aod tl
and must be written to a different --out folder.
"""
import argparse
import glob
import json
import os
import platform
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import site_slc as S  # noqa: E402
import hourly_input as H  # noqa: E402

sys.path.insert(0, S.BIPV_PATH)
from bipv_chain import pipeline, indices  # noqa: E402
from bipv_chain.solar import superficies  # noqa: E402
from bipv_chain.solar.superficies import SUPERFICIES  # noqa: E402

LABEL_SHIFT_S = -60   # A2


def apply_site_adaptations(data_raw):
    """A3, A4 and the data root. Nothing inside the models is changed."""
    pipeline.fijar_raiz_datos(data_raw)
    indices.TZ_AR = S.LOCAL_TZ
    superficies._AZIMUT["optima_norte"] = S.ROOF_AZIMUTH


def read_solrad_year(year, solrad_root):
    """SOLRAD files of the local year plus the neighbouring days needed to cover it in UTC."""
    import pvlib
    files = []
    for y in (year - 1, year, year + 1):
        files += sorted(glob.glob(os.path.join(solrad_root, str(y), "*.dat")))
    ini = pd.Timestamp(f"{year}-01-01", tz=S.LOCAL_TZ).tz_convert("UTC")
    fin = pd.Timestamp(f"{year + 1}-01-01", tz=S.LOCAL_TZ).tz_convert("UTC")
    keep = []
    for f in files:   # slcYYDDD.dat: keep only days within one day of the local year
        yy, ddd = int(os.path.basename(f)[3:5]), int(os.path.basename(f)[5:8])
        day = pd.Timestamp(f"{2000 + yy}-01-01", tz="UTC") + pd.Timedelta(days=ddd - 1)
        if ini - pd.Timedelta(days=1) <= day <= fin:
            keep.append(f)
    if not keep:
        sys.exit(f"No SOLRAD files for {year} in {solrad_root}")
    df = pd.concat([pvlib.iotools.read_solrad(f)[0] for f in keep])
    df = df[~df.index.duplicated()].sort_index()
    t = df.index.tz_convert("UTC") + pd.Timedelta(seconds=LABEL_SHIFT_S)
    df.index = t
    return df[(t >= ini) & (t < fin)]


BMS_COLS = {"ghi": "Global CMP22 (vent/cor) [W/m^2]", "dhi": "Diffuse CM22-1 (vent/cor) [W/m^2]",
            "dni": "Direct CHP1-1 [W/m^2]", "solar_zenith": "Zenith Angle [degrees]"}


def read_bms_year(year, root):
    """SRRL BMS monthly files (download_midc.py) covering the local year, in the SOLRAD layout used below:
    ghi, dni, dhi, *_flag (0 = finite and within the BSRN physically possible limits), solar_zenith."""
    import pvlib
    ini = pd.Timestamp(f"{year}-01-01", tz=S.LOCAL_TZ).tz_convert("UTC")
    fin = pd.Timestamp(f"{year + 1}-01-01", tz=S.LOCAL_TZ).tz_convert("UTC")
    parts = []
    for mes in pd.period_range(f"{year - 1}-12", f"{year + 1}-01", freq="M"):
        f = os.path.join(root, f"BMS_{mes}.csv")
        if os.path.exists(f):
            d = pd.read_csv(f, usecols=["time_utc"] + list(BMS_COLS.values()))
            d.index = pd.DatetimeIndex(pd.to_datetime(d.pop("time_utc"), utc=True))
            parts.append(d.rename(columns={v: k for k, v in BMS_COLS.items()}))
    if not parts:
        sys.exit(f"No BMS files for {year} in {root}")
    df = pd.concat(parts)
    df = df[~df.index.duplicated()].sort_index().apply(pd.to_numeric, errors="coerce")
    s0 = pvlib.irradiance.get_extra_radiation(df.index).to_numpy()
    mu = np.clip(np.cos(np.radians(df["solar_zenith"].to_numpy())), 0, None)
    lim = {"ghi": 1.5 * s0 * mu ** 1.2 + 100, "dhi": 0.95 * s0 * mu ** 1.2 + 50, "dni": s0}
    for k, hi in lim.items():
        v = df[k].to_numpy()
        df[f"{k}_flag"] = np.where(np.isfinite(v) & (v > -4) & (v < hi), 0, 1)
    t = df.index + pd.Timedelta(seconds=LABEL_SHIFT_S)
    df.index = t
    return df[(t >= ini) & (t < fin)]


def read_measurements(year, root):
    return read_bms_year(year, root) if S.MEAS_FORMAT == "bms" else read_solrad_year(year, root)


def write_ghi_cache(df, trabajo, year=None, source="solrad1min", nsrdb_dir=None):
    """A1: the pipeline reads smn_<EST>_produccion.parquet if it exists (pipeline.serie).
    source solrad1h / nsrdb1h: hourly GHI labelled hh:30 (hourly_input.py, H1)."""
    ok = df["ghi"].notna() & (df["ghi_flag"].fillna(1) == 0)
    if source == "solrad1min":
        cache = pd.DataFrame({"Tm_utc": df.index[ok], "LUGAR": S.STATION, "Gh": df.loc[ok, "ghi"].to_numpy(float)})
    else:
        g = H.solrad_hourly(df) if source == "solrad1h" else H.nsrdb_hourly(year, nsrdb_dir or H.NSRDB_DIR)
        ini = pd.Timestamp(f"{year}-01-01", tz=S.LOCAL_TZ).tz_convert("UTC")
        fin = pd.Timestamp(f"{year + 1}-01-01", tz=S.LOCAL_TZ).tz_convert("UTC")
        g = g[(g.index >= ini) & (g.index < fin)].dropna()
        cache = pd.DataFrame({"Tm_utc": g.index, "LUGAR": S.STATION, "Gh": g.to_numpy(float)})
        ok = pd.Series(True, index=g.index)
    cache.to_parquet(os.path.join(trabajo, f"smn_{S.STATION}_produccion.parquet"))
    meas = df[["ghi", "dni", "dhi", "ghi_flag", "dni_flag", "dhi_flag", "solar_zenith"]].copy()
    meas.index.name = "Tm_utc"
    meas.reset_index().to_parquet(os.path.join(trabajo, "solrad_measured.parquet"))
    return int(ok.sum()), len(df)


def versions():
    import numpy, pvlib, scipy, pyarrow
    return dict(python=platform.python_version(), pandas=pd.__version__, numpy=numpy.__version__,
                pvlib=pvlib.__version__, scipy=scipy.__version__, pyarrow=pyarrow.__version__,
                bipv=pipeline.VERSION, bipv_path=S.BIPV_PATH)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--years", nargs="+", type=int, required=True)
    ap.add_argument("--input", default="solrad1min", choices=["solrad1min", "solrad1h", "nsrdb1h"],
                    help="GHI input: SOLRAD 1 min (baseline), SOLRAD hourly means, NSRDB hourly")
    ap.add_argument("--nsrdb-dir", default=None, help="nsrdb1h: folder with NSRDB-format files "
                    "(default data/nsrdb/slc; e.g. data/nsrdb/slc_adapted_M3 for site-adapted GHI)")
    ap.add_argument("--data-raw", default=None, help="default: data/baseline_raw (1 min) or data/baseline_raw_1h")
    ap.add_argument("--solrad-root", default=S.SOLRAD_ROOT)
    ap.add_argument("--out", default=S.BASELINE_OUT)
    ap.add_argument("--only-series", action="store_true", help="stages 1-3 and separation only")
    ap.add_argument("--surfaces", nargs="+", choices=SUPERFICIES, default=list(SUPERFICIES))
    ap.add_argument("--redo", action="store_true")
    # paper settings (dataset v7); change only one per ablation run
    ap.add_argument("--rayleigh", default="recortar", choices=["recortar", "invalidar", "ninguno"])
    ap.add_argument("--clear-sky", default="mcclear", choices=["mcclear", "ineichen", "nsrdb"],
                    help="nsrdb (hourly inputs only): NSRDB's own clear sky at hh:30 in place of McClear "
                         "(hourly_input.prepare_nsrdb_clearsky_raw); CAMS AOD kept")
    ap.add_argument("--aod", default="cams", choices=["cams", "tl"])
    ap.add_argument("--pvgis-shift", type=int, default=-30)
    a = ap.parse_args()
    if a.clear_sky == "nsrdb" and a.input == "solrad1min":
        sys.exit("--clear-sky nsrdb needs an hourly input (solrad1h or nsrdb1h)")
    a.nsrdb_dir_cs = None                  # NSRDB clear sky always from the site's raw NSRDB files

    pipeline.MODO_RAYLEIGH = a.rayleigh
    pipeline.CIELO_DESPEJADO = "mcclear" if a.clear_sky == "nsrdb" else a.clear_sky   # nsrdb: McClear layout
    pipeline.AOD_FUENTE = a.aod
    pipeline.PVGIS_DESFASE_MIN = a.pvgis_shift
    settings = dict(input=a.input + (f"[{os.path.basename(os.path.normpath(a.nsrdb_dir))}]" if a.nsrdb_dir else ""), rayleigh=a.rayleigh, clear_sky=a.clear_sky, aod=a.aod, pvgis_shift=a.pvgis_shift)
    is_baseline = settings == dict(input="solrad1min", rayleigh="recortar", clear_sky="mcclear", aod="cams",
                                   pvgis_shift=-30)
    adaptations = dict(S.ADAPTATIONS)
    if a.input == "solrad1min":
        a.data_raw = a.data_raw or S.DATA_RAW
    else:
        if a.clear_sky == "nsrdb":
            a.data_raw = a.data_raw or H.prepare_nsrdb_clearsky_raw(a.nsrdb_dir_cs)
        else:
            a.data_raw = a.data_raw or H.prepare_hourly_raw()
        H.enable_hourly_neighbours()
        adaptations.update(H.ADAPTATIONS_1H)
        if a.clear_sky == "nsrdb":
            adaptations["H3_clear_sky"] = "NSRDB clear sky (ghi/dni/dhi_clear) at hh:30 in place of McClear."
    if not is_baseline:
        pipeline.VERSION += "-ablation-" + "-".join(f"{k}_{v}" for k, v in settings.items())
    apply_site_adaptations(a.data_raw)
    ver = versions()
    print("Versions:", ver)
    print("Settings:", settings, "(paper v7 baseline)" if is_baseline else "(ABLATION: not the baseline)")

    for year in a.years:
        t0 = time.time()
        salida = os.path.join(a.out, str(year))
        trabajo = os.path.join(salida, "_trabajo")
        os.makedirs(trabajo, exist_ok=True)
        serie_path = os.path.join(trabajo, f"serie_{S.STATION}_produccion.parquet")
        log = dict(year=year, station=S.STATION, settings=settings, baseline=is_baseline,
                   adaptations=adaptations, versions=ver, started=time.strftime("%Y-%m-%d %H:%M:%S"))
        if a.redo or not os.path.exists(serie_path):
            n_ok, n_all = write_ghi_cache(read_measurements(year, a.solrad_root), trabajo, year, a.input, a.nsrdb_dir)
            print(f"[{year}] {a.input}: {n_ok} GHI values (SOLRAD minutes read: {n_all})", flush=True)
            log.update(solrad_minutes=n_all, solrad_minutes_ghi_ok=n_ok)
            n = pipeline.serie(S.STATION, trabajo)
            print(f"[{year}] series: {n} rows ({time.time() - t0:.0f} s)", flush=True)
            log["series_minutes"] = n
        else:
            print(f"[{year}] series exists, skipped")
        if not a.only_series:
            for sup in a.surfaces:
                grp = "techo" if sup == "optima_norte" else "fachada"
                dest = os.path.join(salida, S.STATION, grp, f"{sup}.parquet")
                if os.path.exists(dest) and not a.redo:
                    print(f"[{year}] {sup}: exists, skipped")
                    continue
                t1 = time.time()
                shape = pipeline.superficie(S.STATION, sup, trabajo, salida=salida)
                print(f"[{year}] {sup}: {shape[0]} rows x {shape[1]} columns ({time.time() - t1:.0f} s)", flush=True)
                log.setdefault("surfaces", {})[sup] = dict(rows=shape[0], cols=shape[1])
        log["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
        with open(os.path.join(salida, "run_log.json"), "w") as fh:
            json.dump(log, fh, indent=1, default=str)


if __name__ == "__main__":
    main()
