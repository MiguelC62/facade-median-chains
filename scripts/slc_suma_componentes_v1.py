"""SLC (SOLRAD, 1 min) with Gh = DNI cos Z + DHI as chain input and as reference (18 Nov 2026).

Reason: the global pyranometer of SOLRAD SLC reads low with
low sun (PSP / (DNI cos Z + DHI) = 0.98 with Z < 65°, 0.90 with Z = 80-85°) and the closure filter
max(8 % Gh, 15 W/m2) of verificacion_slc_v1.py discards ~1/4 of the valid winter hours.

Quality control per component, without closure filter (the same rules as C1,
the parallel Utah study), per minute and with the zenith of the file:
  Z < 85°; DNI and DHI flags = 0; BSRN physically possible limits: DNI in [-4, S0], DHI in [-4, 0.95 S0 mu^1.2 + 50];
  tracker failure: valid PSP > 50 and PSP > 1.15 x sum; shading failure: DHI > 1.05 x PSP + 10.
  S0 = 1361 (1 + 0.033 cos(2 pi doy / 365)); sum = max(DNI, 0) mu + DHI.
The PSP / sum closure is kept only as a diagnostic.

Runs the pipeline series of the paper (separation) with the same launcher as Utah_Index
(scripts/baseline/run_baseline.py: adaptations A2-A7, settings of dataset v7), changing only the input Gh (A1).
  --entrada suma : Gh = sum with the per-component control (new)
  --entrada psp  : Gh = global pyranometer with ghi_flag == 0 (as the base of 15 Oct; to compare in the same environment)
  --meses        : limits the input to those local months (test)

Output per year: <salida>/<year>/_trabajo/{serie_SLC_produccion.parquet, solrad_measured.parquet} + run_log.json and
<salida>/<year>/qc_suma_minutos.csv (counts of the control).

Usage: PYTHONPATH=<libs> python slc_suma_componentes_v1.py --utah-index <Utah_Index> --anios 2023 --entrada suma
         --salida <folder> [--meses 1]
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import pandas as pd


def qc_componentes(df):
    """Mask of the per-component control and sum Gh (minute by minute)."""
    z = df["solar_zenith"].to_numpy(float)
    doy = df.index.dayofyear.to_numpy()
    s0 = 1361 * (1 + 0.033 * np.cos(2 * np.pi * doy / 365))
    mu = np.clip(np.cos(np.radians(z)), 0, None)
    g, b, d = (df[c].to_numpy(float) for c in ("ghi", "dni", "dhi"))
    suma = np.clip(b, 0, None) * mu + d
    gok = (df["ghi_flag"].fillna(1).to_numpy() == 0) & np.isfinite(g)
    sol = z < 85
    lim = ((df["dni_flag"].fillna(1).to_numpy() == 0) & (df["dhi_flag"].fillna(1).to_numpy() == 0)
           & np.isfinite(b) & np.isfinite(d) & (b >= -4) & (b <= s0) & (d >= -4) & (d <= 0.95 * s0 * mu ** 1.2 + 50))
    seguidor = gok & (g > 50) & (g > 1.15 * suma)
    sombra = gok & (d > 1.05 * g + 10)
    ok = sol & lim & ~seguidor & ~sombra
    cierre = gok & ((np.abs(g - suma) <= np.maximum(0.08 * g, 15)) | (g < 50))
    return pd.DataFrame({"sol": sol, "lim": sol & lim, "seguidor": sol & lim & seguidor, "sombra": sol & lim & sombra,
                         "qc_comp": ok, "psp_ok": sol & gok, "cierre_ok": sol & gok & cierre,
                         "gh_suma": np.where(ok, suma, np.nan)}, index=df.index)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--utah-index", required=True)
    ap.add_argument("--anios", nargs="+", type=int, required=True)
    ap.add_argument("--entrada", choices=["suma", "psp"], required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--meses", nargs="+", type=int, default=None)
    a = ap.parse_args()
    sys.path.insert(0, os.path.join(a.utah_index, "scripts", "baseline"))
    import run_baseline as RB                       # noqa: E402  (puts S.BIPV_PATH on sys.path and imports bipv_chain)
    S, pipeline = RB.S, RB.pipeline
    pipeline.MODO_RAYLEIGH, pipeline.CIELO_DESPEJADO, pipeline.AOD_FUENTE = "recortar", "mcclear", "cams"
    pipeline.PVGIS_DESFASE_MIN = -30
    if a.entrada == "suma":
        pipeline.VERSION += "-SLC_Gh_suma_componentes"
    RB.apply_site_adaptations(S.DATA_RAW)
    for anio in a.anios:
        t0 = time.time()
        sal = os.path.join(a.salida, str(anio)); tr = os.path.join(sal, "_trabajo")
        os.makedirs(tr, exist_ok=True)
        df = RB.read_measurements(anio, S.SOLRAD_ROOT)
        if a.meses:
            df = df[df.index.tz_convert(S.LOCAL_TZ).month.isin(a.meses)]
        q = qc_componentes(df)
        if a.entrada == "suma":
            ok = q["qc_comp"].to_numpy()
            gh = q["gh_suma"].to_numpy()[ok]
        else:
            ok = (df["ghi"].notna() & (df["ghi_flag"].fillna(1) == 0)).to_numpy()
            gh = df["ghi"].to_numpy(float)[ok]
        pd.DataFrame({"Tm_utc": df.index[ok], "LUGAR": S.STATION, "Gh": gh}).to_parquet(
            os.path.join(tr, f"smn_{S.STATION}_produccion.parquet"))
        me = pd.concat([df[["ghi", "dni", "dhi", "ghi_flag", "dni_flag", "dhi_flag", "solar_zenith"]], q], axis=1)
        me.index.name = "Tm_utc"
        me.reset_index().to_parquet(os.path.join(tr, "solrad_measured.parquet"))
        loc = df.index.tz_convert(S.LOCAL_TZ)
        cnt = q.groupby(loc.month)[["sol", "lim", "seguidor", "sombra", "qc_comp", "psp_ok", "cierre_ok"]].sum()
        cnt.index.name = "mes_local"
        cnt.to_csv(os.path.join(sal, "qc_suma_minutos.csv"))
        n = pipeline.serie(S.STATION, tr)
        log = dict(anio=anio, entrada=a.entrada, meses=a.meses, minutos_entrada=int(ok.sum()), minutos_serie=int(n),
                   version=pipeline.VERSION, ajustes=dict(rayleigh="recortar", cielo="mcclear", aod="cams", pvgis=-30),
                   adaptaciones=S.ADAPTATIONS, utah_index=a.utah_index, bipv_path=S.BIPV_PATH,
                   versiones=RB.versions(), segundos=round(time.time() - t0))
        with open(os.path.join(sal, "run_log.json"), "w") as fh:
            json.dump(log, fh, indent=1, default=str)
        print(f"[{anio}] {a.entrada}: input {int(ok.sum())} min, series {n} rows ({time.time() - t0:.0f} s)", flush=True)


if __name__ == "__main__":
    main()
