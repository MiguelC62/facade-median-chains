"""Check of the TL against CAMS McClear.

On the clear minutes (Reno & Hansen, as in revision_TL_v1.py) compares the measured Gh with:
  - ghi_clear of the pipeline (Ineichen–Perez with climatological TL),
  - ghi_clear of Ineichen–Perez with the adjusted TL (TL_ajustada_ensayo_v1.csv, if the station is there),
  - ghi_clear of McClear (CAMS, independent of the measurement and of the TL).
Reading: if Gh ≈ McClear and McClear > Ineichen(clim TL), the climatological TL is high; if
Gh > McClear by about as much as over Ineichen, the excess comes from the measurement (calibration).

    python scripts/contraste_mcclear_v1.py --dataset <bipv_python_v3> --data-raw <data-raw> --salida <Fase3/turbidez>
        [--estaciones NQN MDZ]
Outputs: TL_contraste_mcclear_mensual_v1.csv and TL_contraste_mcclear_resumen_v1.csv.
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

RAIZ_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ_REPO)
from bipv_chain.pipeline import parametros   # noqa: E402


def estacion(a, est):
    from pvlib.clearsky import detect_clearsky
    fs = sorted(glob.glob(os.path.join(a.data_raw, "datos_CAMS", f"mcclear_{est}_*.csv")))
    if not fs:
        raise FileNotFoundError(f"{est}: no McClear files in datos_CAMS")
    mc = pd.concat([pd.read_csv(f, index_col=0, parse_dates=True) for f in fs])
    mc.index = pd.DatetimeIndex(mc.index).tz_convert("UTC") if mc.index.tz else pd.DatetimeIndex(mc.index).tz_localize("UTC")
    mc = mc[~mc.index.duplicated()]
    col = "ghi_clear" if "ghi_clear" in mc.columns else [c for c in mc.columns if "ghi" in c.lower()][0]
    d = pd.read_parquet(os.path.join(a.dataset, "_trabajo", f"serie_{est}_produccion.parquet"),
                        columns=["Tm_utc", "Gh", "Z", "cosZ", "Ion", "AM_abs", "ghi_clear", "mask_solar"])
    d = d.set_index(pd.DatetimeIndex(d["Tm_utc"]).tz_convert("UTC")).drop(columns="Tm_utc")
    d = d[~d.index.duplicated()]
    grid = pd.date_range(d.index.min().floor("D"), d.index.max().ceil("D"), freq="1min", tz="UTC", inclusive="left")
    g = d.reindex(grid)
    meas = g["Gh"].where(g["mask_solar"].astype("boolean").fillna(False).to_numpy(bool))
    clear = pd.Series(np.asarray(detect_clearsky(meas, g["ghi_clear"].fillna(0.0), times=grid, window_length=10), bool),
                      index=grid) & meas.notna() & (g["Z"] < 75)
    c = g[clear.to_numpy()].copy()
    # McClear: the CAMS index marks the start of the 1-min interval; it is aligned with the measured minute
    c["mcclear"] = mc[col].reindex(c.index).to_numpy()
    alt = parametros(est)["elevacion"]
    t = os.path.join(a.salida, "TL_ajustada_ensayo_v1.csv")
    if os.path.exists(t):
        tt = pd.read_csv(t)
        tt = tt[tt.estacion == est].set_index("mes")["TL_fit"]
        if len(tt):
            fh1, fh2 = np.exp(-alt / 8000), np.exp(-alt / 1250)
            cg1, cg2 = 0.0000509 * alt + 0.868, 0.0000392 * alt + 0.0387
            tl = tt.reindex(c.index.month).to_numpy()
            c["ghi_clear_TLaj"] = cg1 * c["Ion"] * c["cosZ"] * np.exp(-cg2 * c["AM_abs"] * (fh1 + fh2 * (tl - 1)))
    c = c[c["mcclear"] > 0]
    c["mes"] = c.index.month
    agg = {"n_min": ("Gh", "size"),
           "Gh_sobre_Ineichen_TLclim": ("r1", "median"), "Gh_sobre_McClear": ("r2", "median"),
           "McClear_sobre_Ineichen_TLclim": ("r3", "median")}
    c["r1"], c["r2"], c["r3"] = c["Gh"] / c["ghi_clear"], c["Gh"] / c["mcclear"], c["mcclear"] / c["ghi_clear"]
    if "ghi_clear_TLaj" in c:
        c["r4"] = c["Gh"] / c["ghi_clear_TLaj"]
        agg["Gh_sobre_Ineichen_TLajustada"] = ("r4", "median")
    mes = c.groupby("mes").agg(**agg).reset_index()
    mes.insert(0, "estacion", est)
    res = {"estacion": est, **{k: (c[v].median() if v != "Gh" else len(c)) for k, (v, _) in agg.items()}}
    return mes, res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--data-raw", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--estaciones", nargs="+", default=["NQN", "MDZ"])
    a = ap.parse_args()
    if a.data_raw:
        from bipv_chain import pipeline as _pl
        _pl.fijar_raiz_datos(a.data_raw)
    M, R = [], []
    for est in a.estaciones:
        m, r = estacion(a, est)
        M.append(m)
        R.append(r)
        print(r, flush=True)
    pd.concat(M).to_csv(os.path.join(a.salida, "TL_contraste_mcclear_mensual_v1.csv"), index=False)
    pd.DataFrame(R).to_csv(os.path.join(a.salida, "TL_contraste_mcclear_resumen_v1.csv"), index=False)


if __name__ == "__main__":
    main()
