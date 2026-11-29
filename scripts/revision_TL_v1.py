"""Review of the Linke turbidity (steps 1–2; without regenerating).

Step 1: clear-sky detection with pvlib.clearsky.detect_clearsky (Reno & Hansen, 2016)
        on 1-min Gh (regular grid; missing minutes = NaN), with the ghi_clear of the pipeline
        as reference (the detector fits a scale factor, so it tolerates a wrong TL).
Step 2: adjusted TL: on the clear minutes with Z < 75°, the
        Ineichen–Perez model is inverted as it is in solar/posicion.py:
            Ics = cg1·Ion·cosZ·exp(-cg2·AM_abs·(fh1 + fh2·(TL - 1)))
        -> TL = 1 + (-ln(Gh / (cg1·Ion·cosZ)) / (cg2·AM_abs) - fh1) / fh2
        median per day and then per month.

    python scripts/revision_TL_v1.py --dataset <bipv_python_v3> --salida <03_Results/Fase3/turbidez>

Outputs: TL_revision_mensual_v1.csv (station × month), TL_revision_resumen_v1.csv (station).
Note: at high elevation fh2 = exp(-alt/1250) is small (LQ: 0.063), so Ics hardly depends on TL.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

RAIZ_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ_REPO)
from bipv_chain.pipeline import parametros   # noqa: E402

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]


def estacion(dataset, est):
    from pvlib.clearsky import detect_clearsky
    alt = parametros(est)["elevacion"]
    d = pd.read_parquet(os.path.join(dataset, "_trabajo", f"serie_{est}_produccion.parquet"),
                        columns=["Tm_utc", "Gh", "Z", "cosZ", "Ion", "AM_abs", "TL", "ghi_clear", "mask_solar"])
    d = d.set_index(pd.DatetimeIndex(d["Tm_utc"]).tz_convert("UTC")).drop(columns="Tm_utc")
    d = d[~d.index.duplicated()]
    grid = pd.date_range(d.index.min().floor("D"), d.index.max().ceil("D"), freq="1min", tz="UTC", inclusive="left")
    g = d.reindex(grid)
    meas = g["Gh"].where(g["mask_solar"].astype("boolean").fillna(False).to_numpy(bool))
    cs = g["ghi_clear"].fillna(0.0)
    clear = detect_clearsky(meas, cs, times=grid, window_length=10)
    clear = pd.Series(np.asarray(clear, bool), index=grid) & meas.notna() & (g["Z"] < 75)
    c = g[clear.to_numpy()].copy()
    fh1, fh2 = np.exp(-alt / 8000), np.exp(-alt / 1250)
    cg1, cg2 = 0.0000509 * alt + 0.868, 0.0000392 * alt + 0.0387
    with np.errstate(invalid="ignore", divide="ignore"):
        c["TL_fit"] = 1 + (-np.log(c["Gh"] / (cg1 * c["Ion"] * c["cosZ"])) / (cg2 * c["AM_abs"]) - fh1) / fh2
    c["ratio"] = c["Gh"] / c["ghi_clear"]
    c["dia"] = c.index.floor("D")
    dia = c.groupby("dia").agg(TL_fit=("TL_fit", "median"), TL_clim=("TL", "median"), ratio=("ratio", "median"), n=("Gh", "size"))
    dia = dia[dia["n"] >= 30]      # days with at least 30 clear minutes
    dia["mes"] = dia.index.month
    mes = dia.groupby("mes").agg(n_dias=("n", "size"), n_min=("n", "sum"), TL_clim=("TL_clim", "median"),
                                 TL_fit=("TL_fit", "median"), TL_fit_p25=("TL_fit", lambda s: s.quantile(.25)),
                                 TL_fit_p75=("TL_fit", lambda s: s.quantile(.75)), Gh_sobre_ghiclear=("ratio", "median")).reset_index()
    mes.insert(0, "estacion", est)
    mes["dTL"] = mes["TL_fit"] - mes["TL_clim"]
    res = {"estacion": est, "elevacion": alt, "fh2": fh2, "min_despejados": int(clear.sum()),
           "pct_min_validos_despejados": 100 * clear.sum() / meas.notna().sum(), "dias_usados": len(dia),
           "TL_clim_mediana": dia["TL_clim"].median(), "TL_fit_mediana": dia["TL_fit"].median(),
           "dTL_mediana": (dia["TL_fit"] - dia["TL_clim"]).median(),
           "Gh_sobre_ghiclear_despejado": dia["ratio"].median()}
    return mes, res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--data-raw", default=None, help="data-raw folder (parametros_estaciones_tp.csv)")
    a = ap.parse_args()
    if a.data_raw:
        from bipv_chain import pipeline as _pl
        _pl.fijar_raiz_datos(a.data_raw)
    os.makedirs(a.salida, exist_ok=True)
    for est in a.estaciones:
        mes, res = estacion(a.dataset, est)
        mes.to_csv(os.path.join(a.salida, f"_TL_mensual_{est}.csv"), index=False)
        pd.DataFrame([res]).to_csv(os.path.join(a.salida, f"_TL_resumen_{est}.csv"), index=False)
        print(res, flush=True)
    import glob
    for pref, nom in (("_TL_mensual_", "TL_revision_mensual_v1.csv"), ("_TL_resumen_", "TL_revision_resumen_v1.csv")):
        fs = sorted(glob.glob(os.path.join(a.salida, pref + "*.csv")))
        pd.concat([pd.read_csv(f) for f in fs]).to_csv(os.path.join(a.salida, nom), index=False)


if __name__ == "__main__":
    main()
