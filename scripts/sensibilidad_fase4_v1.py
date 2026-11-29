"""Phase 4: T1 (IAM) and T2 (thermal model, mounting and wind) with the common H2 protocol.

    python scripts/sensibilidad_fase4_v1.py --tarea t1|t2 --dataset <bipv_python_v4> --salida <Fase4/T1|T2>
        [--estaciones ...] [--superficies ...] [--etiqueta v4] [--rehacer] [--solo-consolidar]

40 chains K40, K40 common rows of each surface; P is recomputed with potencia() (SAPM + Evans + Caballero with the
AOD of the dataset, as in the pipeline). Variants:
  T1  base = P of the dataset (Gc, with the Martin & Ruiz IAM) | iam_off = P from GTI (no IAM)
  T2  base | montaje_alt = roof with 'fachada_aislada' (integrated roof) and vertical planes with 'rack_techo' (ventilated façade)
         | termico_off = Tc = 25 °C | viento0 = wind 0 m/s (worst case)
Metrics per station × surface × technology × variant (relative to base): dE_mediana_pct (energy of the consensus),
dE_cadena_{mediana,min,max}_pct, rMAE_mediana (spread between chains), cociente = |dE| / base rMAE,
spearman_base, misma_primera. T1 adds dE_irradiancia_pct (Gc vs GTI of the consensus). T2 adds the thermal
loss (base vs termico_off) per wind tercile of the station (perdida_termica_T1/T2/T3_pct) and weighted mean Tc.
Outputs: <salida>/_parciales/<EST>_<sup>.csv, F4_<T>_<etiqueta>.csv, F4_<T>_resumen_<etiqueta>.csv (LQ separate).
"""
import argparse
import glob
import os
import sys
import time

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

RAIZ_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ_REPO)
from bipv_chain import analisis as AN                      # noqa: E402
from bipv_chain.pipeline import TEC                        # noqa: E402
from bipv_chain.potencia import potencia                   # noqa: E402
from config.technologies import TECHNOLOGIES               # noqa: E402
from config.mounting import MOUNTING                       # noqa: E402
from models import thermal                                 # noqa: E402
import pvlib                                               # noqa: E402

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_sur", "vertical_oeste"]


def _fac(x, clave):
    return np.asarray(pvlib.spectrum.spectral_factor_caballero(
        precipitable_water=x["PW"], airmass_absolute=x["AM_abs"], aod500=x["AOD"],
        module_type=TECHNOLOGIES[clave]["spectral_module_type"]), float)


def _P(G, x, clave, fac, **kw):
    P = np.column_stack([potencia(G[:, k], x["Ta"], x["viento"], x["mask_solar"], clave, modo="produccion",
                                  factor_espectral=fac, **kw) for k in range(G.shape[1])])
    return np.where(np.isfinite(P), P, 0.0)


def _metricas(P, Pbase, tb, cols, rmae_b):
    tv, _, _ = AN.evaluar(P, cols)
    j = tb[["modelo", "ranking"]].merge(tv[["modelo", "ranking"]], on="modelo", suffixes=("_b", "_v"))
    dE = 100 * (np.median(P, 1).sum() / np.median(Pbase, 1).sum() - 1)
    dc = 100 * (P.sum(0) / Pbase.sum(0) - 1)
    p1 = tv.sort_values("ranking").modelo.iloc[0]
    return {"dE_mediana_pct": dE, "dE_cadena_mediana_pct": float(np.median(dc)), "dE_cadena_min_pct": float(dc.min()),
            "dE_cadena_max_pct": float(dc.max()), "rMAE_mediana": float(tv["rMAE"].median()),
            "rMAE_mediana_base": float(rmae_b), "cociente": abs(dE) / rmae_b if rmae_b > 0 else np.nan,
            "spearman_base": j.ranking_b.corr(j.ranking_v, method="spearman"), "primera": p1,
            "misma_primera": p1 == tb.sort_values("ranking").modelo.iloc[0]}


def una(a, est, sup):
    tm, sel = AN.filas(a.dataset, est, f"comun_K40_{sup}")
    aux = ["Ta", "wind_speed", "mask_solar", "PW", "AM_abs", "AOD"]
    t = pq.read_table(AN.ruta_superficie(a.dataset, est, sup), columns=aux)
    x = {c: t.column(c).to_numpy()[sel].astype(float) for c in aux}
    x["mask_solar"] = x["mask_solar"].astype(bool)
    x["viento"] = x["wind_speed"]
    out = []
    for cod, clave in TEC[sup]:
        cols_p = AN.cadenas(f"P_{cod}", "K40")
        Gc = AN.cargar_etapa(a.dataset, est, sup, AN.cadenas("Gc", "K40"), sel)
        Pb = AN.cargar_etapa(a.dataset, est, sup, cols_p, sel)
        fac = _fac(x, clave)
        tb, _, _ = AN.evaluar(Pb, cols_p)
        rmae_b = tb["rMAE"].median()
        fila0 = {"estacion": est, "superficie": sup, "tecnologia": cod, "n_minutos": int(sel.sum())}
        if a.tarea == "t1":
            Gt = AN.cargar_etapa(a.dataset, est, sup, AN.cadenas("GTI", "K40"), sel)
            P = _P(Gt, x, clave, fac)
            m = _metricas(P, Pb, tb, cols_p, rmae_b)
            m["dE_irradiancia_pct"] = 100 * (np.median(Gc, 1).sum() / np.median(Gt, 1).sum() - 1)
            tg, _, _ = AN.evaluar(Gt, AN.cadenas("GTI", "K40"))
            tc_, _, _ = AN.evaluar(Gc, AN.cadenas("Gc", "K40"))
            m["rMAE_GTI"], m["rMAE_Gc"] = float(tg.rMAE.median()), float(tc_.rMAE.median())
            out.append({**fila0, "variante": "iam_off", **m})
            del Gt
        else:
            alt = "fachada_aislada" if sup == "optima_norte" else "rack_techo"
            var = {"montaje_alt": dict(montaje=alt), "termico_off": dict(tc_fija=25.0)}
            Ps = {v: _P(Gc, x, clave, fac, **kw) for v, kw in var.items()}
            x0 = dict(x, viento=np.zeros_like(x["viento"]))
            Ps["viento0"] = _P(Gc, x0, clave, fac)
            gmed = np.median(Gc, 1)
            mnt = MOUNTING[TECHNOLOGIES[clave]["mounting"]]
            tcel = np.asarray(thermal.cell_temperature(gmed, x["Ta"], np.where(x["viento"] >= 0, x["viento"], 2.0), mnt), float)
            ter = pd.qcut(pd.Series(x["viento"]).rank(method="first"), 3, labels=False).to_numpy()
            extra = {"Tc_media_pond": float(np.nansum(tcel * gmed) / np.nansum(gmed)),
                     "viento_medio": float(np.nanmean(x["viento"]))}
            eb, eo = np.median(Pb, 1), np.median(Ps["termico_off"], 1)
            for q in range(3):
                mq = ter == q
                extra[f"perdida_termica_T{q + 1}_pct"] = 100 * (1 - eb[mq].sum() / eo[mq].sum())
                extra[f"viento_T{q + 1}_medio"] = float(x["viento"][mq].mean())
            for v, P in Ps.items():
                out.append({**fila0, "variante": v, **_metricas(P, Pb, tb, cols_p, rmae_b), **extra})
        del Gc, Pb
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tarea", choices=["t1", "t2"], required=True)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--superficies", nargs="+", default=SUP)
    ap.add_argument("--etiqueta", default="v4")
    ap.add_argument("--rehacer", action="store_true")
    ap.add_argument("--solo-consolidar", action="store_true")
    a = ap.parse_args()
    par = os.path.join(a.salida, "_parciales")
    os.makedirs(par, exist_ok=True)
    if not a.solo_consolidar:
        for est in a.estaciones:
            for sup in a.superficies:
                f = os.path.join(par, f"{est}_{sup}.csv")
                if os.path.exists(f) and not a.rehacer:
                    continue
                t0 = time.time()
                una(a, est, sup).to_csv(f, index=False)
                print(f"[{a.tarea} {est} {sup}] {time.time() - t0:.0f} s", flush=True)
    d = pd.concat([pd.read_csv(x) for x in sorted(glob.glob(os.path.join(par, "*.csv")))])
    T = a.tarea.upper()
    d.to_csv(os.path.join(a.salida, f"F4_{T}_{a.etiqueta}.csv"), index=False)
    d["grupo"] = np.where(d.estacion == "LQ", "LQ", "9 estaciones (sin LQ)")
    num = [c for c in d.columns if c not in ("estacion", "superficie", "tecnologia", "variante", "grupo", "primera")
           and pd.api.types.is_numeric_dtype(d[c])]
    r = d.groupby(["grupo", "superficie", "tecnologia", "variante"])[num].median()
    r["dE_min_est"] = d.groupby(["grupo", "superficie", "tecnologia", "variante"]).dE_mediana_pct.min()
    r["dE_max_est"] = d.groupby(["grupo", "superficie", "tecnologia", "variante"]).dE_mediana_pct.max()
    r["spearman_min"] = d.groupby(["grupo", "superficie", "tecnologia", "variante"]).spearman_base.min()
    r.reset_index().to_csv(os.path.join(a.salida, f"F4_{T}_resumen_{a.etiqueta}.csv"), index=False)
    print("consolidated in", a.salida, flush=True)


if __name__ == "__main__":
    main()
