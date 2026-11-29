"""Phase 3: C1 (leave-one-out with recomputed consensus), G11 (without the 4 chains with the largest |MBE|)
and supplementary pooling over minutes (G1: all rows, and common day-month + HH:MM UTC minutes).

    python scripts/c1_agrupado_fase3_v1.py --dataset <bipv_python_v2> --salida <03_Results/Fase3/c1_agrupado>
        [--tareas c1 agrupado] [--estaciones ...] [--superficies ...] [--ensambles K40]
        [--etapas Gc P] [--etiqueta v1] [--rehacer] [--solo-consolidar]

C1/G11 per station, surface, ensemble and stage (pieces in _parciales_<et>/):
  F3_C1_<et>.csv (one row per excluded chain), F3_G11_<et>.csv, F3_G11_metricas_<et>.csv.
Pooled (all stations together; ranking with tie-break by MAE):
  F3_agrupado_minutos_<et>.csv, column `conjunto` = todas | comunes_diames_hhmm_utc.
  On the common minutes each station contributes one row per key (that of the earliest year),
  so all weigh the same.
"""
import argparse
import glob
import os
import sys
import time

import numpy as np
import pandas as pd

RAIZ_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ_REPO)

from bipv_chain import analisis as AN      # noqa: E402
from bipv_chain.pipeline import TEC        # noqa: E402

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
SUPERFICIES = ["optima_norte", "vertical_norte", "vertical_este", "vertical_sur", "vertical_oeste"]


def _etapas(sup, pedidas):
    out = []
    for e in pedidas:
        out += [f"P_{c}" for c, _ in TEC[sup]] if e == "P" else [e]
    return out


def _mascara(ens, sup, etapa):
    largo = AN.LARGO[ens]
    return f"comun_{largo}_{sup}", largo


def c1_bloque(a, est, sup, ens):
    col, largo = _mascara(ens, sup, None)
    tm, sel = AN.filas(a.dataset, est, col)
    c1, g11, g11m = [], [], []
    for etapa in _etapas(sup, a.etapas):
        cols = AN.cadenas(etapa, largo)
        X = AN.cargar_etapa(a.dataset, est, sup, cols, sel, tm)
        base, _, _ = AN.evaluar(X, cols)
        clave = dict(estacion=est, superficie=sup, ensamble=ens, etapa=etapa)
        c1.append(AN.c1_leave_one_out(X, cols, base).assign(**clave))
        r, t = AN.excluir_extremos(X, cols, base, k=4)
        g11.append(pd.DataFrame([{**clave, **r}]))
        g11m.append(t.assign(**clave))
        del X
    return {"c1": pd.concat(c1), "g11": pd.concat(g11), "g11m": pd.concat(g11m)}


def _claves(tm):
    t = pd.DatetimeIndex(tm).tz_convert("UTC")
    return (t.month * 100 + t.day) * 10000 + t.hour * 100 + t.minute, t.year


def agrupado(a, sup, ens):
    col, largo = _mascara(ens, sup, None)
    filas = {}
    for est in a.estaciones:
        tm, sel = AN.filas(a.dataset, est, col)
        filas[est] = (tm, sel)
    # common minutes: day-month + HH:MM UTC key present at all stations
    comunes = None
    for est, (tm, sel) in filas.items():
        k, _ = _claves(tm[sel])
        comunes = set(k) if comunes is None else comunes & set(k)
    comunes = np.array(sorted(comunes))
    out = []
    for etapa in _etapas(sup, a.etapas):
        cols = AN.cadenas(etapa, largo)
        acc = {"todas": AN.Acumulador(cols), "comunes_diames_hhmm_utc": AN.Acumulador(cols)}
        for est, (tm, sel) in filas.items():
            X = AN.cargar_etapa(a.dataset, est, sup, cols, sel, tm)
            cons = np.median(X, 1)
            E = X - cons[:, None]
            acc["todas"].sumar(E, cons)
            k, anio = _claves(tm[sel])
            d = pd.DataFrame({"k": k, "anio": anio, "i": np.arange(len(k))})
            d = d[np.isin(d["k"], comunes)].sort_values(["k", "anio"]).drop_duplicates("k")
            idx = d["i"].to_numpy()
            acc["comunes_diames_hhmm_utc"].sumar(E[idx], cons[idx])
            del X, E
        for nom, ac in acc.items():
            out.append(ac.tabla().assign(superficie=sup, ensamble=ens, etapa=etapa, conjunto=nom,
                                         n_estaciones=len(filas), n_claves_comunes=len(comunes)))
    return pd.concat(out)


def consolidar(a):
    dirp = os.path.join(a.salida, f"_parciales_{a.etiqueta}")
    for suf, nom in (("c1", "F3_C1"), ("g11", "F3_G11"), ("g11m", "F3_G11_metricas"), ("agr", "F3_agrupado_minutos")):
        fs = [f for f in sorted(glob.glob(os.path.join(dirp, f"*_{suf}.csv"))) if os.path.getsize(f) > 2]
        if fs:
            df = pd.concat([pd.read_csv(f) for f in fs], ignore_index=True)
            pri = [c for c in ("estacion", "superficie", "ensamble", "etapa", "conjunto") if c in df.columns]
            df[pri + [c for c in df.columns if c not in pri]].to_csv(
                os.path.join(a.salida, f"{nom}_{a.etiqueta}.csv"), index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--tareas", nargs="+", default=["c1", "agrupado"])
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--superficies", nargs="+", default=SUPERFICIES)
    ap.add_argument("--ensambles", nargs="+", default=["K40"])
    ap.add_argument("--etapas", nargs="+", default=["Gc", "P"])
    ap.add_argument("--etiqueta", default="v4")
    ap.add_argument("--rehacer", action="store_true")
    ap.add_argument("--solo-consolidar", action="store_true")
    a = ap.parse_args()
    dirp = os.path.join(a.salida, f"_parciales_{a.etiqueta}")
    os.makedirs(dirp, exist_ok=True)
    tag = "-".join(a.etapas)
    if not a.solo_consolidar:
        for ens in a.ensambles:
            if "c1" in a.tareas:
                for est in a.estaciones:
                    for sup in a.superficies:
                        base = f"{est}_{sup}_{ens}_{tag}"
                        if not a.rehacer and os.path.exists(os.path.join(dirp, f"{base}_g11m.csv")):
                            continue
                        t0 = time.time()
                        for k, v in c1_bloque(a, est, sup, ens).items():
                            v.to_csv(os.path.join(dirp, f"{base}_{k}.csv"), index=False)
                        print(f"[C1 {est} {sup} {ens}] {time.time() - t0:.0f} s", flush=True)
            if "agrupado" in a.tareas:
                for sup in a.superficies:
                    base = f"AGR_{sup}_{ens}_{tag}"
                    f = os.path.join(dirp, f"{base}_agr.csv")
                    if not a.rehacer and os.path.exists(f):
                        continue
                    t0 = time.time()
                    agrupado(a, sup, ens).to_csv(f, index=False)
                    print(f"[agrupado {sup} {ens}] {time.time() - t0:.0f} s", flush=True)
    consolidar(a)
    print("consolidated in", a.salida)


if __name__ == "__main__":
    main()
