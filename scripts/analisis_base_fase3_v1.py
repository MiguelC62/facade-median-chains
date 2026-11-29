"""Phase 3: base analysis per ensemble (P1, S1, R1, ranking with bootstrap).

Per station, surface and ensemble (K40 base, K32 test G4), on the common rows of
Gc/P of that ensemble and surface (G3), evaluates each stage (Dh, GTI, Gc, P_<tec>) against
its consensus (median). Also the "own" Dh (common rows K10 / K8) once per station.

    python scripts/analisis_base_fase3_v1.py --dataset <bipv_python_v2> --salida <03_Results/Fase3/base>
        [--estaciones BAR ...] [--superficies optima_norte ...] [--ensambles K40 K32 K32enK40]
        [--etapas Dh GTI Gc P] [--boot 1000] [--etiqueta v1] [--rehacer] [--solo-consolidar]

Outputs (in --salida): pieces per station in _parciales_<etiqueta>/ (reused if they
exist; the name includes the requested stages, so for test runs with
other stages use another --etiqueta or --salida) and consolidated F3_metricas_ranking_<et>.csv, F3_S1_<et>.csv, F3_P1_<et>.csv,
F3_R1_<et>.csv, F3_G4_K40_vs_K32_<et>.csv, F3_agrupado_mediana_estaciones_<et>.csv.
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

from bipv_chain import analisis as AN                      # noqa: E402
from bipv_chain.mascaras import ENS_GC                     # noqa: E402
from bipv_chain.pipeline import TEC                        # noqa: E402

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
SUPERFICIES = ["optima_norte", "vertical_norte", "vertical_este", "vertical_sur", "vertical_oeste"]
CLAVE = ["estacion", "superficie", "ensamble", "etapa"]


def _etapas(sup, pedidas):
    out = []
    for e in pedidas:
        out += [f"P_{c}" for c, _ in TEC[sup]] if e == "P" else [e]
    return out


def _spec(ens):
    """'K32' -> chains and rows of K32; 'K32enK40' -> chains of K32 on the rows of K40
    (diagnostic: separates the ensemble composition from the coverage)."""
    if "en" in ens:
        c, f = ens.split("en")
        return AN.LARGO[c], AN.LARGO[f]
    return AN.LARGO[ens], AN.LARGO[ens]


def correr_bloque(a, est, sup, ens):
    """One station-surface-ensemble. Returns a dict of tables."""
    largo, largo_f = _spec(ens)
    tm, sel = AN.filas(a.dataset, est, f"comun_{largo_f}_{sup}")
    dias = pd.DatetimeIndex(tm[sel]).tz_convert("UTC").date
    seps, fams = ENS_GC[largo]
    met, s1, p1, tablas = [], [], [], {}
    previo = p1_ant_noP = None
    for etapa in _etapas(sup, a.etapas):
        cols = AN.cadenas(etapa, largo)
        X = AN.cargar_etapa(a.dataset, est, sup, cols, sel, tm)
        t, cons, E = AN.evaluar(X, cols)
        b = AN.bootstrap_ranking(E, dias, cols, t, n_boot=a.boot)
        t = t.merge(b, on="modelo", how="left")
        tablas[etapa] = t
        met.append(t.assign(estacion=est, superficie=sup, ensamble=ens, etapa=etapa))
        if etapa != "Dh":
            s1.append(AN.descomposicion_s1(X, seps, fams, t).assign(
                estacion=est, superficie=sup, ensamble=ens, etapa=etapa))
        fila = {"estacion": est, "superficie": sup, "ensamble": ens, "etapa": etapa, "K": len(cols),
                "n_minutos": X.shape[0], "n_dias": len(set(dias)),
                "consenso_media": cons.mean(), "consenso_mediana": float(np.median(cons)),
                "rMAE_mediana": t["rMAE"].median(), "nMAE_mediana": t["nMAE"].median(),
                "rRMSE_mediana": t["rRMSE"].median(), "absMBE_mediana": t["MBE"].abs().median()}
        # R_s relative to the previous stage of the chain (P_<tec> always against Gc/GTI)
        ant = previo if not (etapa.startswith("P_") and previo and previo.startswith("P_")) else p1_ant_noP
        if ant is not None:
            f0 = next(f for f in p1 if f["etapa"] == ant)
            fila["etapa_previa"] = ant
            fila["R_s_rMAE"] = fila["rMAE_mediana"] / f0["rMAE_mediana"]
            fila["R_s_nMAE"] = fila["nMAE_mediana"] / f0["nMAE_mediana"]
        p1.append(fila)
        if not etapa.startswith("P_"):
            p1_ant_noP = etapa
        previo = etapa
        del X, E
    r1 = AN.correlaciones_rankings(tablas, seps).assign(estacion=est, superficie=sup, ensamble=ens)
    return {"metricas": pd.concat(met), "s1": pd.concat(s1) if s1 else pd.DataFrame(),
            "p1": pd.DataFrame(p1), "r1": r1}


def correr_dh_propio(a, est, ens):
    lc, lf = _spec(ens)
    largo = AN.ALIAS_DH[lc]
    tm, sel = AN.filas(a.dataset, est, f"comun_Dh_{AN.ALIAS_DH[lf]}")
    cols = AN.cadenas("Dh", largo)
    X = AN.cargar_etapa(a.dataset, est, "optima_norte", cols, sel, tm)
    t, _, E = AN.evaluar(X, cols)
    dias = pd.DatetimeIndex(tm[sel]).tz_convert("UTC").date
    t = t.merge(AN.bootstrap_ranking(E, dias, cols, t, n_boot=a.boot), on="modelo", how="left")
    return {"metricas": t.assign(estacion=est, superficie="horizontal", ensamble=ens, etapa="Dh_propio")}


def _guardar(d, dirp, base):
    for k, v in d.items():
        v.to_csv(os.path.join(dirp, f"{base}_{k}.csv"), index=False)


def consolidar(a):
    dirp = os.path.join(a.salida, f"_parciales_{a.etiqueta}")
    et = a.etiqueta
    res = {}
    for k in ("metricas", "s1", "p1", "r1"):
        fs = sorted(glob.glob(os.path.join(dirp, f"*_{k}.csv")))
        fs = [f for f in fs if os.path.getsize(f) > 2]
        if not fs:
            continue
        df = pd.concat([pd.read_csv(f) for f in fs], ignore_index=True)
        prim = [c for c in CLAVE if c in df.columns]
        df = df[prim + [c for c in df.columns if c not in prim]]
        res[k] = df
    nombres = {"metricas": "F3_metricas_ranking", "s1": "F3_S1", "p1": "F3_P1", "r1": "F3_R1"}
    for k, df in res.items():
        df.to_csv(os.path.join(a.salida, f"{nombres[k]}_{et}.csv"), index=False)
    m = res.get("metricas")
    if m is None:
        return
    # G4: K40 vs K32 per station, surface and stage
    # G4 (criterion, K32 with its rows) and diagnostic with the same rows (K32enK40)
    g4 = []
    for (est, sup, etp), g in m.groupby(["estacion", "superficie", "etapa"]):
        for otro, tipo in (("K32", "G4_criterio"), ("K32enK40", "diagnostico_mismas_filas_K40")):
            if {"K40", otro} <= set(g["ensamble"]):
                g40, go = g[g["ensamble"] == "K40"], g[g["ensamble"] == otro]
                r = AN.criterio_k32(g40, go)
                g4.append({"estacion": est, "superficie": sup, "etapa": etp, "comparacion": tipo,
                           "ensamble_b": otro, "n_minutos_K40": int(g40["n_minutos"].iloc[0]),
                           "n_minutos_b": int(go["n_minutos"].iloc[0]), **r})
    if g4:
        pd.DataFrame(g4).to_csv(os.path.join(a.salida, f"F3_G4_K40_vs_K32_{et}.csv"), index=False)
    # Pooled (G1): median over stations of rMAE, nMAE and position
    agr = (m.groupby(["superficie", "ensamble", "etapa", "modelo"])
           .agg(n_estaciones=("estacion", "nunique"), rMAE_mediana_est=("rMAE", "median"),
                nMAE_mediana_est=("nMAE", "median"), ranking_mediana_est=("ranking", "median"),
                ranking_min_est=("ranking", "min"), ranking_max_est=("ranking", "max"),
                n_est_pareto=("pareto_optimo", "sum"), n_est_empate_primera=("empate_con_primera", "sum"))
           .reset_index().sort_values(["superficie", "ensamble", "etapa", "ranking_mediana_est", "rMAE_mediana_est"]))
    agr.to_csv(os.path.join(a.salida, f"F3_agrupado_mediana_estaciones_{et}.csv"), index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--superficies", nargs="+", default=SUPERFICIES)
    ap.add_argument("--ensambles", nargs="+", default=["K40", "K32", "K32enK40"],
                    help="K40, K32, ... or <chains>en<rows> (e.g. K32enK40: 32 chains on the rows of K40)")
    ap.add_argument("--etapas", nargs="+", default=["Dh", "GTI", "Gc", "P"])
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--etiqueta", default="v4")
    ap.add_argument("--rehacer", action="store_true")
    ap.add_argument("--solo-consolidar", action="store_true")
    a = ap.parse_args()
    dirp = os.path.join(a.salida, f"_parciales_{a.etiqueta}")
    os.makedirs(dirp, exist_ok=True)
    if not a.solo_consolidar:
        tag_et = "-".join(a.etapas)
        for est in a.estaciones:
            for ens in a.ensambles:
                if "Dh" in a.etapas:
                    base = f"{est}_horizontal_{ens}_Dh_propio"
                    if a.rehacer or not os.path.exists(os.path.join(dirp, f"{base}_metricas.csv")):
                        t0 = time.time()
                        _guardar(correr_dh_propio(a, est, ens), dirp, base)
                        print(f"[{est} Dh propio {ens}] {time.time() - t0:.0f} s", flush=True)
                for sup in a.superficies:
                    base = f"{est}_{sup}_{ens}_{tag_et}"
                    if not a.rehacer and os.path.exists(os.path.join(dirp, f"{base}_p1.csv")):
                        continue
                    t0 = time.time()
                    _guardar(correr_bloque(a, est, sup, ens), dirp, base)
                    print(f"[{est} {sup} {ens}] {time.time() - t0:.0f} s", flush=True)
    consolidar(a)
    print("consolidated in", a.salida)


if __name__ == "__main__":
    main()
