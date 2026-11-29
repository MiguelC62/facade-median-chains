"""X-MS: comparison with the sub-ensemble of the previous work (Condori and Duran, MC-MCE).

Sub-ensemble K12 = 6 separation models of the manuscript (yang5, yang4, starke1, starke3, engerer2 and BRL; the manuscript used
BRL2, with refitted coefficients; here BRL with the original coefficients) × 2 transpositions (muneer, perez).
Consensus = median of the 12 chains on the K40 common rows of each surface (base v4). Dh with the 6 separation models.
The manuscript evaluated the optimal surface; here all 5 are reported, with focus on optima_norte.

    python scripts/comparacion_manuscrito_v1.py --dataset <bipv_python_v4> --salida <Fase4/X_MS> [--estaciones ...]

Outputs: X_MS_ranking_<et>.csv (per station × surface × stage × chain: metrics, ranking, Pareto) and
X_MS_resumen_<et>.csv (per surface × stage × chain: median position over stations, number of stations in 1st
place and in Pareto, median rMAE); also the position of the same 12 chains within K40.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

RAIZ_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ_REPO)
from bipv_chain import analisis as AN                      # noqa: E402
from bipv_chain.pipeline import TEC                        # noqa: E402

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_sur", "vertical_oeste"]
SEP6 = ["yang5", "yang4", "starke1", "starke3", "engerer2", "BRL"]
FAM2 = ["muneer", "perez"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--etiqueta", default="v4")
    a = ap.parse_args()
    os.makedirs(a.salida, exist_ok=True)
    par = os.path.join(a.salida, "_parciales")
    os.makedirs(par, exist_ok=True)
    for est in a.estaciones:
        fpar = os.path.join(par, f"{est}.csv")
        if os.path.exists(fpar):
            continue
        filas = []
        for sup in SUP:
            _, sel = AN.filas(a.dataset, est, f"comun_K40_{sup}")
            etapas = ["Dh", "Gc", f"P_{TEC[sup][0][0]}"]
            for et in etapas:
                if et == "Dh":
                    if sup != "optima_norte":
                        continue
                    c12 = [f"Dh_{s}" for s in SEP6]
                    c40 = AN.cadenas("Dh", "K40")
                elif et == "Gc":
                    c12 = [f"Gc_{s}_{f}" for f in FAM2 for s in SEP6]
                    c40 = AN.cadenas("Gc", "K40")
                else:
                    c12 = [f"P_{s}_{f}_{et[2:]}" for f in FAM2 for s in SEP6]
                    c40 = AN.cadenas(et, "K40")
                X = AN.cargar_etapa(a.dataset, est, sup, c40, sel)
                idx = {c: k for k, c in enumerate(c40)}
                t12, _, _ = AN.evaluar(X[:, [idx[c] for c in c12]], c12)
                t40, _, _ = AN.evaluar(X, c40)
                p40 = t40.set_index("modelo").ranking
                for r in t12.itertuples():
                    filas.append({"estacion": est, "superficie": sup, "etapa": "P" if et.startswith("P_") else et,
                                  "cadena": r.modelo.replace("Gc_", "").replace("Dh_", "").replace(f"_{et[2:]}", "") if et.startswith("P_") else r.modelo.replace("Gc_", "").replace("Dh_", ""),
                                  "rMAE": r.rMAE, "nMAE": r.nMAE, "MBE": r.MBE, "ranking_K12": r.ranking,
                                  "pareto_K12": bool(r.pareto_optimo), "ranking_en_K40": float(p40[r.modelo])})
                del X
            print(est, sup, flush=True)
        pd.DataFrame(filas).to_csv(fpar, index=False)
    import glob
    d = pd.concat([pd.read_csv(x) for x in sorted(glob.glob(os.path.join(par, "*.csv")))])
    d["cadena"] = d.cadena.str.replace("^P_", "", regex=True)
    d.to_csv(os.path.join(a.salida, f"X_MS_ranking_{a.etiqueta}.csv"), index=False)
    g = d.groupby(["superficie", "etapa", "cadena"])
    r = g.agg(pos_mediana_K12=("ranking_K12", "median"), pos_min=("ranking_K12", "min"), pos_max=("ranking_K12", "max"),
              n_est_primera=("ranking_K12", lambda x: int((x == 1).sum())), n_est_pareto=("pareto_K12", "sum"),
              rMAE_mediana=("rMAE", "median"), pos_mediana_en_K40=("ranking_en_K40", "median")).reset_index()
    r = r.sort_values(["superficie", "etapa", "pos_mediana_K12"])
    r.to_csv(os.path.join(a.salida, f"X_MS_resumen_{a.etiqueta}.csv"), index=False)
    print("done", a.salida)


if __name__ == "__main__":
    main()
