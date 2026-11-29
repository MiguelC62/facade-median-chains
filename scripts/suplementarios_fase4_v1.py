"""Phase 4, supplementary (H7, on v4): I1 (perez vs perezd), I2 (Liu–Jordan) and R2 (ranking methods).

    python scripts/suplementarios_fase4_v1.py --dataset <bipv_python_v4> --salida <Fase4/suplementarios>
        [--tareas i1 i2 r2] [--estaciones ...] [--superficies ...] [--etiqueta v4] [--rehacer] [--solo-consolidar]

Stages: Gc and P of the first technology of each surface (as C1 in Phase 3).
I1  rows comun_K50_I1_<sup>. Ensembles: K40 (perez), K40_perezd (perezd instead of perez), K50_I1 (both).
    Metrics: change of the consensus (energy of the median, %), median rMAE, Spearman between rankings of K40 and
    K40_perezd pairing <sep>_perez with <sep>_perezd; Spearman K40 vs K50_I1 on the 40 common chains;
    mean difference perezd − perez per separation model (energy, %); position of the perezd chains in K50.
I2  rows comun_K50_I2_LJ_<sup>. Ensembles: K40 and K50_I2 (+ 10 lj chains). Change of the consensus, rMAE,
    Spearman K40 vs K50 (40 common), median/min position of the lj chains, bias of lj (energy vs K40 consensus).
R2  rows comun_K40_<sup>, K40. Methods: rank-sum MAE+RMSE+|MBE| (base), MAE only, RMSE only, MAE+RMSE,
    rank-sum + MAD, TOPSIS (MAE, RMSE, |MBE|, MAD; all chains), Pareto (set), RI of Nassar et al. (2025)
    on the total energy (threshold 5 %). Per method: Spearman with the base, common top-5, same first,
    first of the method; for Pareto, size of the front and whether it contains the first of the base; for RI, n retained.
Outputs: <salida>/<tarea>/_parciales/<EST>_<sup>.csv, F4_<TAREA>_<etiqueta>.csv.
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
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bipv_chain import analisis as AN                      # noqa: E402
from bipv_chain.pipeline import TEC                        # noqa: E402
from bipv_chain.separacion import MODELOS                  # noqa: E402
from analisis_error_minutes_v3 import topsis_pareto, indice_riesgo   # noqa: E402

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_sur", "vertical_oeste"]
BASE = ("muneer", "perez", "hdkr", "bugler")


def cols(etapa, fams):
    if etapa.startswith("P_"):
        return [f"P_{s}_{f}_{etapa[2:]}" for f in fams for s in MODELOS]
    return [f"{etapa}_{s}_{f}" for f in fams for s in MODELOS]


def _rho(t1, t2, mapa=None):
    a = t1[["modelo", "ranking"]].copy()
    b = t2[["modelo", "ranking"]].copy()
    if mapa:
        b["modelo"] = b.modelo.map(lambda m: mapa.get(m, m))
    j = a.merge(b, on="modelo")
    return j.ranking_x.corr(j.ranking_y, method="spearman"), len(j)


def _top5(t):
    return set(t.nsmallest(5, "ranking").modelo)


def _primera(t):
    return t.sort_values("ranking").modelo.iloc[0]


def i1(a, est, sup):
    _, sel = AN.filas(a.dataset, est, f"comun_K50_I1_{sup}")
    out = []
    for et in ["Gc", f"P_{TEC[sup][0][0]}"]:
        c50 = cols(et, BASE + ("perezd",))
        X = AN.cargar_etapa(a.dataset, est, sup, c50, sel)
        idx = {c: k for k, c in enumerate(c50)}
        c40 = cols(et, BASE)
        c40d = cols(et, ("muneer", "perezd", "hdkr", "bugler"))
        t40, k40, _ = AN.evaluar(X[:, [idx[c] for c in c40]], c40)
        t40d, k40d, _ = AN.evaluar(X[:, [idx[c] for c in c40d]], c40d)
        t50, k50, _ = AN.evaluar(X, c50)
        mapa = {c.replace("perezd", "perez"): None for c in c40d}
        mapa = {d: d.replace("_perezd", "_perez") for d in c40d}
        rho_d, _ = _rho(t40, t40d, mapa)
        rho_50, _ = _rho(t40, t50[t50.modelo.isin(c40)].assign(ranking=lambda t: t.ranking.rank()))
        cp = [c for c in c50 if "_perez_" in c + "_" and "perezd" not in c]
        cd = [c for c in c50 if "perezd" in c]
        dpd = 100 * (X[:, [idx[c] for c in cd]].sum(0) / X[:, [idx[c] for c in cp]].sum(0) - 1)
        pos_d = t50[t50.modelo.isin(cd)].ranking
        out.append({"estacion": est, "superficie": sup, "etapa": et, "n_minutos": int(sel.sum()),
                    "dcons_K40d_pct": 100 * (k40d.sum() / k40.sum() - 1), "dcons_K50_pct": 100 * (k50.sum() / k40.sum() - 1),
                    "rMAE_K40": t40.rMAE.median(), "rMAE_K40d": t40d.rMAE.median(), "rMAE_K50": t50.rMAE.median(),
                    "spearman_K40_K40d": rho_d, "spearman_K40_K50": rho_50,
                    "top5_comunes_K40_K40d": len(_top5(t40) & {mapa.get(m, m) for m in _top5(t40d)}),
                    "primera_K40": _primera(t40), "primera_K40d": _primera(t40d), "primera_K50": _primera(t50),
                    "dE_perezd_vs_perez_mediana_pct": float(np.median(dpd)), "dE_perezd_vs_perez_min_pct": float(dpd.min()),
                    "dE_perezd_vs_perez_max_pct": float(dpd.max()),
                    "pos_perezd_K50_mediana": float(pos_d.median()), "pos_perezd_K50_min": float(pos_d.min())})
        del X
    return pd.DataFrame(out)


def i2(a, est, sup):
    _, sel = AN.filas(a.dataset, est, f"comun_K50_I2_LJ_{sup}")
    out = []
    for et in ["Gc", f"P_{TEC[sup][0][0]}"]:
        c50 = cols(et, BASE + ("lj",))
        X = AN.cargar_etapa(a.dataset, est, sup, c50, sel)
        idx = {c: k for k, c in enumerate(c50)}
        c40 = cols(et, BASE)
        clj = cols(et, ("lj",))
        t40, k40, _ = AN.evaluar(X[:, [idx[c] for c in c40]], c40)
        t50, k50, _ = AN.evaluar(X, c50)
        rho, _ = _rho(t40, t50[t50.modelo.isin(c40)].assign(ranking=lambda t: t.ranking.rank()))
        pos = t50[t50.modelo.isin(clj)].ranking
        dlj = 100 * (X[:, [idx[c] for c in clj]].sum(0) / k40.sum() - 1)
        out.append({"estacion": est, "superficie": sup, "etapa": et, "n_minutos": int(sel.sum()),
                    "dcons_K50_pct": 100 * (k50.sum() / k40.sum() - 1),
                    "rMAE_K40": t40.rMAE.median(), "rMAE_K50": t50.rMAE.median(),
                    "rMAE_lj_mediana_K50": t50[t50.modelo.isin(clj)].rMAE.median(),
                    "spearman_K40_K50": rho, "top5_comunes": len(_top5(t40) & _top5(t50)),
                    "primera_K40": _primera(t40), "primera_K50": _primera(t50),
                    "pos_lj_K50_mediana": float(pos.median()), "pos_lj_K50_min": float(pos.min()),
                    "sesgo_lj_vs_consenso_K40_mediana_pct": float(np.median(dlj)),
                    "sesgo_lj_min_pct": float(dlj.min()), "sesgo_lj_max_pct": float(dlj.max())})
        del X
    return pd.DataFrame(out)


def r2(a, est, sup):
    _, sel = AN.filas(a.dataset, est, f"comun_K40_{sup}")
    out = []
    for et in ["Gc", f"P_{TEC[sup][0][0]}"]:
        c = cols(et, BASE)
        X = AN.cargar_etapa(a.dataset, est, sup, c, sel)
        tb, cons, E = AN.evaluar(X, c)
        m = tb.set_index("modelo").loc[c].reset_index()
        r = lambda s: pd.Series(s).rank(method="min").to_numpy()
        base = pd.Series(r(m.score_total + m.MAD.rank() / 1000), index=m.modelo)   # tie-break by MAD
        met = {"solo_MAE": r(m.MAE), "solo_RMSE": r(m.RMSE), "MAE_RMSE": r(r(m.MAE) + r(m.RMSE)),
               "ranksum_MAD": r(r(m.MAE) + r(m.RMSE) + r(m.MBE.abs()) + r(m.MAD))}
        tp = topsis_pareto(m.assign(MBE_abs=m.MBE.abs())[["modelo", "MAE", "RMSE", "MBE_abs", "MAD"]])
        met["TOPSIS"] = pd.Series(np.arange(1, len(tp) + 1), index=tp.modelo).reindex(m.modelo).to_numpy()
        ri = indice_riesgo(pd.Series(X.sum(0), index=c), umbral=5.0)
        met["RI"] = ri["tabla"].set_index("modelo").ranking_RI.reindex(m.modelo).to_numpy()
        prim_b = base.idxmin()
        t5b = set(base.nsmallest(5).index)
        for k, v in met.items():
            s = pd.Series(v, index=m.modelo)
            out.append({"estacion": est, "superficie": sup, "etapa": et, "metodo": k,
                        "spearman_base": s.corr(base, method="spearman"), "top5_comunes": len(set(s.nsmallest(5).index) & t5b),
                        "primera": s.idxmin(), "misma_primera": s.idxmin() == prim_b,
                        "n_retenidas_RI": int((~ri["tabla"].excluido_RI).sum()) if k == "RI" else np.nan})
        par = tb[tb.pareto_optimo].modelo if "pareto_optimo" in tb else pd.Series(dtype=str)
        out.append({"estacion": est, "superficie": sup, "etapa": et, "metodo": "Pareto", "spearman_base": np.nan,
                    "top5_comunes": len(set(par) & t5b), "primera": ";".join(par), "misma_primera": prim_b in set(par),
                    "n_pareto": len(par), "primera_base": prim_b})
        del X
    return pd.DataFrame(out)


FUN = {"i1": i1, "i2": i2, "r2": r2}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--tareas", nargs="+", default=["i1", "i2", "r2"])
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--superficies", nargs="+", default=SUP)
    ap.add_argument("--etiqueta", default="v4")
    ap.add_argument("--rehacer", action="store_true")
    ap.add_argument("--solo-consolidar", action="store_true")
    a = ap.parse_args()
    for t in a.tareas:
        par = os.path.join(a.salida, t.upper(), "_parciales")
        os.makedirs(par, exist_ok=True)
        if not a.solo_consolidar:
            for est in a.estaciones:
                for sup in a.superficies:
                    f = os.path.join(par, f"{est}_{sup}.csv")
                    if os.path.exists(f) and not a.rehacer:
                        continue
                    t0 = time.time()
                    FUN[t](a, est, sup).to_csv(f, index=False)
                    print(f"[{t} {est} {sup}] {time.time() - t0:.0f} s", flush=True)
        fs = sorted(glob.glob(os.path.join(par, "*.csv")))
        if fs:
            pd.concat([pd.read_csv(x) for x in fs]).to_csv(
                os.path.join(a.salida, t.upper(), f"F4_{t.upper()}_{a.etiqueta}.csv"), index=False)
    print("done", a.salida, flush=True)


if __name__ == "__main__":
    main()
