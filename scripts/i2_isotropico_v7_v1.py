"""Text S9 (isotropic transposition): ranking of the K50 ensemble on dataset v7, v1 (6 Dec 2026).

K50 = K40 + the 10 chains with the isotropic (Liu-Jordan) transposition model, Gc, rows common to the 50 chains
(comun_K50_I2_LJ_<surface>). For each station and surface: median and best position of the isotropic chains,
their energy relative to the K40 consensus, change of the consensus, Spearman between the K40 positions in K40
and in K50, whether the first chain changes and whether it is isotropic.

    python scripts/i2_isotropico_v7_v1.py --datos <folder with bipv_python_v7> --salida <folder>
           [--estaciones BAR ...] [--solo-resumen]

Writes i2_<station>.csv and I2_v7_resumen.csv (by surface: medians across stations, min/max where named,
share of stations for misma_primera and primera_lj). Requires the 1-min SMN dataset.
"""
import argparse, glob, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from bipv_chain import analisis as AN

EST = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_sur", "vertical_oeste"]

ap = argparse.ArgumentParser()
ap.add_argument("--datos", required=True); ap.add_argument("--salida", required=True)
ap.add_argument("--estaciones", nargs="+", default=EST); ap.add_argument("--solo-resumen", action="store_true")
a = ap.parse_args(); os.makedirs(a.salida, exist_ok=True)
ds = os.path.join(a.datos, "bipv_python_v7")

if not a.solo_resumen:
    c50 = AN.cadenas("Gc", "K50_I2_LJ"); c40 = AN.cadenas("Gc", "K40"); i40 = [c50.index(c) for c in c40]
    for est in a.estaciones:
        out = []
        for sup in SUP:
            tm, sel = AN.filas(ds, est, f"comun_K50_I2_LJ_{sup}")
            try:
                X = AN.cargar_etapa(ds, est, sup, c50, sel, tm)
            except Exception as e:
                print(est, sup, "skip", e); continue
            t50, cons50, _ = AN.evaluar(X, c50); t40, cons40, _ = AN.evaluar(X[:, i40], c40)
            lj = t50[t50.modelo.str.endswith("_lj")]
            j = t40[["modelo", "ranking"]].merge(t50[["modelo", "ranking"]], on="modelo", suffixes=("_40", "_50"))
            p40 = t40.sort_values("ranking").modelo.iloc[0]; p50 = t50.sort_values("ranking").modelo.iloc[0]
            out.append({"estacion": est, "superficie": sup,
                        "pos_lj_mediana": float(lj.ranking.median()), "pos_lj_min": int(lj.ranking.min()),
                        "dE_lj_vs_cons40_pct": float(100 * (np.median(X[:, [c50.index(c) for c in lj.modelo]], 1).sum()
                                                            / cons40.sum() - 1)),
                        "dE_cons50_vs_cons40_pct": float(100 * (cons50.sum() / cons40.sum() - 1)),
                        "spearman_40_50": float(j.ranking_40.corr(j.ranking_50, method="spearman")),
                        "misma_primera": bool(p40 == p50), "primera_lj": bool(p50.endswith("_lj"))})
            del X
        pd.DataFrame(out).to_csv(os.path.join(a.salida, f"i2_{est}.csv"), index=False); print("done", est, flush=True)

d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(a.salida, "i2_*.csv")))])
g = d.groupby("superficie")
r = pd.DataFrame({"pos": g.pos_lj_mediana.median(), "pos_min": g.pos_lj_min.min(),
                  "dE_lj": g.dE_lj_vs_cons40_pct.median(), "dEmin": g.dE_lj_vs_cons40_pct.min(),
                  "dEmax": g.dE_lj_vs_cons40_pct.max(), "dcons": g.dE_cons50_vs_cons40_pct.median(),
                  "sp": g.spearman_40_50.median(), "spmin": g.spearman_40_50.min(),
                  "same": g.misma_primera.mean(), "ljfirst": g.primera_lj.mean()}).reset_index()
r.to_csv(os.path.join(a.salida, "I2_v7_resumen.csv"), index=False); print(r.to_string(index=False))
