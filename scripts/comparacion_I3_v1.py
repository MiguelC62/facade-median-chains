"""I3: effect of the treatment of the Rayleigh limit on the separation (Text S6, Table S7, Fig. S3).

Compares three configurations on the same inputs (McClear, CAMS AOD, corrected PVGIS hour):
  base K40     clipping to the limit (base of the article; dataset v7)
  sin K40      no Rayleigh control (dataset v6sin = configuration of v7 with --modo-rayleigh ninguno)
  base K32     without DIRINDEX and Paulescu1, on the rows of K40 (ensemble K32enK40 of the base)

    python scripts/comparacion_I3_v1.py --fase3 <03_Results/Fase3> [--base v7] [--sin v6sin]

Reads base_<base>/ and base_<sin>/ (F3_P1, F3_S1, F3_metricas_ranking of analisis_base_fase3_v1.py). Writes to
comparacion_bases/: comparacion_{P1,S1,rankings}_v3.csv (read by figuras_suplementario_v1.py for Fig. S3),
I3_resumen_<base>.csv (medians per surface, Table S7) and I3_posicion_recortadas_<base>.csv (change of position of the
DIRINDEX and Paulescu1 chains without the control). Relative metrics of irradiance only: they do not depend on eta_ref.
The column names keep the labels of the original run (v6 = base, v6sin = without control).
"""
import argparse
import os

import numpy as np
import pandas as pd

SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_oeste", "vertical_sur"]
RECORTADAS = ("DIRINDEX", "Paulescu1")


def _lee(fase3, et, nombre):
    f = os.path.join(fase3, f"base_{et}", f"F3_{nombre}_{et}.csv")
    return pd.read_csv(f) if os.path.exists(f) else None


def _spearman(a, b):
    """Spearman between two rankings (Series indexed by chain), on the common chains, renumbered."""
    c = a.index.intersection(b.index)
    if len(c) < 3:
        return np.nan
    return float(np.corrcoef(a[c].rank().to_numpy(), b[c].rank().to_numpy())[0, 1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fase3", required=True)
    ap.add_argument("--base", default="v7", help="tag of the base analysis (clipping)")
    ap.add_argument("--sin", default="v6sin", help="tag of the analysis without Rayleigh control")
    a = ap.parse_args()
    cb = os.path.join(a.fase3, "comparacion_bases")
    os.makedirs(cb, exist_ok=True)
    confs = [(a.base, "K40", "v6_K40"), (a.sin, "K40", "v6sin_K40"), (a.base, "K32enK40", "v6_K32")]
    p1, s1, mr = [], [], {}
    for et, ens, cf in confs:
        P, S, M = _lee(a.fase3, et, "P1"), _lee(a.fase3, et, "S1"), _lee(a.fase3, et, "metricas_ranking")
        if P is None:
            print("missing base_" + et + ": skipped", cf)
            continue
        p1.append(P[P.ensamble == ens].assign(config=cf))
        s1.append(S[S.ensamble == ens].assign(config=cf))
        mr[cf] = M[M.ensamble == ens]
    p1, s1 = pd.concat(p1), pd.concat(s1)
    p1.to_csv(os.path.join(cb, "comparacion_P1_v3.csv"), index=False)
    s1.to_csv(os.path.join(cb, "comparacion_S1_v3.csv"), index=False)

    base = mr["v6_K40"]
    filas, pos = [], []
    for (est, sup, etapa), g in base.groupby(["estacion", "superficie", "etapa"]):
        rb = g.set_index("modelo").ranking
        fila = {"estacion": est, "superficie": sup, "etapa": etapa}
        for cf, col in (("v6sin_K40", "spearman_v6K40_v6sinK40"), ("v6_K32", "spearman_v6K40_v6K32")):
            if cf not in mr:
                continue
            o = mr[cf]
            ro = o[(o.estacion == est) & (o.superficie == sup) & (o.etapa == etapa)].set_index("modelo").ranking
            fila[col] = _spearman(rb, ro)
            fila[col.replace("spearman", "misma_primera")] = bool(len(ro) and rb.idxmin() == ro.idxmin()) if cf == "v6sin_K40" else np.nan
            if cf == "v6sin_K40" and etapa == "Gc":
                for mod in rb.index:
                    if any(r in mod for r in RECORTADAS) and mod in ro.index:
                        pos.append({"estacion": est, "superficie": sup, "modelo": mod,
                                    "pos_v6": rb[mod], "pos_v6sin": ro[mod], "mejora_por_recorte": ro[mod] - rb[mod]})
        filas.append(fila)
    rk = pd.DataFrame(filas)
    rk.to_csv(os.path.join(cb, "comparacion_rankings_v3.csv"), index=False)
    if pos:
        pd.DataFrame(pos).to_csv(os.path.join(cb, f"I3_posicion_recortadas_{a.base}.csv"), index=False)

    # summary: medians over stations per surface and configuration
    d = p1[p1.etapa.isin(["GTI", "Gc"])]
    r1 = d.pivot_table(index=["config", "superficie"], columns="etapa", values=["rMAE_mediana", "R_s_rMAE"], aggfunc="median")
    r1.columns = [f"{v}_{e}" for v, e in r1.columns]
    s = s1[(s1.etapa == "Gc") & s1.metodo.str.startswith("b_")].pivot_table(index=["config", "superficie"], columns="componente", values="fraccion", aggfunc="median")
    s.columns = ["S1_" + c for c in s.columns]
    res = r1.join(s).reset_index()
    res = res[res.superficie.isin(SUP)]
    res.to_csv(os.path.join(cb, f"I3_resumen_{a.base}.csv"), index=False)
    print(res.round(3).to_string(index=False))
    g = rk[(rk.etapa == "Gc") & rk.superficie.isin(SUP)]
    cols = [c for c in g.columns if c.startswith("spearman_")]
    print(g.groupby("superficie")[cols].agg(["median", "min"]).round(3).to_string())
    print("done", cb)


if __name__ == "__main__":
    main()
