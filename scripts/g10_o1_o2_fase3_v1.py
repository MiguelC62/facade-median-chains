"""Phase 3: G10 (rMAE per quarter), O1 (stratification by orientation) and O2 (variation between
stations), on the K40 base of dataset v3.

    python scripts/g10_o1_o2_fase3_v1.py --dataset <bipv_python_v3> --base <Fase3/base_v3> --salida <Fase3/cierre>
        [--tareas g10 o1 o2] [--estaciones ...]

G10: austral quarters (DJF, MAM, JJA, SON) on the same K40 common rows; per station,
     surface and stage (Gc and the first technology of P): rMAE per chain, median over chains and
     Spearman of the rMAE order of the quarter against that of the full period.
     `trimestre_completo` = False if the quarter has fewer than 30 days with data.
O1:  table per surface (median over stations) of P1, S1 and R1 + mean consensus irradiance.
O2:  descriptors per station (latitude, elevation, mean kt, diffuse fraction = ensemble median
     of Kd) together with the main metrics, and a descriptive figure.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

RAIZ_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ_REPO)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bipv_chain import analisis as AN              # noqa: E402
from bipv_chain.pipeline import TEC, parametros     # noqa: E402
from bipv_chain.separacion import MODELOS           # noqa: E402

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_sur", "vertical_oeste"]
ETQ = "v3"   # suffix of the base (--etiqueta)
TRIM = {12: "DEF", 1: "DEF", 2: "DEF", 3: "MAM", 4: "MAM", 5: "MAM", 6: "JJA", 7: "JJA", 8: "JJA",
        9: "SON", 10: "SON", 11: "SON"}


def g10_estacion(a, est):
    out, res = [], []
    for sup in SUP:
        tm, sel = AN.filas(a.dataset, est, f"comun_K40_{sup}")
        t = pd.DatetimeIndex(tm[sel]).tz_convert("UTC")
        tri = np.array([TRIM[m] for m in t.month])
        dia = t.normalize()
        for etapa in ("Gc", f"P_{TEC[sup][0][0]}"):
            cols = AN.cadenas(etapa, "K40")
            X = AN.cargar_etapa(a.dataset, est, sup, cols, sel, tm)
            cons = np.median(X, 1)
            A = np.abs(X - cons[:, None])
            full = 100 * A.mean(0) / np.median(cons)
            for q in ("DEF", "MAM", "JJA", "SON"):
                m = tri == q
                n_dias = len(np.unique(dia[m])) if m.any() else 0
                if m.sum() == 0:
                    res.append({"estacion": est, "superficie": sup, "etapa": etapa, "trimestre": q, "n_minutos": 0,
                                "n_dias": 0, "trimestre_completo": False})
                    continue
                r = 100 * A[m].mean(0) / np.median(cons[m])
                out.append(pd.DataFrame({"estacion": est, "superficie": sup, "etapa": etapa, "trimestre": q,
                                         "modelo": cols, "rMAE": r, "rMAE_periodo": full}))
                res.append({"estacion": est, "superficie": sup, "etapa": etapa, "trimestre": q,
                            "n_minutos": int(m.sum()), "n_dias": int(n_dias), "trimestre_completo": n_dias >= 30,
                            "consenso_media": float(cons[m].mean()), "rMAE_mediana": float(np.median(r)),
                            "rMAE_mediana_periodo": float(np.median(full)),
                            "spearman_vs_periodo": pd.Series(r).corr(pd.Series(full), method="spearman"),
                            "primera_trimestre": cols[int(np.argmin(r))], "primera_periodo": cols[int(np.argmin(full))]})
            del X, A
    return pd.concat(out), pd.DataFrame(res)


def o1(base, salida):
    p1 = pd.read_csv(os.path.join(base, f"F3_P1_{ETQ}.csv")).query("ensamble == 'K40'")
    s1 = pd.read_csv(os.path.join(base, f"F3_S1_{ETQ}.csv")).query("ensamble == 'K40' and etapa == 'Gc'")
    r1 = pd.read_csv(os.path.join(base, f"F3_R1_{ETQ}.csv")).query("ensamble == 'K40'")
    p1["etapa2"] = p1.etapa.where(~p1.etapa.str.startswith("P_"), "P")
    t = p1.pivot_table(index="superficie", columns="etapa2", values="consenso_media", aggfunc="median").add_prefix("consenso_media_")
    t = t.join(p1.pivot_table(index="superficie", columns="etapa2", values="rMAE_mediana", aggfunc="median").add_prefix("rMAE_"))
    p1["trans"] = p1.etapa2 + "/" + p1.etapa_previa.fillna("")
    t = t.join(p1[p1.R_s_rMAE.notna()].pivot_table(index="superficie", columns="trans", values="R_s_rMAE", aggfunc="median").add_prefix("R_s_"))
    t = t.join(s1[s1.metodo.str.startswith("b") & s1.componente.isin(["separacion", "transposicion", "interaccion"])]
               .pivot_table(index="superficie", columns="componente", values="fraccion", aggfunc="median").add_prefix("S1_"))
    r1["par"] = r1.etapa_a + "-" + r1.etapa_b.str.replace("P_(simono|thinfilm|tandem|perovskite)", "P", regex=True)
    t = t.join(r1[r1.par.isin(["Dh-Gc", "GTI-Gc", "Gc-P"])].pivot_table(index="superficie", columns="par", values="spearman", aggfunc="median").add_prefix("R1_spearman_"))
    t = t.reindex(SUP)
    t.to_csv(os.path.join(salida, f"F3_O1_por_orientacion_{ETQ}.csv"))
    return t


def o2(a, base, salida):
    desc = []
    for est in a.estaciones:
        mk = pd.read_parquet(AN.archivo_mascaras(a.dataset, est), columns=["valido_medicion", "hora_aceptada_75"])
        d = pd.read_parquet(AN.ruta_superficie(a.dataset, est, "optima_norte"),
                            columns=["kt", "Gh"] + [f"Kd_{m}" for m in MODELOS])
        d = d[(mk.valido_medicion & mk.hora_aceptada_75).to_numpy()]
        kd = np.nanmedian(d[[f"Kd_{m}" for m in MODELOS]].to_numpy(float), axis=1)
        p = parametros(est)
        desc.append({"estacion": est, "latitud": p["latitud"], "elevacion": p["elevacion"],
                     "kt_medio": float(d.kt.mean()), "kt_energia": float((d.kt * d.Gh).sum() / d.Gh.sum()),
                     "fraccion_difusa_mediana": float(np.nanmedian(kd)),
                     "fraccion_difusa_energia": float(np.nansum(kd * d.Gh) / d.Gh.sum())})
    desc = pd.DataFrame(desc)
    p1 = pd.read_csv(os.path.join(base, f"F3_P1_{ETQ}.csv")).query("ensamble == 'K40'")
    w = p1[p1.etapa.isin(["Dh", "Gc"])].pivot_table(index="estacion", columns=["etapa", "superficie"], values="rMAE_mediana")
    w.columns = [f"rMAE_{e}_{s}" for e, s in w.columns]
    w = w.loc[:, ~w.columns.str.startswith("rMAE_Dh_vertical")].rename(columns={"rMAE_Dh_optima_norte": "rMAE_Dh"})
    rs = p1[p1.etapa == "GTI"].pivot_table(index="estacion", columns="superficie", values="R_s_rMAE").add_prefix("R_s_GTI_Dh_")
    t = desc.set_index("estacion").join(w).join(rs)
    t.to_csv(os.path.join(salida, f"F3_O2_por_estacion_{ETQ}.csv"))
    # descriptive figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from figuras_fase3_v1 import CAT, GRID, INK, _limpio
    ys = [("rMAE_Dh", "rMAE Dh (%)"), ("rMAE_Gc_optima_norte", "rMAE Gc techo (%)"),
          ("rMAE_Gc_vertical_norte", "rMAE Gc vertical N (%)"), ("R_s_GTI_Dh_vertical_norte", "R_s GTI/Dh vertical N")]
    xs = [("latitud", "latitud (°)"), ("kt_energia", "kt medio (pond. por energía)"),
          ("fraccion_difusa_energia", "fracción difusa (pond. por energía)")]
    fig, axs = plt.subplots(len(ys), len(xs), figsize=(11, 10), constrained_layout=True)
    for i, (yc, yl) in enumerate(ys):
        for j, (xc, xl) in enumerate(xs):
            ax = axs[i, j]
            ax.scatter(t[xc], t[yc], s=28, color=CAT[0])
            for e, r in t.iterrows():
                ax.annotate(e, (r[xc], r[yc]), fontsize=7, xytext=(3, 2), textcoords="offset points", color=INK)
            if i == len(ys) - 1:
                ax.set_xlabel(xl)
            if j == 0:
                ax.set_ylabel(yl)
            ax.grid(color=GRID, lw=0.5)
            _limpio(ax)
    fig.suptitle(f"O2 (descriptivo): métricas K40 {ETQ} por estación frente a descriptores; sin inferencia", color=INK)
    fig.savefig(os.path.join(salida, f"F3_fig11_O2_{ETQ}.png"), dpi=200)
    plt.close(fig)
    return t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--base", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--tareas", nargs="+", default=["g10", "o1", "o2"])
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--data-raw", default=None, help="data-raw folder (parametros_estaciones_tp.csv)")
    ap.add_argument("--etiqueta", default="v4", help="suffix of the base and of the outputs (v3, v4)")
    a = ap.parse_args()
    global ETQ
    ETQ = a.etiqueta
    if a.data_raw:
        from bipv_chain import pipeline as _pl
        _pl.fijar_raiz_datos(a.data_raw)
    os.makedirs(os.path.join(a.salida, "_parciales"), exist_ok=True)
    if "g10" in a.tareas:
        for est in a.estaciones:
            f = os.path.join(a.salida, "_parciales", f"g10_{est}_res.csv")
            if os.path.exists(f):
                continue
            det, res = g10_estacion(a, est)
            det.to_csv(os.path.join(a.salida, "_parciales", f"g10_{est}_det.csv"), index=False)
            res.to_csv(f, index=False)
            print("G10", est, flush=True)
        import glob
        for k, nom in (("res", f"F3_G10_trimestral_resumen_{ETQ}.csv"), ("det", f"F3_G10_trimestral_por_cadena_{ETQ}.csv")):
            fs = sorted(glob.glob(os.path.join(a.salida, "_parciales", f"g10_*_{k}.csv")))
            pd.concat([pd.read_csv(x) for x in fs]).to_csv(os.path.join(a.salida, nom), index=False)
    if "o1" in a.tareas:
        o1(a.base, a.salida)
    if "o2" in a.tareas:
        o2(a, a.base, a.salida)
    print("done", a.salida)


if __name__ == "__main__":
    main()
