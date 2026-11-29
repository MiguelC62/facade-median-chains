"""Single robustness pass on dataset v7
(9 Nov 2026).

Per station and surface, on the K40 common rows (the same as in the paper), it computes:

  A  prop_sep     propagation of the separation with fixed transposition: for each family, nMAE of the 10
                  separation models in GTI and Gc against their own median, divided by the nMAE of Dh (same rows).
  B  linajes      consensus by lineage (one median per lineage x family and then the median of those 20), median
                  without each lineage, and correlation between the ranking against the consensus and the distance to the centroid
                  (mean of the 40 chains). Gc and P (technology A).
  C  anova        S1 (sum of squares between chains) for Gc: base (summed over minutes), mean of the
                  per-minute fractions, exclusion of one model (separation or transposition) and 200 balanced
                  4 x 4 designs (4 random separation models x 4 transpositions). With --k50, also K50_I1
                  (+ Perez-Driesse) and K50_I2_LJ (+ isotropic), each on its own common rows.
  D  bloques      ranking of Gc with 7-day block resampling (1000 replicates) versus that of single days.
  E  ventanas     windows of 12 consecutive months: nMAE of Gc and Spearman of the ranking against the whole period.
  F  reflejada    fraction of the consensus GTI that is reflected by the ground, and effect of albedo +-0.1.
  G  escalas      nMAE of Gc and of P (technology A) at 1 min, per hour, per day and per month (sums over the common
                  rows; the consensus of each scale is the median of the aggregated chains), and range of the
                  period energy between chains.

    python scripts/robustez_fase5_v1.py --dataset <bipv_python_v7> --salida <03_Results/Fase5_robustez>
        [--estaciones BAR ...] [--superficies optima_norte ...] [--tareas A B C D E F G] [--k50]
        [--boot 1000] [--etiqueta v7] [--rehacer] [--solo-consolidar]

Resumable: each station-surface writes its pieces to _parciales_<etiqueta>/ and is skipped if they already exist.
Consolidated: R5_<tarea>_<etiqueta>.csv (all stations) and R5_resumen_<etiqueta>.csv (medians over
stations of the quantities used by the manuscript).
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
from bipv_chain.mascaras import ENS_GC                     # noqa: E402

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
SUPERFICIES = ["optima_norte", "vertical_norte", "vertical_este", "vertical_oeste", "vertical_sur"]
TEC_A = {"optima_norte": "simono"}
TEC_A.update({s: "thinfilm" for s in SUPERFICIES[1:]})
LINAJES = {"BRL": ["BRL"], "ENG": ["engerer2", "yang4", "yang5"], "STK": ["starke1", "starke3"],
           "PAU": ["Paulescu1"], "DSC": ["DISC", "DIRINT", "DIRINDEX"]}
SEMILLA = 20261109


# ------------------------------------------------------------------ utilidades
def nmae_cadenas(X, cons):
    """nMAE (%) of each column of X against the consensus cons (mean of the consensus as scale)."""
    return 100 * np.abs(X - cons[:, None]).mean(0) / cons.mean()


def spearman(a, b):
    return float(pd.Series(a).rank().corr(pd.Series(b).rank()))


def s1_fracciones(Y):
    """Y: (n, nf, ns). Returns (fractions summed over minutes, mean per-minute fractions)."""
    nf, ns = Y.shape[1], Y.shape[2]
    m = Y.mean((1, 2), keepdims=True)
    a = Y.mean(1, keepdims=True) - m
    b = Y.mean(2, keepdims=True) - m
    r = Y - m - a - b
    ss_sep = nf * (a ** 2).sum((1, 2))
    ss_tra = ns * (b ** 2).sum((1, 2))
    ss_int = (r ** 2).sum((1, 2))
    tot = ss_sep + ss_tra + ss_int
    agr = np.array([ss_sep.sum(), ss_tra.sum(), ss_int.sum()]) / tot.sum()
    ok = tot > 1e-9
    pm = np.array([(ss_sep[ok] / tot[ok]).mean(), (ss_tra[ok] / tot[ok]).mean(), (ss_int[ok] / tot[ok]).mean()])
    return agr, pm


def leer_extra(dataset, est, sup, columnas, sel):
    """Auxiliary columns (Gh, Albedo_MODIS, s) on the rows sel; there may be NaN."""
    t = pq.read_table(AN.ruta_superficie(dataset, est, sup), columns=list(columnas))
    return {c: t.column(c).to_numpy()[sel].astype("float64") for c in columnas}


# ------------------------------------------------------------------ A: propagation of the separation
def tarea_A(X_dh, X_gti, X_gc, seps, fams):
    filas = []
    cons_dh = np.median(X_dh, 1)
    n_dh = np.median(nmae_cadenas(X_dh, cons_dh))
    mae_dh = np.median(np.abs(X_dh - cons_dh[:, None]).mean(0))
    ns = len(seps)
    for j, f in enumerate(fams):
        for var, X in (("GTI", X_gti), ("Gc", X_gc)):
            Xf = X[:, j * ns:(j + 1) * ns]
            c = np.median(Xf, 1)
            n = np.median(nmae_cadenas(Xf, c))
            mae = np.median(np.abs(Xf - c[:, None]).mean(0))
            filas.append({"familia": f, "variable": var, "nMAE_Dh": n_dh, "nMAE_sep_plano": n,
                          "R_sep_nMAE": n / n_dh, "MAE_Dh_Wm2": mae_dh, "MAE_sep_plano_Wm2": mae,
                          "R_sep_MAE": mae / mae_dh})
    return pd.DataFrame(filas)


# ------------------------------------------------------------------ B: lineages and centroid
def tarea_B(X, modelos, seps, fams, etiqueta):
    ns = len(seps)
    base, cons0, _ = AN.evaluar(X, modelos)
    rk0 = base.set_index("modelo")["ranking"]
    refs = {"R0_K40": cons0}
    # one median per (lineage, family), then the median of the 20
    med_lin = []
    for j, _ in enumerate(fams):
        for lin, ss in LINAJES.items():
            idx = [j * ns + seps.index(s) for s in ss]
            med_lin.append(np.median(X[:, idx], 1))
    refs["R1_linaje"] = np.median(np.column_stack(med_lin), 1)
    for lin, ss in LINAJES.items():
        keep = [k for k, m in enumerate(modelos) if not any(f"_{s}_" in m for s in ss)]
        refs[f"sin_{lin}"] = np.median(X[:, keep], 1)
    filas = []
    for nombre, c in refs.items():
        t, _, _ = AN.evaluar(X, modelos, cons=c)
        rk = t.set_index("modelo")["ranking"]
        top0 = set(rk0[rk0 <= 5].index)
        filas.append({"variable": etiqueta, "referencia": nombre,
                      "dE_vs_R0_pct": 100 * (c.sum() / cons0.sum() - 1),
                      "nMAE_mediana_cadenas": t["nMAE"].median(),
                      "spearman_vs_R0": spearman(rk0.loc[modelos], rk.loc[modelos]),
                      "primera": t.loc[t["ranking"] == 1, "modelo"].iloc[0],
                      "misma_primera": t.loc[t["ranking"] == 1, "modelo"].iloc[0] == base.loc[base["ranking"] == 1, "modelo"].iloc[0],
                      "top5_comunes": len(top0 & set(rk[rk <= 5].index))})
    # distance to the centroid (mean of the 40) versus the ranking against the median
    cen = X.mean(1)
    d = nmae_cadenas(X, cen)
    filas.append({"variable": etiqueta, "referencia": "centroide_media",
                  "dE_vs_R0_pct": 100 * (cen.sum() / cons0.sum() - 1),
                  "nMAE_mediana_cadenas": float(np.median(d)),
                  "spearman_vs_R0": spearman(rk0.loc[modelos], pd.Series(d, index=modelos).rank()),
                  "primera": modelos[int(np.argmin(d))],
                  "misma_primera": modelos[int(np.argmin(d))] == base.loc[base["ranking"] == 1, "modelo"].iloc[0],
                  "top5_comunes": len(set(rk0[rk0 <= 5].index) & set(pd.Series(d, index=modelos).nsmallest(5).index))})
    return pd.DataFrame(filas)


# ------------------------------------------------------------------ C: decomposition
def tarea_C(X, seps, fams, ensamble="K40", n_bal=200):
    ns, nf = len(seps), len(fams)
    Y = X.reshape(X.shape[0], nf, ns)
    filas = []

    def fila(diseno, excl, agr, pm):
        for c, va, vp in zip(("separacion", "transposicion", "interaccion"), agr, pm):
            filas.append({"ensamble": ensamble, "diseno": diseno, "excluido": excl, "componente": c,
                          "fraccion_suma": va, "fraccion_media_minutos": vp})

    agr, pm = s1_fracciones(Y)
    fila("base", "", agr, pm)
    if ensamble != "K40":
        return pd.DataFrame(filas)
    for i, s in enumerate(seps):
        fila("sin_separacion", s, *s1_fracciones(np.delete(Y, i, axis=2)))
    for j, f in enumerate(fams):
        fila("sin_transposicion", f, *s1_fracciones(np.delete(Y, j, axis=1)))
    rng = np.random.default_rng(SEMILLA)
    sub = Y[:: max(1, Y.shape[0] // 100_000)]               # regular subsample to limit memory and time
    for b in range(n_bal):
        idx = np.sort(rng.choice(ns, 4, replace=False))
        fila("balanceado_4x4", "+".join(seps[i] for i in idx), *s1_fracciones(sub[:, :, idx]))
    return pd.DataFrame(filas)


# ------------------------------------------------------------------ D: block bootstrap
def tarea_D(X, modelos, fechas, n_boot):
    t, _, E = AN.evaluar(X, modelos)
    dias = pd.DatetimeIndex(fechas).tz_convert("UTC").normalize()
    bloque = ((dias - dias.min()).days // 7).to_numpy()
    out = []
    for nombre, etiquetas in (("dias", dias.date), ("bloques_7d", bloque)):
        b = AN.bootstrap_ranking(E, etiquetas, modelos, t, n_boot=n_boot)
        b = b.merge(t[["modelo", "ranking"]], on="modelo")
        b["remuestreo"] = nombre
        out.append(b)
    return pd.concat(out, ignore_index=True)


# ------------------------------------------------------------------ E: 12-month windows
def tarea_E(X, modelos, fechas):
    t0, _, _ = AN.evaluar(X, modelos)
    rk0 = t0.set_index("modelo")["ranking"]
    mes = pd.DatetimeIndex(fechas).tz_convert("UTC").to_period("M")
    meses = pd.period_range(mes.min(), mes.max(), freq="M")
    filas = [{"ventana": "periodo", "desde": str(meses[0]), "hasta": str(meses[-1]), "n_minutos": X.shape[0],
              "nMAE_mediana": t0["nMAE"].median(), "spearman_vs_periodo": 1.0,
              "primera": t0.loc[t0["ranking"] == 1, "modelo"].iloc[0]}]
    for i in range(len(meses) - 11):
        w = (mes >= meses[i]) & (mes <= meses[i + 11])
        if w.sum() < 1000:
            continue
        t, _, _ = AN.evaluar(X[w], modelos)
        rk = t.set_index("modelo")["ranking"]
        filas.append({"ventana": "12_meses", "desde": str(meses[i]), "hasta": str(meses[i + 11]),
                      "n_minutos": int(w.sum()), "nMAE_mediana": t["nMAE"].median(),
                      "spearman_vs_periodo": spearman(rk0.loc[modelos], rk.loc[modelos]),
                      "primera": t.loc[t["ranking"] == 1, "modelo"].iloc[0]})
    return pd.DataFrame(filas)


# ------------------------------------------------------------------ F: reflected and albedo
def tarea_F(X_gti, ex):
    cons = np.median(X_gti, 1)
    gh, rho, s = ex["Gh"], ex["Albedo_MODIS"], ex["s"]
    vf = 0.5 * (1 - np.cos(np.radians(s)))
    ok = np.isfinite(gh) & np.isfinite(rho) & np.isfinite(s)
    dg = gh * rho * vf
    d01 = gh * 0.1 * vf
    E = cons[ok].sum()
    n0 = np.median(nmae_cadenas(X_gti[ok], cons[ok]))
    return pd.DataFrame([{
        "n_minutos": int(ok.sum()), "albedo_medio": float(np.nanmean(rho[ok])),
        "fraccion_reflejada_pct": 100 * dg[ok].sum() / E,
        "dE_albedo_mas_0.1_pct": 100 * d01[ok].sum() / E,
        "nMAE_GTI_base": n0,
        "nMAE_GTI_albedo_mas_0.1": n0 * E / (E + d01[ok].sum()),
        "nMAE_GTI_albedo_menos_0.1": n0 * E / (E - d01[ok].sum())}])


# ------------------------------------------------------------------ G: escalas temporales
def tarea_G(X, modelos, fechas, etiqueta):
    tm = pd.DatetimeIndex(fechas).tz_convert("UTC")
    filas = []
    for escala, clave in (("1min", None), ("hora", tm.floor("h")), ("dia", tm.normalize()), ("mes", tm.to_period("M"))):
        if clave is None:
            Z = X
        else:
            Z = pd.DataFrame(X).groupby(np.asarray(clave)).sum().to_numpy()
        c = np.median(Z, 1)
        n = nmae_cadenas(Z, c)
        filas.append({"variable": etiqueta, "escala": escala, "n_valores": Z.shape[0],
                      "nMAE_mediana_cadenas": float(np.median(n)), "nMAE_max_cadenas": float(n.max())})
    tot = X.sum(0)
    sesgo = 100 * (tot / np.median(X, 1).sum() - 1)
    filas.append({"variable": etiqueta, "escala": "periodo", "n_valores": 1,
                  "nMAE_mediana_cadenas": float(np.median(np.abs(sesgo))),
                  "nMAE_max_cadenas": float(sesgo.max() - sesgo.min())})   # period: typical bias and range
    return pd.DataFrame(filas)


# ------------------------------------------------------------------ station-surface block
def correr(a, est, sup):
    seps, fams = ENS_GC["K40"]
    seps, fams = list(seps), list(fams)
    tm, sel = AN.filas(a.dataset, est, f"comun_K40_{sup}")
    fechas = tm[sel]                                       # Series of Timestamps (UTC)
    modelos_gc = AN.cadenas("Gc", "K40")
    out = {}
    X_gc = AN.cargar_etapa(a.dataset, est, sup, modelos_gc, sel, tm)
    if "A" in a.tareas or "F" in a.tareas:
        X_gti = AN.cargar_etapa(a.dataset, est, sup, AN.cadenas("GTI", "K40"), sel, tm)
    if "A" in a.tareas:
        X_dh = AN.cargar_etapa(a.dataset, est, sup, AN.cadenas("Dh", "K40"), sel, tm)
        out["A_prop_sep"] = tarea_A(X_dh, X_gti, X_gc, seps, fams)
        del X_dh
    if "B" in a.tareas or "G" in a.tareas:
        mod_p = AN.cadenas(f"P_{TEC_A[sup]}", "K40")
        X_p = AN.cargar_etapa(a.dataset, est, sup, mod_p, sel, tm)
    if "B" in a.tareas:
        out["B_linajes"] = pd.concat([tarea_B(X_gc, modelos_gc, seps, fams, "Gc"),
                                      tarea_B(X_p, mod_p, seps, fams, f"P_{TEC_A[sup]}")], ignore_index=True)
    if "C" in a.tareas:
        c = [tarea_C(X_gc, seps, fams)]
        if a.k50:
            for ens in ("K50_I1", "K50_I2_LJ"):
                s5, f5 = ENS_GC[ens]
                try:
                    tm5, sel5 = AN.filas(a.dataset, est, f"comun_{ens}_{sup}")
                    X5 = AN.cargar_etapa(a.dataset, est, sup, AN.cadenas("Gc", ens), sel5, tm5)
                    c.append(tarea_C(X5, list(s5), list(f5), ensamble=ens))
                    del X5
                except (KeyError, ValueError, FileNotFoundError) as e:
                    print(f"  [{est} {sup}] {ens} omitido: {e}", flush=True)
        out["C_anova"] = pd.concat(c, ignore_index=True)
    if "D" in a.tareas:
        out["D_bloques"] = tarea_D(X_gc, modelos_gc, fechas, a.boot)
    if "E" in a.tareas:
        out["E_ventanas"] = tarea_E(X_gc, modelos_gc, fechas)
    if "F" in a.tareas:
        try:
            out["F_reflejada"] = tarea_F(X_gti, leer_extra(a.dataset, est, sup, ["Gh", "Albedo_MODIS", "s"], sel))
        except (KeyError, ValueError) as e:                     # auxiliary column missing
            print(f"  [{est} {sup}] F omitida: {e}", flush=True)
    if "G" in a.tareas:
        out["G_escalas"] = pd.concat([tarea_G(X_gc, modelos_gc, fechas, "Gc"),
                                      tarea_G(X_p, mod_p, fechas, f"P_{TEC_A[sup]}")], ignore_index=True)
    return {k: v.assign(estacion=est, superficie=sup) for k, v in out.items()}


# ------------------------------------------------------------------ consolidation
def consolidar(a):
    dirp = os.path.join(a.salida, f"_parciales_{a.etiqueta}")
    res = {}
    for k in ("A_prop_sep", "B_linajes", "C_anova", "D_bloques", "E_ventanas", "F_reflejada", "G_escalas"):
        fs = [f for f in sorted(glob.glob(os.path.join(dirp, f"*__{k}.csv"))) if os.path.getsize(f) > 2]
        if fs:
            df = pd.concat([pd.read_csv(f) for f in fs], ignore_index=True)
            df = df[["estacion", "superficie"] + [c for c in df.columns if c not in ("estacion", "superficie")]]
            df.to_csv(os.path.join(a.salida, f"R5_{k}_{a.etiqueta}.csv"), index=False)
            res[k] = df
    r = []
    q = lambda s: (float(s.median()), float(s.min()), float(s.max()))
    if "A_prop_sep" in res:
        d = res["A_prop_sep"]
        for (sup, var), g in d.groupby(["superficie", "variable"]):
            m = g.groupby("estacion").R_sep_nMAE.median()            # median over families per station
            r.append({"bloque": "A", "superficie": sup, "cantidad": f"R_sep_nMAE_{var}", "mediana": q(m)[0], "min": q(m)[1], "max": q(m)[2]})
            for f, gf in g.groupby("familia"):
                r.append({"bloque": "A", "superficie": sup, "cantidad": f"R_sep_nMAE_{var}_{f}", "mediana": gf.R_sep_nMAE.median(),
                          "min": gf.R_sep_nMAE.min(), "max": gf.R_sep_nMAE.max()})
    if "B_linajes" in res:
        d = res["B_linajes"]
        for (sup, var, ref), g in d.groupby(["superficie", "variable", "referencia"]):
            for c in ("dE_vs_R0_pct", "spearman_vs_R0", "nMAE_mediana_cadenas"):
                r.append({"bloque": "B", "superficie": sup, "cantidad": f"{var}|{ref}|{c}", "mediana": g[c].median(), "min": g[c].min(), "max": g[c].max()})
            r.append({"bloque": "B", "superficie": sup, "cantidad": f"{var}|{ref}|frac_misma_primera", "mediana": g.misma_primera.mean(), "min": np.nan, "max": np.nan})
    if "C_anova" in res:
        d = res["C_anova"]
        for (sup, ens, dis, comp), g in d.groupby(["superficie", "ensamble", "diseno", "componente"]):
            for c in ("fraccion_suma", "fraccion_media_minutos"):
                if dis == "base":
                    v = g[c]
                else:                                               # per station: median over variants, then over stations
                    v = g.groupby("estacion")[c].median()
                lo, hi = (g[c].quantile(0.05), g[c].quantile(0.95)) if dis != "base" else (v.min(), v.max())
                r.append({"bloque": "C", "superficie": sup, "cantidad": f"{ens}|{dis}|{comp}|{c}", "mediana": v.median(), "min": lo, "max": hi})
    if "D_bloques" in res:
        d = res["D_bloques"]
        for (sup, rem), g in d.groupby(["superficie", "remuestreo"]):
            emp = g.groupby("estacion").empate_con_primera.sum()
            anc = g[g.ranking == 1].assign(w=lambda x: x.pos_p95 - x.pos_p05).groupby("estacion").w.median()
            med = g.assign(w=lambda x: x.pos_p95 - x.pos_p05).groupby("estacion").w.median()
            r.append({"bloque": "D", "superficie": sup, "cantidad": f"{rem}|n_empatadas_con_primera", "mediana": emp.median(), "min": emp.min(), "max": emp.max()})
            r.append({"bloque": "D", "superficie": sup, "cantidad": f"{rem}|ancho_p05_p95_mediana_cadenas", "mediana": med.median(), "min": med.min(), "max": med.max()})
    if "E_ventanas" in res:
        d = res["E_ventanas"]
        w = d[d.ventana == "12_meses"]
        for sup, g in w.groupby("superficie"):
            for c in ("spearman_vs_periodo", "nMAE_mediana"):
                m = g.groupby("estacion")[c].min() if c == "spearman_vs_periodo" else g.groupby("estacion")[c].median()
                r.append({"bloque": "E", "superficie": sup, "cantidad": f"12m|{c}", "mediana": m.median(), "min": m.min(), "max": m.max()})
    if "F_reflejada" in res:
        d = res["F_reflejada"]
        for sup, g in d.groupby("superficie"):
            for c in ("fraccion_reflejada_pct", "dE_albedo_mas_0.1_pct", "albedo_medio"):
                r.append({"bloque": "F", "superficie": sup, "cantidad": c, "mediana": g[c].median(), "min": g[c].min(), "max": g[c].max()})
    if "G_escalas" in res:
        d = res["G_escalas"]
        for (sup, var, esc), g in d.groupby(["superficie", "variable", "escala"]):
            for c in ("nMAE_mediana_cadenas", "nMAE_max_cadenas"):
                r.append({"bloque": "G", "superficie": sup, "cantidad": f"{var}|{esc}|{c}", "mediana": g[c].median(), "min": g[c].min(), "max": g[c].max()})
    if r:
        pd.DataFrame(r).to_csv(os.path.join(a.salida, f"R5_resumen_{a.etiqueta}.csv"), index=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--superficies", nargs="+", default=SUPERFICIES)
    ap.add_argument("--tareas", nargs="+", default=list("ABCDEFG"))
    ap.add_argument("--k50", action="store_true", help="adds S1 of K50_I1 and K50_I2_LJ (task C)")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--etiqueta", default="v7")
    ap.add_argument("--rehacer", action="store_true")
    ap.add_argument("--solo-consolidar", action="store_true")
    a = ap.parse_args()
    dirp = os.path.join(a.salida, f"_parciales_{a.etiqueta}")
    os.makedirs(dirp, exist_ok=True)
    if not a.solo_consolidar:
        tag = "".join(sorted(a.tareas)) + ("_k50" if a.k50 else "")
        for est in a.estaciones:
            for sup in a.superficies:
                base = os.path.join(dirp, f"{est}_{sup}_{tag}")
                if not a.rehacer and glob.glob(base + "__*.csv"):
                    continue
                t0 = time.time()
                try:
                    out = correr(a, est, sup)
                except Exception as e:                           # noqa: BLE001  (continues with the next one)
                    print(f"[{est} {sup}] ERROR: {type(e).__name__}: {e}", flush=True)
                    continue
                for k, v in out.items():
                    v.to_csv(f"{base}__{k}.csv", index=False)
                print(f"[{est} {sup}] {time.time() - t0:.0f} s", flush=True)
    consolidar(a)
    print("consolidated in", a.salida, flush=True)


if __name__ == "__main__":
    main()
