# analisis_error_minutes_v3.py — copy of "analisis_error_minutes (2).py" (with the Tm fixes and
# tag pruning) with a single change: run_pipeline() accepts a DataFrame and an explicit list
# of models (Phase 2, BIPV_chain). The metrics do not change.
#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
analisis_error_minutes.py
=========================
Python version of the R script ``analisis_error_minutes.R``.

MC-MCE method (Median-Consensus Model-Chain Evaluation):
    1. Data loading
    2. Filtering of model chains (with optional pruning by tag)
    3. Consensus = median per time step
    4. Global metrics (MAE, RMSE, MBE, MAD, rMAE, rRMSE)
    5. Combined ranking (rank-sum, tie-break by MAD)
    6. Leave-one-out robustness
    7. Pareto + TOPSIS on the Pareto set
    8. Metrics and ranking by location
    9. Figures
   10. Risk index (RI) of Nassar et al. (2025), adapted to model chains
   11. Comparison of methods: RI vs rank-sum consensus vs Pareto vs TOPSIS

Dependencies: numpy, pandas, matplotlib
"""

import os
import re
import warnings

import numpy as np
import pandas as pd


# =========================================================
# 1. DATA LOADING
# =========================================================

def cargar_datos(path):
    dt = pd.read_csv(path)

    # as.POSIXct(..., tz = "America/Argentina/Buenos_Aires")
    #
    # FIX: the R CSV exports Tm as ISO 8601 text with a "Z" suffix
    # (e.g. "2018-01-03T12:05:00Z"), but that "Z" is a wrong label:
    # the digits ARE already Buenos Aires local time (checked to match
    # the HORA/MINUTO columns of the same file exactly), not UTC.
    # Taking the "Z" literally and converting to Buenos Aires would
    # shift the clock by 3 h.
    # The "Z"/offset is ignored and the time is localized directly, without conversion.
    # Earlier formats ("YYYY-MM-DD HH:MM:SS", without "T" or "Z") are
    # also accepted, to stay compatible with earlier exports.
    tm_txt = dt["Tm"].astype(str).str.replace(
        r"Z$", "", regex=True
    ).str.replace("T", " ", n=1, regex=False)
    tm = pd.to_datetime(tm_txt, format="%Y-%m-%d %H:%M:%S", errors="coerce")
    sin_parsear = tm.isna() & dt["Tm"].notna()
    if sin_parsear.any():
        tm[sin_parsear] = pd.to_datetime(dt["Tm"][sin_parsear], errors="coerce")
    dt["Tm"] = tm.dt.tz_localize(
        "America/Argentina/Buenos_Aires", ambiguous="NaT", nonexistent="NaT"
    )
    return dt


# =========================================================
# 2. MODEL FILTERING
# =========================================================

def filtrar_modelos(dt, prefijo, tag="base"):
    columnas = [str(c) for c in dt.columns]

    modelos = [c for c in columnas if re.search("^" + prefijo, c)]

    modelos = [m for m in modelos if not re.search(r"_h$", m)]
    modelos = [m for m in modelos if not re.search("median", m)]
    modelos = [m for m in modelos if not re.search(r"_err$|_abs$|_se$", m)]
    modelos = [m for m in modelos if not re.search("PVG", m)]

    # PRUNING BY TAG (by name)
    #
    # FIX: "_" + tag not anchored at the end matches as a substring.
    # With the V7 convention (explicit family suffix, Muneer included),
    # pruning tag="perez" with the previous version also removed the
    # "_perezd" chains (because "_perezd" starts with the substring
    # "_perez"). The tag is now anchored to a whole segment between
    # underscores: "_perez" matches when followed by another "_" or by
    # the end of the string, and by no other character.
    if tag != "base":
        patron_tag = r"(^|_)" + re.escape(tag) + r"(_|$)"
        modelos = [m for m in modelos if not re.search(patron_tag, m)]

    return modelos


# =========================================================
# 3. CONSENSUS (MEDIAN)
# =========================================================

def calcular_consenso(dt, modelos, prefijo):
    dt = dt.copy()

    # as.numeric on every model column
    for m in modelos:
        dt[m] = pd.to_numeric(dt[m], errors="coerce")

    mat = dt[modelos].to_numpy(dtype=float)

    # rowMedians(mat, na.rm = TRUE)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        med = np.nanmedian(mat, axis=1)

    nuevas = {prefijo + "median": med}
    for j, m in enumerate(modelos):
        e = mat[:, j] - med
        nuevas["err_" + m] = e
        nuevas["abs_" + m] = np.abs(e)
        nuevas["se_" + m] = e ** 2

    dt = pd.concat([dt, pd.DataFrame(nuevas, index=dt.index)], axis=1)
    return dt


# =========================================================
# 4. GLOBAL METRICS
# =========================================================

def _mad_constante_1(x):
    """R mad(x, constant = 1, na.rm = TRUE): median(|x - median(x)|)."""
    x = x[~np.isnan(x)]
    if x.size == 0:
        return np.nan
    return float(np.median(np.abs(x - np.median(x))))


def _nanmean(x):
    x = x[~np.isnan(x)]
    return float(x.mean()) if x.size else np.nan


def calcular_metricas(dt, modelos, prefijo, variable=None):
    med_col = prefijo + "median"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        escala = np.nanmedian(dt[med_col].to_numpy(dtype=float))

    filas = []
    for m in modelos:
        e = dt["err_" + m].to_numpy(dtype=float)
        a = dt["abs_" + m].to_numpy(dtype=float)
        s = dt["se_" + m].to_numpy(dtype=float)
        filas.append({
            "modelo": m,
            "MAE": _nanmean(a),
            "RMSE": np.sqrt(_nanmean(s)),
            "MBE": _nanmean(e),
            "MAD": _mad_constante_1(e),
        })
    df = pd.DataFrame(filas)

    df["rMAE"] = 100 * df["MAE"] / escala
    df["rRMSE"] = 100 * df["RMSE"] / escala

    return df


# =========================================================
# 5. RANKING COMBINADO
# =========================================================

def _rank_min(serie):
    """rank(x, ties.method = "min")."""
    r = serie.rank(method="min")
    return r.astype("int64") if not r.isna().any() else r


def ranking_combinado(metricas):
    df = metricas.copy()

    df["rank_MAE"] = _rank_min(df["MAE"])
    df["rank_RMSE"] = _rank_min(df["RMSE"])
    df["rank_MBE"] = _rank_min(df["MBE"].abs())

    df["score_total"] = df["rank_MAE"] + df["rank_RMSE"] + df["rank_MBE"]

    # tie-break by MAD (arrange is stable, like kind="stable")
    if "MAD" in df.columns:
        df = df.sort_values(["score_total", "MAD"], kind="stable")
    else:
        df = df.sort_values(["score_total"], kind="stable")

    df = df.reset_index(drop=True)
    df["ranking"] = np.arange(1, len(df) + 1)
    df["gap"] = df["score_total"] - df["score_total"].shift(1)

    return df


# =========================================================
# 6. ROBUSTEZ LEAVE-ONE-OUT
# =========================================================

def robustez_leave_one_out(metricas):
    modelos = list(pd.unique(metricas["modelo"]))

    ganadores = []
    rankings = []

    for m_out in modelos:
        metricas_sub = metricas[metricas["modelo"] != m_out]

        rank_df = ranking_combinado(metricas_sub)
        rank_df["iteracion"] = "sin_" + m_out

        ganador_iter = rank_df.loc[rank_df["ranking"].idxmin(), "modelo"]
        ganadores.append(ganador_iter)

        rankings.append(rank_df)

    rankings_all = pd.concat(rankings, ignore_index=True) if rankings else pd.DataFrame()

    # table(ganadores): alphabetical order; then stable arrange(desc(frecuencia))
    conteo = pd.Series(ganadores, dtype="object").value_counts().sort_index()
    freq = conteo.rename_axis("modelo").reset_index(name="frecuencia")
    freq["prop"] = freq["frecuencia"] / freq["frecuencia"].sum()
    freq = freq.sort_values("frecuencia", ascending=False, kind="stable").reset_index(drop=True)

    estabilidad = (
        rankings_all.groupby("modelo", sort=True)["ranking"]
        .agg(ranking_medio="mean", ranking_sd=lambda s: s.std(ddof=1), n="size")
        .reset_index()
        .sort_values("ranking_medio", kind="stable")
        .reset_index(drop=True)
    )

    return {
        "frecuencia_ganadores": freq,
        "estabilidad_ranking": estabilidad,
        "rankings_detalle": rankings_all,
    }


# =========================================================
# 7. TABLE BY LOCATION
# =========================================================

def metricas_por_localidad(dt, modelos, prefijo):
    med_col = prefijo + "median"
    med = dt[med_col].to_numpy(dtype=float)
    lugar = dt["LUGAR"]

    partes = []
    for m in modelos:
        err = dt[m].to_numpy(dtype=float) - med
        tmp = pd.DataFrame({
            "LUGAR": lugar.to_numpy(),
            "abs_e": np.abs(err),
            "e2": err ** 2,
            "e": err,
        })
        g = tmp.groupby("LUGAR", sort=True).agg(
            MAE=("abs_e", "mean"),
            RMSE=("e2", "mean"),
            MBE=("e", "mean"),
        ).reset_index()
        g["RMSE"] = np.sqrt(g["RMSE"])
        g.insert(1, "modelo", m)
        partes.append(g)

    resumen = pd.concat(partes, ignore_index=True)
    resumen = resumen.sort_values(["LUGAR", "modelo"], kind="stable").reset_index(drop=True)

    # rank(MAE) within each LUGAR: ties -> average rank (R default)
    ranking_local = resumen.copy()
    ranking_local["ranking_local"] = ranking_local.groupby("LUGAR")["MAE"].rank(method="average")
    ranking_local = ranking_local.sort_values(["LUGAR", "ranking_local"], kind="stable").reset_index(drop=True)

    return {"tabla_metricas": resumen, "tabla_ranking": ranking_local}


# =========================================================
# 8. FIGURES FOR THE PAPER
# =========================================================

def graficos_paper(df_rank, variable, tag, mostrar=False, directorio="."):
    import matplotlib
    if not mostrar:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def estilo(ax, xlabel, ylabel):
        ax.grid(False)
        for s in ax.spines.values():
            s.set_edgecolor("black")
        ax.set_xlabel(xlabel, fontsize=12)
        ax.set_ylabel(ylabel, fontsize=12)
        ax.tick_params(labelsize=10)

    def barras(columna, xlabel, ylabel):
        # reorder(modelo, columna) + coord_flip: smallest value at the bottom
        d = df_rank.sort_values(columna, kind="stable")
        fig, ax = plt.subplots(figsize=(7, 7))
        ax.barh(d["modelo"], d[columna], color="#4d4d4d")
        estilo(ax, xlabel, ylabel)
        return fig

    def dispersion(xcol, ycol, xlabel, ylabel, log=False):
        fig, ax = plt.subplots(figsize=(7, 7))
        ax.scatter(df_rank[xcol], df_rank[ycol], color="black", s=12)
        for _, r in df_rank.iterrows():
            ax.annotate(r["modelo"], (r[xcol], r[ycol]), textcoords="offset points",
                        xytext=(0, 4), ha="center", fontsize=7)
        if log:
            ax.set_xscale("log")
            ax.set_yscale("log")
        estilo(ax, xlabel, ylabel)
        return fig

    g1 = barras("score_total", "Combined score", "Model")
    g2 = barras("MBE", "MBE", "Model")
    g3 = dispersion("MAE", "RMSE", "MAE", "RMSE", log=True)
    g4 = barras("MAE", "MAE", "Model")
    g5 = dispersion("MAD", "MAE", "MAD (robust error)", "MAE (mean error)")

    figs = {
        f"g1_{variable}_{tag}_ranking.pdf": g1,
        f"g2_{variable}_{tag}_mbe.pdf": g2,
        f"g3_{variable}_{tag}_mae_vs_rmse.pdf": g3,
        f"g4_{variable}_{tag}_mae.pdf": g4,
        f"g5_{variable}_{tag}_mae_vs_mad.pdf": g5,
    }
    for nombre, fig in figs.items():
        fig.tight_layout()
        fig.savefig(os.path.join(directorio, nombre))

    if mostrar:
        plt.show()
    else:
        for fig in figs.values():
            plt.close(fig)


# =========================================================
# 9. TOPSIS AND PARETO
# =========================================================

def topsis_pareto(df):
    # 0. Casos borde
    if len(df) == 0:
        return None

    df = df.copy()

    if len(df) == 1:
        df["topsis_score"] = 1.0
        return df

    # 1. Decision matrix (all criteria are costs)
    mat = df[["MAE", "RMSE", "MBE_abs", "MAD"]].to_numpy(dtype=float)

    # 2. Vector normalization
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", category=RuntimeWarning)
        norm = np.sqrt(np.nansum(mat ** 2, axis=0))
        norm[norm == 0] = 1.0
        mat_norm = mat / norm

        # 3. Constant columns (variance with n-1, like R var())
        var_cols = np.nanvar(mat_norm, axis=0, ddof=1)
        cols_validas = np.nan_to_num(var_cols, nan=0.0) > 1e-12

        if not cols_validas.any():
            df["topsis_score"] = np.nan
            return df

        mat_norm = mat_norm[:, cols_validas]

        # 4. Ideal best / worst
        ideal_best = np.nanmin(mat_norm, axis=0)
        ideal_worst = np.nanmax(mat_norm, axis=0)

        # 5. Distancias
        dist_best = np.sqrt(((mat_norm - ideal_best) ** 2).sum(axis=1))
        dist_worst = np.sqrt(((mat_norm - ideal_worst) ** 2).sum(axis=1))

        # 6. Score
        score = dist_worst / (dist_best + dist_worst)

    df["topsis_score"] = score

    # 7. Sort by decreasing score (NA last, stable order)
    df = df.sort_values("topsis_score", ascending=False, kind="stable",
                        na_position="last").reset_index(drop=True)
    return df


def calcular_pareto(metricas):
    # 1. Validaciones
    if not {"MAE", "RMSE", "MBE"}.issubset(metricas.columns):
        raise ValueError("The dataframe must contain the columns MAE, RMSE, MBE")

    # 2. Prepare data
    df = metricas.copy()
    df["MBE_abs"] = df["MBE"].abs()
    criterios = ["MAE", "RMSE", "MBE_abs"]

    # 3. Dominance: j dominates i if it is <= in all and < in at least one
    A = df[criterios].to_numpy(dtype=float)
    le = (A[:, None, :] <= A[None, :, :]).all(axis=2)   # [j, i]
    lt = (A[:, None, :] < A[None, :, :]).any(axis=2)
    domina = le & lt
    np.fill_diagonal(domina, False)
    es_dominado = domina.any(axis=0)

    # 4. Resultado
    df["pareto_optimo"] = ~es_dominado
    return df


def analizar_error(dt, modelo, variable):
    obs = f"{variable}_median"

    if obs not in dt.columns:
        raise KeyError(f"Reference not found: {obs}")
    if modelo not in dt.columns:
        raise KeyError(f"Model not found: {modelo}")

    err = dt[modelo] - dt[obs]

    df = pd.DataFrame({"Tm": dt["Tm"], "ref": dt[obs], "mod": dt[modelo], "err": err})

    print("\nResumen error:")
    resumen = err.describe(percentiles=[0.25, 0.5, 0.75])
    print(resumen)
    print(f"NA's: {int(err.isna().sum())}")

    print("\nTop errores:")
    top = df.assign(_abs=err.abs()).sort_values("_abs", ascending=False, kind="stable",
                                                na_position="last").drop(columns="_abs")
    print(top.head(10))

    return df


# =========================================================
# 10. RISK INDEX (RI) — Nassar et al. (2025)
#     e-Prime 11, 100887. https://doi.org/10.1016/j.prime.2024.100887
# =========================================================
# Original method (Excel): for each site and tilt, the annual total of
# tilted irradiance H_gt is computed for 8 transposition models and
#
#     RI(i, j) = (H_gt(i) - H_gt(j)) / H_gt(i) * 100          (Eq. 15)
#
# 1. The matrix RI(i, j) is built between all models.
# 2. An acceptable threshold is set (5 %) and the models (row and
#    column) that fall outside the ±threshold band are removed.
# 3. For each retained model, the RI of largest absolute value in its
#    row is taken (with its sign)                               (Eq. 17)
# 4. The "least risky" model is the one with the smallest max |RI|  (Eq. 18)
#
# Adaptation in this script:
#   * "Model" = model chain (column) of the evaluated variable.
#   * "Annual total" = sum of the series over the period (the ratio of
#     totals does not depend on the time step). By default only the time
#     steps where ALL chains have data are summed (filas_comunes), so
#     that the totals are comparable.
#   * "Site" = LUGAR; the global RI (all sites) is also computed.
#   * The paper describes step 2 graphically (Figs. 5 and A2). Here it is
#     implemented as iterative removal: the model with the most pairs
#     outside the band (row + column; tie-break by larger |RI|, then by
#     mean |RI|) is removed until all retained pairs satisfy
#     |RI| <= threshold. It reproduces the Tripoli example of Appendix A2
#     (see verificar_ejemplo_paper()).

def totales_por_modelo(dt, modelos, filas_comunes=True):
    """Total (sum) of each model chain over the period."""
    X = dt[modelos].to_numpy(dtype=float)
    if filas_comunes:
        comunes = ~np.isnan(X).any(axis=1)
        if comunes.any():
            X = X[comunes]
        else:
            warnings.warn("No time steps common to all chains; "
                          "the available data of each chain are used.")
    return pd.Series(np.nansum(X, axis=0), index=list(modelos), dtype=float)


def matriz_ri(totales):
    """RI(i, j) = (H_i - H_j) / H_i * 100 (row i, column j)."""
    H = totales.to_numpy(dtype=float)
    M = (H[:, None] - H[None, :]) / H[:, None] * 100.0
    return pd.DataFrame(M, index=totales.index, columns=totales.index)


def excluir_modelos_ri(mat, umbral=5.0):
    """Iterative removal of the models outside the ±threshold band.

    Returns (retained, excluded_in_removal_order).
    """
    A = np.abs(mat.to_numpy(dtype=float))
    nombres = list(mat.index)
    pos = {m: k for k, m in enumerate(nombres)}
    activos = list(nombres)
    excluidos = []

    while len(activos) > 1:
        ids = [pos[m] for m in activos]
        sub = A[np.ix_(ids, ids)]
        fuera = sub > umbral
        if not fuera.any():
            break
        n_fuera = fuera.sum(axis=0) + fuera.sum(axis=1)       # column + row
        max_abs = np.maximum(sub.max(axis=0), sub.max(axis=1))
        media = (sub.sum(axis=0) + sub.sum(axis=1)) / (2 * (len(ids) - 1))
        orden = sorted(range(len(ids)),
                       key=lambda k: (-n_fuera[k], -max_abs[k], -media[k], k))
        elim = activos[orden[0]]
        excluidos.append(elim)
        activos.remove(elim)

    return activos, excluidos


def indice_riesgo(totales, umbral=5.0):
    """Applies the RI method to a series of totals per model.

    Returns a dict with: tabla, matriz, matriz_filtrada, excluidos (in removal
    order), mejor_modelo and umbral.

    ranking_RI: the retained models are sorted by increasing max |RI|; the
    excluded ones follow, in reverse removal order (the first one removed
    comes last).
    """
    todos = list(totales.index)
    H = totales.astype(float)
    validos = H[np.isfinite(H) & (H != 0)]

    cols = ["modelo", "H_total", "valido_RI", "excluido_RI", "RI_max",
            "RI_abs_max", "RI_abs_max_todos", "ranking_RI"]
    if len(validos) == 0:
        tabla = pd.DataFrame({"modelo": todos, "H_total": H.to_numpy(),
                              "valido_RI": False, "excluido_RI": False,
                              "RI_max": np.nan, "RI_abs_max": np.nan,
                              "RI_abs_max_todos": np.nan, "ranking_RI": np.nan})
        return {"tabla": tabla[cols], "matriz": None, "matriz_filtrada": None,
                "excluidos": [], "mejor_modelo": None, "umbral": umbral}

    mat = matriz_ri(validos)
    retenidos, excluidos = excluir_modelos_ri(mat, umbral)
    mat_f = mat.loc[retenidos, retenidos]

    # Eq. (17): RI of largest absolute value in each row (with sign)
    ri_max = {}
    for i in retenidos:
        fila = mat_f.loc[i]
        ri_max[i] = fila[fila.abs().idxmax()]
    ri_max = pd.Series(ri_max, dtype=float)
    ri_abs = ri_max.abs()

    orden_ret = ri_abs.sort_values(kind="stable").index.tolist()
    orden = orden_ret + excluidos[::-1]
    ranking = {m: k + 1 for k, m in enumerate(orden)}
    ri_abs_todos = mat.abs().max(axis=1)

    tabla = pd.DataFrame({
        "modelo": todos,
        "H_total": H.to_numpy(),
        "valido_RI": [m in validos.index for m in todos],
        "excluido_RI": [m in excluidos for m in todos],
        "RI_max": [ri_max.get(m, np.nan) for m in todos],
        "RI_abs_max": [ri_abs.get(m, np.nan) for m in todos],
        "RI_abs_max_todos": [ri_abs_todos.get(m, np.nan) for m in todos],
        "ranking_RI": [ranking.get(m, np.nan) for m in todos],
    })
    tabla = tabla.sort_values("ranking_RI", kind="stable",
                              na_position="last").reset_index(drop=True)

    return {"tabla": tabla[cols], "matriz": mat, "matriz_filtrada": mat_f,
            "excluidos": excluidos,
            "mejor_modelo": orden_ret[0] if orden_ret else None,
            "umbral": umbral}


def ri_por_localidad(dt, modelos, tabla_ranking_local=None, umbral=5.0,
                     filas_comunes=True):
    """RI by site (LUGAR), as in the paper (one recommended model per site).

    If tabla_ranking_local (Tabla5) is given, compares with the winner by MAE.
    """
    if "LUGAR" not in dt.columns:
        return None

    tablas = []
    for lugar, g in dt.groupby("LUGAR", sort=True):
        res = indice_riesgo(totales_por_modelo(g, modelos, filas_comunes), umbral)
        t = res["tabla"].copy()
        t.insert(0, "LUGAR", lugar)
        tablas.append(t)
    tabla = pd.concat(tablas, ignore_index=True)

    filas = []
    for lugar, t in tabla.groupby("LUGAR", sort=True):
        if t["ranking_RI"].notna().any():
            w = t.loc[t["ranking_RI"].idxmin()]
            fila = {"LUGAR": lugar, "ganador_RI": w["modelo"],
                    "RI_abs_max": w["RI_abs_max"],
                    "n_excluidos": int(t["excluido_RI"].sum())}
        else:
            fila = {"LUGAR": lugar, "ganador_RI": None,
                    "RI_abs_max": np.nan, "n_excluidos": 0}
        if tabla_ranking_local is not None:
            tl = tabla_ranking_local[tabla_ranking_local["LUGAR"] == lugar]
            if len(tl):
                g_mae = tl.loc[tl["ranking_local"].idxmin(), "modelo"]
                fila["ganador_MAE_local"] = g_mae
                fila["coincide"] = bool(fila["ganador_RI"] == g_mae)
                pos = tl.loc[tl["modelo"] == fila["ganador_RI"], "ranking_local"]
                fila["pos_ganador_RI_en_MAE_local"] = float(pos.iloc[0]) if len(pos) else np.nan
        filas.append(fila)
    ganadores = pd.DataFrame(filas)

    conteo = ganadores["ganador_RI"].dropna().value_counts().sort_index()
    freq = conteo.rename_axis("modelo").reset_index(name="frecuencia")
    freq["prop"] = freq["frecuencia"] / max(freq["frecuencia"].sum(), 1)
    freq = freq.sort_values("frecuencia", ascending=False,
                            kind="stable").reset_index(drop=True)

    return {"tabla": tabla, "ganadores": ganadores, "frecuencia_ganadores": freq}


def verificar_ejemplo_paper():
    """Reproduces Appendix A2 of the paper (Tripoli, beta = 30°, Tables A2/A3).

    Checks: excluded models (M and TC), least risky model (R = HDKR,
    RI = 1.94 %) and the vector of max RI. Note: in the printed Table A3,
    row B is not consistent with Eq. (15) applied to the totals of
    Table A2 (e.g. RI(B, MI) = -3.32, not -1.34); B is therefore compared
    separately and is not part of the assertions.
    """
    tot = pd.Series({"LJ": 3026.2, "B": 3039.3, "MI": 3140.1, "H": 3057.8,
                     "R": 3086.0, "SO": 3078.8, "M": 2815.6, "TC": 2682.7,
                     "K": 3116.3, "P": 3112.4})
    res = indice_riesgo(tot, umbral=5.0)
    publicado = {"LJ": -3.76, "B": 2.32, "MI": 3.63, "H": -2.69,
                 "R": 1.94, "SO": -1.99, "K": 2.89, "P": 2.77}
    tabla = res["tabla"].set_index("modelo")
    comp = pd.DataFrame({"RI_max_paper": pd.Series(publicado),
                         "RI_max_calculado": tabla["RI_max"].round(2)}).dropna(how="all")

    assert set(res["excluidos"]) == {"M", "TC"}, res["excluidos"]
    assert res["mejor_modelo"] == "R", res["mejor_modelo"]
    for m, v in publicado.items():
        if m != "B":
            assert abs(tabla.loc[m, "RI_max"] - v) < 0.011, (m, tabla.loc[m, "RI_max"], v)
    assert abs(tabla.loc["R", "RI_abs_max"] - 1.94) < 0.011
    return comp


# =========================================================
# 11. COMPARISON OF METHODS
#     RI (Nassar 2025) vs rank-sum consensus (MC-MCE) vs Pareto vs TOPSIS
# =========================================================

METODOS_RANKING = {
    "RI (Nassar 2025)": "ranking_RI",
    "Consenso rank-sum (MC-MCE)": "rank_MC",
    "TOPSIS (todas las cadenas)": "rank_TOPSIS_todos",
    "TOPSIS (solo Pareto)": "rank_TOPSIS_pareto",
    "MAE (referencia)": "rank_MAE",
}


def frentes_pareto(metricas):
    """Pareto front of each chain (1 = Pareto-optimal, 2 = optimal after
    removing front 1, etc.). Extends calcular_pareto so that Pareto can be
    compared with the methods that give a full ranking."""
    A = np.column_stack([metricas["MAE"].to_numpy(float),
                         metricas["RMSE"].to_numpy(float),
                         metricas["MBE"].abs().to_numpy(float)])
    restante = np.arange(len(A))
    frente = np.zeros(len(A), dtype=int)
    k = 1
    while restante.size:
        sub = A[restante]
        le = (sub[:, None, :] <= sub[None, :, :]).all(axis=2)
        lt = (sub[:, None, :] < sub[None, :, :]).any(axis=2)
        no_dominado = ~(le & lt).any(axis=0)
        frente[restante[no_dominado]] = k
        restante = restante[~no_dominado]
        k += 1
    return pd.Series(frente, index=metricas.index)


def _kendall_tau_b(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = ~(np.isnan(x) | np.isnan(y))
    x, y = x[ok], y[ok]
    n = len(x)
    if n < 2:
        return np.nan
    dx = np.sign(x[:, None] - x[None, :])
    dy = np.sign(y[:, None] - y[None, :])
    iu = np.triu_indices(n, 1)
    s = (dx * dy)[iu].sum()
    n0 = n * (n - 1) / 2
    den = np.sqrt((n0 - (dx[iu] == 0).sum()) * (n0 - (dy[iu] == 0).sum()))
    return float(s / den) if den > 0 else np.nan


def _spearman(x, y):
    d = pd.DataFrame({"x": x, "y": y}).dropna()
    if len(d) < 2:
        return np.nan
    return float(d["x"].rank().corr(d["y"].rank()))


def comparar_metodos(metricas, ranking, pareto_df, topsis_par, ri, k_top=5):
    """Table per chain with the position each method gives it.

    Position columns: ranking_RI, rank_MC (rank-sum + MAD), rank_MAE,
    rank_TOPSIS_todos, rank_TOPSIS_pareto (NaN if not Pareto-optimal) and
    frente_pareto. Returns a dict with the comparison tables.
    """
    base = metricas[["modelo", "MAE", "RMSE", "MBE", "MAD"]].copy()
    base["rank_MAE"] = _rank_min(base["MAE"]).astype(float)

    base = base.merge(
        ranking[["modelo", "score_total", "ranking"]].rename(columns={"ranking": "rank_MC"}),
        on="modelo", how="left")
    base = base.merge(pareto_df[["modelo", "pareto_optimo"]], on="modelo", how="left")
    base["frente_pareto"] = frentes_pareto(metricas).to_numpy()

    # TOPSIS on all chains (same 4 criteria as topsis_pareto)
    t_all = topsis_pareto(pareto_df)
    s_all = t_all.set_index("modelo")["topsis_score"]
    base["topsis_todos"] = base["modelo"].map(s_all)
    base["rank_TOPSIS_todos"] = base["topsis_todos"].rank(ascending=False, method="min")

    # TOPSIS on Pareto only (the one of section 9)
    if topsis_par is not None:
        s_par = topsis_par.set_index("modelo")["topsis_score"]
        base["topsis_pareto"] = base["modelo"].map(s_par)
        base["rank_TOPSIS_pareto"] = base["topsis_pareto"].rank(ascending=False, method="min")
    else:
        base["topsis_pareto"] = np.nan
        base["rank_TOPSIS_pareto"] = np.nan

    base = base.merge(
        ri["tabla"][["modelo", "H_total", "RI_max", "RI_abs_max", "excluido_RI", "ranking_RI"]],
        on="modelo", how="left")

    cols4 = ["ranking_RI", "rank_MC", "rank_TOPSIS_todos", "rank_MAE"]
    base["rank_medio"] = base[cols4].mean(axis=1)
    base["rank_dispersion"] = base[cols4].max(axis=1) - base[cols4].min(axis=1)

    orden = ["modelo", "MAE", "RMSE", "MBE", "MAD", "H_total",
             "RI_max", "RI_abs_max", "excluido_RI", "ranking_RI",
             "score_total", "rank_MC", "rank_MAE",
             "pareto_optimo", "frente_pareto",
             "topsis_todos", "rank_TOPSIS_todos", "topsis_pareto", "rank_TOPSIS_pareto",
             "rank_medio", "rank_dispersion"]
    comp = base[orden].sort_values("rank_MC", kind="stable").reset_index(drop=True)

    return {
        "tabla_comparacion": comp,
        "resumen_metodos": resumen_metodos(comp, ri),
        "ganadores_cruzados": ganadores_cruzados(comp),
        "correlaciones": correlaciones_metodos(comp, k_top),
    }


def resumen_metodos(comp, ri):
    """Comparison sheet of the methods (what each uses, what it gives, who wins)."""
    def ganador(col):
        s = comp[col]
        return (comp.loc[s.idxmin(), "modelo"], s.min()) if s.notna().any() else (None, np.nan)

    g_ri, _ = ganador("ranking_RI")
    g_mc, _ = ganador("rank_MC")
    g_ta, _ = ganador("rank_TOPSIS_todos")
    g_tp, _ = ganador("rank_TOPSIS_pareto")
    n_par = int(comp["pareto_optimo"].sum())

    def sc(col, modelo):
        v = comp.loc[comp["modelo"] == modelo, col]
        return float(v.iloc[0]) if modelo is not None and len(v) else np.nan

    filas = [
        {"metodo": "RI (Nassar 2025)",
         "referencia": "Ninguna (compara totales entre modelos)",
         "criterios": "max |RI(i,j)| entre modelos retenidos (minimax)",
         "sensible_a": "Sesgo integrado (totales); no ve la dispersión temporal",
         "salida": "Ranking + exclusión por umbral",
         "ganador": g_ri, "score_ganador": sc("RI_abs_max", g_ri),
         "seleccion": f"excluidas: {len(ri['excluidos'])} (umbral {ri['umbral']:g} %)"},
        {"metodo": "Consenso rank-sum (MC-MCE)",
         "referencia": "Consenso (mediana de las cadenas)",
         "criterios": "MAE, RMSE, |MBE| (suma de rangos; MAD desempata)",
         "sensible_a": "Desvío medio, cuadrático y sesgo respecto del consenso",
         "salida": "Ranking completo",
         "ganador": g_mc, "score_ganador": sc("score_total", g_mc),
         "seleccion": "todas ordenadas"},
        {"metodo": "Pareto",
         "referencia": "Consenso (mediana de las cadenas)",
         "criterios": "MAE, RMSE, |MBE| (dominancia)",
         "sensible_a": "Compromisos entre criterios sin pesos ni escalas",
         "salida": "Conjunto no dominado (sin orden interno)",
         "ganador": "— (conjunto)", "score_ganador": np.nan,
         "seleccion": f"Pareto-óptimas: {n_par}"},
        {"metodo": "TOPSIS (todas las cadenas)",
         "referencia": "Consenso (mediana de las cadenas)",
         "criterios": "MAE, RMSE, |MBE|, MAD (pesos iguales)",
         "sensible_a": "Distancia a la solución ideal (magnitudes relativas)",
         "salida": "Puntaje de cercanía 0-1",
         "ganador": g_ta, "score_ganador": sc("topsis_todos", g_ta),
         "seleccion": "todas ordenadas"},
        {"metodo": "TOPSIS (solo Pareto)",
         "referencia": "Consenso (mediana de las cadenas)",
         "criterios": "MAE, RMSE, |MBE|, MAD (pesos iguales)",
         "sensible_a": "Ídem, ideal/anti-ideal definidos dentro del conjunto Pareto",
         "salida": "Puntaje de cercanía 0-1 (solo Pareto)",
         "ganador": g_tp, "score_ganador": sc("topsis_pareto", g_tp),
         "seleccion": f"ordenadas: {n_par}"},
    ]
    return pd.DataFrame(filas)


def ganadores_cruzados(comp):
    """Position of the winner of each method in the other methods."""
    filas = []
    for metodo, col in METODOS_RANKING.items():
        s = comp[col]
        if not s.notna().any():
            continue
        fila_g = comp.loc[s.idxmin()]
        fila = {"ganador_de": metodo, "modelo": fila_g["modelo"]}
        for m2, c2 in METODOS_RANKING.items():
            fila[f"pos_en {m2}"] = fila_g[c2]
        fila["pareto_optimo"] = bool(fila_g["pareto_optimo"])
        filas.append(fila)
    return pd.DataFrame(filas)


def correlaciones_metodos(comp, k_top=5):
    """Agreement between methods: Spearman, Kendall tau-b and top-k overlap."""
    cols = {"RI (Nassar 2025)": "ranking_RI",
            "Consenso rank-sum (MC-MCE)": "rank_MC",
            "TOPSIS (todas las cadenas)": "rank_TOPSIS_todos",
            "MAE (referencia)": "rank_MAE",
            "Pareto (frente)": "frente_pareto"}
    k = max(1, min(k_top, len(comp)))
    nombres = list(cols)
    filas = []
    for a in range(len(nombres)):
        for b in range(a + 1, len(nombres)):
            na, nb = nombres[a], nombres[b]
            ca, cb = cols[na], cols[nb]
            fila = {"metodo_a": na, "metodo_b": nb,
                    "spearman": _spearman(comp[ca], comp[cb]),
                    "kendall_tau_b": _kendall_tau_b(comp[ca], comp[cb])}
            if "Pareto (frente)" in (na, nb):
                fila[f"solape_top{k}"] = np.nan
                fila["mismo_ganador"] = np.nan
            else:
                ta = set(comp.nsmallest(k, ca)["modelo"])
                tb = set(comp.nsmallest(k, cb)["modelo"])
                fila[f"solape_top{k}"] = len(ta & tb) / k
                fila["mismo_ganador"] = bool(comp.loc[comp[ca].idxmin(), "modelo"] ==
                                             comp.loc[comp[cb].idxmin(), "modelo"])
            filas.append(fila)
    return pd.DataFrame(filas)


def grafico_comparacion_metodos(comp, variable, tag, mostrar=False, directorio="."):
    """Heat map of positions by method (chains sorted by rank-sum).
    Marks with 'x' the chains excluded by the RI and with a dot the Pareto-optimal ones."""
    import matplotlib
    if not mostrar:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    etiquetas = ["RI", "Rank-sum\n(MC-MCE)", "TOPSIS\n(todas)", "MAE"]
    cols = ["ranking_RI", "rank_MC", "rank_TOPSIS_todos", "rank_MAE"]
    d = comp.sort_values("rank_MC", kind="stable").reset_index(drop=True)
    Z = d[cols].to_numpy(dtype=float)
    n = len(d)

    fig, ax = plt.subplots(figsize=(7, max(5.0, 0.22 * n + 1.5)))
    im = ax.imshow(Z, aspect="auto", cmap="viridis_r", vmin=1, vmax=max(n, 2))
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels(etiquetas, fontsize=9)
    ax.set_yticks(range(n))
    ax.set_yticklabels(d["modelo"], fontsize=7)
    ax.xaxis.tick_top()
    for i in range(n):
        if bool(d.loc[i, "excluido_RI"]):
            ax.text(0, i, "x", ha="center", va="center", color="white", fontsize=8)
        if bool(d.loc[i, "pareto_optimo"]):
            ax.plot(len(cols) - 0.35, i, "o", color="black", markersize=3, clip_on=False)
    ax.set_xlim(-0.5, len(cols) - 0.5)
    cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.08)
    cb.set_label("Posición (1 = mejor)", fontsize=9)
    ax.set_title(f"{variable} ({tag}): posición por método   (x = excluida por RI, "
                 f"• = Pareto-óptima)", fontsize=8, pad=38)
    fig.tight_layout()
    fig.savefig(os.path.join(directorio, f"g6_{variable}_{tag}_comparacion_metodos.pdf"))
    if mostrar:
        plt.show()
    else:
        plt.close(fig)


# =========================================================
# 12. PIPELINE PRINCIPAL
# =========================================================

def run_pipeline(path, variable, tag="base", mostrar_graficos=False, dir_graficos=".",
                 calcular_ri=True, umbral_ri=5.0, filas_comunes=True, k_top=5, modelos=None):
    # v3 (Phase 2, 26-Sep-2026): `path` can be a DataFrame already filtered by the
    # masks of the frozen dataset (bipv_chain.cargar.cargar) and `modelos` the explicit
    # list of ensemble chains. With a CSV and modelos=None it behaves as before.
    dt = path.copy() if isinstance(path, pd.DataFrame) else cargar_datos(path)

    prefijo = variable + "_"

    if modelos is None:
        modelos = filtrar_modelos(dt, prefijo, tag)

    dt = calcular_consenso(dt, modelos, prefijo)

    # metrics
    metricas = calcular_metricas(dt, modelos, prefijo, variable)

    ranking = ranking_combinado(metricas)

    res_robustez = robustez_leave_one_out(metricas)

    # PARETO
    pareto_df = calcular_pareto(metricas)
    pareto = pareto_df[pareto_df["pareto_optimo"]].copy()

    # TOPSIS ON PARETO ONLY
    topsis = topsis_pareto(pareto)

    # LOCALIDAD
    loc = metricas_por_localidad(dt, modelos, prefijo)

    # FIGURES
    graficos_paper(ranking, variable, tag, mostrar=mostrar_graficos, directorio=dir_graficos)

    # RISK INDEX (Nassar 2025) AND COMPARISON OF METHODS
    ri = ri_loc = comparacion = None
    if calcular_ri:
        ri = indice_riesgo(totales_por_modelo(dt, modelos, filas_comunes), umbral_ri)
        ri_loc = ri_por_localidad(dt, modelos, loc["tabla_ranking"], umbral_ri, filas_comunes)
        comparacion = comparar_metodos(metricas, ranking, pareto_df, topsis, ri, k_top)
        grafico_comparacion_metodos(comparacion["tabla_comparacion"], variable, tag,
                                    mostrar=mostrar_graficos, directorio=dir_graficos)

    # PRINTS
    print("\n=== FRECUENCIA GANADORES ===")
    print(res_robustez["frecuencia_ganadores"].to_string(index=False))

    print("\n=== ESTABILIDAD RANKING ===")
    print(res_robustez["estabilidad_ranking"].to_string(index=False))

    print("\n=== PARETO-OPTIMAL MODELS ===")
    print(pareto[["modelo", "MAE", "RMSE", "MBE"]].to_string(index=False))

    print("\n=== TOPSIS (PARETO) ===")
    print(topsis.to_string(index=False) if topsis is not None else None)

    if calcular_ri:
        print(f"\n=== RISK INDEX (RI, threshold {umbral_ri:g} %) ===")
        print("Modelo menos riesgoso:", ri["mejor_modelo"])
        print("Excluded (in removal order):", ri["excluidos"])
        print(ri["tabla"].head(10).to_string(index=False))
        if ri_loc is not None:
            print("\n--- RI by location: winners ---")
            print(ri_loc["ganadores"].to_string(index=False))

        print("\n=== COMPARISON OF METHODS ===")
        print(comparacion["resumen_metodos"].to_string(index=False))
        print("\n--- Position of the winner of each method in the others ---")
        print(comparacion["ganadores_cruzados"].to_string(index=False))
        print("\n--- Agreement between methods ---")
        print(comparacion["correlaciones"].round(3).to_string(index=False))

    return {
        "dt": dt,
        "Tabla1_ranking_global": ranking,
        "Tabla2_robustez": res_robustez,
        "Tabla3_pareto": pareto_df,                       # all + flag
        "Tabla4_metricas_localidad": loc["tabla_metricas"],
        "Tabla5_ranking_localidad": loc["tabla_ranking"],
        "Tabla6_topsis": topsis,                          # Pareto only
        # --- RI and comparison of methods (None if calcular_ri=False) ---
        "RI": ri,                                         # full dict of the RI method
        "Tabla7_RI_global": None if ri is None else ri["tabla"],
        "Tabla7b_RI_matriz": None if ri is None else ri["matriz"],
        "Tabla8_RI_localidad": None if ri_loc is None else ri_loc["tabla"],
        "Tabla8b_RI_ganadores_localidad": None if ri_loc is None else ri_loc["ganadores"],
        "Tabla8c_RI_frecuencia_ganadores": None if ri_loc is None else ri_loc["frecuencia_ganadores"],
        "Tabla9_comparacion_modelos": None if comparacion is None else comparacion["tabla_comparacion"],
        "Tabla10_resumen_metodos": None if comparacion is None else comparacion["resumen_metodos"],
        "Tabla11_ganadores_cruzados": None if comparacion is None else comparacion["ganadores_cruzados"],
        "Tabla12_acuerdo_metodos": None if comparacion is None else comparacion["correlaciones"],
    }


def _exportar(df, nombre, index=False):
    """fwrite(): CSV without index. If the table is NULL in R an empty file is written."""
    if df is None:
        open(nombre, "w").close()
    else:
        df.to_csv(nombre, index=index)


# =========================================================
# 13. EXECUTION
# =========================================================

if __name__ == "__main__":

    # setwd(...)  -> set to your working folder
    DIRECTORIO = "."
    ARCHIVO = "SMN_total_full_lat.csv"

    os.chdir(DIRECTORIO)

    tag = "base"
    # tag = "starke3"

    UMBRAL_RI = 5.0   # acceptable % of the RI method (Nassar et al., 2025)

    # Check of the RI method against the example of the paper (Appendix A2)
    print(verificar_ejemplo_paper())

    res_Dh = run_pipeline(ARCHIVO, "Dh", tag=tag, umbral_ri=UMBRAL_RI)
    res_Gc = run_pipeline(ARCHIVO, "Gc", tag=tag, umbral_ri=UMBRAL_RI)
    res_P = run_pipeline(ARCHIVO, "P", tag=tag, umbral_ri=UMBRAL_RI)

    # =========================
    # RESULTADOS PRINCIPALES
    # =========================
    cols = ["modelo", "MAE", "RMSE", "MBE", "MAD", "score_total", "gap"]
    print("\n--- Gc: ranking global ---")
    print(res_Gc["Tabla1_ranking_global"][cols].to_string(index=False))

    print("\n--- P: ranking global ---")
    print(res_P["Tabla1_ranking_global"][cols].to_string(index=False))

    print("\n--- P: Pareto-optimal ---")
    p3 = res_P["Tabla3_pareto"]
    print(p3[p3["pareto_optimo"]].to_string(index=False))

    # =========================
    # OPTIONAL ANALYSIS
    # =========================
    # dt_gc = res_Gc["dt"]
    # analizar_error(dt_gc, "Gc_yang5_perez", "Gc")

    # =========================================================
    # EXPORT TABLES
    # =========================================================
    resultados = {"Dh": res_Dh, "Gc": res_Gc, "P": res_P}

    for var, res in resultados.items():
        # Table 1: Global ranking
        _exportar(res["Tabla1_ranking_global"], f"Tabla1_{var}_{tag}.csv")
        # Table 4: Metrics by location
        _exportar(res["Tabla4_metricas_localidad"], f"Tabla4_{var}_{tag}.csv")
        # Table 5: Ranking by location
        _exportar(res["Tabla5_ranking_localidad"], f"Tabla5_{var}_{tag}.csv")
        # Table 3: Pareto (all + flag)
        _exportar(res["Tabla3_pareto"], f"Tabla3_{var}_pareto_{tag}.csv")
        # Table 6: TOPSIS (Pareto only)
        _exportar(res["Tabla6_topsis"], f"Tabla6_{var}_topsis_{tag}.csv")
        # Table 7: Risk index (global) and its RI(i,j) matrix
        _exportar(res["Tabla7_RI_global"], f"Tabla7_{var}_RI_{tag}.csv")
        _exportar(res["Tabla7b_RI_matriz"], f"Tabla7b_{var}_RI_matriz_{tag}.csv", index=True)
        # Table 8: Risk index by location
        _exportar(res["Tabla8_RI_localidad"], f"Tabla8_{var}_RI_localidad_{tag}.csv")
        _exportar(res["Tabla8b_RI_ganadores_localidad"], f"Tabla8b_{var}_RI_ganadores_{tag}.csv")
        _exportar(res["Tabla8c_RI_frecuencia_ganadores"], f"Tabla8c_{var}_RI_frecuencia_{tag}.csv")
        # Tables 9-12: comparison of methods
        _exportar(res["Tabla9_comparacion_modelos"], f"Tabla9_{var}_comparacion_modelos_{tag}.csv")
        _exportar(res["Tabla10_resumen_metodos"], f"Tabla10_{var}_resumen_metodos_{tag}.csv")
        _exportar(res["Tabla11_ganadores_cruzados"], f"Tabla11_{var}_ganadores_cruzados_{tag}.csv")
        _exportar(res["Tabla12_acuerdo_metodos"], f"Tabla12_{var}_acuerdo_metodos_{tag}.csv")
