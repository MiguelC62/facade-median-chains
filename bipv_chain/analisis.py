"""Phase 3: ensemble analysis.

Functions on matrices already filtered to the common rows of the ensemble (no NaN):

  evaluar(X, modelos)          consensus = median per minute; metrics of each chain against the
                               consensus; rank-sum ranking and Pareto (identical to
                               scripts/analisis_error_minutes_v3.py, which is left unchanged).
  bootstrap_ranking(...)       uncertainty of the position by resampling days (G5).
  descomposicion_s1(X, ...)    S1 (G8): sum of squares between chains per minute into
                               separation, transposition and interaction (b), and additive
                               model on the 10 x 4 rMAE matrix (a).
  correlaciones_rankings(...)  R1: Spearman/Kendall between stage rankings.
  criterio_k32(...)            G4: K40 vs K32 with thresholds fixed before seeing results.
  cargar_etapa(...)            reads one stage (Dh, GTI, Gc, P_<tec>) of a station and
                               surface on the rows of a mask.

Normalization (G2): nMAE, nRMSE, nMBE = metric / mean of the consensus, in %; the article and its
supplement report nMAE only. rMAE, rRMSE (metric / median of the consensus) are still computed for
compatibility with earlier outputs; within one surface and station they differ from nMAE by a constant
factor, so rankings and positions are the same.
The ranking is read as degree of agreement with the consensus, not as "best chain".
"""
import glob
import os
import re

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from .mascaras import ENS_GC, ENS_DH

ALIAS_DH = {"K40": "K10", "K36_sinDIRINDEX": "K9_sinDIRINDEX",
            "K32_sinDIRINDEX_Paulescu1": "K8_sinDIRINDEX_Paulescu1"}
CORTO = {"K40": "K40", "K36_sinDIRINDEX": "K36", "K32_sinDIRINDEX_Paulescu1": "K32",
         "K50_I1": "K50_I1", "K50_I2_LJ": "K50_I2"}
LARGO = {v: k for k, v in CORTO.items()}


# ---------------------------------------------------------------- carga
def archivo_mascaras(dataset, est):
    fs = glob.glob(os.path.join(dataset, est, "mascaras_v*.parquet"))
    if not fs:
        raise FileNotFoundError(f"{est}: no mascaras_v*.parquet in {dataset}")
    return max(fs, key=lambda f: int(re.search(r"mascaras_v(\d+)", f).group(1)))


def ruta_superficie(dataset, est, sup):
    return os.path.join(dataset, est, "techo" if sup == "optima_norte" else "fachada", f"{sup}.parquet")


def cadenas(etapa, ensamble):
    """Ordered list of chains: for GTI/Gc/P, family outer and separation inner
    (same order as bipv_chain.cargar.cadenas). etapa: Dh, GTI, Gc or P_<tec>."""
    if etapa == "Dh":
        return [f"Dh_{s}" for s in ENS_DH[ALIAS_DH.get(ensamble, ensamble)]]
    seps, fams = ENS_GC[ensamble]
    if etapa.startswith("P_"):
        tec = etapa[2:]
        return [f"P_{s}_{f}_{tec}" for f in fams for s in seps]
    return [f"{etapa}_{s}_{f}" for f in fams for s in seps]


def filas(dataset, est, columna_mascara):
    """Tm_utc of the whole station and boolean vector of the requested mask."""
    mk = pd.read_parquet(archivo_mascaras(dataset, est), columns=["Tm_utc", columna_mascara])
    return mk["Tm_utc"], mk[columna_mascara].to_numpy(bool)


def cargar_etapa(dataset, est, sup, columnas, sel, tm_ref=None):
    """float64 matrix (n_sel x K) of the requested columns on the rows `sel`."""
    t = pq.read_table(ruta_superficie(dataset, est, sup), columns=["Tm_utc"] + list(columnas))
    if tm_ref is not None:
        tm = pd.DatetimeIndex(t.column("Tm_utc").to_pandas()).asi8
        ref = pd.DatetimeIndex(tm_ref).asi8
        if len(tm) != len(ref) or not (tm == ref).all():
            raise ValueError(f"{est}/{sup}: masks and dataset are not aligned")
    X = np.column_stack([t.column(c).to_numpy()[sel].astype("float64") for c in columnas])
    if not np.isfinite(X).all():
        raise ValueError(f"{est}/{sup}: non-finite values in common rows")
    return X


# ---------------------------------------------------------------- metrics
def _rank_min(v):
    return pd.Series(v).rank(method="min").to_numpy()


def evaluar(X, modelos, cons=None):
    """Metrics of each chain against the consensus (median per minute) + ranking + Pareto.

    Returns (table sorted by ranking, consensus, error matrix)."""
    if cons is None:
        cons = np.median(X, axis=1)
    E = X - cons[:, None]
    A = np.abs(E)
    mae = A.mean(0)
    rmse = np.sqrt((E * E).mean(0))
    mbe = E.mean(0)
    mad = np.median(np.abs(E - np.median(E, 0)), 0)
    esc_med, esc_media = float(np.median(cons)), float(cons.mean())
    df = pd.DataFrame({"modelo": modelos, "MAE": mae, "RMSE": rmse, "MBE": mbe, "MAD": mad})
    df["rMAE"] = 100 * mae / esc_med
    df["rRMSE"] = 100 * rmse / esc_med
    df["nMAE"] = 100 * mae / esc_media
    df["nRMSE"] = 100 * rmse / esc_media
    df["nMBE"] = 100 * mbe / esc_media
    df["consenso_mediana"] = esc_med
    df["consenso_media"] = esc_media
    df["n_minutos"] = X.shape[0]
    # rank-sum ranking (MAE + RMSE + |MBE|), tie-break by MAD (script v3)
    df["rank_MAE"] = _rank_min(df["MAE"])
    df["rank_RMSE"] = _rank_min(df["RMSE"])
    df["rank_MBE"] = _rank_min(df["MBE"].abs())
    df["score_total"] = df["rank_MAE"] + df["rank_RMSE"] + df["rank_MBE"]
    # Pareto on MAE, RMSE, |MBE| (script v3)
    C = np.column_stack([mae, rmse, np.abs(mbe)])
    le = (C[:, None, :] <= C[None, :, :]).all(2)
    lt = (C[:, None, :] < C[None, :, :]).any(2)
    dom = le & lt
    np.fill_diagonal(dom, False)
    df["pareto_optimo"] = ~dom.any(0)
    df = df.sort_values(["score_total", "MAD"], kind="stable").reset_index(drop=True)
    df["ranking"] = np.arange(1, len(df) + 1)
    return df, cons, E


# ---------------------------------------------------------------- bootstrap (G5)
def _posiciones(mae, rmse, mbe_abs):
    """Rank-sum position per replicate (rows); tie-break by MAE (the MAD is not additive)."""
    B, K = mae.shape
    pos = np.empty((B, K), dtype=np.int16)
    for b in range(B):
        sc = sum(np.searchsorted(np.sort(m[b]), m[b], "left") + 1 for m in (mae, rmse, mbe_abs))
        orden = np.lexsort((mae[b], sc))
        pos[b, orden] = np.arange(1, K + 1)
    return pos


def bootstrap_ranking(E, dias, modelos, ranking_puntual, n_boot=1000, semilla=20260928):
    """Resampling of days with replacement (the per-minute consensus does not change).

    E: errors (n x K) in the order of `modelos`; dias: day label per row;
    ranking_puntual: table from evaluar() (to identify the first chain)."""
    cod, uniq = pd.factorize(pd.Series(dias))
    nd = len(uniq)
    g = pd.DataFrame(np.abs(E)).groupby(cod).sum().to_numpy()
    s_e = pd.DataFrame(E).groupby(cod).sum().to_numpy()
    s_e2 = pd.DataFrame(E * E).groupby(cod).sum().to_numpy()
    n_d = np.bincount(cod, minlength=nd).astype(float)
    rng = np.random.default_rng(semilla)
    pos = []
    for ini in range(0, n_boot, 100):
        b = min(100, n_boot - ini)
        W = np.stack([np.bincount(rng.integers(0, nd, nd), minlength=nd) for _ in range(b)]).astype(float)
        n = W @ n_d
        mae = (W @ g) / n[:, None]
        rmse = np.sqrt((W @ s_e2) / n[:, None])
        mbe = np.abs((W @ s_e) / n[:, None])
        pos.append(_posiciones(mae, rmse, mbe))
    pos = np.vstack(pos)
    q = np.percentile(pos, [5, 50, 95], axis=0)
    out = pd.DataFrame({"modelo": modelos, "pos_p05": q[0], "pos_p50": q[1], "pos_p95": q[2],
                        "frac_primera": (pos == 1).mean(0), "n_dias": nd, "n_boot": n_boot})
    primera = ranking_puntual.loc[ranking_puntual["ranking"] == 1, "modelo"].iloc[0]
    p95_primera = out.loc[out["modelo"] == primera, "pos_p95"].iloc[0]
    out["empate_con_primera"] = out["pos_p05"] <= p95_primera
    return out


# ---------------------------------------------------------------- S1 (G8)
def descomposicion_s1(X, seps, fams, metricas=None):
    """(b) Sum of squares between chains per minute: separation (rows), transposition
    (columns) and interaction, summed over the minutes. X in family-outer order.
    (a) if the metrics table is given: additive model on the sep x fam rMAE matrix."""
    ns, nf = len(seps), len(fams)
    Y = X.reshape(X.shape[0], nf, ns)                      # (n, fam, sep)
    m = Y.mean((1, 2), keepdims=True)
    a = Y.mean(1, keepdims=True) - m                       # separation effect (n,1,ns)
    b = Y.mean(2, keepdims=True) - m                       # transposition effect (n,nf,1)
    r = Y - m - a - b
    ss_sep = nf * (a ** 2).sum()
    ss_tra = ns * (b ** 2).sum()
    ss_int = (r ** 2).sum()
    ss_tot = ((Y - m) ** 2).sum()
    filas = [{"metodo": "b_suma_cuadrados_por_minuto", "componente": c, "SS": v, "fraccion": v / ss_tot}
             for c, v in (("separacion", ss_sep), ("transposicion", ss_tra),
                          ("interaccion", ss_int), ("total", ss_tot))]
    filas.append({"metodo": "b_suma_cuadrados_por_minuto", "componente": "rms_entre_cadenas_Wm2",
                  "SS": np.sqrt(ss_tot / (X.shape[0] * ns * nf)), "fraccion": np.nan})
    if metricas is not None:
        v = metricas.set_index("modelo")["rMAE"]
        pref = metricas["modelo"].iloc[0].split("_")[0]
        suf = "_" + metricas["modelo"].iloc[0].split("_", 3)[3] if pref == "P" else ""
        M = np.array([[v[f"{pref}_{s}_{f}{suf}"] for f in fams] for s in seps])
        mm = M.mean()
        fa = M.mean(1, keepdims=True) - mm
        fb = M.mean(0, keepdims=True) - mm
        rr = M - mm - fa - fb
        tot = ((M - mm) ** 2).sum()
        for c, val in (("separacion", nf * (fa ** 2).sum()), ("transposicion", ns * (fb ** 2).sum()),
                       ("interaccion", (rr ** 2).sum()), ("total", tot)):
            filas.append({"metodo": "a_aditivo_rMAE", "componente": c, "SS": val,
                          "fraccion": val / tot if tot > 0 else np.nan})
    return pd.DataFrame(filas)


# ---------------------------------------------------------------- R1 and G4
def _kendall(x, y):
    return pd.Series(x).corr(pd.Series(y), method="kendall")


def _spearman(x, y):
    return pd.Series(x).rank().corr(pd.Series(y).rank())


def posicion_por_separacion(tabla, seps):
    """To compare with Dh (R1): median position of the chains of each separation model
    (renumbered 1..10 in correlaciones_rankings so that the change of position is comparable)."""
    t = tabla.copy()
    t["sep"] = t["modelo"].str.split("_").str[1]
    return t.groupby("sep")["ranking"].median().reindex(seps)


def correlaciones_rankings(tablas, seps):
    """tablas: dict stage -> table from evaluar() (same rows). Compares all pairs of stages;
    Dh against the others through the median position per separation model; the rest directly per chain."""
    from itertools import combinations
    out = []
    for e0, e1 in combinations(list(tablas), 2):
        if e0 == "Dh" or e1 == "Dh":
            x = tablas["Dh"].assign(sep=lambda d: d["modelo"].str[3:]).set_index("sep")["ranking"].reindex(seps)
            otra = e1 if e0 == "Dh" else e0
            y = posicion_por_separacion(tablas[otra], seps).rank(method="average")
            tipo = "por_separacion"
        else:
            clave = lambda d: d["modelo"].str.split("_", n=1).str[1].str.replace(r"_(simono|tandem|thinfilm|perovskite)$", "", regex=True)
            x = tablas[e0].assign(k=clave).set_index("k")["ranking"]
            y = tablas[e1].assign(k=clave).set_index("k")["ranking"].reindex(x.index)
            tipo = "por_cadena"
        out.append({"etapa_a": e0, "etapa_b": e1, "comparacion": tipo, "n": len(x),
                    "spearman": _spearman(x.to_numpy(), y.to_numpy()),
                    "kendall": _kendall(x.to_numpy(), y.to_numpy()),
                    "cambio_pos_medio": float(np.mean(np.abs(x.to_numpy() - y.to_numpy()))),
                    "misma_primera": bool(x.idxmin() == y.idxmin())})
    return pd.DataFrame(out)


def criterio_k32(t40, t32, umbral_rho=0.9, min_top5=4, max_cambio_rel=0.10):
    """G4: K40 ranking restricted to the 32 common chains (renumbered) against K32."""
    comunes = t32["modelo"]
    a = t40[t40["modelo"].isin(comunes)].sort_values("ranking")
    pos40 = pd.Series(np.arange(1, len(a) + 1), index=a["modelo"])
    pos32 = t32.set_index("modelo")["ranking"].reindex(pos40.index)
    rho = _spearman(pos40.to_numpy(), pos32.to_numpy())
    top = len(set(pos40.index[:5]) & set(t32.sort_values("ranking")["modelo"].iloc[:5]))
    m40, m32 = t40["rMAE"].median(), t32["rMAE"].median()
    cambio = abs(m32 - m40) / m40
    return {"spearman_32": rho, "top5_comunes": top, "rMAE_mediana_K40": m40,
            "rMAE_mediana_K32": m32, "cambio_rel_rMAE": cambio,
            "cumple": bool(rho >= umbral_rho and top >= min_top5 and cambio < max_cambio_rel)}


# ---------------------------------------------------------------- C1 and G11
def _comparar_con_base(tabla_base, t_nueva, cons_base, cons_nueva, excluida, escala):
    """Summary of changes between the base evaluation (restricted to the remaining chains,
    renumbered) and the evaluation with the recomputed consensus."""
    quedan = t_nueva["modelo"]
    b = tabla_base[tabla_base["modelo"].isin(quedan)].sort_values("ranking").reset_index(drop=True)
    b["pos"] = np.arange(1, len(b) + 1)
    bb = b.set_index("modelo")
    nn = t_nueva.set_index("modelo").loc[bb.index]
    dpos = np.abs(nn["ranking"].to_numpy() - bb["pos"].to_numpy())
    dc = np.abs(cons_nueva - cons_base)
    return {"excluida": excluida, "K_restante": len(quedan),
            "dcons_media_Wm2": float(dc.mean()), "dcons_max_Wm2": float(dc.max()),
            "dcons_rel_pct": float(100 * dc.mean() / escala),
            "spearman_ranking": _spearman(bb["pos"].to_numpy(), nn["ranking"].to_numpy()),
            "dpos_max": int(dpos.max()), "dpos_medio": float(dpos.mean()),
            "misma_primera": bool(bb.index[0] == t_nueva.sort_values("ranking")["modelo"].iloc[0]),
            "drMAE_max_pp": float(np.abs(nn["rMAE"].to_numpy() - bb["rMAE"].to_numpy()).max()),
            "dMAE_rel_max": float(np.abs(nn["MAE"].to_numpy() / bb["MAE"].to_numpy() - 1).max()),
            "cambios_pareto": int((nn["pareto_optimo"].to_numpy() != bb["pareto_optimo"].to_numpy()).sum())}


def c1_leave_one_out(X, modelos, tabla_base):
    """C1: for each excluded chain, consensus = median of the remaining K-1 (recomputed),
    metrics, ranking and Pareto. The median of K-1 is obtained from the row sorted only once."""
    n, K = X.shape
    S = np.sort(X, 1)
    orden = np.argsort(X, 1, kind="stable")
    pos = np.empty((n, K), dtype=np.int16)
    pos[np.arange(n)[:, None], orden] = np.arange(K, dtype=np.int16)
    cons = np.median(X, 1)
    escala = float(np.median(cons))

    def kesimo(j, k):  # k-th (0-based) of the row without chain j
        return np.where(pos[:, j] > k, S[:, k], S[:, k + 1])

    out = []
    for j, m in enumerate(modelos):
        r = K - 1
        cj = kesimo(j, r // 2) if r % 2 else 0.5 * (kesimo(j, r // 2 - 1) + kesimo(j, r // 2))
        otras = [i for i in range(K) if i != j]
        t, _, _ = evaluar(X[:, otras], [modelos[i] for i in otras], cons=cj)
        out.append(_comparar_con_base(tabla_base, t, cons, cj, m, escala))
    return pd.DataFrame(out)


def excluir_extremos(X, modelos, tabla_base, k=4):
    """G11 (b): the k chains with the largest |MBE| in the base evaluation are excluded, the
    consensus is recomputed with the rest, and metrics and ranking are compared."""
    peores = tabla_base.assign(a=tabla_base["MBE"].abs()).nlargest(k, "a")["modelo"].tolist()
    otras = [i for i, m in enumerate(modelos) if m not in peores]
    cons = np.median(X, 1)
    cj = np.median(X[:, otras], 1)
    t, _, _ = evaluar(X[:, otras], [modelos[i] for i in otras], cons=cj)
    r = _comparar_con_base(tabla_base, t, cons, cj, "top%d_absMBE" % k, float(np.median(cons)))
    r["cadenas_excluidas"] = ";".join(peores)
    return r, t


# ---------------------------------------------------------------- pooled over minutes (supplementary G1)
class Acumulador:
    """Per-chain sum of |e|, e, e² and stores the consensus, for metrics pooled over minutes
    (all rows of several stations as if they were a single series)."""

    def __init__(self, modelos):
        self.modelos = modelos
        self.sa = np.zeros(len(modelos))
        self.se = np.zeros(len(modelos))
        self.s2 = np.zeros(len(modelos))
        self.n = 0
        self.cons = []

    def sumar(self, E, cons):
        self.sa += np.abs(E).sum(0)
        self.se += E.sum(0)
        self.s2 += (E * E).sum(0)
        self.n += E.shape[0]
        self.cons.append(cons.astype("float32"))

    def tabla(self):
        c = np.concatenate(self.cons)
        mae, mbe, rmse = self.sa / self.n, self.se / self.n, np.sqrt(self.s2 / self.n)
        med, media = float(np.median(c)), float(c.mean())
        df = pd.DataFrame({"modelo": self.modelos, "MAE": mae, "RMSE": rmse, "MBE": mbe,
                           "rMAE": 100 * mae / med, "rRMSE": 100 * rmse / med, "nMAE": 100 * mae / media,
                           "consenso_mediana": med, "consenso_media": media, "n_minutos": self.n})
        df["score_total"] = (_rank_min(df["MAE"]) + _rank_min(df["RMSE"]) + _rank_min(df["MBE"].abs()))
        # tie-break by MAE (the pooled MAD would require keeping all errors)
        df = df.sort_values(["score_total", "MAE"], kind="stable").reset_index(drop=True)
        df["ranking"] = np.arange(1, len(df) + 1)
        return df
