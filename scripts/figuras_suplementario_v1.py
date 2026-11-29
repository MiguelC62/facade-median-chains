"""Supplementary material of the paper: S figures with the style of the paper and S tables in .csv and .md.

    python scripts/figuras_suplementario_v1.py --resultados <BIPV-Project/03_Results> --idioma es|en --etiqueta v6

Output: <resultados>/Paper/<idioma>/suplementario/.
Figures (reuse figuras_paper_v1.py): rMAE maps of Gc with K32, S1 with K32, position with K32 and rMAE maps of P
(K40; monocrystalline silicon on the roof and CdTe on the façades). Also (figuras_extra): monthly coverage, clear-sky ratios, K40 versus K32, exclusion of chains,
Rayleigh limit (I3) and signed ΔE of each component. The one of resource by orientation (figS_O1) is written by figuras_paper_v1.py.
Tables: S2 (Rayleigh limit per model), S3 (coverage), S4 (chains, median over stations), S5 (propagation per
station), S6 (quarterly stability), S7 (clear sky), S8 (spectral), S9 (thermal), S10 (I1, I2, R2), S11 (X-MS).
With --idioma en, the tables that go as files (S4, S5, S8, S9, S11) have headers and values in English (_ingles).
--solo-tablas: does not regenerate the figures.
It only reorganizes results already computed; it recomputes nothing.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt   # noqa: E402
import numpy as np                # noqa: E402
import pandas as pd               # noqa: E402

import figuras_paper_v1 as fp     # noqa: E402

SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_oeste", "vertical_sur"]


def _como_k40(df, ens):
    """The functions of figuras_paper_v1 filter ensamble == 'K40': the requested ensemble is passed to them with that label."""
    return df[df.ensamble == ens].assign(ensamble="K40")


def _tabla(df, out, nombre, dec=2):
    df = df.copy()
    num = df.select_dtypes("number").columns
    df[num] = df[num].round(dec)
    df.to_csv(os.path.join(out, nombre + ".csv"), index=False)
    fp._md(df, os.path.join(out, nombre + ".md"))
    return len(df)


def figuras(R, et, t, out):
    b = os.path.join(R, "Fase3", f"base_{et}")
    ag = pd.read_csv(os.path.join(b, f"F3_agrupado_mediana_estaciones_{et}.csv"))
    s1 = pd.read_csv(os.path.join(b, f"F3_S1_{et}.csv"))
    m = pd.read_csv(os.path.join(b, f"F3_metricas_ranking_{et}.csv"))
    fp.fig4(_como_k40(ag, "K32"), t, os.path.join(out, "figS_mapas_rMAE_Gc_K32.png"))
    # Fig. S4 (v2, 13 Oct 2026): the S1 decomposition leaves the article (before Fig. 5) and comes here with K40 (a) and K32 (b)
    fig, axs = plt.subplots(1, 2, figsize=(13, 4.4), sharey=True, constrained_layout=True)
    fp.panel_s1(axs[0], s1, t, "K40", leyenda=False)
    fp.panel_s1(axs[1], s1, t, "K32", leyenda=False)
    for ax, l in zip(axs, ("(a) K40", "(b) K32")):
        ax.set_title(l, loc="left", fontsize=11, color=fp.INK)
    h, lab = axs[0].get_legend_handles_labels()
    fig.legend(h, lab, frameon=False, ncol=3, loc="outside lower center", fontsize=10.5)
    fig.savefig(os.path.join(out, "figS_S1.png"))
    plt.close(fig)
    fp.fig6(_como_k40(m, "K32"), t, os.path.join(out, "figS_ranking_K32.png"))
    # P maps: first technology of each surface, presented as stage 'Gc' to reuse fig4
    p = ag[(ag.ensamble == "K40") & (((ag.superficie == "optima_norte") & (ag.etapa == "P_simono")) |
                                     ((ag.superficie != "optima_norte") & (ag.etapa == "P_thinfilm")))].copy()
    p["modelo"] = p.modelo.str.replace(r"^P_", "Gc_", regex=True).str.replace(r"_(simono|thinfilm)$", "", regex=True)
    p["etapa"] = "Gc"
    fp.fig4(p, t, os.path.join(out, "figS_mapas_rMAE_P_K40.png"))


TX = {"es": {"acept": "Horas con sol aceptadas (%)", "mes": "Mes", "cociente": "Cociente en minutos despejados",
             "gm": "Gh medida / McClear", "mi": "McClear / Ineichen–Perez (turbidez climatológica)",
             "sp32": "Spearman K40–K32 (32 cadenas comunes, mismas filas)", "cumple": "cumplen el criterio",
             "c1": "Exclusión de una cadena", "g11": "Exclusión de las 4 de mayor sesgo", "spc": "Spearman con el ranking base (Gc)",
             "de": "ΔE del consenso (%)", "i3a": "recorte vs sin control (40 cadenas)", "i3b": "K40 vs K32 (32 cadenas comunes)",
             "est": "puntos = estaciones; barra = mediana"},
      "en": {"acept": "Accepted sunlit hours (%)", "mes": "Month", "cociente": "Ratio in clear minutes",
             "gm": "Measured Gh / McClear", "mi": "McClear / Ineichen–Perez (climatological turbidity)",
             "sp32": "Spearman K40–K32 (32 common chains, same rows)", "cumple": "meet the criterion",
             "c1": "Leave-one-chain-out", "g11": "Excluding the 4 chains with largest bias", "spc": "Spearman with the base ranking (Gc)",
             "de": "ΔE of the consensus (%)", "i3a": "clipping vs no control (40 chains)", "i3b": "K40 vs K32 (32 common chains)",
             "est": "points = stations; bar = median"}}


def _puntos(ax, grupos, etiquetas, color0=0, ancho=0.3):
    """Points per station and bar of the median, per surface; `grupos` = list of dict surface -> values."""
    k0 = len(grupos)
    for k, (g, lab) in enumerate(zip(grupos, etiquetas)):
        for i, sup in enumerate(SUP):
            v = np.asarray(g[sup], float)
            v = v[np.isfinite(v)]
            x0 = i + (k - (k0 - 1) / 2) * ancho
            ax.scatter(x0 + np.linspace(-0.07, 0.07, len(v)), v, s=14, color=fp.CAT5[color0 + k], alpha=0.6, linewidths=0,
                       label=lab if i == 0 else None)
            ax.plot([x0 - 0.1, x0 + 0.1], [np.median(v)] * 2, color=fp.CAT5[color0 + k], lw=2.5)
    ax.grid(axis="y", color=fp.GRID, lw=0.6)
    fp._limpio(ax)


def figuras_extra(R, et, idioma, t, out):
    tx = TX[idioma]
    f3, f4 = os.path.join(R, "Fase3"), os.path.join(R, f"Fase4_{et}")
    nsup = [t["sup"][s] for s in SUP]
    # --- coverage: accepted hours per month and station
    h = pd.read_csv(os.path.join(R, "O3", f"O3_horas_aceptadas_por_mes_{et}.csv"))
    h["pct"] = 100 * h.horas_aceptadas / h.horas_con_sol.where(h.horas_con_sol > 0)
    piv = h.pivot(index="estacion", columns="mes", values="pct").sort_index()
    fig, ax = plt.subplots(figsize=(13, 3.6), constrained_layout=True)
    im = ax.imshow(piv.to_numpy(), aspect="auto", cmap=fp.AZUL, vmin=0, vmax=100)
    ax.set_yticks(range(len(piv)), piv.index)
    ax.set_xticks(range(0, piv.shape[1], 6), piv.columns[::6], rotation=45, ha="right", fontsize=7)
    fig.colorbar(im, ax=ax, pad=0.01).set_label(tx["acept"])
    fig.savefig(os.path.join(out, "figS_cobertura_mensual.png"))
    plt.close(fig)
    # --- clear sky: monthly ratios on clear minutes
    f = os.path.join(f3, "turbidez", "TL_contraste_mcclear_mensual_v1.csv")
    if os.path.exists(f):
        m = pd.read_csv(f)
        fig, axs = plt.subplots(1, 2, figsize=(11, 3.8), sharex=True, constrained_layout=True)
        ests = sorted(m.estacion.unique())
        cmap = plt.get_cmap("tab10")
        for ax, col, lab in ((axs[0], "Gh_sobre_McClear", tx["gm"]), (axs[1], "McClear_sobre_Ineichen_TLclim", tx["mi"])):
            for k, e in enumerate(ests):
                d = m[m.estacion == e].sort_values("mes")
                ax.plot(d.mes, d[col], "-", marker=fp.MARK[k % 5], ms=4, lw=1.2, color=cmap(k), label=e)
            ax.axhline(1, color=fp.MUTED, lw=0.8, ls="--")
            ax.set_xlabel(tx["mes"])
            ax.set_ylabel(lab)
            ax.set_xticks(range(1, 13))
            ax.grid(axis="y", color=fp.GRID, lw=0.6)
            fp._limpio(ax)
        axs[1].legend(frameon=False, ncol=2, fontsize=7)
        fig.savefig(os.path.join(out, "figS_cielo_despejado_mensual.png"))
        plt.close(fig)
    # --- G4: K40 versus K32 on the same rows (Gc)
    g = pd.read_csv(os.path.join(f3, f"base_{et}", f"F3_G4_K40_vs_K32_{et}.csv"))
    g = g[(g.etapa == "Gc") & (g.comparacion == "diagnostico_mismas_filas_K40") & g.superficie.isin(SUP)]
    fig, ax = plt.subplots(figsize=(8.5, 3.8), constrained_layout=True)
    _puntos(ax, [{s: g[g.superficie == s].spearman_32 for s in SUP}], [tx["sp32"]])
    ax.axhline(0.9, color=fp.MUTED, lw=0.8, ls="--")
    for i, s in enumerate(SUP):
        d = g[g.superficie == s]
        ax.text(i, ax.get_ylim()[0], f"{int(d.cumple.sum())}/{len(d)}", ha="center", va="bottom", fontsize=8, color=fp.INK)
    ax.set_xticks(range(5), nsup)
    ax.set_ylabel(tx["sp32"])
    ax.set_title(f"n/10 {tx['cumple']}; {tx['est']}", fontsize=8, color=fp.MUTED, loc="left")
    fig.savefig(os.path.join(out, "figS_K40_vs_K32.png"))
    plt.close(fig)
    # --- C1 and G11: stability of the ranking under exclusions (Gc, K40)
    c = pd.read_csv(os.path.join(f3, f"c1_agrupado_{et}", f"F3_C1_{et}.csv"))
    c = c[(c.etapa == "Gc") & (c.ensamble == "K40")].groupby(["superficie", "estacion"]).spearman_ranking.median().reset_index()
    g11 = pd.read_csv(os.path.join(f3, f"c1_agrupado_{et}", f"F3_G11_{et}.csv"))
    g11 = g11[(g11.etapa == "Gc") & (g11.ensamble == "K40")]
    fig, ax = plt.subplots(figsize=(8.5, 3.8), constrained_layout=True)
    _puntos(ax, [{s: c[c.superficie == s].spearman_ranking for s in SUP}, {s: g11[g11.superficie == s].spearman_ranking for s in SUP}],
            [tx["c1"], tx["g11"]])
    ax.set_xticks(range(5), nsup)
    ax.set_ylabel(tx["spc"])
    ax.legend(frameon=False, loc="lower left", fontsize=8)
    fig.savefig(os.path.join(out, "figS_exclusion_cadenas.png"))
    plt.close(fig)
    # --- I3: treatment of the Rayleigh limit
    f = os.path.join(f3, "comparacion_bases", "comparacion_rankings_v3.csv")
    if os.path.exists(f):
        r = pd.read_csv(f)
        r = r[(r.etapa == "Gc") & r.superficie.isin(SUP)]
        fig, ax = plt.subplots(figsize=(8.5, 3.8), constrained_layout=True)
        _puntos(ax, [{s: r[r.superficie == s].spearman_v6K40_v6sinK40 for s in SUP}, {s: r[r.superficie == s].spearman_v6K40_v6K32 for s in SUP}],
                [tx["i3a"], tx["i3b"]])
        ax.axhline(0.9, color=fp.MUTED, lw=0.8, ls="--")
        ax.set_xticks(range(5), nsup)
        ax.set_ylabel(tx["spc"])
        ax.legend(frameon=False, loc="lower left", fontsize=8)
        fig.savefig(os.path.join(out, "figS_limite_Rayleigh.png"))
        plt.close(fig)
    # --- signed ΔE of each component (median and range over stations)
    from figuras_fase4_v1 import COMP, TECA, TECB
    tab = pd.read_csv(os.path.join(R, f"Fase4_{et}", "figuras", f"F4_tabla_cociente_{et}.csv"))
    fig, axs = plt.subplots(1, 5, figsize=(16, 4.6), sharey=True, constrained_layout=True)
    ys = np.arange(len(COMP))[::-1]
    for ax, sup in zip(axs, SUP):
        for k, (tm, mk) in enumerate(((TECA, "o"), (TECB, "s"))):
            for y, (exp, var, _) in zip(ys, COMP):
                r = tab[(tab.exp == exp) & (tab.variante == var) & (tab.superficie == sup) & (tab.tecnologia == tm[sup])]
                if r.empty:
                    continue
                r = r.iloc[0]
                yy = y + (0.14 if k == 0 else -0.14)
                ax.plot([r.dE_min, r.dE_max], [yy, yy], color=fp.CAT5[k], lw=2, alpha=0.45)
                ax.plot(r.dE, yy, mk, color=fp.CAT5[k], ms=7, mec="white", mew=1.2, zorder=3)
        ax.axvline(0, color=fp.MUTED, lw=0.8)
        ax.set_yticks(ys, t["comps"])
        ax.grid(axis="x", color=fp.GRID, lw=0.6)
        ax.set_title(t["sup"][sup], color=fp.INK)
        ax.set_xlabel(tx["de"])
        fp._limpio(ax)
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=fp.CAT5[0], ms=7, label=t["tecA"]),
                        Line2D([], [], marker="s", ls="", color=fp.CAT5[1], ms=7, label=t["tecB"])],
               frameon=False, ncol=2, loc="outside lower center")
    fig.savefig(os.path.join(out, "figS_dE_componentes.png"))
    plt.close(fig)


# --- Tables that go as .csv files (S4, S5, S8, S9, S11): headers and values in English with --idioma en.
# The others (S2, S3, S6, S7, S10) are read by tablas_latex_v1.py with the Spanish names and are left untouched.
EN_COLS = {
    "superficie": "surface", "ensamble": "ensemble", "etapa": "stage", "modelo": "chain", "cadena": "chain",
    "estacion": "station", "tecnologia": "technology", "variante": "variant", "n_estaciones": "n_stations",
    "rMAE_mediana_est": "rMAE_median_stations", "nMAE_mediana_est": "nMAE_median_stations",
    "ranking_mediana_est": "rank_median_stations", "ranking_min_est": "rank_min_stations", "ranking_max_est": "rank_max_stations",
    "n_est_pareto": "n_stations_Pareto", "n_est_empate_primera": "n_stations_tied_with_first",
    "n_minutos": "n_minutes", "consenso_media": "consensus_mean", "rMAE_mediana": "rMAE_median_chains",
    "nMAE_mediana": "nMAE_median_chains", "dE_mediana_pct": "dE_consensus_pct", "dE_cadena_mediana_pct": "dE_median_chain_pct",
    "rMAE_mediana_base": "rMAE_base_median_chains", "cociente": "Q", "spearman_base": "spearman_vs_base",
    "misma_primera": "same_first_chain", "AOD500_cams13_mediana": "AOD500_CAMS_median", "Tc_media_pond": "Tc_mean_weighted_C",
    "viento_medio": "wind_mean_m_s", "pos_mediana_K12": "rank_median_K12", "pos_min": "rank_min", "pos_max": "rank_max",
    "n_est_primera": "n_stations_first", "pos_mediana_en_K40": "rank_median_in_K40",
}
for _i in (1, 2, 3):
    EN_COLS[f"perdida_termica_T{_i}_pct"] = f"thermal_loss_wind_tercile{_i}_pct"
    EN_COLS[f"viento_T{_i}_medio"] = f"wind_tercile{_i}_mean_m_s"
EN_SUP = {"optima_norte": "roof", "vertical_norte": "facade_N", "vertical_este": "facade_E",
          "vertical_oeste": "facade_W", "vertical_sur": "facade_S"}
EN_TEC = {"simono": "mono-Si", "tandem": "Si-perovskite_tandem", "thinfilm": "CdTe", "perovskite": "perovskite"}
EN_VAR = {"off": "spectral_off", "aod_tl": "AOD_from_Linke_turbidity", "montaje_alt": "alternative_mounting",
          "termico_off": "Tc_25C", "viento0": "zero_wind"}
_SEP = {s.lower(): s[0].upper() + s[1:] if s.islower() else s for s in fp.SEPS}
_TRA = {"muneer": "Muneer", "perez": "Perez", "hdkr": "HDKR", "bugler": "Bugler"}


def _cadena_en(x):
    """'Gc_yang5_hdkr' -> 'Yang5_HDKR'; 'BRL_muneer' -> 'BRL_Muneer'; 'yang5' -> 'Yang5'."""
    p = str(x).split("_")
    if p[0] in ("Gc", "GTI", "Dh", "P"):
        p = p[1:]
    return "_".join([_SEP.get(p[0].lower(), p[0])] + [_TRA.get(q.lower(), q) for q in p[1:]])


def _ingles(df):
    df = df.copy()
    if "superficie" in df:
        df["superficie"] = df["superficie"].map(lambda s: EN_SUP.get(s, s))
    if "tecnologia" in df:
        df["tecnologia"] = df["tecnologia"].map(lambda s: EN_TEC.get(s, s))
    if "variante" in df:
        df["variante"] = df["variante"].map(lambda s: EN_VAR.get(s, s))
    if "etapa" in df:
        df["etapa"] = df["etapa"].map(lambda s: "P_" + EN_TEC[s[2:]] if str(s).startswith("P_") and s[2:] in EN_TEC else s)
    for c in ("modelo", "cadena"):
        if c in df:
            df[c] = df[c].map(_cadena_en)
    falta = [c for c in df.columns if c not in EN_COLS and c not in ("R_s_rMAE", "R_s_nMAE")]
    if falta:
        print("  warning: columns without translation:", falta)
    return df.rename(columns=EN_COLS)


def tablas(R, et, out, idioma="es"):
    n = {}
    tr = _ingles if idioma == "en" else (lambda d: d)
    f3, f4 = os.path.join(R, "Fase3"), os.path.join(R, f"Fase4_{et}")
    # S2: % of eligible minutes brought to the Rayleigh limit, per model and station
    r = pd.read_csv(os.path.join(f3, f"rayleigh_{et}", "rayleigh_invalidacion_por_modelo_v1.csv"))
    r = r[r.variante == "R0"].pivot(index="modelo", columns="estacion", values="pct_invalida_rayleigh").reset_index()
    n["S2"] = _tabla(r, out, "tablaS2_rayleigh_por_modelo", 1)
    i3 = os.path.join(f3, "comparacion_bases", f"I3_resumen_{et}.csv")
    if os.path.exists(i3):
        n["S2b"] = _tabla(pd.read_csv(i3), out, "tablaS2b_I3_resumen", 3)
    # S3: coverage per station (common rows of each ensemble)
    o3 = pd.read_csv(os.path.join(R, "O3", f"O3_resumen_estaciones_{et}.csv"))
    cols = ["estacion", "dias_con_datos", "pct_horas_aceptadas", "minutos_validos", "minutos_elegibles", "pct_minutos_elegibles",
            "pct_comun_Dh_K10"] + [c for c in o3.columns if c.startswith("pct_comun_K40_") or c.startswith("pct_comun_K32_")]
    n["S3"] = _tabla(o3[cols], out, "tablaS3_cobertura")
    # S4: 40 chains per surface (Gc; K40 and K32), median over stations
    ag = pd.read_csv(os.path.join(f3, f"base_{et}", f"F3_agrupado_mediana_estaciones_{et}.csv"))
    a = ag[(ag.etapa == "Gc") & ag.ensamble.isin(["K40", "K32"]) & ag.superficie.isin(SUP)]
    n["S4"] = _tabla(tr(a.sort_values(["superficie", "ensamble", "ranking_mediana_est", "rMAE_mediana_est"])), out, "tablaS4_cadenas_Gc")
    # S5: propagation per station (K40)
    p1 = pd.read_csv(os.path.join(f3, f"base_{et}", f"F3_P1_{et}.csv"))
    p = p1[(p1.ensamble == "K40") & p1.superficie.isin(SUP)][["estacion", "superficie", "etapa", "n_minutos", "consenso_media",
                                                                "rMAE_mediana", "nMAE_mediana", "R_s_rMAE", "R_s_nMAE"]]
    n["S5"] = _tabla(tr(p), out, "tablaS5_propagacion_por_estacion")
    # S6: quarterly stability (Gc), median over stations
    g = pd.read_csv(os.path.join(f3, f"cierre_{et}", f"F3_G10_trimestral_resumen_{et}.csv"))
    g = g[g.etapa == "Gc"].assign(misma_primera=lambda d: d.primera_trimestre == d.primera_periodo)
    g = g.groupby(["superficie", "trimestre"]).agg(rMAE_mediana=("rMAE_mediana", "median"), spearman_mediana=("spearman_vs_periodo", "median"),
                                                    spearman_min=("spearman_vs_periodo", "min"), misma_primera=("misma_primera", "mean"),
                                                    dias_min=("n_dias", "min")).reset_index()
    n["S6"] = _tabla(g, out, "tablaS6_estabilidad_trimestral")
    # S7: clear sky (A2); read on Gc
    a2 = pd.read_csv(os.path.join(f4, "A2", f"F4_A2_resumen_{et}.csv"))
    n["S7"] = _tabla(a2[a2.etapa == "Gc"], out, "tablaS7_cielo_despejado_Gc", 3)
    # S8: spectral per station (no correction, and AOD source)
    sp = pd.read_csv(os.path.join(f4, "SP1", f"F4_SP1_{et}.csv"))
    sp = sp[sp.variante.isin(["off", "aod_tl"])][["estacion", "superficie", "tecnologia", "variante", "dE_mediana_pct", "rMAE_mediana_base",
                                                   "cociente", "spearman_base", "AOD500_cams13_mediana"]]
    n["S8"] = _tabla(tr(sp), out, "tablaS8_espectral_por_estacion", 3)
    # S9: thermal per station (includes wind terciles)
    t2 = pd.read_csv(os.path.join(f4, "T2", f"F4_T2_{et}.csv")).drop(columns=["primera", "dE_cadena_min_pct", "dE_cadena_max_pct"])
    n["S9"] = _tabla(tr(t2), out, "tablaS9_termico_por_estacion")
    # S10: supplementary tests (Gc), median over stations
    s = os.path.join(f4, "suplementarios")
    i1 = pd.read_csv(os.path.join(s, "I1", f"F4_I1_{et}.csv"))
    i1 = i1[i1.etapa == "Gc"].groupby("superficie").agg(dE_perezd_mediana_pct=("dE_perezd_vs_perez_mediana_pct", "median"),
        dE_perezd_max_abs_pct=("dE_perezd_vs_perez_mediana_pct", lambda x: x.abs().max()), spearman_K40_K40d=("spearman_K40_K40d", "median"),
        spearman_K40_K40d_min=("spearman_K40_K40d", "min"), spearman_K40_K50=("spearman_K40_K50", "median")).reset_index()
    n["S10a"] = _tabla(i1, out, "tablaS10a_I1_perez_driesse", 3)
    i2 = pd.read_csv(os.path.join(s, "I2", f"F4_I2_{et}.csv"))
    i2 = i2[i2.etapa == "Gc"].groupby("superficie")[["sesgo_lj_vs_consenso_K40_mediana_pct", "pos_lj_K50_mediana", "dcons_K50_pct",
                                                      "spearman_K40_K50"]].median().reset_index()
    n["S10b"] = _tabla(i2, out, "tablaS10b_I2_liu_jordan")
    r2 = pd.read_csv(os.path.join(s, "R2", f"F4_R2_{et}.csv"))
    r2 = r2[r2.etapa == "Gc"].groupby("metodo").agg(spearman_mediana=("spearman_base", "median"), spearman_min=("spearman_base", "min"),
                                                     misma_primera=("misma_primera", "mean")).reset_index()
    n["S10c"] = _tabla(r2, out, "tablaS10c_R2_criterios", 3)
    # S11: X-MS
    n["S11"] = _tabla(tr(pd.read_csv(os.path.join(f4, "XMS", f"X_MS_resumen_{et}.csv"))), out, "tablaS11_XMS")
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultados", required=True)
    ap.add_argument("--idioma", choices=["es", "en"], default="es")
    ap.add_argument("--etiqueta", default="v6")
    ap.add_argument("--solo-tablas", action="store_true", help="does not regenerate the figures")
    a = ap.parse_args()
    out = os.path.join(a.resultados, "Paper", a.idioma, "suplementario")
    os.makedirs(out, exist_ok=True)
    if not a.solo_tablas:
        figuras(a.resultados, a.etiqueta, fp.T[a.idioma], out)
        figuras_extra(a.resultados, a.etiqueta, a.idioma, fp.T[a.idioma], out)
    print(tablas(a.resultados, a.etiqueta, out, a.idioma))
    print("done", out)


if __name__ == "__main__":
    main()
