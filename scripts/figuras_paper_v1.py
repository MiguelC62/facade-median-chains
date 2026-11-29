"""Figures 3–8 (and figS_O1) and tables 1, 4 and 5 of the paper, base v4, K40, median over stations.

    python scripts/figuras_paper_v1.py --resultados <BIPV-Project/03_Results> [--idioma es|en] [--etiqueta v4]

Outputs in <resultados>/Paper/<idioma>/: fig3_propagacion, fig4_mapas_S1, fig5_S1, fig6_ranking, fig7_O1,
fig8_componentes, fig9_O2 (.png, 300 dpi, no inner title: the caption goes in the text) and tabla1_estaciones,
tabla4_superficies, tabla5_componentes (.csv and .md). Figures 1 (map) and 2 (diagram) are in another script.
Style and palette: figuras_fase3_v1 (validated categorical: blue, orange, aqua, yellow, magenta; direct labels).
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                        # noqa: E402
import numpy as np                                     # noqa: E402
import pandas as pd                                    # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figuras_fase3_v1 import AZUL, INK, INK2, MUTED, GRID, _limpio   # noqa: E402

CAT5 = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]
MARK = ["o", "s", "D", "^", "v"]
SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_oeste", "vertical_sur"]
SEPS = ["BRL", "engerer2", "starke1", "starke3", "yang4", "yang5", "DIRINDEX", "Paulescu1", "DISC", "DIRINT"]
FAMS = ["muneer", "perez", "hdkr", "bugler"]
TEC1 = {"optima_norte": "simono"}
TEC1.update({s: "thinfilm" for s in SUP[1:]})
plt.rcParams.update({"savefig.dpi": 300, "font.size": 9})

T = {
    "es": {"sup": {"optima_norte": "Techo (óptima N)", "vertical_norte": "Fachada N", "vertical_este": "Fachada E",
                   "vertical_oeste": "Fachada O", "vertical_sur": "Fachada S"},
           "etapas": ["Dh", "GTI", "Gc", "P"], "rmae": "rMAE (mediana de 10 estaciones, %)",
           "rs": "R_s (cociente de rMAE entre etapas)", "trans": ["GTI/Dh", "Gc/GTI", "P/Gc"],
           "comp": {"separacion": "Separación", "transposicion": "Transposición", "interaccion": "Interacción"},
           "frac": "Fracción de la dispersión entre cadenas (Gc)", "pos": "Posición (mediana de 10 estaciones; barra: mín.–máx.)",
           "cons": "Irradiancia efectiva media del consenso, Gc (W m⁻²)", "rmae_gc": "rMAE de Gc (%)",
           "rsgd": "R_s GTI/Dh", "difusa": "Fracción difusa (ponderada por energía)",
           "comps": ["IAM (sin IAM)", "Montaje alternativo", "Térmico OFF (Tc = 25 °C)", "Viento 0 m/s",
                     "Espectral OFF", "AOD CAMS vs TL invertida", "Cielo despejado: TL climatológica",
                     "Cielo despejado: TL ajustada"],
           "coc": "|ΔE| / dispersión entre cadenas", "tecA": "Si mono (techo) / CdTe (fachadas)",
           "tecB": "tándem (techo) / perovskita (fachadas)", "mayor": "efecto > dispersión",
           "esc1": "frente a la discrepancia\nminuto a minuto (rMAE)", "esc2": "frente al sesgo de energía\nde una cadena típica",
           "fams": {"muneer": "Muneer", "perez": "Perez", "hdkr": "HDKR", "bugler": "Bugler"}},
    "en": {"sup": {"optima_norte": "Roof (optimal N)", "vertical_norte": "Façade N", "vertical_este": "Façade E",
                   "vertical_oeste": "Façade W", "vertical_sur": "Façade S"},
           "etapas": ["Dh", "GTI", "Gc", "P"], "rmae": "rMAE (median of 10 stations, %)",
           "rs": "R_s (rMAE ratio between stages)", "trans": ["GTI/Dh", "Gc/GTI", "P/Gc"],
           "comp": {"separacion": "Separation", "transposicion": "Transposition", "interaccion": "Interaction"},
           "frac": "Share of inter-chain spread (Gc)", "pos": "Rank (median of 10 stations; bar: min–max)",
           "cons": "Mean consensus effective irradiance, Gc (W m⁻²)", "rmae_gc": "Gc rMAE (%)",
           "rsgd": "R_s GTI/Dh", "difusa": "Diffuse fraction (energy-weighted)",
           "comps": ["IAM (off)", "Alternative mounting", "Thermal off (Tc = 25 °C)", "Wind 0 m/s",
                     "Spectral off", "CAMS AOD vs inverted TL", "Clear sky: climatological TL",
                     "Clear sky: adjusted TL"],
           "coc": "|ΔE| / inter-chain spread", "tecA": "mono-Si (roof) / CdTe (façades)",
           "tecB": "tandem (roof) / perovskite (façades)", "mayor": "effect > spread",
           "esc1": "relative to the minute-by-minute\ndeviation (rMAE)", "esc2": "relative to the energy bias\nof a typical chain",
           "fams": {"muneer": "Muneer", "perez": "Perez", "hdkr": "HDKR", "bugler": "Bugler"}},
}


# --- v2 (13 Oct 2026, author's comments): model names as in the text and grid of 2 x 3 panels
#     with larger font in the five-surface figures (4, 5 -> supplement, 6 and 7).
NOM_SEP = {s.lower(): (s[0].upper() + s[1:] if s.islower() else s) for s in SEPS}   # engerer2 -> Engerer2; BRL, DIRINDEX unchanged
NOM_FAM = {"muneer": "Muneer", "perez": "Perez", "hdkr": "HDKR", "bugler": "Bugler"}


def nombre_cadena(modelo):
    """'Gc_yang5_hdkr' -> 'Yang5_HDKR' (notation of the text)."""
    p = modelo.split("_")
    if p[0] in ("Gc", "GTI", "P", "Dh"):
        p = p[1:]
    return "_".join([NOM_SEP.get(p[0].lower(), p[0])] + [NOM_FAM.get(q.lower(), q) for q in p[1:]])


def _rejilla(figsize, **kw):
    """Five panels in 2 x 3; the sixth is left free (legend or colour bar). Returns fig, [5 axes], free axis."""
    fig, axs = plt.subplots(2, 3, figsize=figsize, constrained_layout=True, **kw)
    axs = axs.ravel()
    return fig, list(axs[:5]), axs[5]


def fig3(p1, t, out):
    p = p1[p1.ensamble == "K40"].copy()
    p["et"] = np.where(p.etapa.str.startswith("P_"), "P", p.etapa)
    p = p[(p.et != "P") | (p.etapa == p.superficie.map(lambda s: f"P_{TEC1[s]}"))]
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), constrained_layout=True)
    for k, sup in enumerate(SUP):
        x = p[p.superficie == sup]
        v = [x[x.et == e].rMAE_mediana.median() for e in t["etapas"]]
        axs[0].plot(range(4), v, marker=MARK[k], color=CAT5[k], lw=2, ms=7, mec="white", mew=1.2)
        dy = {"vertical_este": 0.35, "vertical_oeste": -0.35}.get(sup, 0)
        axs[0].text(3.12, v[-1] + dy, t["sup"][sup], color=INK2, va="center", fontsize=8)
        rs = [x[x.et == e].R_s_rMAE.median() for e in ["GTI", "Gc", "P"]]
        axs[1].plot(np.arange(3) + (k - 2) * 0.07, rs, MARK[k], color=CAT5[k], ms=7, mec="white", mew=1.2,
                    label=t["sup"][sup])
    axs[0].set_xticks(range(4), t["etapas"])
    axs[0].set_xlim(-0.2, 3.9)
    axs[0].set_ylabel(t["rmae"])
    axs[1].axhline(1, color=MUTED, lw=0.8, ls="--")
    axs[1].set_xticks(range(3), t["trans"])
    axs[1].set_ylabel(t["rs"])
    axs[1].legend(frameon=False, fontsize=8)
    for ax, l in zip(axs, "ab"):
        ax.grid(axis="y", color=GRID, lw=0.6)
        _limpio(ax)
        ax.text(-0.12, 1.02, f"({l})", transform=ax.transAxes, fontweight="bold", color=INK)
    fig.savefig(out)
    plt.close(fig)


def fig4(ag, t, out):
    a = ag[(ag.ensamble == "K40") & (ag.etapa == "Gc")]
    fig, axs, libre = _rejilla((11, 10.5))
    libre.axis("off")
    for k, (ax, sup) in enumerate(zip(axs, SUP)):
        g = a[a.superficie == sup].assign(sep=lambda d: d.modelo.str.split("_").str[1],
                                          fam=lambda d: d.modelo.str.split("_").str[2])
        M = g.pivot(index="sep", columns="fam", values="rMAE_mediana_est").reindex(index=SEPS, columns=FAMS).to_numpy()
        lo, hi = np.nanmin(M), np.nanmax(M)
        im = ax.imshow(M, cmap=AZUL, aspect="auto", vmin=lo, vmax=hi)
        for i in range(10):
            for j in range(4):
                f = (M[i, j] - lo) / (hi - lo + 1e-12)
                ax.text(j, i, f"{M[i, j]:.1f}", ha="center", va="center", fontsize=11.5, color=INK if f < 0.55 else "white")
        ax.set_xticks(range(4), [t["fams"][f] for f in FAMS], fontsize=11.5)
        ax.set_yticks(range(10), [NOM_SEP[s.lower()] for s in SEPS] if k % 3 == 0 else [""] * 10, fontsize=11.5)
        ax.tick_params(length=0)
        for s in ax.spines.values():
            s.set_visible(False)
        ax.set_title(t["sup"][sup], color=INK, fontsize=13)
        cb = fig.colorbar(im, ax=ax, shrink=0.85)
        cb.ax.tick_params(labelsize=10.5)
        cb.set_label("rMAE (%)", fontsize=11)
    fig.savefig(out)
    plt.close(fig)


def panel_s1(ax, s1, t, ens="K40", leyenda=True):
    d = s1[(s1.ensamble == ens) & (s1.etapa == "Gc") & s1.metodo.str.startswith("b")
           & s1.componente.isin(["separacion", "transposicion", "interaccion"])]
    g = d.groupby(["superficie", "componente"]).fraccion.median().unstack().reindex(SUP)
    base = np.zeros(5)
    cols = {"separacion": CAT5[0], "transposicion": CAT5[1], "interaccion": "#898781"}
    for c in ["separacion", "transposicion", "interaccion"]:
        v = g[c].to_numpy()
        ax.bar(range(5), v, 0.6, bottom=base, color=cols[c], edgecolor="white", lw=2, label=t["comp"][c])
        for i in range(5):
            if v[i] > 0.08:
                ax.text(i, base[i] + v[i] / 2, f"{100 * v[i]:.0f} %", ha="center", va="center", color="white", fontsize=10)
        base += v
    ax.set_xticks(range(5), [t["sup"][s].replace(" (", "\n(") for s in SUP], fontsize=10)
    ax.set_ylabel(t["frac"], fontsize=10.5)
    ax.set_ylim(0, 1.02)
    if leyenda:
        ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.16), fontsize=10)
    _limpio(ax)


def fig5(s1, t, out):
    """No longer in the article (moved to the supplement as Fig. S4, with K40 and K32); kept for the supplement."""
    fig, ax = plt.subplots(figsize=(7.5, 3.8), constrained_layout=True)
    panel_s1(ax, s1, t)
    fig.savefig(out)
    plt.close(fig)


def fig6(m, t, out, n=12):
    d = m[(m.ensamble == "K40") & (m.etapa == "Gc")]
    fig, axs, libre = _rejilla((11, 9.5), sharex=True)
    libre.axis("off")
    for k, (ax, sup) in enumerate(zip(axs, SUP)):
        g = d[d.superficie == sup].groupby("modelo").ranking.agg(["median", "min", "max"]).sort_values("median").head(n)
        y = np.arange(len(g))[::-1]
        ax.hlines(y, g["min"], g["max"], color="#86b6ef", lw=3)
        ax.plot(g["median"], y, "o", color=CAT5[0], ms=8, mec="white", mew=1.2)
        ax.set_yticks(y, [nombre_cadena(x) for x in g.index], fontsize=11)
        ax.set_xlim(0.5, 40.5)
        ax.tick_params(axis="x", labelsize=11, labelbottom=True)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_title(t["sup"][sup], color=INK, fontsize=13)
        _limpio(ax)
    fig.supxlabel(t["pos"], fontsize=12, color=INK2)
    fig.savefig(out)
    plt.close(fig)


def fig7(o1, t, out):
    o = o1.set_index("superficie").reindex(SUP)
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.6), constrained_layout=True)
    for ax, col, lab, fmt in zip(axs, ["consenso_media_Gc", "rMAE_Gc", "R_s_GTI/Dh"], [t["cons"], t["rmae_gc"], t["rsgd"]],
                                 ["{:.0f}", "{:.1f}", "{:.2f}"]):
        v = o[col].to_numpy()
        ax.bar(range(5), v, 0.6, color=CAT5[0], edgecolor="white", lw=2)
        for i in range(5):
            ax.text(i, v[i], fmt.format(v[i]), ha="center", va="bottom", fontsize=8, color=INK2)
        ax.set_xticks(range(5), [t["sup"][s].replace(" (", "\n(") for s in SUP], fontsize=8)
        ax.set_ylabel(lab, fontsize=8.5)
        _limpio(ax)
    for ax, l in zip(axs, "abc"):
        ax.text(-0.15, 1.02, f"({l})", transform=ax.transAxes, fontweight="bold", color=INK)
    fig.savefig(out)
    plt.close(fig)


def sesgo_energia(R, et):
    """Energy scale: bias of the period energy of P relative to the consensus, K40.
    Per station, surface and technology: median over chains of |nMBE| (typical chain) and range (max - min) of nMBE;
    then median of the nine stations without LQ, as for the ratio Q."""
    m = pd.read_csv(os.path.join(R, "Fase3", f"base_{et}", f"F3_metricas_ranking_{et}.csv"),
                    usecols=["estacion", "superficie", "ensamble", "etapa", "nMBE"])
    m = m[(m.ensamble == "K40") & m.etapa.str.startswith("P_") & (m.estacion != "LQ")]
    g = (m.groupby(["superficie", "etapa", "estacion"]).nMBE
         .agg(sesgo_energia=lambda x: x.abs().median(), rango_energia=lambda x: x.max() - x.min())
         .groupby(["superficie", "etapa"]).median().reset_index())
    g["tecnologia"] = g.etapa.str.replace("P_", "", regex=False)
    return g.drop(columns="etapa")


def fig8(tab, t, out):
    from figuras_fase4_v1 import COMP, TECA, TECB
    fig, axs, libre = _rejilla((12, 10.5))
    ys = np.arange(len(COMP))[::-1]
    for k_ax, (ax, sup) in enumerate(zip(axs, SUP)):
        ax.axvspan(1, 40, color="#f1efe8", zorder=0)
        for k, (tm, mk) in enumerate(((TECA, "o"), (TECB, "s"))):
            for y, (exp, var, _) in zip(ys, COMP):
                r = tab[(tab.exp == exp) & (tab.variante == var) & (tab.superficie == sup) & (tab.tecnologia == tm[sup])]
                if r.empty:
                    continue
                r = r.iloc[0]
                yy = y + (0.15 if k == 0 else -0.15)
                ax.plot([max(r.coc_min, 1e-3), max(r.coc_max, 1e-3)], [yy, yy], color=CAT5[k], lw=2.2, alpha=0.45)
                ax.plot(max(r.cociente, 1e-3), yy, mk, color=CAT5[k], ms=9, mec="white", mew=1.5, zorder=3)
                if "sesgo_energia" in tab.columns and r.sesgo_energia > 0:   # second scale: |dE| / typical energy bias
                    ax.plot(max(abs(r.dE) / r.sesgo_energia, 1e-3), yy, mk, mfc="white", mec=CAT5[k], ms=8, mew=1.7, zorder=2)
        ax.set_xscale("log")
        ax.set_xlim(2e-3, 30)
        ax.axvline(1, color=MUTED, lw=1, ls="--")
        ax.set_yticks(ys, t["comps"] if k_ax % 3 == 0 else [""] * len(ys), fontsize=11)
        ax.tick_params(axis="x", labelsize=10.5)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_title(t["sup"][sup], color=INK, fontsize=13)
        ax.set_xlabel(t["coc"], fontsize=11)
        ax.text(1.15, -0.5, t["mayor"], fontsize=9, color=MUTED)
        _limpio(ax)
    from matplotlib.lines import Line2D
    h = [Line2D([], [], marker="o", ls="", color=CAT5[0], ms=9, label=t["tecA"]),
         Line2D([], [], marker="s", ls="", color=CAT5[1], ms=9, label=t["tecB"]),
         Line2D([], [], marker="o", ls="", color=INK, ms=9, label=t["esc1"]),
         Line2D([], [], marker="o", ls="", mfc="white", mec=INK, mew=1.7, ms=8, label=t["esc2"])]
    libre.axis("off")
    libre.legend(handles=h, frameon=False, loc="center", fontsize=11, borderaxespad=0)
    fig.savefig(out)
    plt.close(fig)


def fig9(o2, t, out):
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.9), constrained_layout=True)
    x = o2.fraccion_difusa_energia.to_numpy()
    for k, sup in enumerate(SUP):
        axs[0].plot(x, o2[f"rMAE_Gc_{sup}"], MARK[k], color=CAT5[k], ms=7, mec="white", mew=1.2, label=t["sup"][sup])
        axs[1].plot(x, o2[f"R_s_GTI_Dh_{sup}"], MARK[k], color=CAT5[k], ms=7, mec="white", mew=1.2)
    orden = np.argsort(x)
    xs = x[orden].copy()
    for j in range(1, len(xs)):                       # separates labels that are very close
        xs[j] = max(xs[j], xs[j - 1] + 0.0075)
    for ax in axs:
        for j, i in enumerate(orden):
            ax.text(xs[j], 1.01, o2.estacion.iloc[i], transform=ax.get_xaxis_transform(), rotation=90,
                    ha="center", va="bottom", fontsize=7, color=MUTED)
            ax.axvline(x[i], color=GRID, lw=0.5, zorder=0)
    axs[0].set_ylabel(t["rmae_gc"])
    axs[1].set_ylabel(t["rsgd"])
    axs[1].axhline(1, color=MUTED, lw=0.8, ls="--")
    for ax, l in zip(axs, "ab"):
        ax.set_xlabel(t["difusa"])
        ax.grid(color=GRID, lw=0.6)
        _limpio(ax)
        ax.text(-0.12, 1.1, f"({l})", transform=ax.transAxes, fontweight="bold", color=INK)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, ncol=5, loc="outside lower center", fontsize=8)
    fig.savefig(out)
    plt.close(fig)


def _md(df, f):
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for r in df.itertuples(index=False):
        lines.append("| " + " | ".join(str(v) for v in r) + " |")
    open(f, "w", encoding="utf-8").write("\n".join(lines) + "\n")


def tablas(R, et, idioma, out):
    o3 = pd.read_csv(os.path.join(R, "O3", f"O3_resumen_estaciones_{et}.csv"))
    # Single descriptor of the diffuse fraction: energy-weighted, the same as in Fig. 9 and Results 4.5.
    o2 = pd.read_csv(os.path.join(R, "Fase3", f"cierre_{et}", f"F3_O2_por_estacion_{et}.csv"))
    fd_e = o3.estacion.map(o2.set_index("estacion").fraccion_difusa_energia)
    t1 = pd.DataFrame({"Estación" if idioma == "es" else "Station": o3.estacion,
                       "Lat (°)": o3.latitud.round(2), "Lon (°)": o3.longitud.round(2), "Alt (m)": o3.elevacion,
                       "Período" if idioma == "es" else "Period": o3.desde_utc.str[:7] + " – " + o3.hasta_utc.str[:7],
                       "Días" if idioma == "es" else "Days": o3.dias_con_datos,
                       "Horas acept. (%)" if idioma == "es" else "Accepted h (%)": o3.pct_horas_aceptadas.round(1),
                       "Min. elegibles" if idioma == "es" else "Eligible min": o3.minutos_elegibles,
                       "kt medio" if idioma == "es" else "Mean kt": o3.kt_medio.round(2),
                       "Fr. difusa" if idioma == "es" else "Diffuse fr.": fd_e.round(2)})
    o1 = pd.read_csv(os.path.join(R, "Fase3", f"cierre_{et}", f"F3_O1_por_orientacion_{et}.csv")).set_index("superficie").reindex(SUP)
    t4 = o1[["consenso_media_Gc", "rMAE_Dh", "rMAE_GTI", "rMAE_Gc", "rMAE_P", "R_s_GTI/Dh", "R_s_Gc/GTI", "R_s_P/Gc",
             "S1_separacion", "S1_transposicion", "S1_interaccion", "R1_spearman_Dh-Gc", "R1_spearman_Gc-P"]].round(2).reset_index()
    # N1: the GTI/Dh attenuation depends on the normalization on E and W; added
    # nMAE (mean of the consensus), R_s with nMAE and absolute MAE (W m-2). K40; median over chains and over stations.
    b = os.path.join(R, "Fase3", f"base_{et}")
    p1 = pd.read_csv(os.path.join(b, f"F3_P1_{et}.csv"))
    p1 = p1[p1.ensamble == "K40"]
    med = lambda e, c: p1[p1.etapa == e].groupby("superficie")[c].median().reindex(SUP).to_numpy()
    mt = pd.read_csv(os.path.join(b, f"F3_metricas_ranking_{et}.csv"), usecols=["estacion", "superficie", "ensamble", "etapa", "MAE"])
    mt = mt[mt.ensamble == "K40"]
    mae = lambda e: (mt[mt.etapa == e].groupby(["superficie", "estacion"]).MAE.median()
                     .groupby("superficie").median().reindex(SUP).to_numpy())
    extra = pd.DataFrame({"nMAE_Dh": med("Dh", "nMAE_mediana"), "nMAE_GTI": med("GTI", "nMAE_mediana"),
                          "nMAE_Gc": med("Gc", "nMAE_mediana"), "R_s_nMAE_GTI/Dh": med("GTI", "R_s_nMAE"),
                          "MAE_Dh_Wm2": mae("Dh"), "MAE_GTI_Wm2": mae("GTI"), "MAE_Gc_Wm2": mae("Gc")}).round(2)
    t4 = pd.concat([t4, extra], axis=1)
    t5 = pd.read_csv(os.path.join(R, f"Fase4_{et}", "figuras", f"F4_tabla_cociente_{et}.csv"))
    t5 = t5.merge(sesgo_energia(R, et), on=["superficie", "tecnologia"], how="left")
    t5["cociente_energia"] = (t5.dE.abs() / t5.sesgo_energia).round(2)
    t5[["sesgo_energia", "rango_energia"]] = t5[["sesgo_energia", "rango_energia"]].round(2)
    t5 = t5.assign(dE=lambda d: d.dE.round(2).astype(str) + " [" + d.dE_min.round(1).astype(str) + "; " + d.dE_max.round(1).astype(str) + "]",
                   cociente=lambda d: d.cociente.round(2))[["exp", "variante", "superficie", "tecnologia", "dE", "rMAE", "cociente", "sesgo_energia", "rango_energia", "cociente_energia"]]
    t5["rMAE"] = t5.rMAE.round(2)
    for n, df in (("tabla1_estaciones", t1), ("tabla4_superficies", t4), ("tabla5_componentes", t5)):
        df.to_csv(os.path.join(out, n + ".csv"), index=False)
        _md(df, os.path.join(out, n + ".md"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultados", required=True)
    ap.add_argument("--idioma", choices=["es", "en"], default="es")
    ap.add_argument("--etiqueta", default="v4")
    a = ap.parse_args()
    R, et, t = a.resultados, a.etiqueta, T[a.idioma]
    out = os.path.join(R, "Paper", a.idioma)
    os.makedirs(out, exist_ok=True)
    b = os.path.join(R, "Fase3", f"base_{et}")
    fig3(pd.read_csv(os.path.join(b, f"F3_P1_{et}.csv")), t, os.path.join(out, "fig3_propagacion.png"))
    fig4(pd.read_csv(os.path.join(b, f"F3_agrupado_mediana_estaciones_{et}.csv")), t, os.path.join(out, "fig4_mapas_rMAE_Gc.png"))
    fig5(pd.read_csv(os.path.join(b, f"F3_S1_{et}.csv")), t, os.path.join(out, "fig5_S1.png"))
    fig6(pd.read_csv(os.path.join(b, f"F3_metricas_ranking_{et}.csv")), t, os.path.join(out, "fig6_ranking.png"))
    fig7(pd.read_csv(os.path.join(R, "Fase3", f"cierre_{et}", f"F3_O1_por_orientacion_{et}.csv")), t, os.path.join(out, "figS_O1.png"))
    fig8(pd.read_csv(os.path.join(R, f"Fase4_{et}", "figuras", f"F4_tabla_cociente_{et}.csv")).merge(sesgo_energia(R, et), on=["superficie", "tecnologia"], how="left"), t, os.path.join(out, "fig7_componentes.png"))
    fig9(pd.read_csv(os.path.join(R, "Fase3", f"cierre_{et}", f"F3_O2_por_estacion_{et}.csv")), t, os.path.join(out, "fig8_O2.png"))
    tablas(R, et, a.idioma, out)
    print("done", out)


if __name__ == "__main__":
    main()
