"""Phase 3 (G9): figures and G4 summary from the tables of analisis_base_fase3_v1.py.

    python scripts/figuras_fase3_v1.py --base <03_Results/Fase3/base> [--etiqueta v1] [--ensambles K40 K32]

Figures (PNG, in <base>/figuras/):
  F3_fig1_mapa_rMAE_<etapa>_<ens>   10 x 4 map (separation x transposition) of rMAE, median over
                                    stations, one panel per surface (own scale per panel)
  F3_fig2_Rs_<ens>                  R_s (rMAE) per stage transition and surface; points = stations
  F3_fig3_rango_posicion_<etapa>_<ens>  position of each chain over stations (min–max, median)
  F3_fig4_G4_<et>                   fraction of stages that meet G4, criterion and same rows
Table: F3_G4_resumen_<et>.csv (per station and surface).
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                        # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
import numpy as np                                     # noqa: E402
import pandas as pd                                    # noqa: E402

SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_sur", "vertical_oeste"]
SUP_T = {"optima_norte": "Techo (óptima N)", "vertical_norte": "Vertical N", "vertical_este": "Vertical E",
         "vertical_sur": "Vertical S", "vertical_oeste": "Vertical O"}
SEPS = ["BRL", "engerer2", "starke1", "starke3", "DIRINDEX", "Paulescu1", "yang4", "yang5", "DISC", "DIRINT"]
FAMS = ["muneer", "perez", "hdkr", "bugler"]
AZUL = LinearSegmentedColormap.from_list("azul", ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
CAT = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
# 9 Dec 2026: text, labels, ticks and axes in black for contrast (were grey #52514e, #898781, #c3c2b7)
INK, INK2, MUTED, GRID = "#0b0b0b", "#0b0b0b", "#0b0b0b", "#e1e0d9"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#0b0b0b", "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.titlecolor": INK,
                     "figure.facecolor": "white", "savefig.dpi": 200})


def _limpio(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def fig_mapa(agr, etapa, ens, out):
    fig, axs = plt.subplots(1, 5, figsize=(15, 4.8), constrained_layout=True)
    etapa_in = etapa
    for ax, sup in zip(axs, SUP):
        etapa = {"P": "P_simono" if sup == "optima_norte" else "P_thinfilm"}.get(etapa_in, etapa_in)
        d = agr[(agr.superficie == sup) & (agr.ensamble == ens) & (agr.etapa == etapa)].set_index("modelo")
        if d.empty:
            ax.set_visible(False)
            continue
        seps = [s for s in SEPS if any(m.split("_")[1] == s for m in d.index)]
        suf = "_" + d.index[0].split("_", 3)[3] if etapa.startswith("P_") else ""
        M = np.array([[d.loc[f"{etapa.split('_')[0]}_{s}_{f}{suf}", "rMAE_mediana_est"] for f in FAMS] for s in seps])
        im = ax.imshow(M, cmap=AZUL, aspect="auto")
        vmin, vmax = M.min(), M.max()
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                claro = (M[i, j] - vmin) / (vmax - vmin + 1e-12) < 0.55
                ax.text(j, i, f"{M[i, j]:.2f}" if vmax < 10 else f"{M[i, j]:.1f}", ha="center", va="center",
                        fontsize=7.5, color=INK if claro else "white")
        ax.set_xticks(range(4), FAMS, rotation=30)
        ax.set_yticks(range(len(seps)), seps if sup == SUP[0] else [""] * len(seps))
        ax.set_title(SUP_T[sup])
        ax.tick_params(length=0)
        for s in ax.spines.values():
            s.set_visible(False)
        fig.colorbar(im, ax=ax, shrink=0.8, label="rMAE (%)")
    etiqueta = "P (techo: simono; verticales: thinfilm)" if etapa_in == "P" else etapa_in
    fig.suptitle(f"{etiqueta}, {ens}: rMAE contra el consenso (mediana entre las 10 estaciones)", color=INK)
    fig.savefig(out)
    plt.close(fig)


def fig_rs(p1, ens, out):
    d = p1[(p1.ensamble == ens) & p1.R_s_rMAE.notna()].copy()
    d["trans"] = d.etapa.where(~d.etapa.str.startswith("P_"), "P") + "/" + d.etapa_previa
    trans = ["GTI/Dh", "Gc/GTI", "P/Gc"]
    fig, ax = plt.subplots(figsize=(11, 4.6), constrained_layout=True)
    ancho = 0.25
    for k, t in enumerate(trans):
        for i, sup in enumerate(SUP):
            v = d[(d.trans == t) & (d.superficie == sup)]["R_s_rMAE"].to_numpy()
            x = i + (k - 1) * ancho
            jit = np.linspace(-0.06, 0.06, len(v)) if len(v) > 1 else [0]
            ax.scatter(x + np.asarray(jit), v, s=12, color=CAT[k], alpha=0.55, linewidths=0)
            ax.plot([x - 0.09, x + 0.09], [np.median(v)] * 2, color=CAT[k], lw=2.5,
                    label=t if i == 0 else None)
    ax.axhline(1, color=MUTED, lw=1, ls="--")
    ax.set_yscale("log")
    ax.set_xticks(range(5), [SUP_T[s] for s in SUP])
    ax.set_ylabel("R_s = rMAE(etapa) / rMAE(etapa previa)")
    ax.grid(axis="y", color=GRID, lw=0.6)
    _limpio(ax)
    ax.legend(frameon=False, ncol=3, loc="upper left")
    ax.set_title(f"P1, {ens}: propagación de la discrepancia (puntos = estaciones; P con las 2 tecnologías; barra = mediana)")
    fig.savefig(out)
    plt.close(fig)


def fig_rango(met, etapa, ens, out):
    fig, axs = plt.subplots(1, 5, figsize=(17, 9), constrained_layout=True, sharex=True)
    for ax, sup in zip(axs, SUP):
        d = met[(met.superficie == sup) & (met.ensamble == ens) & (met.etapa == etapa)]
        if d.empty:
            ax.set_visible(False)
            continue
        g = d.groupby("modelo")["ranking"].agg(["min", "median", "max",
                                                 lambda s: s.quantile(.25), lambda s: s.quantile(.75)])
        g.columns = ["min", "med", "max", "q1", "q3"]
        g = g.sort_values(["med", "q1"], ascending=False)
        y = np.arange(len(g))
        ax.hlines(y, g["min"], g["max"], color="#9ec5f4", lw=1.2)
        ax.hlines(y, g["q1"], g["q3"], color="#2a78d6", lw=3)
        ax.scatter(g["med"], y, s=14, color="#0d366b", zorder=3)
        ax.set_yticks(y, [m.split("_", 1)[1] for m in g.index], fontsize=6.5)
        ax.set_title(SUP_T[sup])
        ax.set_xlabel("posición (1 = mayor acuerdo con el consenso)")
        ax.grid(axis="x", color=GRID, lw=0.6)
        _limpio(ax)
    fig.suptitle(f"{etapa}, {ens}: posición de cada cadena en las 10 estaciones "
                 f"(línea fina = mín–máx, gruesa = p25–p75, punto = mediana)", color=INK)
    fig.savefig(out)
    plt.close(fig)


def resumen_g4(g4, out_csv, out_png):
    g = g4[~g4.etapa.str.startswith("Dh")]
    r = (g.groupby(["estacion", "superficie", "comparacion"])
         .agg(etapas=("cumple", "size"), cumplen=("cumple", "sum"),
              spearman_min=("spearman_32", "min"), top5_min=("top5_comunes", "min"),
              cambio_rel_rMAE_max=("cambio_rel_rMAE", "max"),
              cobertura_b_sobre_K40=("n_minutos_b", "first"), n_K40=("n_minutos_K40", "first"))
         .reset_index())
    r["cobertura_b_sobre_K40"] = r["cobertura_b_sobre_K40"] / r.pop("n_K40")
    r.to_csv(out_csv, index=False)
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.6), constrained_layout=True)
    for ax, (comp, tit) in zip(axs, (("G4_criterio", "Criterio G4: K32 con sus filas"),
                                     ("diagnostico_mismas_filas_K40", "Diagnóstico: K32 en las filas de K40"))):
        x = r[r.comparacion == comp].pivot(index="estacion", columns="superficie", values="cumplen")
        n = r[r.comparacion == comp].pivot(index="estacion", columns="superficie", values="etapas")
        f = (x / n)[SUP]
        im = ax.imshow(f.to_numpy(), cmap=AZUL, vmin=0, vmax=1, aspect="auto")
        for i in range(f.shape[0]):
            for j in range(f.shape[1]):
                ax.text(j, i, f"{int(x[SUP].iloc[i, j])}/{int(n[SUP].iloc[i, j])}", ha="center", va="center",
                        fontsize=8, color=INK if f.iloc[i, j] < 0.55 else "white")
        ax.set_xticks(range(5), [SUP_T[s] for s in SUP], rotation=25)
        ax.set_yticks(range(len(f)), f.index)
        ax.set_title(tit)
        ax.tick_params(length=0)
        for s in ax.spines.values():
            s.set_visible(False)
    fig.colorbar(im, ax=axs, shrink=0.8, label="fracción de etapas (GTI, Gc, P×2) que cumplen")
    fig.savefig(out_png)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True)
    ap.add_argument("--etiqueta", default="v4")
    ap.add_argument("--ensambles", nargs="+", default=["K40", "K32"])
    a = ap.parse_args()
    et = a.etiqueta
    fdir = os.path.join(a.base, "figuras")
    os.makedirs(fdir, exist_ok=True)
    agr = pd.read_csv(os.path.join(a.base, f"F3_agrupado_mediana_estaciones_{et}.csv"))
    p1 = pd.read_csv(os.path.join(a.base, f"F3_P1_{et}.csv"))
    met = pd.read_csv(os.path.join(a.base, f"F3_metricas_ranking_{et}.csv"))
    for ens in a.ensambles:
        for etapa in ("Gc", "P"):
            fig_mapa(agr, etapa, ens, os.path.join(fdir, f"F3_fig1_mapa_rMAE_{etapa}_{ens}_{et}.png"))
        fig_rs(p1, ens, os.path.join(fdir, f"F3_fig2_Rs_{ens}_{et}.png"))
        fig_rango(met, "Gc", ens, os.path.join(fdir, f"F3_fig3_rango_posicion_Gc_{ens}_{et}.png"))
    g4f = os.path.join(a.base, f"F3_G4_K40_vs_K32_{et}.csv")
    if os.path.exists(g4f):
        resumen_g4(pd.read_csv(g4f), os.path.join(a.base, f"F3_G4_resumen_{et}.csv"),
                   os.path.join(fdir, f"F3_fig4_G4_{et}.png"))
    print("figures in", fdir)


if __name__ == "__main__":
    main()
