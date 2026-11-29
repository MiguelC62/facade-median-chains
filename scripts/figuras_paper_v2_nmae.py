"""Figures 3, 4, 6 (components) and 7 (stations) of the paper with nMAE and Q_E / Q_R (stage 2 of the response to the
internal review, 9 Nov 2026). Reuses style, palette and texts of figuras_paper_v1.

    python scripts/figuras_paper_v2_nmae.py --resultados <BIPV-Project/03_Results> --salida <folder> [--idioma en|es]

Inputs (v7): Fase3/base_v7/F3_P1_v7.csv, F3_agrupado_mediana_estaciones_v7.csv, Fase3/cierre_v7/F3_O2_por_estacion_v7.csv,
Etapa1_revision/tabla5_por_estacion_v7.csv. Outputs: fig3_propagacion.png, fig4_mapas_nMAE_Gc.png, fig7_componentes.png,
fig8_O2.png (the names used by main.tex, except fig4, which is renamed).
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figuras_paper_v1 as F                                         # noqa: E402
from figuras_paper_v1 import plt, CAT5, MARK, SUP, SEPS, FAMS, TEC1, NOM_SEP, _rejilla   # noqa: E402
from figuras_fase3_v1 import AZUL, INK, INK2, MUTED, GRID, _limpio  # noqa: E402

EXTRA = {"en": {"nmae": "nMAE (median of 10 stations, %)", "rs": "R_s (nMAE ratio between stages)",
                "nmae_gc": "Gc nMAE (%)", "rsgd": "R_s GTI/Dh (nMAE)", "coc": "|ΔE| / inter-chain energy scale",
                "esc1": "relative to the energy bias\nof a typical chain (Q_E)", "esc2": "relative to the energy range\nacross chains (Q_R)",
                "mayor": "effect > scale"},
         "es": {"nmae": "nMAE (mediana de 10 estaciones, %)", "rs": "R_s (cociente de nMAE entre etapas)",
                "nmae_gc": "nMAE de Gc (%)", "rsgd": "R_s GTI/Dh (nMAE)", "coc": "|ΔE| / escala de energía entre cadenas",
                "esc1": "frente al sesgo de energía\nde una cadena típica (Q_E)", "esc2": "frente al rango de energía\nentre cadenas (Q_R)",
                "mayor": "efecto > escala"}}


def fig3(p1, t, out):
    p = p1[p1.ensamble == "K40"].copy()
    p["et"] = np.where(p.etapa.str.startswith("P_"), "P", p.etapa)
    p = p[(p.et != "P") | (p.etapa == p.superficie.map(lambda s: f"P_{TEC1[s]}"))]
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), constrained_layout=True)
    for k, sup in enumerate(SUP):
        x = p[p.superficie == sup]
        v = [x[x.et == e].nMAE_mediana.median() for e in t["etapas"]]
        axs[0].plot(range(4), v, marker=MARK[k], color=CAT5[k], lw=2, ms=7, mec="white", mew=1.2)
        dy = {"vertical_este": 0.3, "vertical_oeste": -0.3}.get(sup, 0)
        axs[0].text(3.12, v[-1] + dy, t["sup"][sup], color=INK2, va="center", fontsize=8)
        rs = [x[x.et == e].R_s_nMAE.median() for e in ["GTI", "Gc", "P"]]
        axs[1].plot(np.arange(3) + (k - 2) * 0.07, rs, MARK[k], color=CAT5[k], ms=7, mec="white", mew=1.2, label=t["sup"][sup])
    axs[0].set_xticks(range(4), t["etapas"]); axs[0].set_xlim(-0.2, 3.9); axs[0].set_ylabel(t["nmae"])
    axs[1].axhline(1, color=MUTED, lw=0.8, ls="--"); axs[1].set_xticks(range(3), t["trans"]); axs[1].set_ylabel(t["rs"])
    axs[1].legend(frameon=False, fontsize=8)
    for ax, l in zip(axs, "ab"):
        ax.grid(axis="y", color=GRID, lw=0.6); _limpio(ax)
        ax.text(-0.12, 1.02, f"({l})", transform=ax.transAxes, fontweight="bold", color=INK)
    fig.savefig(out); plt.close(fig)


def fig4(ag, t, out):
    a = ag[(ag.ensamble == "K40") & (ag.etapa == "Gc")]
    fig, axs, libre = _rejilla((11, 10.5)); libre.axis("off")
    for k, (ax, sup) in enumerate(zip(axs, SUP)):
        g = a[a.superficie == sup].assign(sep=lambda d: d.modelo.str.split("_").str[1], fam=lambda d: d.modelo.str.split("_").str[2])
        M = g.pivot(index="sep", columns="fam", values="nMAE_mediana_est").reindex(index=SEPS, columns=FAMS).to_numpy()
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
        cb = fig.colorbar(im, ax=ax, shrink=0.85); cb.ax.tick_params(labelsize=10.5); cb.set_label("nMAE (%)", fontsize=11)
    fig.savefig(out); plt.close(fig)


def aplicar_fase7(t5, R, et):
    """Evans without the eta_ref cap (Fase7_evans): replaces the rows T1, T2 and SP1 of the per-station table (A2 does not change)."""
    f7 = os.path.join(R, "Fase7_evans", f"R7_componentes_{et}.csv")
    if not os.path.exists(f7):
        return t5
    c7 = pd.read_csv(f7)
    c7 = c7[c7.variante != "base_tope"].copy()
    mapa = {"iam_off": ("T1", "iam_off"), "termico_off": ("T2", "termico_off"), "montaje_alt": ("T2", "montaje_alt"),
            "viento0": ("T2", "viento0"), "espectral_off": ("SP1", "off"), "aod_tl": ("SP1", "aod_tl")}
    c7["exp"] = [mapa[v][0] for v in c7.variante]
    c7["variante"] = [mapa[v][1] for v in c7.variante]
    return pd.concat([t5[~t5.exp.isin(["T1", "T2", "SP1"])],
                      c7[["estacion", "exp", "variante", "superficie", "tecnologia", "QE", "QR"]]], ignore_index=True)


def fig_componentes(tab, t, out, ambas=True):
    """Q_E (filled; bar: min-max over stations) and Q_R (open), per station and then median (without LQ)."""
    from figuras_fase4_v1 import COMP, TECA, TECB
    tab = tab[tab.estacion != "LQ"]
    fig, axs, libre = _rejilla((12, 10.5))
    ys = np.arange(len(COMP))[::-1]
    for k_ax, (ax, sup) in enumerate(zip(axs, SUP)):
        ax.axvspan(1, 60, color="#f1efe8", zorder=0)
        for k, (tm, mk) in enumerate(((TECA, "o"), (TECB, "s")) if ambas else ((TECA, "o"),)):
            for y, (exp, var, _) in zip(ys, COMP):
                var = {"aod_fuente": "aod_tl"}.get(var, var)   # name of the variant in tabla5_por_estacion
                r = tab[(tab.exp == exp) & (tab.variante == var) & (tab.superficie == sup) & (tab.tecnologia == tm[sup])]
                if r.empty:
                    continue
                yy = (y + (0.15 if k == 0 else -0.15)) if ambas else y
                qe, qr = r.QE.to_numpy(), r.QR.to_numpy()
                ax.plot([max(qe.min(), 1e-3), max(qe.max(), 1e-3)], [yy, yy], color=CAT5[k], lw=2.2, alpha=0.45)
                ax.plot(max(np.median(qe), 1e-3), yy, mk, color=CAT5[k], ms=9, mec="white", mew=1.5, zorder=3)
                ax.plot(max(np.median(qr), 1e-3), yy, mk, mfc="white", mec=CAT5[k], ms=8, mew=1.7, zorder=2)
        ax.set_xscale("log"); ax.set_xlim(2e-3, 60); ax.axvline(1, color=MUTED, lw=1, ls="--")
        ax.set_yticks(ys, t["comps"] if k_ax % 3 == 0 else [""] * len(ys), fontsize=11)
        ax.tick_params(axis="x", labelsize=10.5); ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_title(t["sup"][sup], color=INK, fontsize=13); ax.set_xlabel(t["coc"], fontsize=11)
        ax.text(1.15, -0.5, t["mayor"], fontsize=9, color=MUTED); _limpio(ax)
    from matplotlib.lines import Line2D
    h = [Line2D([], [], marker="o", ls="", color=CAT5[0], ms=9, label=t["tecA"])]
    if ambas:
        h.append(Line2D([], [], marker="s", ls="", color=CAT5[1], ms=9, label=t["tecB"]))
    h += [
         Line2D([], [], marker="o", ls="", color=INK, ms=9, label=t["esc1"]),
         Line2D([], [], marker="o", ls="", mfc="white", mec=INK, mew=1.7, ms=8, label=t["esc2"])]
    libre.axis("off"); libre.legend(handles=h, frameon=False, loc="center", fontsize=11, borderaxespad=0)
    fig.savefig(out); plt.close(fig)


def fig9(o2, p1, t, out):
    p = p1[p1.ensamble == "K40"]
    n = p[p.etapa == "Gc"].pivot(index="estacion", columns="superficie", values="nMAE_mediana")
    r = p[p.etapa == "GTI"].pivot(index="estacion", columns="superficie", values="R_s_nMAE")
    o2 = o2.set_index("estacion")
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.9), constrained_layout=True)
    x = o2.fraccion_difusa_energia
    for k, sup in enumerate(SUP):
        axs[0].plot(x, n.loc[x.index, sup], MARK[k], color=CAT5[k], ms=7, mec="white", mew=1.2, label=t["sup"][sup])
        axs[1].plot(x, r.loc[x.index, sup], MARK[k], color=CAT5[k], ms=7, mec="white", mew=1.2)
    xv = x.to_numpy(); orden = np.argsort(xv); xs = xv[orden].copy()
    for j in range(1, len(xs)):
        xs[j] = max(xs[j], xs[j - 1] + 0.0075)
    for ax in axs:
        for j, i in enumerate(orden):
            ax.text(xs[j], 1.01, x.index[i], transform=ax.get_xaxis_transform(), rotation=90, ha="center", va="bottom", fontsize=7, color=MUTED)
            ax.axvline(xv[i], color=GRID, lw=0.5, zorder=0)
    axs[0].set_ylabel(t["nmae_gc"]); axs[1].set_ylabel(t["rsgd"]); axs[1].axhline(1, color=MUTED, lw=0.8, ls="--")
    for ax, l in zip(axs, "ab"):
        ax.set_xlabel(t["difusa"]); ax.grid(color=GRID, lw=0.6); _limpio(ax)
        ax.text(-0.12, 1.1, f"({l})", transform=ax.transAxes, fontweight="bold", color=INK)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, ncol=5, loc="outside lower center", fontsize=8)
    fig.savefig(out); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultados", required=True); ap.add_argument("--salida", required=True)
    ap.add_argument("--idioma", choices=["es", "en"], default="en"); ap.add_argument("--etiqueta", default="v7")
    a = ap.parse_args(); R, et = a.resultados, a.etiqueta
    t = dict(F.T[a.idioma]); t.update(EXTRA[a.idioma])
    os.makedirs(a.salida, exist_ok=True)
    b = os.path.join(R, "Fase3", f"base_{et}")
    p1 = pd.read_csv(os.path.join(b, f"F3_P1_{et}.csv"))
    fig3(p1, t, os.path.join(a.salida, "fig3_propagacion.png"))
    fig4(pd.read_csv(os.path.join(b, f"F3_agrupado_mediana_estaciones_{et}.csv")), t, os.path.join(a.salida, "fig4_mapas_nMAE_Gc.png"))
    t5 = pd.read_csv(os.path.join(R, "Etapa1_revision", f"tabla5_por_estacion_{et}.csv"))
    t5 = aplicar_fase7(t5, R, et)
    fig_componentes(t5, t, os.path.join(a.salida, "fig7_componentes.png"), ambas=False)   # main: mono-Si / CdTe
    fig_componentes(t5, t, os.path.join(a.salida, "figS_componentes_perovskita.png"))      # SM (Fig. S11): the four technologies
    fig9(pd.read_csv(os.path.join(R, "Fase3", f"cierre_{et}", f"F3_O2_por_estacion_{et}.csv")), p1, t, os.path.join(a.salida, "fig8_O2.png"))
    print("done:", a.salida)


if __name__ == "__main__":
    main()
