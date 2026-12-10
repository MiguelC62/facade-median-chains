"""Figs. 3, 6 and 7 of the paper, v4 (9 Dec 2026): as figuras_paper_v3_orientacion.py (same data and layout), with the
stage and ratio labels typeset with subscripts (D_h, G_c, R_s) instead of plain text, after a co-author comment.

    python scripts/figuras_paper_v4_subindices.py --resultados <BIPV-Project/03_Results> --salida <folder>

Outputs: fig3_propagacion_v4.png (Fig. 3), fig6_ranking_v4.png (Fig. 6), fig8_O2_v4.png (Fig. 7).
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figuras_paper_v1 as F                                         # noqa: E402
import figuras_paper_v2_nmae as V2                                   # noqa: E402
from figuras_paper_v1 import plt, CAT5, MARK, SUP, TEC1             # noqa: E402
from figuras_fase3_v1 import INK, INK2, MUTED, GRID, _limpio         # noqa: E402
from figuras_paper_v3_orientacion import SUP_EN                     # noqa: E402

ETAPAS = ["Dh", "GTI", "Gc", "P"]
LAB_ETAPAS = [r"$D_\mathrm{h}$", "GTI", r"$G_\mathrm{c}$", r"$P$"]
LAB_TRANS = [r"GTI/$D_\mathrm{h}$", r"$G_\mathrm{c}$/GTI", r"$P/G_\mathrm{c}$"]
LAB_RS = r"$R_\mathrm{s}$ (nMAE ratio between stages)"
LAB_NMAE = "nMAE (median of 10 stations, %)"
LAB_NMAE_GC = r"nMAE of $G_\mathrm{c}$ (%)"
LAB_RSGD = r"$R_\mathrm{s}$ GTI/$D_\mathrm{h}$ (nMAE)"


def fig3(p1, out):
    p = p1[p1.ensamble == "K40"].copy()
    p["et"] = np.where(p.etapa.str.startswith("P_"), "P", p.etapa)
    p = p[(p.et != "P") | (p.etapa == p.superficie.map(lambda s: f"P_{TEC1[s]}"))]
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), constrained_layout=True)
    for k, sup in enumerate(SUP):
        x = p[p.superficie == sup]
        v = [x[x.et == e].nMAE_mediana.median() for e in ETAPAS]
        axs[0].plot(range(4), v, marker=MARK[k], color=CAT5[k], lw=2, ms=7, mec="white", mew=1.2)
        dy = {"vertical_este": 0.3, "vertical_oeste": -0.3}.get(sup, 0)
        axs[0].text(3.12, v[-1] + dy, SUP_EN[sup], color=INK2, va="center", fontsize=8)
        rs = [x[x.et == e].R_s_nMAE.median() for e in ["GTI", "Gc", "P"]]
        axs[1].plot(np.arange(3) + (k - 2) * 0.07, rs, MARK[k], color=CAT5[k], ms=7, mec="white", mew=1.2, label=SUP_EN[sup])
    axs[0].set_xticks(range(4), LAB_ETAPAS); axs[0].set_xlim(-0.2, 3.9); axs[0].set_ylabel(LAB_NMAE)
    axs[1].axhline(1, color=MUTED, lw=0.8, ls="--"); axs[1].set_xticks(range(3), LAB_TRANS); axs[1].set_ylabel(LAB_RS)
    axs[1].legend(frameon=False, fontsize=8)
    for ax, l in zip(axs, "ab"):
        ax.grid(axis="y", color=GRID, lw=0.6); _limpio(ax)
        ax.text(-0.12, 1.02, f"({l})", transform=ax.transAxes, fontweight="bold", color=INK)
    fig.savefig(out, dpi=300); plt.close(fig)


def fig7(o2, p1, t, out):
    t = dict(t); t["nmae_gc"] = LAB_NMAE_GC; t["rsgd"] = LAB_RSGD
    V2.fig9(o2, p1, t, out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultados", required=True); ap.add_argument("--salida", required=True)
    ap.add_argument("--etiqueta", default="v7")
    a = ap.parse_args(); R, et = a.resultados, a.etiqueta
    F.T["en"]["sup"] = dict(SUP_EN)
    t = dict(F.T["en"]); t.update(V2.EXTRA["en"])
    os.makedirs(a.salida, exist_ok=True)
    b = os.path.join(R, "Fase3", f"base_{et}")
    p1 = pd.read_csv(os.path.join(b, f"F3_P1_{et}.csv"))
    fig3(p1, os.path.join(a.salida, "fig3_propagacion_v4.png"))
    fig7(pd.read_csv(os.path.join(R, "Fase3", f"cierre_{et}", f"F3_O2_por_estacion_{et}.csv")), p1, t,
         os.path.join(a.salida, "fig8_O2_v4.png"))
    plt.rcParams["savefig.dpi"] = 500   # Fig. 6 at 500 dpi (Elsevier, line art with text)
    F.fig6(pd.read_csv(os.path.join(b, f"F3_metricas_ranking_{et}.csv")), t, os.path.join(a.salida, "fig6_ranking_v4.png"))
    print("done:", a.salida)


if __name__ == "__main__":
    main()
