"""Fig. 7 of the paper, v5 (10 Dec 2026): as fig8_O2_v4.png of figuras_paper_v4_subindices.py (same data and layout),
with larger station codes (about 8 pt at the published width of 190 mm), spread apart where stations are close
(BAR, MDZ, NQN and PIL; TUC and RGL) and joined to their position by a short leader line, after a co-author comment.

    python scripts/figuras_paper_v5_fig7.py --resultados <BIPV-Project/03_Results> --salida <folder>

Output: fig7_O2_v5.png (Fig. 7).
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figuras_paper_v1 as F                                         # noqa: E402
import figuras_paper_v2_nmae as V2                                   # noqa: E402
from figuras_paper_v1 import plt, CAT5, MARK, SUP                   # noqa: E402
from figuras_fase3_v1 import INK, MUTED, GRID, _limpio               # noqa: E402
from figuras_paper_v3_orientacion import SUP_EN                     # noqa: E402
from figuras_paper_v4_subindices import LAB_NMAE_GC, LAB_RSGD       # noqa: E402

FS_COD = 10.5    # printed at 190 mm (figure 10 in wide): about 7.9 pt
GAP = 0.0135     # minimum separation of the codes in diffuse fraction (code height plus a margin)


def fig7(o2, p1, t, out):
    p = p1[p1.ensamble == "K40"]
    n = p[p.etapa == "Gc"].pivot(index="estacion", columns="superficie", values="nMAE_mediana")
    r = p[p.etapa == "GTI"].pivot(index="estacion", columns="superficie", values="R_s_nMAE")
    o2 = o2.set_index("estacion")
    fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), constrained_layout=True)
    x = o2.fraccion_difusa_energia
    for k, sup in enumerate(SUP):
        axs[0].plot(x, n.loc[x.index, sup], MARK[k], color=CAT5[k], ms=7, mec="white", mew=1.2, label=t["sup"][sup])
        axs[1].plot(x, r.loc[x.index, sup], MARK[k], color=CAT5[k], ms=7, mec="white", mew=1.2)
    xv = x.to_numpy(); orden = np.argsort(xv); xo = xv[orden]
    # clusters of stations closer than GAP: their codes are spread symmetrically around the cluster centre
    xs = xo.copy(); grupos = [[0]]
    for j in range(1, len(xo)):
        (grupos[-1].append(j) if xo[j] - xo[j - 1] < GAP else grupos.append([j]))
    for g in grupos:
        c = xo[g].mean(); m = len(g)
        for q, j in enumerate(g):
            xs[j] = c + (q - (m - 1) / 2) * GAP
    for ax in axs:
        tr = ax.get_xaxis_transform()
        for j, i in enumerate(orden):
            ax.axvline(xv[i], color=GRID, lw=0.5, zorder=0)
            ax.plot([xv[i], xv[i], xs[j]], [1.0, 1.02, 1.06], transform=tr, color=MUTED, lw=0.6, clip_on=False)
            ax.text(xs[j], 1.07, x.index[i], transform=tr, rotation=90, ha="center", va="bottom", fontsize=FS_COD,
                    color=INK)
    axs[0].set_ylabel(LAB_NMAE_GC); axs[1].set_ylabel(LAB_RSGD); axs[1].axhline(1, color=MUTED, lw=0.8, ls="--")
    for ax, l in zip(axs, "ab"):
        ax.set_xlabel(t["difusa"]); ax.grid(color=GRID, lw=0.6); _limpio(ax)
        ax.text(-0.12, 1.1, f"({l})", transform=ax.transAxes, fontweight="bold", color=INK)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, ncol=5, loc="outside lower center", fontsize=8)
    fig.savefig(out); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultados", required=True); ap.add_argument("--salida", required=True)
    ap.add_argument("--etiqueta", default="v7")
    a = ap.parse_args(); R, et = a.resultados, a.etiqueta
    F.T["en"]["sup"] = dict(SUP_EN)
    t = dict(F.T["en"]); t.update(V2.EXTRA["en"])
    os.makedirs(a.salida, exist_ok=True)
    p1 = pd.read_csv(os.path.join(R, "Fase3", f"base_{et}", f"F3_P1_{et}.csv"))
    fig7(pd.read_csv(os.path.join(R, "Fase3", f"cierre_{et}", f"F3_O2_por_estacion_{et}.csv")), p1, t,
         os.path.join(a.salida, "fig7_O2_v5.png"))
    print("done:", a.salida)


if __name__ == "__main__":
    main()
