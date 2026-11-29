"""Ranking of the chains at the SLC verification site (outputs of verificacion_slc_v1.py), like Fig. 5 of the paper.

Author's request (7 Nov 2026, comment in supplementary.tex): show the ranking of the chains at SLC against the
level-1 reference (measured DHI and GHI, transposed with the same family) and compare it with the ranking against the consensus.
Ranking criterion: sum of ranks of MAE, RMSE and |bias| (that of the paper), without resampling of days (a single site).

Outputs: figS_SLC_ranking.png (panel a: 10 separation models; b-f: the first 12 chains against the reference on
each surface) and tablaS14_SLC_ranking.csv (40 chains x 5 surfaces; positions and rMAE against reference and consensus).
Usage: python figura_slc_ranking_v1.py --entrada <03_Results/SLC> --salida <folder>
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

plt.rcParams.update({"savefig.dpi": 300, "font.size": 15, "text.color": "black", "axes.labelcolor": "black",
                     "xtick.color": "black", "ytick.color": "black", "axes.titlecolor": "black"})
CAT = {"muneer": "#2a78d6", "perez": "#eb6834", "hdkr": "#1baf7a", "bugler": "#eda100"}
NOM_FAM = {"muneer": "Muneer", "perez": "Perez", "hdkr": "HDKR", "bugler": "Bugler"}
NOM_SEP = {"brl": "BRL", "engerer2": "Engerer2", "starke1": "Starke1", "starke3": "Starke3", "yang4": "Yang4",
           "yang5": "Yang5", "dirindex": "DIRINDEX", "paulescu1": "Paulescu1", "disc": "DISC", "dirint": "DIRINT"}
SUP = [("optima_norte", "Roof (S, optimal tilt)"), ("vertical_sur", "Façade S (equator)"),
       ("vertical_este", "Façade E"), ("vertical_oeste", "Façade W"), ("vertical_norte", "Façade N (pole)")]
GRID, N = "#d9d9d9", 12


def nombre(c):
    s, f = c.rsplit("_", 1)
    return f"{NOM_SEP[s.lower()]}_{NOM_FAM[f]}"


def panel(ax, etiquetas, r_ref, r_con, colores, titulo, xmax):
    y = list(range(len(etiquetas)))[::-1]
    for yy, a, b, c in zip(y, r_ref, r_con, colores):
        ax.plot([a, b], [yy, yy], color=c, lw=1.4, alpha=0.5, zorder=2)
        ax.plot(b, yy, "o", mfc="white", mec=c, mew=1.8, ms=11, zorder=3)
        ax.plot(a, yy, "o", color=c, ms=6.5, zorder=4)
    ax.set_yticks(y, etiquetas)
    ax.set_xlim(0, xmax + 1)
    ax.grid(axis="x", color=GRID, lw=0.6)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_title(titulo, fontsize=15, loc="left")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--entrada", required=True)
    ap.add_argument("--salida", required=True)
    a = ap.parse_args()
    n0 = pd.read_csv(os.path.join(a.entrada, "SLC_N0_separacion.csv")).query("subset == 'all' and modelo != 'MEDIANA_K10'")
    n1 = pd.read_csv(os.path.join(a.entrada, "SLC_N1_cadenas.csv")).query("subset == 'all'")
    rs = pd.read_csv(os.path.join(a.entrada, "SLC_N1_resumen.csv")).query("subset == 'all'").set_index("superficie")
    fig, axs = plt.subplots(2, 3, figsize=(14, 12.5), constrained_layout=True)
    m = n0.sort_values("med_ranking")
    panel(axs[0, 0], [NOM_SEP[x.lower()] for x in m.modelo], m.med_ranking, m.cons_ranking, ["#444444"] * len(m),
          f"(a) $D_h$, 10 separation models\nSpearman {m['spearman_med_vs_cons'].iloc[0]:.2f}", 10)
    filas = []
    for l, ax, (sup, etq) in zip("bcdef", axs.flat[1:], SUP):
        g = n1[n1.superficie == sup].sort_values("med_ranking")
        filas.append(g.assign(surface=etq))
        h = g.head(N)
        panel(ax, [nombre(c) for c in h.cadena], h.med_ranking, h.cons_ranking,
              [CAT[c.rsplit("_", 1)[1].lower()] for c in h.cadena],
              f"({l}) {etq}\nSpearman {rs.loc[sup, 'spearman_ref_vs_cons']:.2f}", 40)
    for ax in axs[1]:
        ax.set_xlabel("Rank")
    h = [Line2D([], [], marker="o", ls="", color="#444444", ms=6.5, label="Rank against the measurement-based reference"),
         Line2D([], [], marker="o", ls="", mfc="white", mec="#444444", mew=1.8, ms=11, label="Rank against the consensus")]
    h += [Line2D([], [], marker="s", ls="", color=CAT[f], ms=8, label=NOM_FAM[f]) for f in CAT if f != "bugler"]
    fig.legend(handles=h, loc="outside lower center", ncol=3, frameon=False, fontsize=15)
    os.makedirs(a.salida, exist_ok=True)
    out = os.path.join(a.salida, "figS_SLC_ranking.png")
    fig.savefig(out)
    plt.close(fig)
    t = pd.concat(filas)
    t = pd.DataFrame({"surface": t.surface.str.replace("equator", "equator-facing").str.replace("pole)", "pole-facing)"), "chain": t.cadena.map(nombre),
                      "rank_vs_reference": t.med_ranking, "rank_vs_consensus": t.cons_ranking.astype(int),
                      "rMAE_vs_reference_pct": t.med_rMAE.round(2), "nMBE_vs_reference_pct": t.med_nMBE.round(2),
                      "rMAE_vs_consensus_pct": t.cons_rMAE.round(2)})
    t.to_csv(os.path.join(a.salida, "tablaS14_SLC_ranking.csv"), index=False)
    print("->", out)


if __name__ == "__main__":
    main()
