"""v2 (5 Dec 2026): copy of figura_slc_v1.py with nMAE (MAE / mean of the reference) instead of rMAE.
Figure S of the SLC verification site (outputs of verificacion_slc_v1.py).

Panel (a): Dh of the 10 models, error against the measured DHI (nMAE) versus the discrepancy with the K10 median.
Panels (b)-(f): Gc of the 40 chains per surface, error against the level-1 reference (measured components
transposed with the same family) versus the discrepancy with the K40 median; vertical line: the K40 median.
Usage: python figura_slc_v2_nmae.py --entrada <folder with the CSV files> --salida <png>
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

plt.rcParams.update({"savefig.dpi": 300, "font.size": 9})
CAT = {"muneer": "#2a78d6", "perez": "#eb6834", "hdkr": "#1baf7a", "bugler": "#eda100"}
MARK = {"muneer": "o", "perez": "s", "hdkr": "D", "bugler": "^"}
NOM_FAM = {"muneer": "Muneer", "perez": "Perez", "hdkr": "HDKR", "bugler": "Bugler"}
SEPS = ["BRL", "engerer2", "starke1", "starke3", "yang4", "yang5", "DIRINDEX", "Paulescu1", "DISC", "DIRINT"]
NOM_SEP = {s: (s[0].upper() + s[1:] if s.islower() else s) for s in SEPS}
INK, MUTED, GRID = "#0b0b0b", "#0b0b0b", "#e6e6e6"   # 9 Dec 2026: black for contrast
SUP = [("optima_norte", "Roof (S, optimal tilt)"), ("vertical_sur", "Façade S (equator-facing)"),
       ("vertical_este", "Façade E"), ("vertical_oeste", "Façade W"), ("vertical_norte", "Façade N (pole-facing)")]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--entrada", required=True)
    ap.add_argument("--salida", required=True)
    a = ap.parse_args()
    n0 = pd.read_csv(os.path.join(a.entrada, "SLC_N0_separacion.csv")).query("subset == 'all'")
    n1 = pd.read_csv(os.path.join(a.entrada, "SLC_N1_cadenas.csv")).query("subset == 'all'")
    rs = pd.read_csv(os.path.join(a.entrada, "SLC_N1_resumen.csv")).query("subset == 'all'").set_index("superficie")
    fig, axs = plt.subplots(2, 3, figsize=(10, 6.6), constrained_layout=True)
    ax = axs[0, 0]
    m = n0[n0["modelo"] != "MEDIANA_K10"]
    ax.scatter(m["med_nMAE"], m["cons_nMAE"], color=INK, s=22, zorder=3)
    for _, r in m.iterrows():
        ax.annotate(NOM_SEP[r["modelo"]], (r["med_nMAE"], r["cons_nMAE"]), xytext=(3, 2), textcoords="offset points",
                    fontsize=7, color=INK)
    med = n0.loc[n0["modelo"] == "MEDIANA_K10", "med_nMAE"].iloc[0]
    ax.axvline(med, color=MUTED, ls="--", lw=1)
    ax.text(med, ax.get_ylim()[1], " K10 median", color=MUTED, fontsize=7, va="top")
    ax.set_xlabel("nMAE against measured DHI (%)")
    ax.set_ylabel("nMAE against the K10 median (%)")
    ax.set_title(f"(a) $D_h$, 10 separation models\nSpearman {m['spearman_med_vs_cons'].iloc[0]:.2f}", fontsize=10,
                 color=INK, loc="left")
    for k, (sup, etq) in enumerate(SUP, start=1):
        ax = axs.flat[k]
        g = n1[n1["superficie"] == sup]
        for fam in CAT:
            h = g[g["cadena"].str.endswith("_" + fam)]
            ax.scatter(h["med_nMAE"], h["cons_nMAE"], s=16, color=CAT[fam], marker=MARK[fam], edgecolor="white",
                       lw=0.4, zorder=3)
        ax.axvline(rs.loc[sup, "nMAE_mediana_vs_ref"], color=MUTED, ls="--", lw=1)
        ax.set_title(f"({'abcdef'[k]}) {etq}\nSpearman {rs.loc[sup, 'spearman_ref_vs_cons']:.2f}", fontsize=10,
                     color=INK, loc="left")
        ax.set_xlabel("nMAE against level-1 reference (%)")
        if k == 3:
            ax.set_ylabel("nMAE against the K40 median (%)")
    for ax in axs.flat:
        ax.grid(color=GRID, lw=0.6)
        ax.tick_params(colors=INK)
    h = [Line2D([], [], marker=MARK[f], ls="", color=CAT[f], ms=6, label=NOM_FAM[f]) for f in CAT]
    h.append(Line2D([], [], ls="--", color=MUTED, label="K40 median"))
    fig.legend(handles=h, loc="outside lower center", ncol=5, frameon=False)
    fig.savefig(a.salida)
    print("->", a.salida)


if __name__ == "__main__":
    main()
