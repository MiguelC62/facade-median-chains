"""Fig. 1 of the paper (chain diagram), v2 (2 Dec 2026).

Replaces fig2() of figuras_paper_fig12_v1.py: notation of manuscript v2.5 (nMAE instead of rMAE,
two-way ANOVA instead of "S1 decomposition", façades named by their orientation to the equator,
main technologies only) and a line on the verification sites.

    python scripts/figuras_paper_fig1_v2.py --out <folder> [--idioma es|en]
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                        # noqa: E402
from matplotlib.patches import FancyBboxPatch          # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figuras_fase3_v1 import INK, INK2, MUTED, GRID   # noqa: E402

FS_TIT, FS_CUE = 14.5, 13


def fig1(idioma, out):
    es = idioma == "es"
    fig, ax = plt.subplots(figsize=(14, 6.4))
    ax.set_xlim(0, 119)
    ax.set_ylim(0, 53)
    ax.axis("off")

    def caja(x, y, w, h, titulo, cuerpo, color="#2a78d6", fondo="#eef4fc"):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc=fondo, ec=color, lw=1.6))
        ax.text(x + w / 2, y + h - 2.0, titulo, ha="center", va="top", fontsize=FS_TIT, fontweight="bold", color=INK)
        ax.text(x + w / 2, y + h - 7.0, cuerpo, ha="center", va="top", fontsize=FS_CUE, color=INK2, linespacing=1.35)

    def flecha(x0, y0, x1, y1):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.6))

    Gh, Dh, Gc = r"$G_\mathrm{h}$", r"$D_\mathrm{h}$", r"$G_\mathrm{c}$"
    y, h = 23.5, 28
    caja(0.5, y, 20, h, "Datos" if es else "Inputs",
         f"{Gh} 1 min (SMN)\n10 estaciones\nCAMS McClear\n(cielo despejado)\nERA5, PVGIS,\nMODIS\nBSRN + 75 %/h" if es else
         f"1-min {Gh} (SMN)\n10 stations\nCAMS McClear\n(clear sky)\nERA5, PVGIS,\nMODIS\nBSRN QC + 75 %/h")
    caja(23.5, y, 22, h, "Separación (10)" if es else "Separation (10)",
         f"BRL, Engerer2,\nStarke1, Starke3,\nYang4, Yang5,\nDIRINDEX, Paulescu1,\nDISC, DIRINT\n→ {Dh}\n(recorte al límite\nde Rayleigh)" if es else
         f"BRL, Engerer2,\nStarke1, Starke3,\nYang4, Yang5,\nDIRINDEX, Paulescu1,\nDISC, DIRINT\n→ {Dh}\n(Rayleigh-limit\nclipping)")
    caja(48.5, y, 22, h, "Transposición (4)" if es else "Transposition (4)",
         "Muneer, Perez,\nHDKR, Bugler\n5 superficies:\ntecho óptimo;\nfachadas al ecuador,\nE, O y polo\n→ GTI" if es else
         "Muneer, Perez,\nHDKR, Bugler\n5 surfaces:\noptimal roof;\nfaçades facing the\nequator, E, W, pole\n→ GTI")
    caja(73.5, y, 14, h, "Pérdidas\nangulares" if es else "Angular\nlosses",
         f"\nMartin y Ruiz\n\n→ {Gc}\n(40 cadenas)" if es else f"\nMartin & Ruiz\n\n→ {Gc}\n(40 chains)")
    caja(90.5, y, 28, h, "Conversión FV" if es else "PV conversion",
         "Espectral: Caballero et al.\nTérmico: Sandia (montaje)\nEficiencia: Evans\nTecho: Si monocristalino\nFachadas: vidrio FV de CdTe\n→ P" if es else
         "Spectral: Caballero et al.\nThermal: Sandia (mounting)\nEfficiency: Evans\nRoof: mono-Si\nFaçades: CdTe PV glass\n→ P")
    for x0, x1 in ((21.1, 22.9), (46.1, 47.9), (71.1, 72.9), (88.1, 89.9)):
        flecha(x0, y + h / 2, x1, y + h / 2)
    xb, wb = 6.75, 105
    caja(xb, 0.8, wb, 18, "Evaluación por consenso en cada etapa" if es else "Consensus evaluation at each stage",
         (f"Consenso = mediana por minuto de {Dh} (K10), GTI, {Gc} y P (K40; K32 compañero)\n"
          r"Métricas: nMAE, $R_s$ = nMAE$_s$ / nMAE$_{s-1}$, ANOVA separación × transposición, ranking por suma de rangos" "\n"
          r"Por estación; agrupado = mediana de 10 estaciones · Sensibilidad: $Q_\mathrm{E}$, $Q_\mathrm{R}$" "\n"
          f"Verificación: SLC ({Dh} medida) y GLD (planos inclinado y verticales medidos)") if es else
         (f"Consensus = per-minute median of {Dh} (K10), GTI, {Gc} and P (K40; K32 companion)\n"
          r"Metrics: nMAE, $R_s$ = nMAE$_s$ / nMAE$_{s-1}$, separation × transposition ANOVA, rank-sum ranking" "\n"
          r"Per station; pooled = median of 10 stations · Sensitivity: $Q_\mathrm{E}$, $Q_\mathrm{R}$" "\n"
          f"Verification: SLC (measured {Dh}) and GLD (measured tilted and vertical planes)"),
         color="#898781", fondo="#f4f3ee")
    for x in (34.5, 59.5, 80.5, 104.5):
        ax.plot([x, x], [y - 0.9, 19.6], color=GRID, lw=1.3, ls=(0, (2, 2)))
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    ap.add_argument("--idioma", choices=["es", "en"], default="en")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    fig1(a.idioma, os.path.join(a.out, f"Fig1_{a.idioma}.png"))
    print("done")
