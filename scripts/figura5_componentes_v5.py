"""v5 (9 Dec 2026): as v4 with more contrast (darker range bars, lighter shading, darker labels), after a co-author comment.

Figs. 5 and S4 of paper v2.2 (28 Nov 2026): effect of each downstream component relative to the inter-chain energy spread.
Same data and computation as figuras_paper_v3_orientacion.py (fig7_componentes.png); changes only the presentation:
component names and order as in Table 7, a single technology per surface (mono-Si roof, CdTe facades), a legend with one
filled marker (Q_E, bar: range across stations) and one open marker (Q_R), the shaded-zone label at the top of each
panel (it overlapped the x tick labels) and plain x tick labels (0.01, 0.1, 1, 10).

    python scripts/figura5_componentes_v5.py --resultados <BIPV-Project/03_Results> --salida <folder>
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figuras_paper_v2_nmae as V2                                   # noqa: E402
from figuras_paper_v1 import plt, CAT5, SUP, _rejilla                # noqa: E402
from figuras_fase3_v1 import INK, INK2, MUTED, GRID, _limpio         # noqa: E402
from figuras_fase4_v1 import TECA, TECB                              # noqa: E402
from matplotlib.lines import Line2D                                  # noqa: E402
from matplotlib.transforms import blended_transform_factory          # noqa: E402

SUP_EN = {"optima_norte": "Roof (optimal tilt)", "vertical_norte": "Equator-facing façade", "vertical_este": "East façade",
          "vertical_oeste": "West façade", "vertical_sur": "Pole-facing façade"}
COMP = [("T1", "iam_off", "Angular losses off"),
        ("T2", "termico_off", "Thermal model off\n(Tc = 25 °C)"),
        ("T2", "montaje_alt", "Alternative mounting"),
        ("T2", "viento0", "Zero wind"),
        ("SP1", "off", "Spectral correction off"),
        ("SP1", "aod_tl", "AOD inverted from $T_L$")]


def figura(tab, out):
    tab = tab[tab.estacion != "LQ"]
    fig, axs, libre = _rejilla((12, 10.5))
    ys = np.arange(len(COMP))[::-1]
    col = CAT5[0]
    for k_ax, (ax, sup) in enumerate(zip(axs, SUP)):
        ax.axvspan(1, 60, color="#f6f4ee", zorder=0)
        for y, (exp, var, _) in zip(ys, COMP):
            r = tab[(tab.exp == exp) & (tab.variante == var) & (tab.superficie == sup) & (tab.tecnologia == TECA[sup])]
            if r.empty:
                print("sin datos:", sup, exp, var); continue
            qe, qr = r.QE.to_numpy(), r.QR.to_numpy()
            ax.plot([max(qe.min(), 1e-3), max(qe.max(), 1e-3)], [y, y], color=col, lw=2.6, alpha=0.85, solid_capstyle="round")
            ax.plot(max(np.median(qe), 1e-3), y, "o", color=col, ms=9, mec="white", mew=1.5, zorder=3)
            ax.plot(max(np.median(qr), 1e-3), y, "o", mfc="white", mec=col, ms=8, mew=1.7, zorder=2)
        ax.set_xscale("log"); ax.set_xlim(2e-3, 60); ax.set_ylim(-0.6, len(COMP) - 0.2)
        ax.axvline(1, color=MUTED, lw=1, ls="--")
        ax.set_xticks([1e-2, 1e-1, 1, 10], ["0.01", "0.1", "1", "10"])
        ax.xaxis.set_minor_formatter(plt.NullFormatter())
        ax.set_yticks(ys, [c[2] for c in COMP] if k_ax % 3 == 0 else [""] * len(ys), fontsize=11)
        ax.tick_params(axis="x", labelsize=10.5); ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_title(SUP_EN[sup], color=INK, fontsize=13)
        ax.set_xlabel("|ΔE| / inter-chain energy spread", fontsize=11)
        tr = blended_transform_factory(ax.transData, ax.transAxes)
        ax.text(1.25, 0.985, "effect > spread", transform=tr, fontsize=9.5, color=INK2, va="top")
        _limpio(ax)
    h = [Line2D([], [], marker="o", ls="", color=col, mec="white", mew=1.5, ms=9,
                label="$Q_E$: relative to the energy bias\nof a typical chain (median of\nnine stations; bar: range)"),
         Line2D([], [], marker="o", ls="", mfc="white", mec=col, mew=1.7, ms=8,
                label="$Q_R$: relative to the energy range\nacross the 40 chains (median)")]
    libre.axis("off")
    leg = libre.legend(handles=h, frameon=False, loc="center", fontsize=11, borderaxespad=0, labelspacing=1.4)
    libre.text(0.5, 0.12, "mono-Si on the roof, CdTe PV glass on the façades;\nshaded: effect larger than the spread",
               transform=libre.transAxes, ha="center", fontsize=9.5, color=INK2)
    fig.savefig(out, dpi=300); plt.close(fig)


def figura_s4(tab, out):
    """Fig. S4: same as Fig. 5 with the perovskite-based technologies (tandem on the roof, perovskite on the facades)."""
    tab = tab[tab.estacion != "LQ"]
    fig, axs, libre = _rejilla((12, 10.5))
    ys = np.arange(len(COMP))[::-1]
    tecs = ((TECA, "o", CAT5[0], 0.17), (TECB, "s", CAT5[1], -0.17))
    for k_ax, (ax, sup) in enumerate(zip(axs, SUP)):
        ax.axvspan(1, 60, color="#f6f4ee", zorder=0)
        for tm, mk, col, dy in tecs:
            for y, (exp, var, _) in zip(ys, COMP):
                r = tab[(tab.exp == exp) & (tab.variante == var) & (tab.superficie == sup) & (tab.tecnologia == tm[sup])]
                if r.empty:
                    print("sin datos:", sup, exp, var, tm[sup]); continue
                qe, qr = r.QE.to_numpy(), r.QR.to_numpy(); yy = y + dy
                ax.plot([max(qe.min(), 1e-3), max(qe.max(), 1e-3)], [yy, yy], color=col, lw=2.4, alpha=0.85, solid_capstyle="round")
                ax.plot(max(np.median(qe), 1e-3), yy, mk, color=col, ms=8, mec="white", mew=1.3, zorder=3)
                ax.plot(max(np.median(qr), 1e-3), yy, mk, mfc="white", mec=col, ms=7, mew=1.6, zorder=2)
        ax.set_xscale("log"); ax.set_xlim(2e-3, 60); ax.set_ylim(-0.6, len(COMP) - 0.2)
        ax.axvline(1, color=MUTED, lw=1, ls="--")
        ax.set_xticks([1e-2, 1e-1, 1, 10], ["0.01", "0.1", "1", "10"])
        ax.xaxis.set_minor_formatter(plt.NullFormatter())
        ax.set_yticks(ys, [c[2] for c in COMP] if k_ax % 3 == 0 else [""] * len(ys), fontsize=11)
        ax.tick_params(axis="x", labelsize=10.5); ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_title(SUP_EN[sup], color=INK, fontsize=13)
        ax.set_xlabel("|ΔE| / inter-chain energy spread", fontsize=11)
        tr = blended_transform_factory(ax.transData, ax.transAxes)
        ax.text(1.25, 0.985, "effect > spread", transform=tr, fontsize=9.5, color=INK2, va="top")
        _limpio(ax)
    gris = "#555555"
    h = [Line2D([], [], marker="o", ls="", color=CAT5[0], mec="white", ms=9, label="mono-Si (roof) / CdTe PV glass (façades)"),
         Line2D([], [], marker="s", ls="", color=CAT5[1], mec="white", ms=9, label="perovskite–Si tandem (roof) /\nperovskite (façades)"),
         Line2D([], [], ls="", label=" "),
         Line2D([], [], marker="o", ls="-", color=gris, mec="white", mew=1.3, ms=9, lw=2, alpha=0.8,
                label="filled: $Q_E$, relative to the energy bias\nof a typical chain (median of nine\nstations; bar: range)"),
         Line2D([], [], marker="o", ls="", mfc="white", mec=gris, mew=1.6, ms=8,
                label="open: $Q_R$, relative to the energy range\nacross the 40 chains (median)")]
    libre.axis("off")
    libre.legend(handles=h, frameon=False, loc="center", fontsize=10.5, borderaxespad=0, labelspacing=1.2)
    libre.text(0.5, 0.04, "shaded: effect larger than the spread", transform=libre.transAxes, ha="center", fontsize=9.5, color=INK2)
    fig.savefig(out, dpi=300); plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultados", required=True); ap.add_argument("--salida", required=True)
    ap.add_argument("--etiqueta", default="v7")
    a = ap.parse_args(); R, et = a.resultados, a.etiqueta
    t5 = V2.aplicar_fase7(pd.read_csv(os.path.join(R, "Etapa1_revision", f"tabla5_por_estacion_{et}.csv")), R, et)
    os.makedirs(a.salida, exist_ok=True)
    figura(t5, os.path.join(a.salida, "fig5_componentes_v5.png"))
    figura_s4(t5, os.path.join(a.salida, "figS4_componentes_perovskita_v5.png"))
    # check against Table 7 (medians over nine stations)
    t = t5[(t5.estacion != "LQ")]
    for exp, var, lab in COMP:
        row = []
        for s in SUP:
            r = t[(t.exp == exp) & (t.variante == var) & (t.superficie == s) & (t.tecnologia == TECA[s])]
            row.append("%.2f;%.2f" % (r.QE.median(), r.QR.median()) if len(r) else "-")
        print(lab.replace("\n", " "), row)


if __name__ == "__main__":
    main()
