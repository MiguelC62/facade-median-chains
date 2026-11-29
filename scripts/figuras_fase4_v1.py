"""Phase 4: common figures of the H2 protocol (effect of the component versus the spread between models).

    python scripts/figuras_fase4_v1.py --fase4 <BIPV-Project/03_Results/Fase4> [--etiqueta v4]

Reads T1/, T2/, SP1/ and A2/ (F4_*_v4.csv, per station). Figures (in <fase4>/figuras/):
  F4_fig12_cociente_<et>.png   ratio |ΔE| / rMAE of P per component and surface (log scale; 1 = effect equal
                               to the spread between chains). Point = median of 9 stations (without LQ); bar = range.
  F4_fig13_dE_<et>.png         ΔE of the consensus (%, signed) per component; grey band = ± rMAE of P (spread).
  F4_tabla_cociente_<et>.csv   table of the plotted medians and ranges.
Technologies: roof si_mono (A) and tandem (B); façades thin film (A) and perovskite (B). Colour and marker by technology.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                        # noqa: E402
import numpy as np                                     # noqa: E402
import pandas as pd                                    # noqa: E402

from figuras_fase3_v1 import SUP_T, CAT, INK, INK2, MUTED, GRID, _limpio   # noqa: E402

SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_oeste", "vertical_sur"]
TECA = {"optima_norte": "simono"}
TECB = {"optima_norte": "tandem"}
for s in SUP[1:]:
    TECA[s], TECB[s] = "thinfilm", "perovskite"
NOM_TEC = {"simono": "si_mono", "tandem": "tándem", "thinfilm": "thin film (CdTe)", "perovskite": "perovskita"}
COMP = [("T1", "iam_off", "IAM (sin IAM)"),
        ("T2", "montaje_alt", "Montaje alternativo"),
        ("T2", "termico_off", "Térmico OFF (Tc = 25 °C)"),
        ("T2", "viento0", "Viento 0 m/s"),
        ("SP1", "off", "Espectral OFF"),
        ("SP1", "aod_fuente", "AOD CAMS vs TL invertida"),
        ("A2", "v3", "Cielo despejado: TL climatológica"),
        ("A2", "v3TL", "Cielo despejado: TL ajustada")]


def cargar(f4, et):
    fs = []
    for exp in ("T1", "T2", "SP1"):
        d = pd.read_csv(os.path.join(f4, exp, f"F4_{exp}_{et}.csv"))
        if exp == "SP1":   # AOD source: v1–v4 base = TL and variant cams13; v5 base = CAMS and variant aod_tl
            d["variante"] = d["variante"].replace({"aod_tl" if (d["variante"] == "aod_tl").any() else "cams13": "aod_fuente"})
        d["exp"] = exp
        fs.append(d[["exp", "estacion", "superficie", "tecnologia", "variante", "dE_mediana_pct", "rMAE_mediana_base", "cociente"]])
    a = pd.read_csv(os.path.join(f4, "A2", f"F4_A2_{et}.csv"))
    a = a[a.etapa.str.startswith("P_")].copy()
    a["tecnologia"] = a.etapa.str[2:]
    a["exp"] = "A2"
    fs.append(a[["exp", "estacion", "superficie", "tecnologia", "variante", "dE_mediana_pct", "rMAE_mediana_base", "cociente"]])
    d = pd.concat(fs)
    return d[d.estacion != "LQ"]


def tabla(d):
    g = d.groupby(["exp", "variante", "superficie", "tecnologia"])
    t = g.agg(cociente=("cociente", "median"), coc_min=("cociente", "min"), coc_max=("cociente", "max"),
              dE=("dE_mediana_pct", "median"), dE_min=("dE_mediana_pct", "min"), dE_max=("dE_mediana_pct", "max"),
              rMAE=("rMAE_mediana_base", "median"), n_est=("estacion", "nunique")).reset_index()
    return t


def _panel(ax, t, sup, campo, lo, hi, log):
    ys = np.arange(len(COMP))[::-1]
    for k, (tec_map, marker) in enumerate(((TECA, "o"), (TECB, "s"))):
        tec = tec_map[sup]
        for y, (exp, var, _) in zip(ys, COMP):
            r = t[(t.exp == exp) & (t.variante == var) & (t.superficie == sup) & (t.tecnologia == tec)]
            if r.empty:
                continue
            r = r.iloc[0]
            yy = y + (0.14 if k == 0 else -0.14)
            v, a, b = r[campo], r[lo], r[hi]
            if log:
                v, a, b = max(v, 1e-3), max(a, 1e-3), max(b, 1e-3)
            ax.plot([a, b], [yy, yy], color=CAT[k], lw=2, alpha=0.45, solid_capstyle="round")
            ax.plot(v, yy, marker, color=CAT[k], ms=8, mec="white", mew=1.5, zorder=3)
    ax.set_yticks(ys)
    ax.set_ylim(-0.6, len(COMP) - 0.4)
    ax.grid(axis="x", color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    _limpio(ax)


def fig_cociente(t, out):
    fig, axs = plt.subplots(1, 5, figsize=(16, 4.9), sharey=True, constrained_layout=True)
    for ax, sup in zip(axs, SUP):
        ax.axvspan(1, 20, color="#f1efe8", zorder=0)
        _panel(ax, t, sup, "cociente", "coc_min", "coc_max", log=True)
        ax.set_xscale("log")
        ax.set_xlim(2e-3, 15)
        ax.axvline(1, color=MUTED, lw=1, ls="--")
        ax.set_title(SUP_T[sup], color=INK)
        ax.set_xlabel("|ΔE| / dispersión entre cadenas")
        ax.text(1.15, -0.45, "efecto > dispersión", fontsize=7, color=MUTED, va="bottom")
    axs[0].set_yticklabels([c[2] for c in COMP])
    from matplotlib.lines import Line2D
    h = [Line2D([], [], marker="o", ls="", color=CAT[0], ms=8, label="si_mono (techo) / thin film (fachadas)"),
         Line2D([], [], marker="s", ls="", color=CAT[1], ms=8, label="tándem (techo) / perovskita (fachadas)")]
    fig.legend(handles=h, frameon=False, ncol=2, loc="outside lower center")
    fig.suptitle("Fase 4 (v4, K40): efecto de cada componente sobre la energía anual frente a la dispersión entre las 40 "
                 "cadenas (rMAE de P). Punto = mediana de 9 estaciones (sin LQ); barra = rango", color=INK, fontsize=10)
    fig.savefig(out)
    plt.close(fig)


def fig_dE(t, out):
    fig, axs = plt.subplots(1, 5, figsize=(16, 4.9), sharey=True, constrained_layout=True)
    for ax, sup in zip(axs, SUP):
        r = t[(t.superficie == sup) & (t.exp == "T1")]
        disp = float(r.rMAE.median()) if not r.empty else np.nan
        ax.axvspan(-disp, disp, color="#ecebe4", zorder=0)
        ax.axvline(0, color=MUTED, lw=0.8)
        _panel(ax, t, sup, "dE", "dE_min", "dE_max", log=False)
        lim = max(10, disp * 1.1)
        ax.set_xlim(-lim, lim)
        ax.set_title(f"{SUP_T[sup]}  (banda = ± {disp:.1f} %)", color=INK)
        ax.set_xlabel("ΔE del consenso respecto de la base (%)")
    axs[0].set_yticklabels([c[2] for c in COMP])
    from matplotlib.lines import Line2D
    h = [Line2D([], [], marker="o", ls="", color=CAT[0], ms=8, label="si_mono (techo) / thin film (fachadas)"),
         Line2D([], [], marker="s", ls="", color=CAT[1], ms=8, label="tándem (techo) / perovskita (fachadas)"),
         plt.Rectangle((0, 0), 1, 1, color="#ecebe4", label="± dispersión entre cadenas (rMAE de P, base)")]
    fig.legend(handles=h, frameon=False, ncol=3, loc="outside lower center")
    fig.suptitle("Fase 4 (v4, K40): cambio de la energía anual del consenso por componente (mediana de 9 estaciones; "
                 "barra = rango entre estaciones)", color=INK, fontsize=10)
    fig.savefig(out)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fase4", required=True)
    ap.add_argument("--etiqueta", default="v4")
    a = ap.parse_args()
    d = cargar(a.fase4, a.etiqueta)
    t = tabla(d)
    out = os.path.join(a.fase4, "figuras")
    os.makedirs(out, exist_ok=True)
    t.to_csv(os.path.join(out, f"F4_tabla_cociente_{a.etiqueta}.csv"), index=False)
    fig_cociente(t, os.path.join(out, f"F4_fig12_cociente_{a.etiqueta}.png"))
    fig_dE(t, os.path.join(out, f"F4_fig13_dE_{a.etiqueta}.png"))
    print("figures in", out)


if __name__ == "__main__":
    main()
