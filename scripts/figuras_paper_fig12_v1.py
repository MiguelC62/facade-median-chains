"""Figures 1 (station map) and 2 (chain diagram) and tables 2 (models) and 3 (technologies) of the paper.

    python scripts/figuras_paper_fig12_v1.py --resultados <BIPV-Project/03_Results> [--idioma es|en] [--etiqueta v4]

Map with Natural Earth 1:10m outlines stored in data/sudamerica_ne10m.geojson (no downloads). Outputs in <resultados>/Paper/<idioma>/.
Table 2 lists the models with their bibliography keys.
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                        # noqa: E402
from matplotlib.patches import FancyBboxPatch          # noqa: E402
import numpy as np                                     # noqa: E402
import pandas as pd                                    # noqa: E402

RAIZ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from figuras_fase3_v1 import AZUL, INK, INK2, MUTED, GRID   # noqa: E402
from figuras_paper_v1 import _md                            # noqa: E402

plt.rcParams.update({"savefig.dpi": 300, "font.size": 9})
TX = {"es": {"difusa": "Fracción difusa (ponderada por energía)", "alt": "m"},
      "en": {"difusa": "Diffuse fraction (energy-weighted)", "alt": "m"}}


def fig1(o3, idioma, out):
    """Map with Natural Earth 1:10m outlines (data/sudamerica_ne10m.geojson; without cartopy or downloads).
    v2 (13 Oct 2026): 1:10m outlines (before 1:110m), sequential yellow-blue colour scale with more contrast and
    larger markers (author's comments)."""
    import json
    from matplotlib.patches import Polygon
    gj = json.load(open(os.path.join(RAIZ, "data", "sudamerica_ne10m.geojson"), encoding="utf-8"))
    fig, ax = plt.subplots(figsize=(5.2, 7.6))
    ax.set_facecolor("#e6eef8")
    for f in gj["features"]:
        g = f["geometry"]
        polys = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
        arg = f["properties"]["name"] in ("Argentina", "Southern Patagonian Ice Field")
        for pol in polys:
            ax.add_patch(Polygon(np.array(pol[0]), closed=True, fc="#f4f3ee" if arg else "#e9e8e1",
                                 ec="#7d7b74" if arg else "#aeaca3", lw=0.6 if arg else 0.4, zorder=1))
    ax.set_xlim(-76, -52)
    ax.set_ylim(-56, -20)
    ax.set_aspect(1 / np.cos(np.deg2rad(38)))
    ax.grid(color="#d8d6ce", lw=0.4, zorder=0)
    ax.set_xticks(range(-75, -50, 5), [f"{-x}°O" if idioma == "es" else f"{-x}°W" for x in range(-75, -50, 5)])
    ax.set_yticks(range(-55, -19, 5), [f"{-y}°S" for y in range(-55, -19, 5)])
    ax.tick_params(labelsize=10)
    fd = o3.fraccion_difusa_energia.to_numpy()  # energy-weighted as in Table 1 and Fig. 8
    cmap = plt.get_cmap("YlGnBu")
    sc = ax.scatter(o3.longitud, o3.latitud, c=fd, cmap=cmap, vmin=0.15, vmax=0.55, s=120, edgecolor=INK, lw=0.8, zorder=5)
    off = {"MDZ": (-9, 0), "BAR": (-9, 0), "USH": (8, -5), "BSAS": (8, -3), "PIL": (8, 3)}
    for r in o3.itertuples():
        dx, dy = off.get(r.estacion, (8, 0))
        ax.annotate(f"{r.estacion} ({r.elevacion:.0f} m)", (r.longitud, r.latitud), xytext=(dx, dy),
                    textcoords="offset points", fontsize=9.5, color=INK, ha="left" if dx > 0 else "right", va="center", zorder=6)
    cb = fig.colorbar(sc, ax=ax, shrink=0.55, pad=0.03)
    cb.set_label(TX[idioma]["difusa"], fontsize=10)
    cb.ax.tick_params(labelsize=9.5)
    ax.text(0.99, 0.005, "Natural Earth 1:10m", transform=ax.transAxes, ha="right", va="bottom", fontsize=6.5, color=MUTED)
    fig.savefig(out, bbox_inches="tight", dpi=400)
    plt.close(fig)


FS_TIT, FS_CUE = 14.5, 13   # v3 (3 Nov 2026): larger font (author's comment)


def fig2(idioma, out):
    """Chain diagram. v2 (13 Oct 2026): notation of the text (Gh, Dh, Gc), centred lower box, larger font,
    technologies as in Table 3 (author's comments)."""
    es = idioma == "es"
    fig, ax = plt.subplots(figsize=(14, 5.9))
    ax.set_xlim(0, 119)
    ax.set_ylim(0, 49)
    ax.axis("off")

    def caja(x, y, w, h, titulo, cuerpo, color="#2a78d6", fondo="#eef4fc"):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc=fondo, ec=color, lw=1.6))
        ax.text(x + w / 2, y + h - 2.0, titulo, ha="center", va="top", fontsize=FS_TIT, fontweight="bold", color=INK)
        ax.text(x + w / 2, y + h - 7.0, cuerpo, ha="center", va="top", fontsize=FS_CUE, color=INK2, linespacing=1.35)

    def flecha(x0, y0, x1, y1):
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.6))

    Gh, Dh, Gc = r"$G_\mathrm{h}$", r"$D_\mathrm{h}$", r"$G_\mathrm{c}$"
    y, h = 19.5, 28
    caja(0.5, y, 20, h, "Datos" if es else "Inputs",
         f"{Gh} 1 min (SMN)\n10 estaciones\nCAMS McClear\n(cielo despejado)\nERA5, PVGIS,\nMODIS\nBSRN + 75 %/h" if es else
         f"1-min {Gh} (SMN)\n10 stations\nCAMS McClear\n(clear sky)\nERA5, PVGIS,\nMODIS\nBSRN QC + 75 %/h")
    caja(23.5, y, 22, h, "Separación (10)" if es else "Separation (10)",
         f"BRL, Engerer2,\nStarke1, Starke3,\nYang4, Yang5,\nDIRINDEX, Paulescu1,\nDISC, DIRINT\n→ {Dh}\n(recorte al límite\nde Rayleigh)" if es else
         f"BRL, Engerer2,\nStarke1, Starke3,\nYang4, Yang5,\nDIRINDEX, Paulescu1,\nDISC, DIRINT\n→ {Dh}\n(Rayleigh-limit\nclipping)")
    caja(48.5, y, 22, h, "Transposición (4)" if es else "Transposition (4)",
         "Muneer, Perez,\nHDKR, Bugler\n5 superficies:\ntecho óptimo;\nfachadas N, E, S, O\n→ GTI" if es else
         "Muneer, Perez,\nHDKR, Bugler\n5 surfaces:\noptimal roof;\nfaçades N, E, S, W\n→ GTI")
    caja(73.5, y, 14, h, "IAM", f"Martin & Ruiz\n(2001)\n\n→ {Gc}\n(40 cadenas)" if es else f"Martin & Ruiz\n(2001)\n\n→ {Gc}\n(40 chains)")
    caja(90.5, y, 28, h, "Conversión FV" if es else "PV conversion",
         "Espectral: Caballero (2018)\nTérmico: SAPM (montaje)\nEficiencia: Evans\nTecho: Si mono / tándem\nFachadas: CdTe / perovskita\n→ P" if es else
         "Spectral: Caballero (2018)\nThermal: SAPM (mounting)\nEfficiency: Evans\nRoof: mono-Si / tandem\nFaçades: CdTe / perovskite\n→ P")
    for x0, x1 in ((21.1, 22.9), (46.1, 47.9), (71.1, 72.9), (88.1, 89.9)):
        flecha(x0, y + h / 2, x1, y + h / 2)
    xb, wb = 6.75, 105         # lower box centred on the row of stages (0.5–118.5)
    caja(xb, 0.8, wb, 14, "Evaluación por consenso en cada etapa" if es else "Consensus evaluation at each stage",
         (f"Consenso = mediana por minuto de {Dh} (K10), GTI, {Gc} y P (K40; K32 compañero)\n"
          r"Métricas: rMAE, $R_s$ = rMAE$_s$ / rMAE$_{s-1}$, descomposición S1, ranking por suma de rangos con remuestreo de días" "\n"
          "Por estación; agrupado = mediana de 10 estaciones · Sensibilidad: efecto / dispersión entre cadenas") if es else
         (f"Consensus = per-minute median of {Dh} (K10), GTI, {Gc} and P (K40; K32 companion)\n"
          r"Metrics: rMAE, $R_s$ = rMAE$_s$ / rMAE$_{s-1}$, S1 decomposition, rank-sum ranking with day resampling" "\n"
          "Per station; pooled = median of 10 stations · Sensitivity: effect / inter-chain spread"),
         color="#898781", fondo="#f4f3ee")
    for x in (34.5, 59.5, 80.5, 104.5):
        ax.plot([x, x], [y - 0.9, 15.6], color=GRID, lw=1.3, ls=(0, (2, 2)))
    fig.savefig(out, bbox_inches="tight", dpi=300)
    plt.close(fig)


def tabla2(idioma, out):
    es = idioma == "es"
    sep = [("BRL", "Ridley, Boland & Lauret (2010)", "kt, AST, α, Kt diario, ψ", "no"),
           ("Engerer2", "Engerer (2015); Bright & Engerer (2019)", "kt, AST, Z, ΔKtc, Kde", "sí"),
           ("Starke1", "Starke et al. (2018)", "kt, AST, α, Kt diario, ψ, CSI", "sí"),
           ("Starke3", "Starke et al. (2021)", "ídem + Kt horario; coef. por Köppen", "sí"),
           ("Yang4", "Yang (2022)", "Engerer2 + Kd horaria de Engerer2", "sí"),
           ("Yang5", "Yang et al. (2024)", "Yang4 con coef. por tipología RCC (tp)", "sí"),
           ("DIRINDEX", "Perez et al. (2002)", "DIRINT + DNI de cielo despejado", "sí (DNI desp.)"),
           ("Paulescu1", "Paulescu & Paulescu (2022) [VERIFICAR]", "kt, Kt horario/diario, ψ, Kcs, Gcs", "sí"),
           ("DISC", "Maxwell (1987)", "kt, masa de aire", "no"),
           ("DIRINT", "Perez et al. (1992)", "kt', Z, Δkt' (vecinos)", "no")]
    tra = [("Muneer", "Muneer (1990)", "anisótropo, 2 componentes; sombreado/soleado"),
           ("Perez", "Perez et al. (1990)", "anisótropo, 3 componentes (circunsolar, horizonte)"),
           ("HDKR", "Reindl, Beckman & Duffie (1990)", "Hay–Davies + brillo del horizonte (Klucher)"),
           ("Bugler", "Bugler (1977)", "anisótropo, circunsolar")]
    otros = [("IAM", "Martin & Ruiz (2001)", "sobre GTI por cadena → Gc"),
             ("Cielo despejado", "Lefèvre et al. (2013), Gschwind et al. (2019) [VERIFICAR]", "CAMS McClear 1 min: Ics, Icsd, DNI despejada"),
             ("Límite de Rayleigh", "Long & Shi (2008)", "recorte Dh = min(RL, Gh)"),
             ("Térmico", "King et al. (2004)", "SAPM por montaje"),
             ("Espectral", "Caballero et al. (2018)", "AM, PW, AOD; coef. por tecnología"),
             ("Eficiencia", "Evans (1981) [VERIFICAR]", "η = η_ref [1 − γ (Tc − 25)]")]
    h = ["Modelo", "Referencia", "Entradas / forma", "Usa cielo despejado"] if es else ["Model", "Reference", "Inputs / form", "Uses clear sky"]
    t = pd.DataFrame(sep, columns=h)
    t2 = pd.DataFrame([(a, b, c, "—") for a, b, c in tra + otros], columns=h)
    df = pd.concat([t.assign(**{"Etapa" if es else "Stage": "Separación" if es else "Separation"}),
                    t2.assign(**{"Etapa" if es else "Stage": ["Transposición" if es else "Transposition"] * 4
                                 + ["Otros" if es else "Other"] * len(otros)})])
    df = df[[df.columns[-1]] + list(df.columns[:-1])]
    df.to_csv(os.path.join(out, "tabla2_modelos.csv"), index=False)
    _md(df, os.path.join(out, "tabla2_modelos.md"))


def tabla3(idioma, out):
    from config.technologies import TECHNOLOGIES as T
    from config.mounting import MOUNTING as M
    es = idioma == "es"
    sup = {"si_mono": "techo" if es else "roof", "tandem_si_perovskita": "techo" if es else "roof",
           "thin_film": "fachadas" if es else "façades", "perovskite": "fachadas" if es else "façades"}
    fil = []
    for k in ("si_mono", "tandem_si_perovskita", "thin_film", "perovskite"):
        v = T[k]
        m = M[v["mounting"]]
        fil.append({("Tecnología" if es else "Technology"): k, ("Superficie" if es else "Surface"): sup[k],
                    "η_ref": v["eta_ref"], "γ (1/K)": v["beta"], ("Montaje SAPM" if es else "SAPM mounting"): v["mounting"],
                    "a": m["a"], "b": m["b"], "ΔT (°C)": m["deltaT"],
                    ("Coef. espectral" if es else "Spectral coef."): v.get("spectral_module_type"),
                    ("Fuente η/γ" if es else "η/γ source"): str(v.get("source_eta", ""))[:60]})
    df = pd.DataFrame(fil)
    df.to_csv(os.path.join(out, "tabla3_tecnologias.csv"), index=False)
    _md(df, os.path.join(out, "tabla3_tecnologias.md"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultados", required=True)
    ap.add_argument("--idioma", choices=["es", "en"], default="es")
    ap.add_argument("--etiqueta", default="v4")
    ap.add_argument("--sin-mapa", action="store_true")
    a = ap.parse_args()
    out = os.path.join(a.resultados, "Paper", a.idioma)
    os.makedirs(out, exist_ok=True)
    o3 = pd.read_csv(os.path.join(a.resultados, "O3", f"O3_resumen_estaciones_{a.etiqueta}.csv"))
    o2 = pd.read_csv(os.path.join(a.resultados, "Fase3", f"cierre_{a.etiqueta}", f"F3_O2_por_estacion_{a.etiqueta}.csv"))
    o3["fraccion_difusa_energia"] = o3.estacion.map(o2.set_index("estacion").fraccion_difusa_energia)
    if not a.sin_mapa:
        fig1(o3, a.idioma, os.path.join(out, "fig1_mapa.png"))
    fig2(a.idioma, os.path.join(out, "fig2_esquema.png"))
    tabla2(a.idioma, out)
    tabla3(a.idioma, out)
    print("done", out)


if __name__ == "__main__":
    main()
