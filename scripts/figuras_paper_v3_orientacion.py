"""Figures of paper v1.5 (11 Nov 2026): same figures as figuras_paper_v2_nmae.py (3, 4, components, stations)
and figuras_paper_v1.fig6 (ranking), with the surfaces named by their orientation to the equator (equator-/pole-facing,
author's decision of 10 Nov) and the components figure without the clear-sky rows (A2), as in Table 7.
It does not modify the original scripts: it changes the labels in memory.

    python scripts/figuras_paper_v3_orientacion.py --resultados <BIPV-Project/03_Results> --salida <folder>
"""
import argparse, os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figuras_paper_v1 as F          # noqa: E402
import figuras_paper_v2_nmae as V2    # noqa: E402
import figuras_fase4_v1 as F4         # noqa: E402

SUP_EN = {"optima_norte": "Roof (optimal tilt)", "vertical_norte": "Equator-facing", "vertical_este": "Façade E",
          "vertical_oeste": "Façade W", "vertical_sur": "Pole-facing"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultados", required=True); ap.add_argument("--salida", required=True)
    ap.add_argument("--etiqueta", default="v7")
    a = ap.parse_args(); R, et = a.resultados, a.etiqueta
    F.T["en"]["sup"] = dict(SUP_EN)
    keep = [i for i, c in enumerate(F4.COMP) if c[0] != "A2"]
    F4.COMP[:] = [F4.COMP[i] for i in keep]
    t = dict(F.T["en"]); t.update(V2.EXTRA["en"])
    t["comps"] = [F.T["en"]["comps"][i] for i in keep]
    os.makedirs(a.salida, exist_ok=True)
    b = os.path.join(R, "Fase3", f"base_{et}")
    p1 = pd.read_csv(os.path.join(b, f"F3_P1_{et}.csv"))
    V2.fig3(p1, t, os.path.join(a.salida, "fig3_propagacion.png"))
    V2.fig4(pd.read_csv(os.path.join(b, f"F3_agrupado_mediana_estaciones_{et}.csv")), t, os.path.join(a.salida, "fig4_mapas_nMAE_Gc.png"))
    t5 = V2.aplicar_fase7(pd.read_csv(os.path.join(R, "Etapa1_revision", f"tabla5_por_estacion_{et}.csv")), R, et)
    V2.fig_componentes(t5, t, os.path.join(a.salida, "fig7_componentes.png"), ambas=False)
    V2.fig_componentes(t5, t, os.path.join(a.salida, "figS_componentes_perovskita.png"))
    V2.fig9(pd.read_csv(os.path.join(R, "Fase3", f"cierre_{et}", f"F3_O2_por_estacion_{et}.csv")), p1, t, os.path.join(a.salida, "fig8_O2.png"))
    F.fig6(pd.read_csv(os.path.join(b, f"F3_metricas_ranking_{et}.csv")), t, os.path.join(a.salida, "fig6_ranking.png"))
    print("done:", a.salida)


if __name__ == "__main__":
    main()
