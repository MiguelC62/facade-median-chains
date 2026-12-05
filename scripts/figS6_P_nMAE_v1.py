"""Fig. S6 (nMAE maps of P, K40; mono-Si on the roof, CdTe on the façades), 5 Dec 2026: replaces figS_mapas_rMAE_P_K40.png
of figuras_suplementario_v1.py so that the supplement uses nMAE only (as the article).
    python scripts/figS6_P_nMAE_v1.py --resultados <03_Results> --salida <folder> [--idioma en|es]"""
import argparse, os, sys
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figuras_paper_v2_nmae as F2          # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--resultados", required=True); ap.add_argument("--salida", required=True)
ap.add_argument("--idioma", choices=["es", "en"], default="en"); ap.add_argument("--etiqueta", default="v7")
a = ap.parse_args()
t = dict(F2.F.T[a.idioma]); t.update(F2.EXTRA[a.idioma])
ag = pd.read_csv(os.path.join(a.resultados, "Fase3", f"base_{a.etiqueta}", f"F3_agrupado_mediana_estaciones_{a.etiqueta}.csv"))
p = ag[(ag.ensamble == "K40") & (((ag.superficie == "optima_norte") & (ag.etapa == "P_simono")) |
                                 ((ag.superficie != "optima_norte") & (ag.etapa == "P_thinfilm")))].copy()
p["modelo"] = p.modelo.str.replace(r"^P_", "Gc_", regex=True).str.replace(r"_(simono|thinfilm)$", "", regex=True)
p["etapa"] = "Gc"
os.makedirs(a.salida, exist_ok=True)
F2.fig4(p, t, os.path.join(a.salida, f"figS6_mapas_nMAE_P_K40_{a.idioma}.png"))
print("done", a.salida)
