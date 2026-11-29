"""Figures S9 (verification) and S10 (ranking) of the SLC site from another results folder (18 Nov 2026: sum-of-components
reference, decision C1). Does not modify figura_slc_v1.py, figura_slc_ranking_v1.py or figuras_suplementario_grandes_v1.py:
  --figura s9 : figura_slc_v1 with the enlarged font of figuras_suplementario_grandes_v1 (as in v1.5)
  --figura s10: figura_slc_ranking_v1 as it is (also writes tablaS14_SLC_ranking.csv)
Usage: python figuras_slc_v2.py --figura s9|s10 --entrada <verif_C> --salida <folder>
"""
import argparse, os, sys

ap = argparse.ArgumentParser(); ap.add_argument("--figura", choices=["s9", "s10"], required=True)
ap.add_argument("--entrada", required=True); ap.add_argument("--salida", required=True)
a = ap.parse_args(); os.makedirs(a.salida, exist_ok=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
if a.figura == "s9":
    import figuras_suplementario_grandes_v1  # noqa: F401,E402  (applies the font enlargement to savefig)
    import figura_slc_v1 as F                 # noqa: E402
    sys.argv = ["figura_slc_v1.py", "--entrada", a.entrada, "--salida", os.path.join(a.salida, "figS_SLC_verificacion.png")]
else:
    import figura_slc_ranking_v1 as F         # noqa: E402
    sys.argv = ["figura_slc_ranking_v1.py", "--entrada", a.entrada, "--salida", a.salida]
F.main()
print("done", a.salida)
