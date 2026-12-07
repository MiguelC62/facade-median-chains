"""Table S16 (sensitivity to the clear-sky input), nMAE of Gc, v1 (5 Dec 2026).

Compares the base dataset (v7, McClear) with v3 (Ineichen-Perez, climatological Linke turbidity) and v3TL
(Ineichen-Perez, Linke turbidity fitted to clear minutes) on the minutes common to both datasets, with nMAE
(MAE against the K40 consensus divided by the mean of the consensus) instead of rMAE. rMAE is also written
as a check: it reproduces the original values of a2_turbidez_fase4_v1.py exactly.

    python scripts/tablaS16_cielo_despejado_nMAE_v1.py --datos <folder with bipv_python_v7, _v3, _v3TL>
           --salida <folder> [--variantes v3 v3TL] [--estaciones BAR ...] [--solo-resumen]

Writes a2n_<variant>_<station>.csv and S16_nMAE.csv (LQ, and median across the other stations; v3TL exists
only where the turbidity could be fitted). Requires the 1-min SMN datasets.
"""
import argparse, glob, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from bipv_chain import analisis as AN

EST = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_sur", "vertical_oeste"]

ap = argparse.ArgumentParser()
ap.add_argument("--datos", required=True); ap.add_argument("--salida", required=True)
ap.add_argument("--variantes", nargs="+", default=["v3", "v3TL"])
ap.add_argument("--estaciones", nargs="+", default=EST); ap.add_argument("--solo-resumen", action="store_true")
a = ap.parse_args(); os.makedirs(a.salida, exist_ok=True)
base = os.path.join(a.datos, "bipv_python_v7")

if not a.solo_resumen:
    for var in a.variantes:
        alt = os.path.join(a.datos, f"bipv_python_{var}")
        for est in a.estaciones:
            out = []
            for sup in SUP:
                try:
                    tb, sb = AN.filas(base, est, f"comun_K40_{sup}"); ta, sa = AN.filas(alt, est, f"comun_K40_{sup}")
                except Exception as e:  # station not available in this variant
                    print(var, est, "skip", e); break
                ib = pd.DatetimeIndex(tb).asi8; ia = pd.DatetimeIndex(ta).asi8
                com = np.intersect1d(ib[sb], ia[sa])
                row = {"variante": var, "estacion": est, "superficie": sup}
                for lab, ds, sel in (("base", base, sb & np.isin(ib, com)), ("alt", alt, sa & np.isin(ia, com))):
                    X = AN.cargar_etapa(ds, est, sup, AN.cadenas("Gc", "K40"), sel)
                    c = np.median(X, 1); mae = np.abs(X - c[:, None]).mean(0)
                    row[f"rMAE_{lab}"] = float(np.median(100 * mae / np.median(c)))
                    row[f"nMAE_{lab}"] = float(np.median(100 * mae / c.mean())); del X
                out.append(row)
            if out:
                pd.DataFrame(out).to_csv(os.path.join(a.salida, f"a2n_{var}_{est}.csv"), index=False)
                print("done", var, est, flush=True)

d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(a.salida, "a2n_*.csv")))])
d["grupo"] = np.where(d.estacion == "LQ", "LQ", "sin LQ")
r = (d.groupby(["variante", "grupo", "superficie"])[["nMAE_base", "nMAE_alt", "rMAE_base", "rMAE_alt"]]
     .median().round(2).reset_index())
r.to_csv(os.path.join(a.salida, "S16_nMAE.csv"), index=False); print(r.to_string(index=False))
