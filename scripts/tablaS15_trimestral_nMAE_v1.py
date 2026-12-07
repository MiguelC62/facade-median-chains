"""Table S15 (quarterly stability), nMAE of Gc by quarter, v1 (5 Dec 2026).

Same rows and quarters as g10_estacion() of g10_o1_o2_fase3_v1.py, with nMAE (MAE against the K40 consensus
divided by the mean of the consensus) instead of rMAE. rMAE is also written as a check: it reproduces
F3_G10_trimestral_resumen_v7.csv exactly.

    python scripts/tablaS15_trimestral_nMAE_v1.py --datos <folder with bipv_python_v7> --salida <folder>
           [--estaciones BAR BSAS ...] [--solo-resumen]

Writes g10n_<station>.csv for each station and S15_nMAE.csv (median across stations by surface and quarter).
Requires the 1-min SMN dataset (one station takes a few minutes).
"""
import argparse, glob, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from bipv_chain import analisis as AN

EST = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_sur", "vertical_oeste"]
TRIM = {12: "DEF", 1: "DEF", 2: "DEF", 3: "MAM", 4: "MAM", 5: "MAM",
        6: "JJA", 7: "JJA", 8: "JJA", 9: "SON", 10: "SON", 11: "SON"}

ap = argparse.ArgumentParser()
ap.add_argument("--datos", required=True); ap.add_argument("--salida", required=True)
ap.add_argument("--estaciones", nargs="+", default=EST); ap.add_argument("--solo-resumen", action="store_true")
a = ap.parse_args(); os.makedirs(a.salida, exist_ok=True)
ds = os.path.join(a.datos, "bipv_python_v7")

if not a.solo_resumen:
    for est in a.estaciones:
        res = []
        for sup in SUP:
            tm, sel = AN.filas(ds, est, f"comun_K40_{sup}")
            t = pd.DatetimeIndex(tm[sel]).tz_convert("UTC")
            tri = np.array([TRIM[m] for m in t.month])
            X = AN.cargar_etapa(ds, est, sup, AN.cadenas("Gc", "K40"), sel, tm)
            cons = np.median(X, 1); A = np.abs(X - cons[:, None])
            for q in ("DEF", "MAM", "JJA", "SON"):
                m = tri == q
                if not m.any():
                    continue
                mae = A[m].mean(0)
                res.append({"estacion": est, "superficie": sup, "trimestre": q, "n_minutos": int(m.sum()),
                            "rMAE_mediana": float(np.median(100 * mae / np.median(cons[m]))),
                            "nMAE_mediana": float(np.median(100 * mae / cons[m].mean()))})
            del X, A
        pd.DataFrame(res).to_csv(os.path.join(a.salida, f"g10n_{est}.csv"), index=False)
        print("done", est, flush=True)

d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(a.salida, "g10n_*.csv")))])
r = d.groupby(["superficie", "trimestre"])[["rMAE_mediana", "nMAE_mediana"]].median().round(2).reset_index()
r.to_csv(os.path.join(a.salida, "S15_nMAE.csv"), index=False); print(r.to_string(index=False))
