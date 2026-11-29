"""Generates dataset v1 of BIPV_chain (production mode) for the 10 stations.

Usage (Windows, from the model_PV_python folder):
    .venv\\Scripts\\python.exe scripts\\generar_dataset_v1.py ^
        --data-raw "<data-raw folder>" ^
        --salida   "<output folder>\\bipv_python_v1"

Options:
    --estaciones BAR LQ ...   (all 10 by default)
    --rehacer                 recomputes even if the file already exists (skipped by default)
    --solo-serie / --superficie <name>   to run in parts

Output: <salida>/<EST>/techo/optima_norte.parquet, <EST>/fachada/vertical_*.parquet,
chain_manifest_v1.csv and log_generacion_v1.csv (rows, times and versions).
Requires pyarrow:  .venv\\Scripts\\python.exe -m pip install pyarrow
"""
import argparse
import os
import platform
import sys
import time

RAIZ_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ_REPO)

import pandas as pd  # noqa: E402

from bipv_chain import pipeline  # noqa: E402
from bipv_chain.solar.superficies import SUPERFICIES  # noqa: E402

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]


def _versiones():
    import numpy, pvlib, scipy, pyarrow
    return dict(python=platform.python_version(), pandas=pd.__version__, numpy=numpy.__version__,
                pvlib=pvlib.__version__, scipy=scipy.__version__, pyarrow=pyarrow.__version__,
                bipv=pipeline.VERSION)


def _ruta_sup(salida, est, sup):
    return os.path.join(salida, est, "techo" if sup == "optima_norte" else "fachada", f"{sup}.parquet")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-raw", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--rehacer", action="store_true")
    ap.add_argument("--solo-serie", action="store_true")
    ap.add_argument("--superficie", choices=SUPERFICIES)
    ap.add_argument("--etiqueta", default="v6", help="suffix of the log (v1, v2...; base of the paper: v4)")
    ap.add_argument("--modo-rayleigh", default="recortar", choices=["invalidar", "recortar", "ninguno"],
                    help="treatment of the Rayleigh limit on Dh (v1/v2: invalidar; v3: recortar)")
    ap.add_argument("--tl-ajustada", default=None,
                    help="CSV estacion,mes,TL_fit (revision_TL_v1.py): replaces the climatological TL at those stations")
    ap.add_argument("--cielo-despejado", default="mcclear", choices=["ineichen", "mcclear"],
                    help="clear sky for Ics/Kcs/DIRINDEX and the filter Gh<=1.5·Ics (mcclear: data-raw/datos_CAMS)")
    ap.add_argument("--aod", default="cams", choices=["cams", "tl"],
                    help="AOD of the spectral correction: cams (AOD500 of McClear verbose, base v5) or tl (inversion of the TL, v1–v4)")
    ap.add_argument("--pvgis-desfase", type=int, default=-30,
                    help="minutes added to the PVGIS label (v6: -30, HH:30 -> HH:00; v1–v5: 0)")
    ap.add_argument("--serie-base", default=None,
                    help="_trabajo folder of another dataset: reuses its series (Kd) and only recomputes Dh")
    a = ap.parse_args()
    pipeline.MODO_RAYLEIGH = a.modo_rayleigh
    pipeline.CIELO_DESPEJADO = a.cielo_despejado
    pipeline.AOD_FUENTE = a.aod
    pipeline.PVGIS_DESFASE_MIN = a.pvgis_desfase
    if a.tl_ajustada:
        import numpy as _np
        t = pd.read_csv(a.tl_ajustada)
        for est_, g in t.groupby("estacion"):
            if est_ in a.estaciones:
                v = _np.full(12, _np.nan)
                v[g["mes"].to_numpy(int) - 1] = g["TL_fit"].to_numpy(float)
                pipeline.TL_AJUSTADA[est_] = v
        print("Adjusted TL at:", sorted(pipeline.TL_AJUSTADA))
    if a.modo_rayleigh != "invalidar" or a.cielo_despejado != "ineichen":
        pipeline.VERSION = f"bipv_chain-produccion-{a.etiqueta}-rayleigh_{a.modo_rayleigh}" + ("-TLajustada" if a.tl_ajustada else "") + ("-mcclear" if a.cielo_despejado == "mcclear" else "") + ("-aodcams" if a.aod == "cams" else "") + ("-pvgis%+d" % a.pvgis_desfase if a.pvgis_desfase else "")

    pipeline.fijar_raiz_datos(a.data_raw)
    os.makedirs(a.salida, exist_ok=True)
    trabajo = os.path.join(a.salida, "_trabajo")
    os.makedirs(trabajo, exist_ok=True)
    ver = _versiones()
    print("Versiones:", ver)
    log_path = os.path.join(a.salida, f"log_generacion_{a.etiqueta}.csv")
    sups = [a.superficie] if a.superficie else list(SUPERFICIES)

    for est in a.estaciones:
        t0 = time.time()
        serie_path = os.path.join(trabajo, f"serie_{est}_produccion.parquet")
        base = os.path.join(a.serie_base, f"serie_{est}_produccion.parquet") if a.serie_base else None
        if (a.rehacer or not os.path.exists(serie_path)) and base and os.path.exists(base):
            n = pipeline.serie_desde_base(est, trabajo, base)
            print(f"[{est}] series from {base} with Rayleigh '{a.modo_rayleigh}': {n} minutes ({time.time() - t0:.0f} s)")
        elif a.rehacer or not os.path.exists(serie_path):
            n = pipeline.serie(est, trabajo)
            print(f"[{est}] series: {n} minutes ({time.time() - t0:.0f} s)")
        else:
            n = len(pd.read_parquet(serie_path, columns=["Gh"]))
            print(f"[{est}] series already exists: {n} minutes")
        filas_log = []
        if not a.solo_serie:
            for sup in sups:
                destino = _ruta_sup(a.salida, est, sup)
                if os.path.exists(destino) and not a.rehacer:
                    print(f"[{est}] {sup}: already exists, skipped")
                    continue
                t1 = time.time()
                forma = pipeline.superficie(est, sup, trabajo, salida=a.salida)   # writes to <salida>/<EST>/...
                dt = time.time() - t1
                print(f"[{est}] {sup}: {forma[0]} rows x {forma[1]} columns ({dt:.0f} s)")
                filas_log.append(dict(estacion=est, superficie=sup, filas=forma[0], columnas=forma[1],
                                      segundos=round(dt, 1), fecha=time.strftime("%Y-%m-%d %H:%M:%S"), **ver))
        if filas_log:
            log = pd.DataFrame(filas_log)
            log.to_csv(log_path, mode="a", header=not os.path.exists(log_path), index=False)
    pipeline.manifiesto().to_csv(os.path.join(a.salida, "chain_manifest_v1.csv"), index=False)
    print("Done.")


if __name__ == "__main__":
    main()
