"""Köppen-Geiger class of each station (for Starke3) from the maps of Beck et al. (2023).

Reads data-raw/koppen/<period>/koppen_geiger_<res>.tif (legend 1-30 in data-raw/koppen/legend.txt) at the point
of each station of datos_SMN/parametros_estaciones_tp.csv (plus the extra sites of --extra) and writes a table
with the class at 0.1° and at 1 km, the main group used by Starke3, the class of `parametros_estaciones_tp.csv`
and the 3x3 neighbours (to see whether the point falls on a border or on a coastal pixel).

Decision: the classes of the paper are those of the 1991-2020 map at 0.1°, which reproduces the 10
classes used; at 1 km only USH changes (Dfc instead of ET: coastal pixel, 4 of 8 neighbours are water).

Usage: python scripts/koppen_estaciones_v1.py --data-raw <data-raw> --salida <csv>
Needs rasterio (python -m pip install rasterio).
"""
import argparse
import csv
import os

import numpy as np
import rasterio

RES = {"0p1": "0,1°", "0p00833333": "1 km"}


def leyenda(data_raw):
    ley = {0: "agua"}
    for linea in open(os.path.join(data_raw, "koppen", "legend.txt"), encoding="utf-8"):
        p = linea.split()
        if len(p) > 2 and p[0].rstrip(":").isdigit():
            ley[int(p[0].rstrip(":"))] = p[1]
    return ley


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-raw", default=os.environ.get("BIPV_DATA_RAW", "data-raw"))
    ap.add_argument("--periodo", default="1991_2020")
    ap.add_argument("--extra", nargs="*", default=["SLC:40.7722:-111.95495"], help="nombre:lat:lon")
    ap.add_argument("--salida", required=True)
    a = ap.parse_args()
    ley = leyenda(a.data_raw)
    sitios = []
    with open(os.path.join(a.data_raw, "datos_SMN", "parametros_estaciones_tp.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            r = {k.strip(): v.strip() for k, v in r.items()}
            sitios.append((r["nombre"], float(r["latitud"]), float(r["longitud"]), r["kgc"]))
    for s in a.extra:
        n, la, lo = s.split(":")
        sitios.append((n, float(la), float(lo), ""))
    filas = []
    for n, la, lo, kgc in sitios:
        fila = {"estacion": n, "latitud": la, "longitud": lo, "kgc_parametros": kgc}
        for res, etq in RES.items():
            with rasterio.open(os.path.join(a.data_raw, "koppen", a.periodo, f"koppen_geiger_{res}.tif")) as src:
                i, j = src.index(lo, la)
                w = src.read(1, window=rasterio.windows.Window(j - 1, i - 1, 3, 3), boundless=True, fill_value=0)
            clase = ley[int(w[1, 1])]
            vals, cuenta = np.unique(np.delete(w.ravel(), 4), return_counts=True)
            fila[f"clase_{res}"] = clase
            fila[f"grupo_{res}"] = clase[0] if clase != "agua" else ""
            fila[f"vecinos_{res}"] = " ".join(f"{ley[int(v)]}:{c}" for v, c in zip(vals, cuenta))
        fila["coincide_0p1"] = (fila["grupo_0p1"] == kgc) if kgc else ""
        filas.append(fila)
    os.makedirs(os.path.dirname(os.path.abspath(a.salida)), exist_ok=True)
    with open(a.salida, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(filas[0]))
        w.writeheader()
        w.writerows(filas)
    for r in filas:
        print(f"{r['estacion']:5s} parametros {r['kgc_parametros'] or '-':2s} | 0,1° {r['clase_0p1']:4s} ({r['vecinos_0p1']}) "
              f"| 1 km {r['clase_0p00833333']:4s} ({r['vecinos_0p00833333']})")


if __name__ == "__main__":
    main()
