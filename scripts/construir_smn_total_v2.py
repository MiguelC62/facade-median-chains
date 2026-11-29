"""Builds SMN_total_v2.csv from the original SMN xlsx files.

Replaces SMN_total.csv (built from the *_f.csv files). Same format:
FECHA = "YYYY-MM-DDTHH:MM:SSZ" with the digits in local time UTC-3 (the "Z" is kept for
compatibility with bipv_chain.tiempo), LUGAR, RAD (W m-2, 2 decimals).

Steps per station:
 1. Reading of each sheet (bipv_chain.insumos.crudos_smn): minute rounded, not truncated.
 2. Time convention of the file -> local time UTC-3. Checked with the GHI-sun offset on clear
    days (BSAS, LQ, MDZ and USH come in UTC: +180 min).
 3. Rows without date or without RAD, and dates outside the period of the file: dropped.
 4. Duplicated time stamps: if all copies have the same value one is kept; if they differ,
    all are dropped (it is not known which one is right).
 5. Periods with the logger clock shifted (EXCLUSIONES), detected by sunrise/sunset.
 6. Sensor out of service: GHI < 5 W m-2 with Z < 60 degrees.

    python scripts/construir_smn_total_v2.py --crudos <datos_SMN> --scratch <dir> --estaciones BAR ...   (step 1)
    python scripts/construir_smn_total_v2.py --scratch <dir> --salida <crudos_filtrados> --escribir        (step 2)
"""
import argparse, glob, os, sys
import numpy as np, pandas as pd, pvlib

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from bipv_chain.insumos.crudos_smn import leer_estacion

ORDEN = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
EN_UTC = {"BSAS", "LQ", "MDZ", "USH"}  # all its sheets
# Periods to exclude, in local time UTC-3: [from, to)
EXCLUSIONES = [
    ("RGL", "2023-05-23 01:02", "2023-06-26 11:39",
     "reloj atrasado ~44 min: retroceso de 41 min el 23-05 01:43 y salto de +44 min el 26-06 10:55"),
    ("USH", "2023-06-29 10:31", "2023-09-24 13:38",
     "reloj corrido tras reinicio del CR1000 (29-06): deriva de -20 a -110 min en jul, -400 min del 08-08 al 24-09 (nota del SMN en el xlsx)"),
    ("USH", "2023-10-16 20:19", "2024-01-01 00:00",
     "reloj atrasado ~40 min desde el 16-10 (CR1000) hasta el final del archivo"),
    ("TUC", "2018-09-01 00:00", "2018-11-14 15:47",
     "reloj adelantado ~8-9 min desde el cambio de registrador (sep-2018) hasta que se atrasa 9 min el 14-11 15:46 (bloque repetido)"),
]




def procesar(crudos, est, par):
    x = leer_estacion(crudos, est)
    r = {"estacion": est, "filas_xlsx": len(x)}
    if est in EN_UTC:
        x["t"] = x["t"] - pd.Timedelta(hours=3)
    r["convencion_xlsx"] = "UTC" if est in EN_UTC else "local UTC-3"
    sin = x["t"].isna() | x["RAD"].isna()
    r["sin_fecha_o_valor"] = int(sin.sum()); x = x[~sin]
    ini, fin = x["t"].quantile(0.0001), x["t"].quantile(0.9999)
    fuera = (x["t"] < ini - pd.Timedelta(days=30)) | (x["t"] > fin + pd.Timedelta(days=30))
    r["fecha_fuera_de_periodo"] = int(fuera.sum()); x = x[~fuera]
    dup = x["t"].duplicated(keep=False)
    rango = x[dup].groupby("t")["RAD"].transform(lambda v: v.max() - v.min())
    conflicto = pd.Series(False, index=x.index); conflicto[rango.index] = rango > 0.005
    r["duplicados_identicos_quitados"] = int((dup & ~conflicto).sum() - x.loc[dup & ~conflicto, "t"].nunique())
    r["duplicados_en_conflicto_quitados"] = int(conflicto.sum())
    x = x[~conflicto].drop_duplicates("t").sort_values("t")
    exc = pd.Series(False, index=x.index)
    for e, a, b, _ in EXCLUSIONES:
        if e == est:
            exc |= (x["t"] >= a) & (x["t"] < b)
    r["reloj_corrido_quitados"] = int(exc.sum()); x = x[~exc]
    p = par.loc[est]
    tu = pd.DatetimeIndex(x["t"]).tz_localize("UTC") + pd.Timedelta(hours=3)
    z = pvlib.solarposition.get_solarposition(tu, p.latitud, p.longitud, altitude=p.elevacion,
                                              method="nrel_numpy")["apparent_zenith"].to_numpy()
    sensor = (z < 60) & (x["RAD"].to_numpy() < 5)
    r["sensor_fuera_quitados"] = int(sensor.sum()); x = x[~sensor]
    r["filas_finales"] = len(x); r["desde_local"] = x["t"].min(); r["hasta_local"] = x["t"].max()
    return x[["t", "RAD"]].assign(LUGAR=est), r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--crudos"); ap.add_argument("--scratch", required=True); ap.add_argument("--salida")
    ap.add_argument("--estaciones", nargs="*", default=[]); ap.add_argument("--escribir", action="store_true")
    a = ap.parse_args()
    if a.estaciones:
        par = pd.read_csv(os.path.join(a.crudos, "parametros_estaciones_tp.csv")).set_index("nombre")
        for est in a.estaciones:
            x, r = procesar(a.crudos, est, par)
            x.to_parquet(os.path.join(a.scratch, f"v2_{est}.parquet"))
            pd.DataFrame([r]).to_csv(os.path.join(a.scratch, f"v2_resumen_{est}.csv"), index=False)
            print(r, flush=True)
    if a.escribir:
        partes = [pd.read_parquet(os.path.join(a.scratch, f"v2_{e}.parquet")) for e in ORDEN]
        d = pd.concat(partes, ignore_index=True)
        out = pd.DataFrame({"FECHA": d["t"].dt.strftime("%Y-%m-%dT%H:%M:%SZ"), "LUGAR": d["LUGAR"],
                            "RAD": d["RAD"].round(2)})
        out.to_csv(os.path.join(a.salida, "SMN_total_v2.csv"), index=False)
        pd.concat([pd.read_csv(os.path.join(a.scratch, f"v2_resumen_{e}.csv")) for e in ORDEN]).to_csv(
            os.path.join(a.salida, "SMN_total_v2_resumen.csv"), index=False)
        pd.DataFrame(EXCLUSIONES, columns=["estacion", "desde_local", "hasta_local", "motivo"]).to_csv(
            os.path.join(a.salida, "SMN_total_v2_exclusiones.csv"), index=False)
        print(len(out), "rows written")


if __name__ == "__main__":
    main()
