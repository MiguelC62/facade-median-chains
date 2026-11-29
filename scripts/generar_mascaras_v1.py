"""Phase 2: generates mascaras_v1.parquet per station and the O3 tables.

Usage: python scripts/generar_mascaras_v1.py --dataset <bipv_python_v1> --data-raw <data-raw>
         --o3 <BIPV-Project/03_Results/O3> [--estaciones ...]
"""
import argparse
import json
import os
import platform
import sys
import time

RAIZ_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ_REPO)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pyarrow.parquet as pq  # noqa: E402

from bipv_chain import pipeline  # noqa: E402

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]


def tablas_o3(base, est, m, horas):
    from bipv_chain.separacion import MODELOS
    from bipv_chain.solar.superficies import SUPERFICIES
    from bipv_chain.pipeline import TEC
    par = pipeline.parametros(est)
    ref = pq.read_table(os.path.join(base, est, "techo", "optima_norte.parquet"),
                        columns=["Tm_utc", "Gh", "kt", "Albedo_MODIS", "albedo_fuente"] +
                        [f"Kd_{s}" for s in MODELOS] + [f"Dh_{s}" for s in MODELOS]).to_pandas()
    eleg = (m["valido_medicion"] & m["hora_aceptada_75"]).to_numpy()
    tm = pd.DatetimeIndex(ref["Tm_utc"])
    e = ref[eleg]
    kd_med = np.nanmedian(e[[f"Kd_{s}" for s in MODELOS]].to_numpy(), axis=1)
    h_sol = horas[horas["min_sol"] > 0]
    res = dict(estacion=est, latitud=par["latitud"], longitud=par["longitud"], elevacion=par["elevacion"],
               tp=par["tp"], kgc=par["kgc"], desde_utc=str(tm.min()), hasta_utc=str(tm.max()),
               dias_calendario=round((tm.max() - tm.min()).total_seconds() / 86400, 1),
               dias_con_datos=int(pd.Index(tm.floor("D")).nunique()),
               horas_con_sol=int(len(h_sol)), horas_aceptadas=int(h_sol["aceptada"].sum()),
               pct_horas_aceptadas=round(100 * h_sol["aceptada"].mean(), 2),
               minutos_validos=int(m["valido_medicion"].sum()), minutos_elegibles=int(eleg.sum()),
               pct_minutos_elegibles=round(100 * eleg.sum() / max(m["valido_medicion"].sum(), 1), 2),
               kt_medio=round(float(e["kt"].mean()), 3), kt_p10=round(float(e["kt"].quantile(.1)), 3),
               kt_p50=round(float(e["kt"].median()), 3), kt_p90=round(float(e["kt"].quantile(.9)), 3),
               GHI_medio=round(float(e["Gh"].mean()), 1), GHI_p50=round(float(e["Gh"].median()), 1),
               GHI_p90=round(float(e["Gh"].quantile(.9)), 1),
               fraccion_difusa_mediana=round(float(np.nanmedian(kd_med)), 3),
               fraccion_difusa_media=round(float(np.nanmean(kd_med)), 3),
               albedo_medio=round(float(e["Albedo_MODIS"].mean()), 3))
    af = e["albedo_fuente"].value_counts()
    for k in ("MODIS", "interpolado", "heuristico_nieve", "extrapolado_borde"):
        res[f"pct_albedo_{k}"] = round(100 * af.get(k, 0) / max(len(e), 1), 2)
    for c in [c for c in m.columns if c.startswith("comun_")]:
        res[f"pct_{c}"] = round(100 * m[c].sum() / max(eleg.sum(), 1), 2)
    # accepted hours per month
    hm = h_sol.assign(mes=h_sol.index.tz_convert("UTC").strftime("%Y-%m")).groupby("mes").agg(
        horas_con_sol=("min_sol", "size"), horas_aceptadas=("aceptada", "sum"))
    hm.insert(0, "estacion", est)
    # coverage per separation model (Dh) and per chain (Gc and P), over eligible minutes
    cob = []
    for s in MODELOS:
        cob.append(dict(estacion=est, superficie="(todas)", variable="Dh", cadena=s,
                        pct_cobertura=round(100 * np.isfinite(e[f"Dh_{s}"].to_numpy()).mean(), 2)))
    fams = ("muneer", "perez", "perezd", "hdkr", "bugler", "lj")
    for sup in SUPERFICIES:
        tecs = [c for c, _ in TEC[sup]]
        cols = [f"Gc_{s}_{f}" for f in fams for s in MODELOS] + [f"P_{s}_{f}_{c}" for c in tecs for f in fams for s in MODELOS]
        d = pq.read_table(os.path.join(base, est, "techo" if sup == "optima_norte" else "fachada", f"{sup}.parquet"),
                          columns=cols).to_pandas()[eleg]
        for f in fams:
            for s in MODELOS:
                cob.append(dict(estacion=est, superficie=sup, variable="Gc", cadena=f"{s}_{f}",
                                pct_cobertura=round(100 * np.isfinite(d[f"Gc_{s}_{f}"].to_numpy()).mean(), 2)))
                for c in tecs:
                    cob.append(dict(estacion=est, superficie=sup, variable=f"P_{c}", cadena=f"{s}_{f}",
                                    pct_cobertura=round(100 * np.isfinite(d[f"P_{s}_{f}_{c}"].to_numpy()).mean(), 2)))
        del d
    return pd.DataFrame([res]), hm.reset_index(), pd.DataFrame(cob)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--data-raw", required=True)
    ap.add_argument("--o3", required=True)
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--etiqueta", default="v4", help="dataset version: names of masks, O3 and json")
    ap.add_argument("--solo-consolidar", action="store_true")
    a = ap.parse_args()
    v = a.etiqueta
    pipeline.fijar_raiz_datos(a.data_raw)
    import bipv_chain.mascaras as MSK
    MSK.RAIZ_DATOS = a.data_raw
    os.makedirs(a.o3, exist_ok=True)
    for est in ([] if a.solo_consolidar else a.estaciones):
        t0 = time.time()
        m, horas = MSK.construir(a.dataset, est)
        m.to_parquet(os.path.join(a.dataset, est, f"mascaras_{v}.parquet"), compression="zstd")
        r, hm, cob = tablas_o3(a.dataset, est, m, horas)
        r.to_csv(os.path.join(a.o3, f"_o3_resumen_{est}.csv"), index=False)
        hm.to_csv(os.path.join(a.o3, f"_o3_horas_mes_{est}.csv"), index=False)
        cob.to_csv(os.path.join(a.o3, f"_o3_cobertura_{est}.csv"), index=False)
        print(f"[{est}] masks and O3 done ({time.time() - t0:.0f} s): "
              f"eligible {r['minutos_elegibles'][0]} of {r['minutos_validos'][0]}, "
              f"K40 roof {r['pct_comun_K40_optima_norte'][0]} %")
    # consolidate whatever exists
    import glob
    for pref, nombre in (("_o3_resumen_", f"O3_resumen_estaciones_{v}.csv"), ("_o3_horas_mes_", f"O3_horas_aceptadas_por_mes_{v}.csv"),
                         ("_o3_cobertura_", f"O3_cobertura_por_cadena_{v}.csv")):
        fs = sorted(glob.glob(os.path.join(a.o3, pref + "*.csv")))
        if fs:
            pd.concat([pd.read_csv(f) for f in fs], ignore_index=True).to_csv(os.path.join(a.o3, nombre), index=False)
    import numpy, pvlib
    try:   # actual version of the dataset (Parquet metadata), not that of the module
        import pyarrow.parquet as _pq
        _md = _pq.read_schema(os.path.join(a.dataset, a.estaciones[0], "techo", "optima_norte.parquet")).metadata or {}
        codigo = _md.get(b"bipv_version", pipeline.VERSION.encode()).decode()
    except Exception:
        codigo = pipeline.VERSION
    meta = dict(version=f"dataset_congelado_{v}", fecha=time.strftime("%Y-%m-%d %H:%M:%S"), codigo=codigo, fuente_smn=pipeline.ARCHIVO_SMN["produccion"],
                criterios={"valido_medicion": f"row of dataset {v} with mask_solar",
                           "hora_aceptada_75": "> 75 % valid minutes over minutes with geometric sun (Z<85, Ioh>20, cosZ>0.10), UTC hour",
                           "comun_*": "eligible and all chains of the ensemble with data; Gc and P of the 2 technologies"},
                ensambles_Gc_P={k: {"separacion": list(v[0]), "transposicion": list(v[1]), "K": len(v[0]) * len(v[1])}
                                for k, v in MSK.ENS_GC.items()},
                ensambles_Dh={k: list(v) for k, v in MSK.ENS_DH.items()},
                versiones=dict(python=platform.python_version(), pandas=pd.__version__, numpy=numpy.__version__, pvlib=pvlib.__version__))
    with open(os.path.join(a.dataset, f"dataset_congelado_{v}.json"), "w", encoding="utf-8") as f:
        json.dump(meta, f, ensure_ascii=False, indent=2)


if __name__ == "__main__":
    main()
