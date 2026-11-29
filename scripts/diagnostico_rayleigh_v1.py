"""Diagnostic of the Rayleigh filter on modelled Dh (author's request, 29 Sep).

Recomputes, from the Kd_<sep> of the dataset (without regenerating anything), which eligible minutes would be
invalidated by the Rayleigh limit (Long & Shi 2008, QCRad) with different thresholds, and the
resulting coverage of common rows (Dh K10 and K8). R0 reproduces the production filter.

    python scripts/diagnostico_rayleigh_v1.py --dataset <bipv_python_v2> --salida <03_Results/Fase3/rayleigh>

Variants (invalidation condition, always with Gh > 50 and Dh/Gh < 0.8, as in QCRad):
  R0      Dh < RL - 1           (production)
  A5/A10/A20/A30   Dh < RL - δ   (absolute tolerance, W m-2)
  F90/F80/F70/F50  Dh < f·RL - 1 (relative tolerance)
  U3/U5   Dh < RL - max(1, u·Gh), u = 3 % or 5 % (uncertainty of Gh, which passes entirely to Dh
          in the models that estimate DNI and obtain Dh as a residual)
  SIN     no Rayleigh filter (the BSRN upper bound is kept)
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

RAIZ_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ_REPO)
from bipv_chain.separacion import MODELOS, limite_rayleigh   # noqa: E402
from bipv_chain.pipeline import parametros                    # noqa: E402
from bipv_chain import analisis as AN                         # noqa: E402

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
VARIANTES = {"R0": ("abs", 1), "A5": ("abs", 5), "A10": ("abs", 10), "A20": ("abs", 20), "A30": ("abs", 30),
             "F90": ("rel", .9), "F80": ("rel", .8), "F70": ("rel", .7), "F50": ("rel", .5),
             "U3": ("gh", .03), "U5": ("gh", .05), "SIN": (None, None)}
K8 = [m for m in MODELOS if m not in ("DIRINDEX", "Paulescu1")]


def estacion(dataset, est):
    cols = ["Tm_utc", "Gh", "Z", "cosZ", "Ion", "kt"] + [f"Kd_{m}" for m in MODELOS] + [f"Dh_{m}" for m in MODELOS]
    d = pq.read_table(AN.ruta_superficie(dataset, est, "optima_norte"), columns=cols).to_pandas()
    mk = pd.read_parquet(AN.archivo_mascaras(dataset, est),
                         columns=["valido_medicion", "hora_aceptada_75", "comun_Dh_K10", "comun_Dh_K8_sinDIRINDEX_Paulescu1"])
    eleg = (mk["valido_medicion"] & mk["hora_aceptada_75"]).to_numpy()
    d, mk = d[eleg].reset_index(drop=True), mk[eleg].reset_index(drop=True)
    Gh = d["Gh"].to_numpy(float)
    RL = limite_rayleigh(d["Z"].to_numpy(float), parametros(est)["elevacion"])
    sup = 0.75 * d["Ion"].to_numpy(float) * np.maximum(d["cosZ"].to_numpy(float), 1e-3) ** 1.2 + 30
    base_cond = Gh > 50
    fil_mod, fil_cob, fil_def = [], [], []
    ok_var = {v: {} for v in VARIANTES}
    for m in MODELOS:
        with np.errstate(invalid="ignore"):
            Dh = np.minimum(np.maximum(d[f"Kd_{m}"].to_numpy(float) * Gh, 0), Gh)
            frac = Dh / np.maximum(Gh, 1e-6)
            fin_sup = np.isfinite(Dh) & (Dh >= -2) & (Dh <= sup)
            cond = base_cond & (frac < 0.8)
        for v, (tipo, p) in VARIANTES.items():
            if tipo is None:
                viola = np.zeros(len(Dh), bool)
            elif tipo == "abs":
                viola = cond & (Dh < RL - p)
            elif tipo == "rel":
                viola = cond & (Dh < p * RL - 1)
            else:   # tolerance = uncertainty of Gh (u·Gh), for Dh = Gh - DNI·cosZ
                viola = cond & (Dh < RL - np.maximum(1, p * Gh))
            ok = fin_sup & ~viola
            ok_var[v][m] = ok
            fil_mod.append({"estacion": est, "modelo": m, "variante": v, "n_elegibles": len(Dh),
                            "pct_invalida_rayleigh": 100 * viola.mean(), "pct_invalida_total": 100 * (~ok).mean()})
        if m in ("DIRINDEX", "Paulescu1"):
            v0 = cond & (Dh < RL - 1)
            if v0.any():
                dfc = RL[v0] - Dh[v0]
                fil_def.append({"estacion": est, "modelo": m, "n_viola_R0": int(v0.sum()),
                                "deficit_p50_Wm2": np.median(dfc), "deficit_p90_Wm2": np.percentile(dfc, 90),
                                "Dh_sobre_RL_p50": np.median(Dh[v0] / RL[v0]), "Dh_sobre_RL_p10": np.percentile(Dh[v0] / RL[v0], 10),
                                "RL_p50_Wm2": np.median(RL[v0]), "kt_p50": np.median(d["kt"].to_numpy()[v0]),
                                "pct_kt_mayor_0_7": 100 * (d["kt"].to_numpy()[v0] > 0.7).mean(),
                                "Z_p50": np.median(d["Z"].to_numpy()[v0]),
                                "Dh_modelo_p50": np.median(Dh[v0]),
                                "Dh_mediana_otros8_p50": np.nanmedian(np.nanmedian(
                                    np.column_stack([d[f"Dh_{k}"].to_numpy(float)[v0] for k in K8]), axis=1))})
    for v in VARIANTES:
        k10 = np.logical_and.reduce([ok_var[v][m] for m in MODELOS])
        k8 = np.logical_and.reduce([ok_var[v][m] for m in K8])
        fil_cob.append({"estacion": est, "variante": v, "cob_K10_pct": 100 * k10.mean(), "cob_K8_pct": 100 * k8.mean(),
                        "ganancia_K10_vs_R0_pp": np.nan})
    # check: R0 must reproduce the production masks
    k10_r0 = np.logical_and.reduce([ok_var["R0"][m] for m in MODELOS])
    k8_r0 = np.logical_and.reduce([ok_var["R0"][m] for m in K8])
    ctrl = {"estacion": est, "difs_K10": int((k10_r0 != mk["comun_Dh_K10"].to_numpy()).sum()),
            "difs_K8": int((k8_r0 != mk["comun_Dh_K8_sinDIRINDEX_Paulescu1"].to_numpy()).sum())}
    cob = pd.DataFrame(fil_cob)
    cob["ganancia_K10_vs_R0_pp"] = cob["cob_K10_pct"] - cob.loc[cob.variante == "R0", "cob_K10_pct"].iloc[0]
    return pd.DataFrame(fil_mod), cob, pd.DataFrame(fil_def), ctrl


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--data-raw", default=None, help="data-raw folder (parametros_estaciones_tp.csv)")
    a = ap.parse_args()
    if a.data_raw:
        from bipv_chain import pipeline as _pl
        _pl.fijar_raiz_datos(a.data_raw)
    os.makedirs(a.salida, exist_ok=True)
    M, C, D, K = [], [], [], []
    for est in a.estaciones:
        m, c, dd, k = estacion(a.dataset, est)
        M.append(m); C.append(c); D.append(dd); K.append(k)
        print(est, k, flush=True)
    pd.concat(M).to_csv(os.path.join(a.salida, "rayleigh_invalidacion_por_modelo_v1.csv"), index=False)
    pd.concat(C).to_csv(os.path.join(a.salida, "rayleigh_cobertura_por_variante_v1.csv"), index=False)
    pd.concat(D).to_csv(os.path.join(a.salida, "rayleigh_deficit_DIRINDEX_Paulescu1_v1.csv"), index=False)
    pd.DataFrame(K).to_csv(os.path.join(a.salida, "rayleigh_control_R0_v1.csv"), index=False)


if __name__ == "__main__":
    main()
