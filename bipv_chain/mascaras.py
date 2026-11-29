"""Phase 2: masks that freeze the dataset.

Dataset v1 is not modified. Per station, `mascaras_v1.parquet` is written, with one
row per minute of the dataset (same order as each surface file) and boolean
columns that define which minutes enter each ensemble.

Definitions:
  valido_medicion   the minute passed the measurement filters (dataset row with
                    mask_solar): Gh <= 1.5·Ics, BSRN PPL/ERL, kt and psi defined.
  hora_aceptada_75  its UTC hour has MORE than 75 % valid minutes, over the total
                    minutes of the hour with geometric sun (same condition as
                    mask_solar: Z < 85°, Ioh > 20, cosZ > 0.10), on the full grid
                    of the station period.
  elegible          valido_medicion & hora_aceptada_75.
  comun_*           elegible & all chains of the ensemble with data (Dh; or Gc and P of
                    the 2 technologies of the surface).

Ensembles (K = number of chains):
  Dh:  K10 (base), K9 without DIRINDEX, K8 without DIRINDEX and Paulescu1
  Gc/P per surface: K40 (base), K36 without DIRINDEX, K32 without DIRINDEX and Paulescu1,
       K50_I1 (base + perezd), K50_I2 (base + lj)
"""

import os

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from .separacion import MODELOS
from .solar.posicion import solsep, mascara_solar
from .solar.superficies import SUPERFICIES
from .pipeline import BASE_K40, TEC, parametros, RAIZ_DATOS

SIN_DIRINDEX = [m for m in MODELOS if m != "DIRINDEX"]
SIN_DI_PA = [m for m in MODELOS if m not in ("DIRINDEX", "Paulescu1")]
ENS_GC = {
    "K40": (MODELOS, BASE_K40),
    "K36_sinDIRINDEX": (SIN_DIRINDEX, BASE_K40),
    "K32_sinDIRINDEX_Paulescu1": (SIN_DI_PA, BASE_K40),
    "K50_I1": (MODELOS, BASE_K40 + ("perezd",)),
    "K50_I2_LJ": (MODELOS, BASE_K40 + ("lj",)),
}
ENS_DH = {"K10": MODELOS, "K9_sinDIRINDEX": SIN_DIRINDEX, "K8_sinDIRINDEX_Paulescu1": SIN_DI_PA}


def _ruta(base, est, sup):
    return os.path.join(base, est, "techo" if sup == "optima_norte" else "fachada", f"{sup}.parquet")


def horas_aceptadas(tm_validos, est, smn_trabajo=None):
    """Boolean series per UTC hour: > 75 % valid minutes over minutes with sun."""
    par = parametros(est)
    tm = pd.DatetimeIndex(tm_validos).tz_convert("UTC")
    if smn_trabajo and os.path.exists(smn_trabajo):
        s = pd.read_parquet(smn_trabajo, columns=["Tm_utc"])["Tm_utc"]
        ini, fin = s.min(), s.max()
    else:
        ini, fin = tm.min(), tm.max()
    grilla = pd.date_range(ini.floor("h"), fin.ceil("h"), freq="1min", inclusive="left")
    sp = solsep(grilla, par["latitud"], par["longitud"], 3.0, par["elevacion"], modo="produccion")
    sol, _ = mascara_solar(sp["Z"], sp["Ioh"])
    den = pd.Series(sol.astype(int), index=grilla).groupby(grilla.floor("h")).sum()
    num = pd.Series(1, index=tm).groupby(tm.floor("h")).sum().reindex(den.index, fill_value=0)
    frac = (num / den.where(den > 0)).fillna(0.0)
    return pd.DataFrame({"min_sol": den, "min_validos": num, "fraccion": frac, "aceptada": frac > 0.75})


def construir(base, est):
    ref = pq.read_table(_ruta(base, est, "optima_norte"),
                        columns=["Tm_utc", "mask_solar"] + [f"Dh_{m}" for m in MODELOS]).to_pandas()
    tm = pd.DatetimeIndex(ref["Tm_utc"])
    valido = ref["mask_solar"].to_numpy(bool)
    horas = horas_aceptadas(tm[valido], est, os.path.join(base, "_trabajo", f"smn_{est}_produccion.parquet"))
    acept = horas["aceptada"].reindex(tm.floor("h")).fillna(False).to_numpy(bool)
    eleg = valido & acept
    m = pd.DataFrame({"Tm_utc": ref["Tm_utc"], "valido_medicion": valido, "hora_aceptada_75": acept})
    for nom, seps in ENS_DH.items():
        dh = ref[[f"Dh_{s}" for s in seps]].to_numpy()
        m[f"comun_Dh_{nom}"] = eleg & np.isfinite(dh).all(1)
    for sup in SUPERFICIES:
        tecs = [c for c, _ in TEC[sup]]
        fams = sorted({f for _, fs in ENS_GC.values() for f in fs})
        cols = [f"Gc_{s}_{f}" for f in fams for s in MODELOS] + [f"P_{s}_{f}_{c}" for c in tecs for f in fams for s in MODELOS]
        d = pq.read_table(_ruta(base, est, sup), columns=["Tm_utc"] + cols).to_pandas()
        if not (pd.DatetimeIndex(d["Tm_utc"]) == tm).all():
            raise ValueError(f"{est}/{sup}: row order does not match optima_norte")
        fin = {c: np.isfinite(d[c].to_numpy()) for c in cols}
        for nom, (seps, fs) in ENS_GC.items():
            ok = eleg.copy()
            for f in fs:
                for s in seps:
                    ok &= fin[f"Gc_{s}_{f}"]
                    for c in tecs:
                        ok &= fin[f"P_{s}_{f}_{c}"]
            m[f"comun_{nom}_{sup}"] = ok
        del d, fin
    return m, horas
