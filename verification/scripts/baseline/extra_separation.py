"""Added separation models, computed on the baseline series without changing it.

The paper models (10, in serie_SLC_produccion.parquet) are untouched. This script reads the same
series (same valid minutes, same GHI, same solar geometry Z and Ion) and adds Kd/Dh for published
models that are not in the paper, with the same Dh post-processing (pipeline dh_filtrada, Rayleigh
mode of the run). Output: <run>/_trabajo/extra_separation_SLC.parquet (Tm_utc, Kd_*, Dh_*).
evaluate_baseline.py picks it up automatically.

Models (pvlib unless noted):
    Erbs (Erbs et al. 1982), ErbsDriesse (Driesse et al. 2024), OrgillHollands (1977),
    Boland (Boland et al. 2008, logistic in kt), Louche (Louche et al. 1991),
    Reindl_red (Reindl, Beckman & Duffie 1990, kt + sin(alpha); own code),
    RuizArias_G0 (Ruiz-Arias et al. 2010, model G0; own code).
    NSRDB (only with --add-nsrdb-dhi, for nsrdb1h runs): NSRDB's own DHI, capped at GHI.
Own-code coefficients to be checked against the original papers before publication.

Example:  & $PY extra_separation.py --years 2023
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import pvlib.irradiance as irr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import site_slc as S  # noqa: E402

sys.path.insert(0, S.BIPV_PATH)
from bipv_chain.separacion import dh_filtrada  # noqa: E402


def _kd_from_dni(ghi, dni, cosz):
    dhi = ghi - dni * cosz
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.clip(np.where(ghi > 0, dhi / ghi, np.nan), 0, 1)


def kd_models(d):
    t = pd.DatetimeIndex(d["Tm_utc"])
    ghi = pd.Series(d["Gh"].to_numpy(float), index=t)
    zen = pd.Series(d["Z"].to_numpy(float), index=t)
    cosz = np.cos(np.radians(zen.to_numpy()))
    ion = d["Ion"].to_numpy(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        kt = np.clip(ghi.to_numpy() / np.maximum(ion * cosz, 1e-3), 0, 1.2)
    sa = cosz
    out = {}
    out["Erbs"] = irr.erbs(ghi, zen, t)["dhi"].to_numpy() / ghi.to_numpy()
    out["ErbsDriesse"] = irr.erbs_driesse(ghi, zen, t)["dhi"].to_numpy() / ghi.to_numpy()
    out["OrgillHollands"] = irr.orgill_hollands(ghi, zen, t)["dhi"].to_numpy() / ghi.to_numpy()
    out["Boland"] = irr.boland(ghi, zen, t)["dhi"].to_numpy() / ghi.to_numpy()
    out["Louche"] = _kd_from_dni(ghi.to_numpy(), irr.louche(ghi, zen, t)["dni"].to_numpy(), cosz)
    out["Reindl_red"] = np.where(kt <= 0.3, np.minimum(1.020 - 0.254 * kt + 0.0123 * sa, 1.0),
                                 np.where(kt < 0.78, np.clip(1.400 - 1.749 * kt + 0.177 * sa, 0.1, 0.97),
                                          np.maximum(0.486 * kt - 0.182 * sa, 0.1)))
    out["RuizArias_G0"] = 0.952 - 1.041 * np.exp(-np.exp(2.300 - 4.702 * kt))
    return {k: np.clip(np.asarray(v, float), 0, 1) for k, v in out.items()}


def nsrdb_own_dhi(year, tm, folder=None):
    """NSRDB's own hourly DHI at the rows of an nsrdb1h run (Dh_NSRDB, no Rayleigh/BSRN filter)."""
    fr = []
    for y in (year - 1, year, year + 1):
        f = os.path.join(folder or os.path.join(S.ROOT, "data", "nsrdb", S.NSRDB_NAME), f"nsrdb_aggregated_{S.NSRDB_NAME}_{y}_60min.csv")
        if os.path.exists(f):
            fr.append(pd.read_csv(f, usecols=["time_utc", "dhi"]))
    n = pd.concat(fr)
    s = pd.Series(n["dhi"].to_numpy(float), index=pd.DatetimeIndex(pd.to_datetime(n["time_utc"], utc=True)))
    s = s[~s.index.duplicated()]
    return s.reindex(pd.DatetimeIndex(pd.to_datetime(tm, utc=True))).to_numpy()


def run(folder, rayleigh, add_nsrdb=False, year=None, nsrdb_dir=None):
    tr = os.path.join(folder, "_trabajo")
    cols = ["Tm_utc", "Gh", "Z", "cosZ", "Ion", "mask_solar"]
    d = pd.read_parquet(os.path.join(tr, f"serie_{S.STATION}_produccion.parquet"), columns=cols)
    kd = kd_models(d)
    out = pd.DataFrame({"Tm_utc": d["Tm_utc"]})
    off = ~d["mask_solar"].astype(bool).to_numpy()
    for m, k in kd.items():
        k = np.where(off, np.nan, k)
        out["Kd_" + m] = k
        out["Dh_" + m] = dh_filtrada(k, d["Gh"], d["Z"], d["cosZ"], d["Ion"], S.ALT, modo_rayleigh=rayleigh)
    if add_nsrdb:
        dh = nsrdb_own_dhi(year, d["Tm_utc"], nsrdb_dir)
        out["Dh_NSRDB"] = np.where(off, np.nan, np.minimum(dh, d["Gh"].to_numpy(float)))
    out.to_parquet(os.path.join(tr, f"extra_separation_{S.STATION}.parquet"))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--years", nargs="+", type=int, required=True)
    ap.add_argument("--out", default=S.BASELINE_OUT)
    ap.add_argument("--rayleigh", default="recortar", choices=["recortar", "invalidar", "ninguno"],
                    help="must match the run in --out")
    ap.add_argument("--add-nsrdb-dhi", action="store_true",
                    help="nsrdb1h runs: also store NSRDB's own DHI as model 'NSRDB'")
    ap.add_argument("--nsrdb-dir", default=None, help="folder of the NSRDB files used by the run")
    a = ap.parse_args()
    for y in a.years:
        o = run(os.path.join(a.out, str(y)), a.rayleigh, a.add_nsrdb_dhi, y, a.nsrdb_dir)
        print(f"[{y}] added models: {[c[3:] for c in o.columns if c.startswith('Dh_')]}")


if __name__ == "__main__":
    main()
