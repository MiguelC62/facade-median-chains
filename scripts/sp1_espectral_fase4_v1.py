"""Phase 4, SP1: weight of the spectral correction (Caballero et al., 2018) per technology and orientation,
and sensitivity to the AOD source (H2/H4).

    python scripts/sp1_espectral_fase4_v1.py --dataset <bipv_python_v4> --data-raw <data-raw> --salida <Fase4/SP1>
        [--estaciones ...] [--superficies ...] [--etiqueta v4] [--rehacer] [--solo-consolidar]

Variants of P (40 chains K40, K40 common rows of each surface; P is recomputed with potencia(), SAPM + Evans):
  base      spectral ON with the AOD of the dataset (Kasten inversion of the TL, broadband) = P of the dataset
  off       no spectral correction (factor = 1)
  cams13    spectral ON with AOD500 of CAMS McClear verbose, AOD550·(550/500)^1.3
  cams10    same with α = 1.0      cams16    same with α = 1.6
PW and AM_abs are those of the dataset in all variants (PW from ERA5).

Per station × surface × technology × variant:
  dE_mediana_pct   change of the consensus energy (median over chains per minute) relative to base, %
  dE_cadena_*      change of the energy of each chain (median, min, max over the 40), %
  rMAE_mediana     spread between chains of the variant (median of rMAE, as in Phase 3), %
  cociente         |dE_mediana_pct| / rMAE_mediana of base (effect of the component / spread between models; H2)
  spearman_base    Spearman of the ranking (rank-sum MAE+RMSE+|MBE|) against base; misma_primera
  factor_mediana   median of the spectral factor (weighted by the Gc of the median)
  control_base_max_rel  check: P recomputed with the AOD of the dataset vs P of the dataset (must be ≈ 0)
Outputs: <salida>/_parciales/<EST>_<sup>.csv and F4_SP1_<etiqueta>.csv, F4_SP1_resumen_<etiqueta>.csv
(median over stations without LQ; LQ separate, outside the Caballero domain, H4).
"""
import argparse
import glob
import os
import sys
import time

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

RAIZ_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ_REPO)
from bipv_chain import analisis as AN                      # noqa: E402
from bipv_chain.pipeline import TEC                        # noqa: E402
from bipv_chain.potencia import potencia                   # noqa: E402
from config.technologies import TECHNOLOGIES               # noqa: E402
import pvlib                                               # noqa: E402

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_sur", "vertical_oeste"]
ESP = ["BC", "DU", "SS", "OR", "SU", "NI", "AM", "SO"]
ALFAS = {"cams13": 1.3, "cams10": 1.0, "cams16": 1.6}


def aod550_cams(data_raw, est):
    fs = sorted(glob.glob(os.path.join(data_raw, "datos_CAMS_verbose", f"mcclear_{est}_*.csv")))
    if not fs:
        raise FileNotFoundError(f"{est}: no McClear verbose in datos_CAMS_verbose")
    cols = ["Unnamed: 0"] + [f"AOD {e}" for e in ESP]
    d = pd.concat([pd.read_csv(f, index_col=0, parse_dates=True, usecols=lambda c: c in cols) for f in fs])
    d.index = pd.DatetimeIndex(d.index).tz_convert("UTC")
    d = d[~d.index.duplicated()]
    return d.sum(1, min_count=1)


def factor(pw, am, aod, clave):
    f = pvlib.spectrum.spectral_factor_caballero(precipitable_water=pw, airmass_absolute=am, aod500=aod,
                                                 module_type=TECHNOLOGIES[clave]["spectral_module_type"])
    return np.asarray(f, float)


def una(a, est, sup, a550):
    tm, sel = AN.filas(a.dataset, est, f"comun_K40_{sup}")
    aux = ["Ta", "wind_speed", "mask_solar", "PW", "AM_abs", "AOD"]
    if "AOD_TL" in pq.read_schema(AN.ruta_superficie(a.dataset, est, sup)).names:   # v5: base = CAMS
        aux.append("AOD_TL")
    t = pq.read_table(AN.ruta_superficie(a.dataset, est, sup), columns=["Tm_utc"] + aux)
    tt = pd.DatetimeIndex(t.column("Tm_utc").to_pandas())
    if len(tt) != len(tm):
        raise ValueError(f"{est}/{sup}: masks and dataset not aligned")
    x = {c: t.column(c).to_numpy()[sel] for c in aux}
    tsel = tt[sel].tz_convert("UTC")
    c550 = a550.reindex(tsel).to_numpy()
    cob = np.isfinite(c550).mean()
    c550 = np.where(np.isfinite(c550), c550, np.nanmedian(c550))   # minutes without CAMS (≈ 0): station median
    pw, am = x["PW"].astype(float), x["AM_abs"].astype(float)
    out = []
    for cod, clave in TEC[sup]:
        cols_gc = AN.cadenas("Gc", "K40")
        cols_p = AN.cadenas(f"P_{cod}", "K40")
        G = AN.cargar_etapa(a.dataset, est, sup, cols_gc, sel)
        Pb = AN.cargar_etapa(a.dataset, est, sup, cols_p, sel)
        fac = {"base": factor(pw, am, x["AOD"].astype(float), clave), "off": None}
        if "AOD_TL" in x:   # v5: variant with the AOD inverted from the TL (the base of v1–v4)
            fac["aod_tl"] = factor(pw, am, x["AOD_TL"].astype(float), clave)
        for v, al in ALFAS.items():
            fac[v] = factor(pw, am, c550 * (550 / 500) ** al, clave)
        P = {}
        for v, f in fac.items():
            P[v] = np.column_stack([potencia(G[:, k], x["Ta"], x["wind_speed"], x["mask_solar"], clave,
                                             modo="produccion", factor_espectral=f) for k in range(G.shape[1])])
            P[v] = np.where(np.isfinite(P[v]), P[v], 0.0)
        ctrl = float(np.nanmax(np.abs(P["base"] - Pb)) / max(np.nanmax(np.abs(Pb)), 1e-9))
        tb, _, _ = AN.evaluar(P["base"], cols_p)
        eb_med = np.median(P["base"], 1).sum()
        eb_cad = P["base"].sum(0)
        rmae_b = tb["rMAE"].median()
        gmed = np.median(G, 1)
        for v in fac:
            tv, _, _ = AN.evaluar(P[v], cols_p)
            j = tb[["modelo", "ranking"]].merge(tv[["modelo", "ranking"]], on="modelo", suffixes=("_b", "_v"))
            dE = 100 * (np.median(P[v], 1).sum() / eb_med - 1)
            dc = 100 * (P[v].sum(0) / eb_cad - 1)
            fv = np.ones(len(gmed)) if fac[v] is None else fac[v]
            out.append({"estacion": est, "superficie": sup, "tecnologia": cod, "variante": v, "n_minutos": int(sel.sum()),
                        "dE_mediana_pct": dE, "dE_cadena_mediana_pct": float(np.median(dc)),
                        "dE_cadena_min_pct": float(dc.min()), "dE_cadena_max_pct": float(dc.max()),
                        "rMAE_mediana": float(tv["rMAE"].median()), "rMAE_mediana_base": float(rmae_b),
                        "cociente": abs(dE) / rmae_b if rmae_b > 0 else np.nan,
                        "spearman_base": j.ranking_b.corr(j.ranking_v, method="spearman"),
                        "primera": tv.sort_values("ranking").modelo.iloc[0],
                        "misma_primera": tv.sort_values("ranking").modelo.iloc[0] == tb.sort_values("ranking").modelo.iloc[0],
                        "factor_mediana": float(np.nansum(fv * gmed) / np.nansum(gmed)),
                        "AOD_dataset_mediana": float(np.nanmedian(x["AOD"])),
                        "AOD500_cams13_mediana": float(np.nanmedian(c550) * 1.1 ** 1.3),
                        "cobertura_cams": float(cob), "control_base_max_rel": ctrl})
        del G, Pb, P
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--data-raw", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--superficies", nargs="+", default=SUP)
    ap.add_argument("--etiqueta", default="v4")
    ap.add_argument("--rehacer", action="store_true")
    ap.add_argument("--solo-consolidar", action="store_true")
    a = ap.parse_args()
    par = os.path.join(a.salida, "_parciales")
    os.makedirs(par, exist_ok=True)
    if not a.solo_consolidar:
        for est in a.estaciones:
            a550 = None
            for sup in a.superficies:
                f = os.path.join(par, f"{est}_{sup}.csv")
                if os.path.exists(f) and not a.rehacer:
                    continue
                if a550 is None:
                    a550 = aod550_cams(a.data_raw, est)
                t0 = time.time()
                una(a, est, sup, a550).to_csv(f, index=False)
                print(f"[{est} {sup}] {time.time() - t0:.0f} s", flush=True)
    fs = sorted(glob.glob(os.path.join(par, "*.csv")))
    d = pd.concat([pd.read_csv(x) for x in fs])
    d.to_csv(os.path.join(a.salida, f"F4_SP1_{a.etiqueta}.csv"), index=False)
    d["grupo"] = np.where(d.estacion == "LQ", "LQ", "9 estaciones (sin LQ)")
    r = d.groupby(["grupo", "superficie", "tecnologia", "variante"]).agg(
        dE_mediana_pct=("dE_mediana_pct", "median"), dE_min_est=("dE_mediana_pct", "min"), dE_max_est=("dE_mediana_pct", "max"),
        rMAE_base=("rMAE_mediana_base", "median"), cociente=("cociente", "median"),
        spearman_base=("spearman_base", "median"), spearman_min=("spearman_base", "min"),
        misma_primera=("misma_primera", "mean"), factor_mediana=("factor_mediana", "median"),
        control_max=("control_base_max_rel", "max")).reset_index()
    r.to_csv(os.path.join(a.salida, f"F4_SP1_resumen_{a.etiqueta}.csv"), index=False)
    print("consolidated in", a.salida, "| base check (max rel.):", float(d.control_base_max_rel.max()), flush=True)


if __name__ == "__main__":
    main()
