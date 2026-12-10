"""Sensitivity test of the PV conversion model: Huld efficiency instead of Evans (9 Nov 2026).

Question: is the near identity between the relative spread of Gc and that of P (Rs P/Gc = 0.97-0.99, the same for all
technologies) a property of the chains or a consequence of the almost linear conversion model?
With Huld the efficiency depends on irradiance (it drops at low irradiance), so a chain that underestimates Gc
also estimates a lower efficiency.

Per station and surface, on the K40 common rows, with the main technology of the surface
(mono-Si on the roof, CdTe on the façades) and for the 40 chains:

  base    P stored in the dataset (Evans + SAPM + Caballero, inverter 0.95): that of the article.
  huld    P = 0.95 · huld(G, Tm, pdc0 = eta_ref·1000 W m-2), PVGIS-5 coefficients of Huld et al. (2011) for
          'csi' (mono-Si) or 'cdte'; G = Gc · spectral factor; Tm = SAPM module temperature (Tc - dT·G/1000).
          Replaces Evans entirely (includes its own thermal dependence).
  huldG   only the low-irradiance part: P_base · huld(G, 25 °C) / (eta_ref·G). Separates the effect of
          irradiance from that of temperature.

Per variant it computes: nMAE of P (median over chains), Rs P/Gc, ΔE of the consensus relative to base, typical
bias and energy range between chains, Spearman of the ranking with base and whether the first chain is the same; the
same on the subset of minutes with Gc consensus < 200 W m-2 (and the fraction of the energy in them).
It also checks that the base P recomputed here matches the stored one (relative error of the energy).

    python scripts/huld_fase6_v1.py --dataset <bipv_python_v7> --salida <03_Results/Fase6_huld>
        [--estaciones BAR ...] [--superficies optima_norte ...] [--etiqueta v7] [--rehacer] [--solo-consolidar]

Resumable: each station-surface writes _parciales_<etiqueta>/<est>_<sup>.csv and is skipped if it already exists.
Consolidated: R6_huld_<etiqueta>.csv (all stations) and R6_huld_resumen_<etiqueta>.csv (medians, minimum and
maximum over stations, per surface, variant and quantity).
"""
import argparse
import glob
import os
import sys
import time

import numpy as np
import pandas as pd
import pvlib
import pyarrow.parquet as pq

RAIZ_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ_REPO)

from bipv_chain import analisis as AN                      # noqa: E402
from config.mounting import MOUNTING                       # noqa: E402
from config.technologies import TECHNOLOGIES               # noqa: E402
from models.spectral import spectral_modifier              # noqa: E402

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
SUPERFICIES = ["optima_norte", "vertical_norte", "vertical_este", "vertical_oeste", "vertical_sur"]
# column code, key of config/technologies.py, Huld cell type
TEC = {"optima_norte": ("simono", "si_mono", "csi")}
TEC.update({s: ("thinfilm", "thin_film", "cdte") for s in SUPERFICIES[1:]})
INVERSOR = 0.95
VIENTO_FALLBACK = 2.0
G_BAJA = 200.0          # W m-2: threshold of the low-irradiance subset (Gc consensus)


# ------------------------------------------------------------------ conversion
def termico(G, ta, ws, mnt):
    """Tc (SAPM, validated as in bipv_chain.potencia) and Tm (module) for a matrix G (n x K)."""
    tc = pvlib.temperature.sapm_cell(G, ta[:, None], ws[:, None], mnt["a"], mnt["b"], mnt["deltaT"])
    tc = np.where(G < 1.0, ta[:, None], np.maximum(tc, ta[:, None]))
    tm = tc - mnt["deltaT"] * G / 1000.0
    return tc, tm


def p_evans(G, tc, tec):
    eff = np.clip(tec["eta_ref"] * (1 - tec["beta"] * (tc - 25)), 0, tec["eta_ref"])
    return np.where(G > 0, G * eff * INVERSOR, 0.0)


def p_huld(G, tm, tec, celda, kv="pvgis5"):
    with np.errstate(divide="ignore", invalid="ignore"):
        p = pvlib.pvarray.huld(G, tm, pdc0=tec["eta_ref"] * 1000.0, cell_type=celda, k_version=kv)
    p = np.where(np.isfinite(p) & (G > 1.0), p, 0.0)
    return np.clip(p, 0, None) * INVERSOR


# ------------------------------------------------------------------ metrics
def nmae(X, c):
    return 100 * np.abs(X - c[:, None]).mean(0) / c.mean()


def spearman(a, b):
    return float(pd.Series(a).rank().corr(pd.Series(b).rank()))


def metricas(X, Xgc, modelos, rk_base, primera_base, E_base, sub):
    t, cons, _ = AN.evaluar(X, modelos)
    rk = t.set_index("modelo")["ranking"]
    n_p = float(np.median(nmae(X, cons)))
    cgc = np.median(Xgc, 1)
    n_gc = float(np.median(nmae(Xgc, cgc)))
    sesgo = 100 * (X.sum(0) / cons.sum() - 1)
    d = {"nMAE_P": n_p, "nMAE_Gc": n_gc, "Rs_P_Gc": n_p / n_gc,
         "dE_consenso_vs_base_pct": 100 * (cons.sum() / E_base - 1),
         "sesgo_tipico_pct": float(np.median(np.abs(sesgo))), "rango_energia_pct": float(sesgo.max() - sesgo.min()),
         "spearman_vs_base": spearman(rk_base.loc[modelos], rk.loc[modelos]),
         "primera": t.loc[t["ranking"] == 1, "modelo"].iloc[0]}
    d["misma_primera"] = d["primera"] == primera_base
    if sub.sum() > 1000:
        cs, cgs = np.median(X[sub], 1), np.median(Xgc[sub], 1)
        a, b = float(np.median(nmae(X[sub], cs))), float(np.median(nmae(Xgc[sub], cgs)))
        d.update({"bajaG_nMAE_P": a, "bajaG_nMAE_Gc": b, "bajaG_Rs_P_Gc": a / b,
                  "bajaG_fraccion_energia_P_pct": 100 * cons[sub].sum() / cons.sum()})
    return d


# ------------------------------------------------------------------ station-surface block
def correr(a, est, sup):
    cod, clave, celda = TEC[sup]
    tec, mnt = TECHNOLOGIES[clave], MOUNTING[TECHNOLOGIES[clave]["mounting"]]
    tm_ref, sel = AN.filas(a.dataset, est, f"comun_K40_{sup}")
    mod_gc, mod_p = AN.cadenas("Gc", "K40"), AN.cadenas(f"P_{cod}", "K40")
    Xgc = AN.cargar_etapa(a.dataset, est, sup, mod_gc, sel, tm_ref)
    Xp = AN.cargar_etapa(a.dataset, est, sup, mod_p, sel, tm_ref)
    t = pq.read_table(AN.ruta_superficie(a.dataset, est, sup), columns=["Ta", "wind_speed", "PW", "AM_abs", "AOD"])
    ex = {c: t.column(c).to_numpy()[sel].astype("float64") for c in t.column_names}
    ws = np.where(np.isfinite(ex["wind_speed"]) & (ex["wind_speed"] >= 0), ex["wind_speed"], VIENTO_FALLBACK)
    fs = spectral_modifier(pd.DataFrame({k: ex[k] for k in ("PW", "AM_abs", "AOD")}), clave, apply_spectral=True)
    fs = np.asarray(fs, float)
    G = Xgc * fs[:, None]
    tc, tmod = termico(G, ex["Ta"], ws, mnt)
    P_ev = p_evans(G, tc, tec)
    control = 100 * abs(P_ev.sum() / Xp.sum() - 1)              # recomputed vs stored base P (energy, %)
    P_hu = p_huld(G, tmod, tec, celda, a.k_version)
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = p_huld(G, np.full_like(G, 25.0), tec, celda, a.k_version) / (INVERSOR * tec["eta_ref"] * G)
    rel = np.where(np.isfinite(rel) & (G > 1.0), rel, 0.0)
    P_hg = Xp * rel
    del G, tc, tmod
    t0, cons0, _ = AN.evaluar(Xp, mod_p)
    rk0 = t0.set_index("modelo")["ranking"]
    prim0 = t0.loc[t0["ranking"] == 1, "modelo"].iloc[0]
    E0 = cons0.sum()
    sub = np.median(Xgc, 1) < G_BAJA
    filas = []
    for var, X in (("base", Xp), ("huld", P_hu), ("huldG", P_hg)):
        d = metricas(X, Xgc, mod_p, rk0, prim0, E0, sub)
        cx = np.median(X, 1)
        d.update({"variante": var, "tecnologia": cod, "n_minutos": int(X.shape[0]),
                  "control_P_base_recalculada_pct": control,
                  "eta_relativa_consenso": float(cx.sum() / cons0.sum())})
        filas.append(d)
    return pd.DataFrame(filas).assign(estacion=est, superficie=sup)


# ------------------------------------------------------------------ consolidation
def consolidar(a):
    dirp = os.path.join(a.salida, f"_parciales_{a.etiqueta}")
    fs = sorted(glob.glob(os.path.join(dirp, "*.csv")))
    if not fs:
        print("no partial files"); return
    d = pd.concat([pd.read_csv(f) for f in fs], ignore_index=True)
    lead = ["estacion", "superficie", "tecnologia", "variante"]
    d = d[lead + [c for c in d.columns if c not in lead]]
    d.to_csv(os.path.join(a.salida, f"R6_huld_{a.etiqueta}.csv"), index=False)
    num = [c for c in d.columns if c not in lead + ["primera"] and pd.api.types.is_numeric_dtype(d[c])]
    r = []
    for (sup, var), g in d.groupby(["superficie", "variante"]):
        for c in num:
            v = g[c].astype(float)
            r.append({"superficie": sup, "variante": var, "cantidad": c, "mediana": v.median(),
                      "min": v.min(), "max": v.max(), "n_estaciones": int(v.notna().sum())})
    pd.DataFrame(r).to_csv(os.path.join(a.salida, f"R6_huld_resumen_{a.etiqueta}.csv"), index=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--superficies", nargs="+", default=SUPERFICIES)
    ap.add_argument("--etiqueta", default="v7")
    ap.add_argument("--k-version", default="pvgis5", choices=["pvgis5", "pvgis6"],
                    help="Huld coefficients: pvgis5 (Huld et al. 2011/2010, as in the article) or pvgis6 (Chatzipanagi et al. 2025)")
    ap.add_argument("--rehacer", action="store_true")
    ap.add_argument("--solo-consolidar", action="store_true")
    a = ap.parse_args()
    dirp = os.path.join(a.salida, f"_parciales_{a.etiqueta}")
    os.makedirs(dirp, exist_ok=True)
    if not a.solo_consolidar:
        for est in a.estaciones:
            for sup in a.superficies:
                f = os.path.join(dirp, f"{est}_{sup}.csv")
                if os.path.exists(f) and not a.rehacer:
                    continue
                t0 = time.time()
                try:
                    out = correr(a, est, sup)
                except Exception as e:                           # noqa: BLE001  (continues with the next one)
                    print(f"[{est} {sup}] ERROR: {type(e).__name__}: {e}", flush=True)
                    continue
                out.to_csv(f, index=False)
                c = out["control_P_base_recalculada_pct"].iloc[0]
                print(f"[{est} {sup}] {time.time() - t0:.0f} s  (control P base: {c:.3f} %)", flush=True)
    consolidar(a)
    print("consolidated in", a.salida, flush=True)


if __name__ == "__main__":
    main()
