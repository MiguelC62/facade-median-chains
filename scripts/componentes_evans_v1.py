"""Evans efficiency without the eta_ref cap, recomputed
component tests, decomposition in energy and robust spread.

Reason: models/efficiency.py clips eta to [0, eta_ref], so with Tc < 25 °C the
efficiency does not rise. Fixing Tc = 25 °C increased the energy at every station, even where the mean cell
temperature is 13-23 °C. Here P is recomputed without the upper cap (only eta >= 0), without rewriting the dataset.

Per station × surface × technology (the two of each surface), on the K40 common rows:

  control        P with the cap (replica of bipv_chain.potencia) against the stored P: energy difference (%).
  base_tope      P with the cap (the one of the article so far).
  base           P without the cap (new base).
  iam_off        P from the GTI (no angular losses).
  termico_off    Tc = 25 °C.
  montaje_alt    roof with 'fachada_aislada' and façades with 'rack_techo' (as in sensibilidad_fase4_v1.py).
  viento0        wind 0 m/s.
  espectral_off  spectral factor = 1.
  aod_tl         spectral factor with the AOD inverted from the Linke turbidity (column AOD_TL).
  (The clear-sky test compares complete datasets and is not recomputed here; its effect on P follows that on Gc.)

Per variant: dE of the consensus relative to the new base (%), Spearman of the ranking with the base and whether the first chain
is the same. Per station (new base and capped base): energy bias of each chain relative to the consensus and its
summaries: B_s (median of |bias|), W_s (range), IQR, P10-P90, standard deviation and range without Bugler; Q_E = |dE|/B_s and
Q_R = |dE|/W_s. Row of Table 4 for P: nMAE of P (median over chains), Rs P/Gc and Spearman Gc-P. Two-factor
decomposition (10 separation × 4 transposition) of the energy bias of the 40 chains over the period and per month
(sums of squares of the months), for Gc and for P.

    python scripts/componentes_evans_v1.py --dataset <bipv_python_v7> --salida <03_Results/Fase7_evans>
        [--estaciones BAR ...] [--superficies optima_norte ...] [--etiqueta v7] [--rehacer] [--solo-consolidar]

Resumable (_parciales_<etiqueta>/<est>_<sup>__<bloque>.csv). Consolidated: R7_<bloque>_<etiqueta>.csv and
R7_resumen_<etiqueta>.csv (medians, minimum and maximum over stations; the component tests without LQ, as in
Table 5).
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

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
SUPERFICIES = ["optima_norte", "vertical_norte", "vertical_este", "vertical_oeste", "vertical_sur"]
TEC = {"optima_norte": [("simono", "si_mono"), ("tandem", "tandem_si_perovskita")]}
TEC.update({s: [("thinfilm", "thin_film"), ("perovskite", "perovskite")] for s in SUPERFICIES[1:]})
ALT = {"optima_norte": "fachada_aislada"}               # montaje alternativo (sensibilidad_fase4_v1.py)
INVERSOR = 0.95
VIENTO_FALLBACK = 2.0
BLOQUES = ("componentes", "dispersion", "tabla4P", "anova_energia")


# ------------------------------------------------------------------ conversion (replica of bipv_chain.potencia)
def p_evans(G, ta, ws, tec, mnt, tope=False, tc_fija=None):
    """G: effective irradiance with the spectral factor (n x K). tope=True reproduces the clipping eta <= eta_ref."""
    if tc_fija is None:
        tc = pvlib.temperature.sapm_cell(G, ta[:, None], ws[:, None], mnt["a"], mnt["b"], mnt["deltaT"])
        tc = np.where(G < 1.0, ta[:, None], np.maximum(tc, ta[:, None]))
    else:
        tc = np.full_like(G, float(tc_fija))
    eff = tec["eta_ref"] * (1 - tec["beta"] * (tc - 25))
    eff = np.clip(eff, 0, tec["eta_ref"]) if tope else np.clip(eff, 0, None)
    return np.where(G > 0, G * eff * INVERSOR, 0.0)


def factor(ex, clave, aod="AOD"):
    return np.asarray(pvlib.spectrum.spectral_factor_caballero(
        precipitable_water=ex["PW"], airmass_absolute=ex["AM_abs"], aod500=ex[aod],
        module_type=TECHNOLOGIES[clave]["spectral_module_type"]), float)


def frac_frio(G, P, ta, ws, mnt):
    """Fraction of the consensus energy produced with the (consensus) cell below 25 °C (%)."""
    g = np.median(G, 1)
    tc = pvlib.temperature.sapm_cell(g, ta, ws, mnt["a"], mnt["b"], mnt["deltaT"])
    tc = np.where(g < 1.0, ta, np.maximum(tc, ta))
    c = np.median(P, 1)
    return float(100 * c[tc < 25].sum() / c.sum())


# ------------------------------------------------------------------ metrics
def sesgos(X):
    """Energy bias of each chain relative to the consensus (%)."""
    c = np.median(X, 1)
    return 100 * (X.sum(0) / c.sum() - 1)


def dispersion(b, mod):
    sinbug = np.array(["bugler" not in m.lower() for m in mod])
    q = np.percentile(b, [10, 25, 75, 90])
    return {"Bs": float(np.median(np.abs(b))), "Ws": float(b.max() - b.min()), "IQR": float(q[2] - q[1]),
            "P10_P90": float(q[3] - q[0]), "SD": float(b.std(ddof=1)), "Ws_sin_bugler": float(np.ptp(b[sinbug]))}


def nmae(X):
    c = np.median(X, 1)
    return 100 * np.abs(X - c[:, None]).mean(0) / c.mean()


def rangos(X, mod):
    t, _, _ = AN.evaluar(X, mod)
    return t.set_index("modelo")["ranking"], t.loc[t["ranking"] == 1, "modelo"].iloc[0]


def spearman(a, b):
    return float(pd.Series(np.asarray(a, float)).rank().corr(pd.Series(np.asarray(b, float)).rank()))


def anova(b, nsep):
    """Two factors without replication on the (family × separation) matrix of biases: SS of separation, transposition and
    interaction (residual). b in the order of AN.cadenas (family outer, separation inner)."""
    M = b.reshape(-1, nsep)                                  # rows: transposition; columns: separation
    g = M.mean()
    ss_sep = M.shape[0] * ((M.mean(0) - g) ** 2).sum()
    ss_tra = M.shape[1] * ((M.mean(1) - g) ** 2).sum()
    ss_tot = ((M - g) ** 2).sum()
    return ss_sep, ss_tra, ss_tot - ss_sep - ss_tra


def anova_filas(X, tm, nsep, var):
    filas = []
    s, t, i = anova(sesgos(X), nsep)
    tot = s + t + i
    filas.append({"variable": var, "escala": "periodo", "separacion": s / tot, "transposicion": t / tot,
                  "interaccion": i / tot})
    mes = pd.DatetimeIndex(tm).tz_convert("UTC").strftime("%Y-%m") if pd.DatetimeIndex(tm).tz is not None \
        else pd.DatetimeIndex(tm).strftime("%Y-%m")
    acc = np.zeros(3)
    for m in np.unique(mes):
        k = mes == m
        if k.sum() < 1000:
            continue
        acc += np.array(anova(sesgos(X[k]), nsep))
    filas.append({"variable": var, "escala": "mes", "separacion": acc[0] / acc.sum(),
                  "transposicion": acc[1] / acc.sum(), "interaccion": acc[2] / acc.sum()})
    return filas


# ------------------------------------------------------------------ station-surface block
def correr(a, est, sup):
    tm_ref, sel = AN.filas(a.dataset, est, f"comun_K40_{sup}")
    tm = pd.DatetimeIndex(tm_ref)[sel]
    mod_gc, mod_gti = AN.cadenas("Gc", "K40"), AN.cadenas("GTI", "K40")
    nsep = len(AN.ENS_GC["K40"][0])
    Xgc = AN.cargar_etapa(a.dataset, est, sup, mod_gc, sel, tm_ref)
    Xgti = AN.cargar_etapa(a.dataset, est, sup, mod_gti, sel, tm_ref)
    cols = ["Ta", "wind_speed", "PW", "AM_abs", "AOD", "AOD_TL"]
    t = pq.read_table(AN.ruta_superficie(a.dataset, est, sup), columns=cols)
    ex = {c: t.column(c).to_numpy()[sel].astype("float64") for c in cols}
    ws = np.where(np.isfinite(ex["wind_speed"]) & (ex["wind_speed"] >= 0), ex["wind_speed"], VIENTO_FALLBACK)
    out = {b: [] for b in BLOQUES}
    rk_gc, _ = rangos(Xgc, mod_gc)
    out["anova_energia"] += [dict(d, tecnologia="") for d in anova_filas(Xgc, tm, nsep, "Gc")]
    n_gc = nmae(Xgc)
    for cod, clave in TEC[sup]:
        mod_p = AN.cadenas(f"P_{cod}", "K40")
        try:
            Xp = AN.cargar_etapa(a.dataset, est, sup, mod_p, sel, tm_ref)
        except (KeyError, ValueError) as e:                  # technology missing in the dataset
            print(f"  [{est} {sup}] {cod} omitida: {e}", flush=True)
            continue
        tec = TECHNOLOGIES[clave]
        mnt = MOUNTING[tec["mounting"]]
        fs = factor(ex, clave)
        G = Xgc * fs[:, None]
        P_tope = p_evans(G, ex["Ta"], ws, tec, mnt, tope=True)
        control = 100 * abs(P_tope.sum() / Xp.sum() - 1)
        P0 = p_evans(G, ex["Ta"], ws, tec, mnt)
        rk0, prim0 = rangos(P0, mod_p)
        b0 = sesgos(P0)
        disp0 = dispersion(b0, mod_p)
        E0 = np.median(P0, 1).sum()
        alt = MOUNTING[ALT.get(sup, "rack_techo")]
        variantes = {                                        # computed one at a time so as not to accumulate memory
            "base_tope": lambda: P_tope,
            "iam_off": lambda: p_evans(Xgti * fs[:, None], ex["Ta"], ws, tec, mnt),
            "termico_off": lambda: p_evans(G, ex["Ta"], ws, tec, mnt, tc_fija=25.0),
            "montaje_alt": lambda: p_evans(G, ex["Ta"], ws, tec, alt),
            "viento0": lambda: p_evans(G, ex["Ta"], np.zeros_like(ws), tec, mnt),
            "espectral_off": lambda: p_evans(Xgc, ex["Ta"], ws, tec, mnt),
            "aod_tl": lambda: p_evans(Xgc * factor(ex, clave, "AOD_TL")[:, None], ex["Ta"], ws, tec, mnt),
        }
        for var, fn in variantes.items():
            P = fn()
            dE = 100 * (np.median(P, 1).sum() / E0 - 1)
            rk, prim = rangos(P, mod_p)
            out["componentes"].append({
                "tecnologia": cod, "variante": var, "dE_consenso_pct": dE,
                "QE": abs(dE) / disp0["Bs"], "QR": abs(dE) / disp0["Ws"],
                "spearman_vs_base": spearman(rk0.loc[mod_p], rk.loc[mod_p]), "misma_primera": prim == prim0,
                "control_P_tope_vs_guardada_pct": control})
            if var == "base_tope":
                d = dispersion(sesgos(P), mod_p)
                out["dispersion"].append(dict(d, tecnologia=cod, variable="P", base="tope"))
        out["dispersion"].append(dict(disp0, tecnologia=cod, variable="P", base="sin_tope"))
        n_p = nmae(P0)
        rkg = rk_gc.copy()
        rkg.index = [m.replace("Gc_", "P_", 1) + f"_{cod}" for m in rkg.index]
        out["tabla4P"].append({"tecnologia": cod, "nMAE_P": float(np.median(n_p)), "nMAE_Gc": float(np.median(n_gc)),
                               "Rs_P_Gc": float(np.median(n_p) / np.median(n_gc)),
                               "spearman_Gc_P": spearman(rkg.loc[mod_p], rk0.loc[mod_p]),
                               "dE_base_sin_tope_vs_tope_pct": 100 * (E0 / np.median(P_tope, 1).sum() - 1),
                               "fraccion_energia_Tc_menor_25_pct": frac_frio(G, P0, ex["Ta"], ws, mnt)})
        out["anova_energia"] += [dict(d, tecnologia=cod) for d in anova_filas(P0, tm, nsep, "P")]
        del variantes, P_tope, P0, G
    out["dispersion"].append(dict(dispersion(sesgos(Xgc), mod_gc), tecnologia="", variable="Gc", base=""))
    return {b: pd.DataFrame(v).assign(estacion=est, superficie=sup) for b, v in out.items() if v}


# ------------------------------------------------------------------ consolidation
def consolidar(a):
    dirp = os.path.join(a.salida, f"_parciales_{a.etiqueta}")
    res = {}
    for b in BLOQUES:
        fs = sorted(glob.glob(os.path.join(dirp, f"*__{b}.csv")))
        if fs:
            d = pd.concat([pd.read_csv(f) for f in fs], ignore_index=True)
            lead = [c for c in ("estacion", "superficie", "tecnologia", "variable", "variante", "base", "escala") if c in d]
            d = d[lead + [c for c in d.columns if c not in lead]]
            d.to_csv(os.path.join(a.salida, f"R7_{b}_{a.etiqueta}.csv"), index=False)
            res[b] = d
    r = []
    for b, d in res.items():
        dd = d[d.estacion != "LQ"] if b == "componentes" else d
        keys = [c for c in ("superficie", "tecnologia", "variable", "variante", "base", "escala") if c in dd]
        num = [c for c in dd.columns if c not in keys + ["estacion"] and pd.api.types.is_numeric_dtype(dd[c])]
        for k, g in dd.fillna({"tecnologia": ""}).groupby(keys, dropna=False):
            for c in num:
                v = g[c].astype(float)
                r.append(dict(zip(keys, k if isinstance(k, tuple) else (k,)), bloque=b, cantidad=c,
                              mediana=v.median(), min=v.min(), max=v.max(), n_estaciones=int(v.notna().sum())))
    if r:
        pd.DataFrame(r).to_csv(os.path.join(a.salida, f"R7_resumen_{a.etiqueta}.csv"), index=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--superficies", nargs="+", default=SUPERFICIES)
    ap.add_argument("--etiqueta", default="v7")
    ap.add_argument("--rehacer", action="store_true")
    ap.add_argument("--solo-consolidar", action="store_true")
    a = ap.parse_args()
    dirp = os.path.join(a.salida, f"_parciales_{a.etiqueta}")
    os.makedirs(dirp, exist_ok=True)
    if not a.solo_consolidar:
        for est in a.estaciones:
            for sup in a.superficies:
                marca = os.path.join(dirp, f"{est}_{sup}__componentes.csv")
                if os.path.exists(marca) and not a.rehacer:
                    continue
                t0 = time.time()
                try:
                    out = correr(a, est, sup)
                except Exception as e:                           # noqa: BLE001  (continues with the next one)
                    print(f"[{est} {sup}] ERROR: {type(e).__name__}: {e}", flush=True)
                    continue
                for b, d in out.items():
                    d.to_csv(os.path.join(dirp, f"{est}_{sup}__{b}.csv"), index=False)
                c = out["componentes"]["control_P_tope_vs_guardada_pct"].max() if "componentes" in out else float("nan")
                print(f"[{est} {sup}] {time.time() - t0:.0f} s  (check P with cap: {c:.3f} %)", flush=True)
    consolidar(a)
    print("consolidated in", a.salida, flush=True)


if __name__ == "__main__":
    main()
