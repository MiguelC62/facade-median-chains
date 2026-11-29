"""Phase 4, A2: sensitivity to clear sky / turbidity (H6: base v4 = McClear; v3 = Ineichen with climatological TL;
v3TL = Ineichen with adjusted TL, 6 stations). H2 protocol on the K40 common minutes of BOTH bases.

    python scripts/a2_turbidez_fase4_v1.py --base <bipv_python_v4> --alt <bipv_python_v3> --nombre-alt v3 --salida <Fase4/A2>
        [--estaciones ...] [--superficies ...] [--etiqueta v4] [--rehacer] [--solo-consolidar]

Per station × surface × stage (Gc and P of each technology), variant = nombre-alt, relative to the base:
  n_base, n_alt, n_comunes (K40 common minutes of each base and their intersection)
  dE_mediana_pct            energy of the alt consensus vs base on the common minutes, %
  dE_cadena_{mediana,min,max}_pct
  rMAE_mediana, rMAE_mediana_base, cociente = |dE| / base rMAE
  spearman_base, misma_primera, top5_comunes
Also (P not filtered by the other base): dE_energia_propia_pct = energy of the consensus of each base on its own
common minutes (effect of the filter Gh ≤ 1.5·Ics + change of the series).
--eta-ref-alt TEC=VALUE (repeatable; e.g. thinfilm=0.14): the alternative base was produced with another reference
efficiency for that technology; its P is multiplied by eta_ref(current config)/VALUE so that ΔE compares only the clear
sky (dataset v7: CdTe 0.10 against 0.14 of v3 and v3TL). η_ref is a constant factor: it does not
change rankings or rMAE.
Outputs: <salida>/_parciales/<alt>_<EST>_<sup>.csv, F4_A2_<etiqueta>.csv, F4_A2_resumen_<etiqueta>.csv (LQ separate).
"""
import argparse
import glob
import os
import sys
import time

import numpy as np
import pandas as pd

RAIZ_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ_REPO)
from bipv_chain import analisis as AN                      # noqa: E402
from bipv_chain.pipeline import TEC                        # noqa: E402
from config.technologies import TECHNOLOGIES               # noqa: E402

CFG_TEC = {c: n for lst in TEC.values() for c, n in lst}   # 'thinfilm' -> 'thin_film'


def _escalas(pares):
    """['thinfilm=0.14'] -> {'thinfilm': eta_ref_actual / 0.14}."""
    out = {}
    for p in pares or []:
        c, v = p.split("=")
        out[c] = TECHNOLOGIES[CFG_TEC[c]]["eta_ref"] / float(v)
    return out

ESTACIONES = ["BAR", "BSAS", "CR", "LQ", "MDZ", "NQN", "PIL", "RGL", "TUC", "USH"]
SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_sur", "vertical_oeste"]


def una(a, est, sup):
    tb, sb = AN.filas(a.base, est, f"comun_K40_{sup}")
    ta, sa = AN.filas(a.alt, est, f"comun_K40_{sup}")
    ib = pd.DatetimeIndex(tb).asi8
    ia = pd.DatetimeIndex(ta).asi8
    comunes = np.intersect1d(ib[sb], ia[sa])
    selb = sb & np.isin(ib, comunes)
    sela = sa & np.isin(ia, comunes)
    out = []
    etapas = ["Gc"] + [f"P_{c}" for c, _ in TEC[sup]]
    for et in etapas:
        cols = AN.cadenas(et, "K40")
        Xb = AN.cargar_etapa(a.base, est, sup, cols, selb)
        Xa = AN.cargar_etapa(a.alt, est, sup, cols, sela)
        f_alt = a.escala.get(et[2:], 1.0) if et.startswith("P_") else 1.0
        Xa = Xa * f_alt
        if not (ib[selb] == ia[sela]).all():
            raise ValueError(f"{est}/{sup}: common minutes not aligned")
        tb_, _, _ = AN.evaluar(Xb, cols)
        ta_, _, _ = AN.evaluar(Xa, cols)
        j = tb_[["modelo", "ranking"]].merge(ta_[["modelo", "ranking"]], on="modelo", suffixes=("_b", "_a"))
        dE = 100 * (np.median(Xa, 1).sum() / np.median(Xb, 1).sum() - 1)
        dc = 100 * (Xa.sum(0) / Xb.sum(0) - 1)
        rb = float(tb_["rMAE"].median())
        t5b = set(tb_.nsmallest(5, "ranking").modelo)
        t5a = set(ta_.nsmallest(5, "ranking").modelo)
        # energy on the own minutes of each base (includes the effect of the measurement filter)
        Pb_all = AN.cargar_etapa(a.base, est, sup, cols, sb)
        Pa_all = AN.cargar_etapa(a.alt, est, sup, cols, sa) * f_alt
        out.append({"variante": a.nombre_alt, "estacion": est, "superficie": sup, "etapa": et,
                    "n_base": int(sb.sum()), "n_alt": int(sa.sum()), "n_comunes": int(len(comunes)),
                    "dE_mediana_pct": dE, "dE_cadena_mediana_pct": float(np.median(dc)),
                    "dE_cadena_min_pct": float(dc.min()), "dE_cadena_max_pct": float(dc.max()),
                    "rMAE_mediana": float(ta_["rMAE"].median()), "rMAE_mediana_base": rb,
                    "cociente": abs(dE) / rb if rb > 0 else np.nan,
                    "spearman_base": j.ranking_b.corr(j.ranking_a, method="spearman"),
                    "primera_base": tb_.sort_values("ranking").modelo.iloc[0],
                    "primera_alt": ta_.sort_values("ranking").modelo.iloc[0],
                    "misma_primera": tb_.sort_values("ranking").modelo.iloc[0] == ta_.sort_values("ranking").modelo.iloc[0],
                    "top5_comunes": len(t5b & t5a),
                    "dE_energia_propia_pct": 100 * (np.median(Pa_all, 1).sum() / np.median(Pb_all, 1).sum() - 1)})
        del Xb, Xa, Pb_all, Pa_all
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--base", required=True)
    ap.add_argument("--alt", required=True)
    ap.add_argument("--nombre-alt", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--estaciones", nargs="+", default=ESTACIONES)
    ap.add_argument("--superficies", nargs="+", default=SUP)
    ap.add_argument("--etiqueta", default="v4")
    ap.add_argument("--rehacer", action="store_true")
    ap.add_argument("--solo-consolidar", action="store_true")
    ap.add_argument("--eta-ref-alt", nargs="*", default=[], help="TEC=VALUE: eta_ref with which the alternative base was produced")
    a = ap.parse_args()
    a.escala = _escalas(a.eta_ref_alt)
    if a.escala:
        print("rescaling of P of the alternative base:", a.escala, flush=True)
    par = os.path.join(a.salida, "_parciales")
    os.makedirs(par, exist_ok=True)
    if not a.solo_consolidar:
        for est in a.estaciones:
            if not os.path.isdir(os.path.join(a.alt, est)):
                print(f"[{a.nombre_alt} {est}] no data in the alternative base; skipped", flush=True)
                continue
            for sup in a.superficies:
                f = os.path.join(par, f"{a.nombre_alt}_{est}_{sup}.csv")
                if os.path.exists(f) and not a.rehacer:
                    continue
                t0 = time.time()
                una(a, est, sup).to_csv(f, index=False)
                print(f"[{a.nombre_alt} {est} {sup}] {time.time() - t0:.0f} s", flush=True)
    d = pd.concat([pd.read_csv(x) for x in sorted(glob.glob(os.path.join(par, "*.csv")))])
    d.to_csv(os.path.join(a.salida, f"F4_A2_{a.etiqueta}.csv"), index=False)
    d["grupo"] = np.where(d.estacion == "LQ", "LQ", "sin LQ")
    k = ["variante", "grupo", "superficie", "etapa"]
    num = ["dE_mediana_pct", "dE_cadena_mediana_pct", "rMAE_mediana_base", "rMAE_mediana", "cociente",
           "spearman_base", "top5_comunes", "misma_primera", "dE_energia_propia_pct"]
    r = d.groupby(k)[num].median()
    r["dE_min_est"] = d.groupby(k).dE_mediana_pct.min()
    r["dE_max_est"] = d.groupby(k).dE_mediana_pct.max()
    r["spearman_min"] = d.groupby(k).spearman_base.min()
    r["n_estaciones"] = d.groupby(k).estacion.nunique()
    r.reset_index().to_csv(os.path.join(a.salida, f"F4_A2_resumen_{a.etiqueta}.csv"), index=False)
    print("consolidated in", a.salida, flush=True)


if __name__ == "__main__":
    main()
