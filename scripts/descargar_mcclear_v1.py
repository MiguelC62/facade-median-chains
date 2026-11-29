"""Downloads CAMS McClear (clear sky, 1 min) for the check of the TL.

Requires a free account at https://www.soda-pro.com (the registered e-mail is passed with --email).
Run on the author's computer (SoDa was not reachable from the development environment).

    python scripts/descargar_mcclear_v1.py --email <e-mail registered at SoDa> --data-raw <PV_Utah/data-raw>
        [--estaciones NQN MDZ]

Output: <data-raw>/datos_CAMS/mcclear_<EST>_<YYYY-MM>.csv (one per month, skipped if it exists).
Period: that of the station series in dataset v3 (min/max Tm_utc).
"""
import argparse
import os
import sys
import time

import pandas as pd

RAIZ_REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, RAIZ_REPO)
from bipv_chain.pipeline import parametros   # noqa: E402

PERIODO = {"BAR": ("2018-01", "2019-12"), "BSAS": ("2022-01", "2023-12"), "CR": ("2022-02", "2023-09"),
           "LQ": ("2022-01", "2023-12"), "MDZ": ("2023-05", "2024-06"), "NQN": ("2018-01", "2019-12"),
           "PIL": ("2022-01", "2023-09"), "RGL": ("2022-01", "2023-12"), "TUC": ("2017-03", "2018-12"),
           "USH": ("2022-01", "2023-10")}


def main():
    from pvlib.iotools import get_cams
    ap = argparse.ArgumentParser()
    ap.add_argument("--email", required=True)
    ap.add_argument("--data-raw", required=True)
    ap.add_argument("--estaciones", nargs="+", default=["NQN", "MDZ"])
    ap.add_argument("--verbose", action="store_true",
                    help="McClear verbose mode (aerosols, water vapour, ozone; 1 min UT only): saves to datos_CAMS_verbose/")
    ap.add_argument("--meses", nargs="+", default=None, help="only these months YYYY-MM (e.g. a 1-request test)")
    ap.add_argument("--max-pedidos", type=int, default=95,
                    help="maximum number of requests to SoDa in this run (the service allows 100 per day)")
    a = ap.parse_args()
    if a.data_raw:
        from bipv_chain import pipeline as _pl
        _pl.fijar_raiz_datos(a.data_raw)
    out = os.path.join(a.data_raw, "datos_CAMS_verbose" if a.verbose else "datos_CAMS")
    os.makedirs(out, exist_ok=True)
    pedidos = 0
    meses_fallidos = 0   # consecutive months not downloaded: SoDa usually stops responding (timeout) after the daily quota
    for est in a.estaciones:
        p = parametros(est)
        for mes in pd.period_range(*PERIODO[est], freq="M"):
            if a.meses and str(mes) not in a.meses:
                continue
            f = os.path.join(out, f"mcclear_{est}_{mes}.csv")
            if os.path.exists(f):
                continue
            if pedidos >= a.max_pedidos:
                print(f"Limit of {a.max_pedidos} requests in this run: stopping. "
                      f"Run again another day; it resumes from {est} {mes}.", flush=True)
                return
            ini = mes.start_time.tz_localize("UTC")
            fin = mes.end_time.tz_localize("UTC").floor("min")
            bajado = False
            for intento in range(2):
                pedidos += 1
                try:
                    d, meta = get_cams(p["latitud"], p["longitud"], ini, fin, email=a.email, identifier="mcclear",
                                       altitude=p["elevacion"], time_step="1min", time_ref="UT", integrated=False,
                                       verbose=a.verbose,
                                       timeout=120)
                    d.to_csv(f)
                    print(f"[{est}] {mes}: {len(d)} rows (request {pedidos})", flush=True)
                    bajado = True
                    break
                except Exception as e:
                    txt = str(e).lower()
                    if any(k in txt for k in ("quota", "maximum", "limit", "too many", "429", "exceeded")):
                        print(f"[{est}] {mes}: the service reports a request limit ({e!r}). Stopping; "
                              "run again tomorrow (it resumes where it stopped).", flush=True)
                        return
                    print(f"[{est}] {mes}: error {e!r}; reintento {intento + 1}", flush=True)
                    time.sleep(30)
            meses_fallidos = 0 if bajado else meses_fallidos + 1
            if meses_fallidos >= 2:
                print(f"Two consecutive months without a SoDa response (daily quota probably used up): stopping. "
                      f"Run again tomorrow; it resumes from the first missing month.", flush=True)
                return
    print(f"Download complete ({pedidos} requests in this run).", flush=True)


if __name__ == "__main__":
    main()
