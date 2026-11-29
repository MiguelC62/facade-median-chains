"""Builds data/baseline_raw/ for Salt Lake City with the same layout and the same products as the
paper data-raw folder, so that the paper pipeline (bipv_chain, tag paper-v7) runs unchanged.

Run on the Windows PC (the downloads need internet). Steps, each skipped if its output exists.
Golden (SRRL BMS): set $env:UTAH_SITE = "golden" first; everything goes to data/baseline_raw_golden/.

    site    datos_SMN/parametros_estaciones_tp.csv (station row; tp from Yang's map RCC.csv and Koppen class from
            the Beck et al. map, both by coordinates as for the paper stations: site_params.py;
            needs rasterio) and
            turbidez/LinkeTurbidities.h5 (copied from the paper data-raw)           [no account]
    pvgis   datos_PVGIS/horizontal/SLC_<lat>_<lon>_E5_0deg_-179deg_<y0>_<y1>.csv  [no account]
    modis   albedo/modis_albedo_estaciones.csv (MCD43A3 via Google Earth Engine, as in the paper;
            pip install earthengine-api, earthengine authenticate, --ee-project <ID>)
    era5    datos_ERA5/era5_RH_SLC.csv (needs a Copernicus CDS account and ~/.cdsapirc)
    mcclear datos_CAMS[_verbose]/mcclear_SLC_<YYYY-MM>.csv (needs a SoDa account e-mail;
            100 requests per day, one request per month; re-run on following days)

Examples (from Utah_Index\\scripts\\baseline):
    & $PY prepare_baseline_inputs.py site --paper-data-raw <data-raw folder of the paper>
    & $PY prepare_baseline_inputs.py pvgis --years 2015-2023
    & $PY prepare_baseline_inputs.py modis --years 2015-2023 --ee-project <Earth Engine project ID>
    & $PY prepare_baseline_inputs.py mcclear --email <SoDa e-mail> --years 2023
    & $PY prepare_baseline_inputs.py era5 --years 2015-2023
"""
import argparse
import io
import json
import os
import shutil
import sys
import time
import zipfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from site_slc import STATION, LAT, LON, ALT, KGC, DATA_RAW as DATA_RAW_SLC, SITE  # noqa: E402

PAPER_DATA_RAW = os.environ.get("BIPV_DATA_RAW", "data-raw")


def years_arg(txt):
    if "-" in txt:
        a, b = txt.split("-")
        return list(range(int(a), int(b) + 1))
    return [int(y) for y in txt.split(",")]


def _out(*parts):
    p = os.path.join(DATA_RAW_SLC, *parts)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    return p


# ----------------------------------------------------------------------------- site
def step_site(a):
    """tp (Yang's RCC map, nearest cell) and Koppen class (Beck et al. map at the point) looked up by coordinates,
    as for the paper stations (site_params.py); --kgc only overrides the Koppen lookup on purpose."""
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    import site_params as SP
    f = _out("datos_SMN", "parametros_estaciones_tp.csv")
    tp, c = SP.yang5_tp(LAT, LON, os.path.join(a.paper_data_raw, "RCC.csv"))
    if a.kgc:
        kg_full, kg, src = a.kgc, a.kgc[0].upper(), "set by hand (--kgc)"
    else:
        tif = a.koppen_tif or SP.find_koppen_tif(a.paper_data_raw)
        if not tif:
            sys.exit("site: no Koppen GeoTIFF (Beck et al.) found in the paper data-raw (e.g. "
                     "data-raw\\koppen\\Beck_KG_V1_present_0p0083.tif); give --koppen-tif or, on purpose, --kgc")
        kg_full, kg, src = SP.koppen(LAT, LON, tif)
    row = pd.DataFrame([{"archivo": "SOLRAD slc (NOAA GML)" if SITE == "slc" else "MIDC BMS (NREL SRRL)", "latitud": LAT, "longitud": LON, "elevacion": ALT,
                         "tp": tp, "AOD": c["AOD"], "albedo": c["albedo"], "cloud": c["cloud"],
                         "nombre": STATION, "tz": -7, " kgc": kg}])
    row.to_csv(f, index=False)
    with open(_out("datos_SMN", "site_parameters_source.json"), "w") as fh:
        json.dump({"station": STATION, "lat": LAT, "lon": LON, "tp": tp, "rcc_cell": [float(c["lat"]), float(c["lon"])],
                   "koppen_full": kg_full, "kgc": kg, "koppen_source": src,
                   "written": time.strftime("%Y-%m-%d %H:%M")}, fh, indent=1)
    print(f"site: {f}  (RCC cell {c['lat']}, {c['lon']} -> tp {tp}; Koppen {kg_full} -> kgc {kg}, {src})")
    if KGC and kg != KGC and not a.kgc:
        print(f"site: NOTE the hand value in site_slc.py was {KGC}; the map gives {kg} (map value used)")
    h5 = _out("turbidez", "LinkeTurbidities.h5")
    if not os.path.exists(h5):
        shutil.copyfile(os.path.join(a.paper_data_raw, "turbidez", "LinkeTurbidities.h5"), h5)
        print(f"site: copied {h5}")


# ---------------------------------------------------------------------------- PVGIS
def step_pvgis(a):
    import requests
    y0, y1 = min(a.years), max(a.years)
    if y1 > 2023:
        print("pvgis: PVGIS-ERA5 (API v5_3) ends in 2023; years after 2023 are not available.")
        y1 = 2023
    f = _out("datos_PVGIS", "horizontal", f"{STATION}_{LAT:.3f}_{LON:.3f}_E5_0deg_-179deg_{y0}_{y1}.csv")
    if os.path.exists(f):
        print(f"pvgis: exists {f}")
        return
    url = "https://re.jrc.ec.europa.eu/api/v5_3/seriescalc"
    par = dict(lat=LAT, lon=LON, raddatabase="PVGIS-ERA5", startyear=y0, endyear=y1, angle=0, aspect=-179,
               components=1, outputformat="csv")
    r = requests.get(url, params=par, timeout=300)
    r.raise_for_status()
    if "time," not in r.text:
        sys.exit(f"pvgis: unexpected answer:\n{r.text[:500]}")
    with open(f, "w", encoding="utf-8", newline="") as fh:
        fh.write(r.text)
    print(f"pvgis: {f}")


# ---------------------------------------------------------------------------- MODIS
def _get_json(url, params, hdr):
    import requests
    r = requests.get(url, params=params, headers=hdr, timeout=120)
    try:
        js = r.json()
    except ValueError:
        js = None
    if not isinstance(js, dict):
        raise RuntimeError(f"ORNL answered HTTP {r.status_code}: {r.text[:500]}")
    return js


def _write_modis(out, f):
    x = pd.DataFrame.from_dict(out, orient="index").rename_axis("fecha").reset_index().sort_values("fecha")
    for c in ("Albedo_BSA", "Albedo_WSA"):
        if c not in x:
            x[c] = np.nan
    return x


def step_modis_gee(a):
    """Same extraction as the paper (albedo_MODIS.R): Earth Engine MODIS/061/MCD43A3, first value of
    the 500 m pixel at the point, shortwave BSA/WSA x 0.001, no QA filter. Dates from the image
    start time in UTC."""
    import ee
    f = _out("albedo", "modis_albedo_estaciones.csv")
    if os.path.exists(f):
        print(f"modis: exists {f}")
        return
    ee.Initialize(project=a.ee_project) if a.ee_project else ee.Initialize()
    pt = ee.Geometry.Point([LON, LAT])
    bands = ["Albedo_BSA_shortwave", "Albedo_WSA_shortwave"]

    def one(img):
        s = img.select(bands).reduceRegion(reducer=ee.Reducer.first(), geometry=pt, scale=500)
        return ee.Feature(None, {"fecha": img.date().format("YYYY-MM-dd"),
                                 "bsa": s.get(bands[0]), "wsa": s.get(bands[1])})

    out = {}
    for y in range(min(a.years) - 1, max(a.years) + 2):
        col = ee.ImageCollection("MODIS/061/MCD43A3").filterBounds(pt).filterDate(f"{y}-01-01", f"{y + 1}-01-01")
        for ft in col.map(one).getInfo()["features"]:
            p = ft["properties"]
            out[p["fecha"]] = {"Albedo_BSA": np.nan if p.get("bsa") is None else p["bsa"] * 0.001,
                               "Albedo_WSA": np.nan if p.get("wsa") is None else p["wsa"] * 0.001}
        print(f"modis (Earth Engine): {y} done", flush=True)
    x = _write_modis(out, f)
    x.insert(0, "archivo", "MCD43A3 v061 Earth Engine, first 500 m pixel")
    x.insert(0, "nombre", STATION)
    x[["nombre", "archivo", "fecha", "Albedo_BSA", "Albedo_WSA"]].to_csv(f, index=False)
    print(f"modis: {f} ({len(x)} days, {int(x['Albedo_WSA'].isna().sum())} without data)")


def step_modis(a):
    """MCD43A3 daily albedo. Only Earth Engine is supported: the ORNL DAAC web service no longer
    serves MCD43A3 (14 Oct 2026: 'Product MCD43A3 not found'; it offers MCD43A, a different
    calculated-albedo product), so it would not be the paper input."""
    return step_modis_gee(a)


# ----------------------------------------------------------------------------- ERA5
def step_era5(a):
    import cdsapi
    f = _out("datos_ERA5", f"era5_RH_{STATION}.csv")
    if os.path.exists(f):
        print(f"era5: exists {f}")
        return
    tmp = f + ".download"
    req = {"variable": ["2m_temperature", "2m_dewpoint_temperature"],
           "location": {"longitude": LON, "latitude": LAT},
           "date": [f"{min(a.years)}-01-01/{max(a.years)}-12-31"], "data_format": "csv"}
    cdsapi.Client().retrieve("reanalysis-era5-single-levels-timeseries", req, tmp)
    if zipfile.is_zipfile(tmp):
        with zipfile.ZipFile(tmp) as z:
            name = [n for n in z.namelist() if n.endswith(".csv")][0]
            m = pd.read_csv(io.BytesIO(z.read(name)))
    else:
        m = pd.read_csv(tmp)
    tcol = "valid_time" if "valid_time" in m.columns else "time"
    t2m = m["t2m"].to_numpy(float) - 273.15
    d2m = m["d2m"].to_numpy(float) - 273.15
    # Magnus (Alduchov & Eskridge 1996), as in the paper (scripts/era5_procesar_descargas.py)
    rh = 100 * np.exp(17.625 * d2m / (243.04 + d2m)) / np.exp(17.625 * t2m / (243.04 + t2m))
    t = pd.to_datetime(m[tcol], utc=True).dt.tz_localize(None)
    out = pd.DataFrame({"Tm_ERA5": t.dt.strftime("%Y-%m-%d %H:%M:%S"), "T2m_ERA5": t2m, "RH": rh})
    out.to_csv(f, index=False)
    os.remove(tmp)
    meta = {k: m[k].iloc[0] for k in ("latitude", "longitude") if k in m.columns}
    print(f"era5: {f} ({len(out)} hours; grid point {meta})")


# --------------------------------------------------------------------------- McClear
def step_mcclear(a):
    from pvlib.iotools import get_cams
    if not a.email:
        sys.exit("mcclear: --email (SoDa account) is required")
    dv, dn = _out("datos_CAMS_verbose", "x"), _out("datos_CAMS", "x")
    dv, dn = os.path.dirname(dv), os.path.dirname(dn)
    plain = ["Observation period", "ghi_extra", "ghi_clear", "bhi_clear", "dhi_clear", "dni_clear"]
    n_req = fails = 0
    months = pd.period_range(f"{min(a.years)}-01", f"{max(a.years)}-12", freq="M")
    for mes in months:
        fv = os.path.join(dv, f"mcclear_{STATION}_{mes}.csv")
        fn = os.path.join(dn, f"mcclear_{STATION}_{mes}.csv")
        if os.path.exists(fv) and os.path.exists(fn):
            continue
        if n_req >= a.max_requests:
            print(f"mcclear: {a.max_requests} requests reached; run again tomorrow (continues at {mes}).")
            return
        ini = mes.start_time.tz_localize("UTC")
        fin = mes.end_time.tz_localize("UTC").floor("min")
        ok = False
        for attempt in range(2):
            n_req += 1
            try:
                d, _ = get_cams(LAT, LON, ini, fin, email=a.email, identifier="mcclear", altitude=ALT,
                                time_step="1min", time_ref="UT", integrated=False, verbose=True, timeout=120)
                d.to_csv(fv)
                d[[c for c in plain if c in d.columns]].to_csv(fn)
                print(f"mcclear: {mes} {len(d)} rows (request {n_req})", flush=True)
                ok = True
                break
            except Exception as e:   # noqa: BLE001
                txt = str(e).lower()
                if any(k in txt for k in ("quota", "maximum", "limit", "too many", "429", "exceeded")):
                    print(f"mcclear: daily limit reached ({e!r}); run again tomorrow.")
                    return
                print(f"mcclear: {mes}: {e!r}; retry {attempt + 1}", flush=True)
                time.sleep(30)
        fails = 0 if ok else fails + 1
        if fails >= 2:
            print("mcclear: two months without answer (daily quota?); run again tomorrow.")
            return
    print(f"mcclear: complete ({n_req} requests in this run)")


STEPS = {"site": step_site, "pvgis": step_pvgis, "modis": step_modis, "era5": step_era5, "mcclear": step_mcclear}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("steps", nargs="+", choices=list(STEPS))
    ap.add_argument("--years", type=years_arg, default=years_arg("2015-2023"))
    ap.add_argument("--paper-data-raw", default=PAPER_DATA_RAW)
    ap.add_argument("--koppen-tif", default=None, help="Beck et al. Koppen-Geiger GeoTIFF (default: searched in data-raw)")
    ap.add_argument("--kgc", default=None, help="override the Koppen lookup by hand (e.g. BSk); normally not used")
    ap.add_argument("--email", default=os.environ.get("SODA_EMAIL"))
    ap.add_argument("--max-requests", type=int, default=95)
    ap.add_argument("--ee-project", default=os.environ.get("EE_PROJECT"),
                    help="Google Cloud project registered for Earth Engine")
    a = ap.parse_args()
    os.makedirs(DATA_RAW_SLC, exist_ok=True)
    for s in a.steps:
        STEPS[s](a)
    with open(os.path.join(DATA_RAW_SLC, "README_inputs.json"), "w") as fh:
        files = {r: sorted(fs) for r, _, fs in os.walk(DATA_RAW_SLC) if fs}
        json.dump({"updated": time.strftime("%Y-%m-%d %H:%M"), "files": files}, fh, indent=1)


if __name__ == "__main__":
    main()
