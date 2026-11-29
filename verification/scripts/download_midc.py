"""Download NREL MIDC 1-min data month by month (raw data API, no account needed).

Stations used to test the transferability of the NSRDB site adaptation fitted at SLC:
    USEPCC  SOLRMAP Utah Geological Survey, Cedar City  37.69601 N 113.16483 W 1675 m  2010-07 .. 2013-09  (RSR)
    USEPMF  SOLRMAP Utah Geological Survey, Milford     38.41431 N 113.02967 W 1550 m  2010-07 .. 2013-09  (RSR)
    BMS     NREL SRRL Baseline Measurement System, Golden, CO  39.742 N 105.18 W 1829 m  1981 ..           (thermopiles, tilted planes)
The two Utah stations only cover 2010-2013 (pre GOES-16); Golden covers the GOES-16 years.

API: https://midcdmz.nrel.gov/apps/data_api.pl?site=SITE&begin=YYYYMMDD&end=YYYYMMDD
(read with pvlib.iotools.read_midc_raw_data_from_nrel). One request per month; months already on
disk are skipped. For BMS only the irradiance, albedo/snow and meteorological columns are kept
(--keep), because the full raw file has >100 columns.

Output: data/midc/<SITE>/<SITE>_<YYYY-MM>.csv (index in local standard time as returned, plus a UTC
column), and data/midc/<SITE>/columns.txt.

Examples (from Utah_Index\\scripts):
    & $PY download_midc.py --site USEPCC --start 2010-07 --end 2013-09
    & $PY download_midc.py --site USEPMF --start 2010-07 --end 2013-09
    & $PY download_midc.py --site BMS --start 2018-01 --end 2024-12
    & $PY download_midc.py --site BMS --probe          # list the columns of one day, nothing saved
"""
import argparse
import os
import re
import time

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
KEEP_BMS = (r"Global|Direct|Diffuse|Tilt|Vertical|North|South|East|West|Albedo|Reflected|Snow|"
            r"Temperature|Humidity|Wind Speed|Pressure|Zenith|Azimuth|Precip")


def fetch(site, start, end):
    from pvlib.iotools import read_midc_raw_data_from_nrel
    return read_midc_raw_data_from_nrel(site, start, end, timeout=120)


def fetch_month(site, mes):
    """Whole month; if MIDC refuses (e.g. a request spanning an instrument change), day by day."""
    try:
        return fetch(site, mes.start_time, mes.end_time.normalize())
    except Exception as e:   # noqa: BLE001
        print(f"{site} {mes}: month request failed ({e!r}); trying day by day", flush=True)
    parts = []
    for day in pd.date_range(mes.start_time, mes.end_time.normalize(), freq="D"):
        for attempt in range(2):
            try:
                parts.append(fetch(site, day, day))
                break
            except Exception:   # noqa: BLE001
                time.sleep(5)
    return pd.concat(parts) if parts else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--site", required=True)
    ap.add_argument("--start", help="YYYY-MM")
    ap.add_argument("--end", help="YYYY-MM")
    ap.add_argument("--dest", default=os.path.join(ROOT, "data", "midc"))
    ap.add_argument("--keep", default=None, help="regex of columns to keep (default: all; BMS: irradiance/met)")
    ap.add_argument("--probe", action="store_true", help="download one day and print the columns")
    a = ap.parse_args()
    keep = a.keep or (KEEP_BMS if a.site.upper() == "BMS" else None)

    if a.probe:
        day = pd.Timestamp(a.start or "2023-06-15")
        d = fetch(a.site, day, day)
        print(f"{a.site} {day.date()}: {d.shape[0]} rows; index tz: {d.index.tz}")
        for c in d.columns:
            print("  ", c)
        return

    out = os.path.join(a.dest, a.site)
    os.makedirs(out, exist_ok=True)
    for mes in pd.period_range(a.start, a.end, freq="M"):
        f = os.path.join(out, f"{a.site}_{mes}.csv")
        if os.path.exists(f):
            continue
        d = fetch_month(a.site, mes)
        if d is None or d.empty:
            print(f"{a.site} {mes}: no data")
            continue
        if keep:
            d = d[[c for c in d.columns if re.search(keep, c, re.I)]]
        idx = pd.DatetimeIndex(d.index)
        utc = (idx.tz_convert("UTC") if idx.tz is not None else idx).strftime("%Y-%m-%d %H:%M:%S")
        d = pd.concat([pd.Series(utc, index=d.index, name="time_utc"), d], axis=1)   # one concat: no fragmentation warning
        d.to_csv(f)
        if not os.path.exists(os.path.join(out, "columns.txt")):
            with open(os.path.join(out, "columns.txt"), "w") as fh:
                fh.write("\n".join(d.columns))
        print(f"{a.site} {mes}: {len(d)} rows, {d.shape[1]} columns", flush=True)
        time.sleep(1)


if __name__ == "__main__":
    main()
