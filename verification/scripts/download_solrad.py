"""
download_solrad.py -- Downloads the daily NOAA SOLRAD files for one station and one or more years.

Resolution: 1 min from 1 Jan 2015; 3 min before (same file names, read with pvlib.iotools.read_solrad).
Scripts that build hourly means from minutes must use the expected number of records per hour
(60 or 20) for the coverage rule.

Usage (from the scripts/ folder):
    python download_solrad.py --year 2023
    python download_solrad.py --years 2010-2014
    python download_solrad.py --year 2023 --station slc --dest ../data/solrad

Saves to  <dest>/<station>/<year>/<station><yy><ddd>.dat  and skips files that already exist,
so it can be interrupted and run again.
Source: https://gml.noaa.gov/aftp/data/radiation/solrad/  (public-domain data, NOAA GML)
"""
import argparse
import os
import time
import urllib.error
import urllib.request
from datetime import date, timedelta

URL = "https://gml.noaa.gov/aftp/data/radiation/solrad/{st}/{year}/{st}{yy}{ddd:03d}.dat"


def main():
    ap = argparse.ArgumentParser(description="Download NOAA SOLRAD daily files")
    ap.add_argument("--year", type=int)
    ap.add_argument("--years", help="range, e.g. 2010-2014")
    ap.add_argument("--station", default="slc")
    ap.add_argument("--dest", default=os.path.join("..", "data", "solrad"))
    a = ap.parse_args()
    if a.years:
        y0, y1 = (int(x) for x in a.years.split("-"))
        years = range(y0, y1 + 1)
    elif a.year:
        years = [a.year]
    else:
        ap.error("give --year or --years")
    for year in years:
        a.year = year
        download_year(a)


def download_year(a):
    folder = os.path.join(a.dest, a.station, str(a.year))
    os.makedirs(folder, exist_ok=True)
    d, end = date(a.year, 1, 1), date(a.year, 12, 31)
    ok = missing = 0
    while d <= end:
        ddd = d.timetuple().tm_yday
        name = f"{a.station}{str(a.year)[2:]}{ddd:03d}.dat"
        path = os.path.join(folder, name)
        if os.path.exists(path) and os.path.getsize(path) > 0:
            ok += 1
        else:
            url = URL.format(st=a.station, year=a.year, yy=str(a.year)[2:], ddd=ddd)
            for _ in range(3):
                try:
                    with urllib.request.urlopen(url, timeout=60) as r, open(path, "wb") as f:
                        f.write(r.read())
                    ok += 1
                    break
                except urllib.error.HTTPError as e:
                    if e.code == 404:
                        print(f"  not on NOAA server: {name}")
                        missing += 1
                        break
                    time.sleep(2)
                except Exception:
                    time.sleep(2)
            else:
                print(f"  could not download: {name}")
                missing += 1
        if ddd % 30 == 0:
            print(f"  day {ddd}: {ok} downloaded/existing, {missing} missing")
        d += timedelta(days=1)
    print(f"Done: {ok} files in {folder} ({missing} missing)")


if __name__ == "__main__":
    main()
