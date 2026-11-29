"""Attach the measured Golden planes to the 1-min chain files of the Zenodo record.

The Zenodo files GLD_<year>_<plane>.parquet hold only model output (chains, consensus_K40, ref_*). The measured
plane irradiance belongs to NREL (SRRL BMS) and is not redistributed. Download it with ../download_midc.py
(files BMS_YYYY-MM.csv), then run this script: it reads the same BMS columns, time labels and local year as
golden_measured_planes.py and adds a `measured` column joined on time_utc.
Run: UTAH_SITE=golden python attach_golden_measured.py --zenodo <verification_1min/GLD> --out <folder>
     [--bms <folder with BMS_YYYY-MM.csv>] [--years 2018 ... 2023]
"""
import argparse, glob, os, sys
import pandas as pd
os.environ.setdefault("UTAH_SITE", "golden")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import golden_measured_planes as G  # noqa: E402
PLANE = {"roof40S": "optima_norte", "verticalS_equator": "vertical_sur", "verticalE": "vertical_este",
         "verticalW": "vertical_oeste", "verticalN_pole_obstructed": "vertical_norte"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zenodo", required=True, help="folder with GLD_<year>_<plane>.parquet")
    ap.add_argument("--out", required=True)
    ap.add_argument("--bms", default=G.S.SOLRAD_ROOT, help="folder with BMS_YYYY-MM.csv (download_midc.py)")
    ap.add_argument("--years", type=int, nargs="+", default=list(range(2018, 2024)))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    for year in a.years:
        planes = G.read_planes(year, a.bms)
        for f in sorted(glob.glob(os.path.join(a.zenodo, f"GLD_{year}_*.parquet"))):
            name = os.path.basename(f)[len(f"GLD_{year}_"):-len(".parquet")]
            if name not in PLANE:
                continue
            d = pd.read_parquet(f)
            m = planes[PLANE[name]].astype("float32").rename("measured")
            d = d.join(m, on="time_utc", how="left")
            d.insert(1, "measured", d.pop("measured"))
            miss = int(d["measured"].isna().sum())
            d.to_parquet(os.path.join(a.out, os.path.basename(f)), index=False)
            print(f"[{year}] {name}: {len(d)} min, {miss} without measurement", flush=True)


if __name__ == "__main__":
    main()
