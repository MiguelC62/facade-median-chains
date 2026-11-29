"""Site parameters of the separation models, looked up from the same maps as the BIPV paper, by coordinates.

    yang5_tp(lat, lon)   Yang5 typology: Yang's global 0.5-deg map (paper data-raw/RCC.csv), nearest cell
    koppen(lat, lon)     Koppen-Geiger class for Starke3: Beck et al. 1-km map (GeoTIFF, legend 1-30), pixel at the
                         point (nearest non-zero pixel within ~5 km if the point falls on water/no data); returns the
                         full class (e.g. "BSk") and the main group used by Starke3 ("B")

Used by prepare_baseline_inputs.py (step site) for every station, and meant for the Utah engine (one lookup per
pixel), so that a change of site changes tp and kgc automatically.

Maps:
    RCC.csv: <data-raw>\RCC.csv (paper data-raw)
    Koppen:  Beck et al. (2023) High-resolution (1 km) Koppen-Geiger maps for 1901-2099, Sci. Data 10, 724
             (figshare 21789074): data-raw\\koppen\\1991_2020\\koppen_geiger_0p00833333.tif (1 km) by default (legend 1-30 in
             data-raw\\koppen\\legend.txt); 0.1-deg and 1961-1990 maps kept next to it; --koppen-tif to use another.
Reading the GeoTIFF needs rasterio (python -m pip install rasterio).
"""
import glob
import os

import numpy as np
import pandas as pd

BECK_LEGEND = {1: "Af", 2: "Am", 3: "Aw", 4: "BWh", 5: "BWk", 6: "BSh", 7: "BSk", 8: "Csa", 9: "Csb", 10: "Csc",
               11: "Cwa", 12: "Cwb", 13: "Cwc", 14: "Cfa", 15: "Cfb", 16: "Cfc", 17: "Dsa", 18: "Dsb", 19: "Dsc",
               20: "Dsd", 21: "Dwa", 22: "Dwb", 23: "Dwc", 24: "Dwd", 25: "Dfa", 26: "Dfb", 27: "Dfc", 28: "Dfd",
               29: "ET", 30: "EF"}
# Default map (decision 15 Oct 2026): Beck et al. (2023), 1991-2020, 1 km - Utah's B/D boundary follows elevation
# (valleys mostly B, higher ground D); the 0.1-deg map changes the main class at 6.5 % of Utah's 1-km cells.
# For the four validation sites both maps agree (SLC BSk, Golden Dfb, Cedar City BSk, Milford BSk). The 0.1-deg map is
# the one that reproduces the 10 Argentine classes of the paper (1 km gives Dfc instead of ET at USH, a coastal
# pixel): use --koppen-tif ...\\koppen_geiger_0p1.tif to reproduce the manuscript stations.
KOPPEN_PATTERNS = ("koppen/1991_2020/koppen_geiger_0p00833333.tif", "koppen/1991_2020/*.tif", "koppen/*.tif",
                   "*koppen*.tif")


def yang5_tp(lat, lon, rcc_csv):
    """(tp, cell row) of the nearest 0.5-deg cell of Yang's typology map."""
    rcc = pd.read_csv(rcc_csv)
    i = ((rcc["lat"] - lat) ** 2 + (rcc["lon"] - lon) ** 2).idxmin()
    c = rcc.loc[i]
    return int(c["tp"]), c


def find_koppen_tif(data_raw):
    for p in KOPPEN_PATTERNS:
        f = sorted(glob.glob(os.path.join(data_raw, p)))
        if f:
            return f[0]
    return None


def koppen(lat, lon, tif, search_px=5):
    """(full class, main group, source) from a Beck et al. Koppen-Geiger GeoTIFF."""
    try:
        import rasterio
        from rasterio.windows import Window
    except ImportError as e:
        raise SystemExit("koppen: rasterio is needed to read the Koppen GeoTIFF (python -m pip install rasterio)") from e
    with rasterio.open(tif) as src:
        r, c = src.index(lon, lat)
        w = Window(c - search_px, r - search_px, 2 * search_px + 1, 2 * search_px + 1)
        a = src.read(1, window=w, boundless=True, fill_value=0)
    v = int(a[search_px, search_px])
    if v == 0:                                   # water / no data at the point: nearest classified pixel
        ii, jj = np.nonzero(a)
        if len(ii) == 0:
            raise ValueError(f"koppen: no class within {search_px} px of {lat}, {lon} in {tif}")
        k = np.argmin((ii - search_px) ** 2 + (jj - search_px) ** 2)
        v = int(a[ii[k], jj[k]])
    full = BECK_LEGEND[v]
    return full, full[0], os.path.basename(tif)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-raw", default=os.environ.get("BIPV_DATA_RAW", "data-raw"))
    ap.add_argument("--koppen-tif", default=None)
    ap.add_argument("--sites", nargs="+", default=["SLC:40.77220:-111.95495", "GLD:39.742:-105.180",
                                                   "CedarCity:37.69601:-113.16483", "Milford:38.41431:-113.02967"],
                    help="name:lat:lon")
    a = ap.parse_args()
    tif = a.koppen_tif or find_koppen_tif(a.data_raw)
    for s in a.sites:
        n, la, lo = s.split(":")
        la, lo = float(la), float(lo)
        tp, cell = yang5_tp(la, lo, os.path.join(a.data_raw, "RCC.csv"))
        kg = koppen(la, lo, tif) if tif else ("?", "?", "no Koppen GeoTIFF found")
        print(f"{n}: tp {tp} (cell {cell['lat']}, {cell['lon']}); Koppen {kg[0]} -> {kg[1]} ({kg[2]})")
