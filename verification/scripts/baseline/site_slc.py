"""Site definition for the baseline run of the BIPV paper pipeline at Salt Lake City (SOLRAD).

Everything that differs from the Argentine stations of the paper is listed in ADAPTATIONS and is
written to the run log, so that the baseline is "paper pipeline + input adapters" and nothing else.

Second site (15 Oct 2026, consensus stage): NREL SRRL BMS, Golden, CO. Selected with the environment
variable UTAH_SITE=golden (default: slc, unchanged). Every baseline script imports this module as S, so
the same scripts run either site; give each site its own --out folder (S.BASELINE_OUT is the default).
    PowerShell:  $env:UTAH_SITE = "golden"   (and  Remove-Item Env:UTAH_SITE  to go back to SLC)
"""
import os

STATION = "SLC"
LAT, LON, ALT = 40.77220, -111.95495, 1288          # NOAA SOLRAD Salt Lake City
LOCAL_TZ = "Etc/GMT+7"                              # MST, fixed (no daylight saving), like UTC-3 in Argentina
KGC = "B"                                           # Koppen-Geiger main class for Starke3 (BSk)
ROOF_AZIMUTH = 180                                  # equator-facing roof in the northern hemisphere

SITE = os.environ.get("UTAH_SITE", "slc").strip().lower()
MEAS_FORMAT = "solrad"                               # reader of the 1-min measurements (run_baseline.py)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))       # Utah_Index
BIPV_PATH = os.environ.get("BIPV_CHAIN_PATH", os.path.dirname(ROOT))   # repository root (bipv_chain, models, config)
DATA_RAW_SLC = os.path.join(ROOT, "data", "baseline_raw")   # same layout as the paper data-raw
SOLRAD_ROOT = os.path.join(ROOT, "data", "solrad", "slc")
DATA_RAW = DATA_RAW_SLC
BASELINE_OUT = os.path.join(ROOT, "results", "baseline_slc")
NSRDB_NAME = "slc"                                  # data/nsrdb/<name>/nsrdb_aggregated_<name>_<year>_60min.csv

ADAPTATIONS = {
    "A1_ghi_source": "SOLRAD SLC 1-min GHI (ghi_flag == 0) replaces SMN GHI; written as the pipeline "
                     "GHI cache smn_SLC_produccion.parquet, so tiempo.leer_smn is not used.",
    "A2_time_label": "SOLRAD stamps the end of each minute; relabelled to the start of the minute "
                     "(shift -60 s), the label McClear uses and the pipeline pairs with.",
    "A3_local_day": "Local day for psi and kt_daily: Etc/GMT+7 (MST) instead of "
                    "America/Argentina/Buenos_Aires (indices.TZ_AR).",
    "A4_roof_azimuth": "Surface 'optima_norte' (equator-facing, optimum tilt from latitude) gets "
                       "azimuth 180 (south) instead of 0 (superficies._AZIMUT).",
    "A5_site_parameters": "tp from Yang's global typology map (data-raw/RCC.csv, nearest 0.5 deg cell; "
                          "SLC -> 4); Koppen class B.",
    "A6_inputs": "Same input products as the paper, downloaded for the SLC point: CAMS McClear 1 min "
                 "(verbose file also used as the non-verbose one), PVGIS-ERA5 hourly T2m/WS10m, ERA5 "
                 "t2m/d2m -> RH (Magnus, Alduchov & Eskridge 1996), MODIS MCD43A3 v061 daily albedo (paper: "
                 "Google Earth Engine, first value of the 500 m pixel at the point, shortwave BSA/WSA x 0.001, "
                 "no QA filter, missing days as NaN; here the same extraction with the Earth Engine Python API, "
                 "with one extra year at each end instead of the exact years), Linke turbidity h5 "
                 "(same file).",
    "A7_years": "One run per local (MST) calendar year; each year has its own work folder.",
}

# ----------------------------------------------------------------------------- Golden (SRRL BMS)
if SITE == "golden":
    STATION = "GLD"
    LAT, LON, ALT = 39.742, -105.180, 1829          # NREL SRRL Baseline Measurement System
    LOCAL_TZ = "Etc/GMT+7"                          # MST, fixed
    KGC = "B"                                       # BSk (cold semi-arid; Denver area), as SLC
    ROOF_AZIMUTH = 180
    MEAS_FORMAT = "bms"
    SOLRAD_ROOT = os.path.join(ROOT, "data", "midc", "BMS")       # 1-min measurements (name kept for the scripts)
    DATA_RAW_SLC = DATA_RAW = os.path.join(ROOT, "data", "baseline_raw_golden")
    BASELINE_OUT = os.path.join(ROOT, "results", "baseline_golden")
    NSRDB_NAME = "golden"
    ADAPTATIONS = dict(ADAPTATIONS)
    ADAPTATIONS.update({
        "A1_ghi_source": "SRRL BMS 1-min GHI 'Global CMP22 (vent/cor)' replaces SMN GHI (DHI 'Diffuse CM22-1 "
                         "(vent/cor)', DNI 'Direct CHP1-1' kept for the evaluation); flag 0 = finite and within the "
                         "BSRN physically possible limits (Long & Shi 2008), set by run_baseline.read_bms_year; "
                         "written as the pipeline GHI cache smn_GLD_produccion.parquet.",
        "A2_time_label": "MIDC BMS 1-min values are taken as averages ending at the time stamp (as SOLRAD; the file "
                         "zenith is computed at the stamp itself); relabelled to the start of the minute (-60 s).",
        "A5_site_parameters": "tp from Yang's global typology map (data-raw/RCC.csv, nearest 0.5 deg cell); "
                              "Koppen class B (BSk).",
        "A6_inputs": ADAPTATIONS["A6_inputs"].replace("SLC point", "Golden (SRRL) point"),
    })
elif SITE != "slc":
    raise ValueError(f"UTAH_SITE={SITE!r}: use slc or golden")
