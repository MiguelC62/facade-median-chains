# Inputs

| Input | Source | Distributed here? |
|---|---|---|
| 1-min global horizontal irradiance, ten Argentine stations | Servicio Meteorológico Nacional (SMN), obtained through a private request | **No.** Not publicly available; can be requested from the SMN |
| Station parameters: code (`nombre`, used by the scripts), name, latitude, longitude, altitude, Yang et al. climate type `tp`, Köppen–Geiger group `kgc` | Table 1 of the article; `tp` from the global typology map (`RCC.csv`) | Yes: `inputs/datos_SMN/parametros_estaciones_tp.csv` (copy to `BIPV_DATA_RAW/datos_SMN/`) |
| Climatological Linke turbidity | `LinkeTurbidities.h5`, distributed with pvlib (`pvlib/data/`) | No (copy to `BIPV_DATA_RAW/turbidez/`) |
| Clear-sky irradiance (McClear) and AOD at 550 nm | CAMS solar radiation time-series, Copernicus Atmosphere Data Store (`scripts/descargar_mcclear_v1.py`) | No (public; download script) |
| Hourly air temperature and wind speed | PVGIS 5.3, ERA5 hourly data | No (public) |
| Dew-point temperature | ERA5 hourly data on single levels, Copernicus Climate Data Store, doi:10.24381/cds.adbb2d47 (`scripts/era5_procesar_descargas.py`) | No (public) |
| Daily white-sky albedo | MODIS MCD43A3 V061, doi:10.5067/MODIS/MCD43A3.061 | No (public) |
| Köppen–Geiger class | Beck et al. (2023), figshare, doi:10.6084/m9.figshare.21789074 (`scripts/koppen_estaciones_v1.py`) | No (public) |
| Linke turbidity fitted to clear minutes (station × month) | Derived in this work | Yes: `inputs/TL_ajustada_ensayo_v1.csv` |
| SOLRAD Salt Lake City, 1 min | NOAA GML, https://gml.noaa.gov/aftp/data/radiation/solrad/slc/ | No (public; `verification/scripts/download_solrad.py`) |
| NREL SRRL BMS, Golden, 1 min | NREL MIDC, doi:10.7799/1052221 | No (public; `verification/scripts/download_midc.py`) |

The folder layout expected by the scripts (`BIPV_DATA_RAW`) is described at the top of `bipv_chain/pipeline.py` and `bipv_chain/insumos/`.

Helper scripts for the inputs (run once, before `run_argentina.bat`):

- `scripts/construir_smn_total_v2.py`: builds the 1-min SMN series (`SMN_total_v2.csv`) from the original SMN spreadsheets (requires the SMN data).
- `scripts/era5_mostrar_areas.py`, `scripts/era5_procesar_descargas.py`: ERA5 requests on the CDS web form and conversion to relative humidity at each station.
- `scripts/reconstruir_meteo_MDZ_2024_v1.py`: completes the hourly PVGIS file of Mendoza for 2024 (outside PVGIS-ERA5) with ERA5.
- `scripts/descargar_mcclear_v1.py`: CAMS McClear (and verbose aerosol output) at 1 min.

Map outlines of Fig. 2: Natural Earth 1:10m (public domain), `data/sudamerica_ne10m.geojson`.

