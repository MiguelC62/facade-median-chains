# facade-median-chains

Code and data for the article

> Condorí, M., Duran, R., Colton, J.S. *The ensemble median as an estimate of façade irradiance for BIPV without plane-of-array measurements: verification and sources of uncertainty across 40 model chains.* Submitted to *Solar Energy* (2026).

The article runs 40 separation–transposition model chains (10 separation × 4 transposition models) with 1-min global horizontal irradiance at ten stations in Argentina, for an optimally tilted roof and four vertical façades, down to PV power. It then verifies the ensemble median against measured diffuse irradiance at Salt Lake City (NOAA SOLRAD) and against measured tilted and vertical planes at Golden (NREL SRRL BMS).

## Contents

| Folder | What it holds |
|---|---|
| `bipv_chain/` | The model chain: quality control and masks, solar geometry, 10 separation models, 4 transposition models (Muneer, Perez, HDKR, Bugler), angular losses, power, ranking and ensemble analysis |
| `models/`, `config/` | Cell temperature (Sandia), spectral factor (Caballero et al.), efficiency, technologies and mounting coefficients |
| `scripts/` | Scripts that produce every result of the article for the ten Argentine stations (dataset, spread, propagation, decomposition, ranking, sensitivity, robustness, figures and tables) and the Salt Lake City separation check |
| `verification/` | Verification at Salt Lake City and Golden: pipeline run with each site's GHI, chains against measured planes, thermal-offset correction, baselines and daily verification (Section 4.1, Texts S2–S3) |
| `inputs/` | Small inputs that are not public products: Linke turbidity fitted to clear minutes (station × month) and the station parameters |
| `data/` | Natural Earth 1:10m outlines for the station map (public domain) |
| `data_files/` | The supplementary data tables of the article (CSV) and their README |
| `run_argentina.bat` | One script with every step, in order, with the arguments of the run used in the article |
| `docs/` | `REPRODUCE.md` (which script produces each table and figure) and `INPUTS.md` (input data and where to get them) |

**Zenodo record (code and data):** https://doi.org/10.5281/zenodo.24512684

The larger datasets (1-min output of the 40 chains at Salt Lake City and Golden, the summary of the Salt Lake City verification and the aggregated results of the Argentine stations) are in the Zenodo record of this repository (see *Data*). With the aggregated results, every table and figure for the Argentine stations can be regenerated without the SMN data (step 8 of `run_argentina.bat`).

## Data

- **Argentine stations.** The 1-min irradiance data belong to the Servicio Meteorológico Nacional (SMN). They were obtained through a private request, are not publicly available, and are **not** included here; they can be requested from the SMN. Only aggregated results are distributed: metrics by station, chain, surface and month. Nothing is given at daily or minute resolution.
- **Verification sites.** SOLRAD (NOAA GML) and NREL SRRL BMS data are public. The repository provides download scripts (`verification/scripts/download_*.py`) rather than the raw files. The Zenodo record holds only model output: the 1-min output of the 40 chains on each plane, the consensus and the `ref_*` transpositions of the measured components, on the minutes used in the article. The measurements are not redistributed; `verification/scripts/baseline/attach_golden_measured.py` joins the downloaded Golden planes to these files by `time_utc`.
- **Other inputs** are public products: CAMS McClear and AOD, ERA5 (through PVGIS and the CDS), MODIS MCD43A3 and the Köppen–Geiger maps of Beck et al. (2023). See `docs/INPUTS.md`.

## Installation

Python ≥ 3.10.

```
python -m venv .venv
.venv\Scripts\activate          (Windows)   |   source .venv/bin/activate   (Linux/macOS)
pip install -r requirements.txt
```

The article was produced with Python 3.14.2, pandas 3.0.5, numpy 2.5.2, scipy 1.18.1, pvlib 0.16.1 and pyarrow 25.0.1. The verification tests C1–C3 (thermal offset, baselines, daily verification) were also run with Python 3.10, pandas 2.3.3 and pvlib 0.15.2 and reproduced the earlier results exactly.

## Reproducing the results

1. Argentine stations (requires the SMN data): set `BIPV_DATA_RAW`, `BIPV_OUT` and `BIPV_RESULTS`, then run `run_argentina.bat`. Without the SMN data, copy `argentina_aggregated/` of the Zenodo record as `BIPV_RESULTS` and run only step 8 (figures and tables).
2. Verification sites: see `verification/README.md`.
3. Tables and figures: see `docs/REPRODUCE.md`.

Comments, docstrings, help texts and console messages are in English. Script, function, variable and column names, command-line options and the column names of the result files are kept in Spanish, as they were when the article results were produced: renaming them would change the result files and break the link with the Zenodo record. Arguments and outputs are documented at the top of each script; the supplementary data files (`data_files/`) use English names.

## License

Code: MIT (`LICENSE`). Data and results: CC BY 4.0 (`LICENSE-data.md`).

## Citation

See `CITATION.cff`. Please cite the article and the Zenodo record: Condorí, M., Duran, R., Colton, J.S. (2026). Code and data for "The ensemble median as an estimate of façade irradiance for BIPV without plane-of-array measurements: verification and sources of uncertainty across 40 model chains" (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.24512684

## Contact

Miguel Condorí, INENCO (UNSa–CONICET), Salta, Argentina, and Department of Physics and Astronomy, Brigham Young University, Provo, UT, USA — macondori@conicet.gov.ar
