# Verification at Salt Lake City and Golden (Section 4.1, Texts S2–S3)

The model chain of the article is run at two sites in the USA with the site's 1-min global horizontal irradiance as its only irradiance input. The other inputs are the same products as in Argentina (CAMS McClear and AOD, PVGIS-ERA5, ERA5 dew point, MODIS albedo).

- **SLC**: NOAA SOLRAD, Salt Lake City, 2022–2023. Diffuse and direct normal irradiance are measured. The chain input is G_h = DNI cos Z + D_h.
- **GLD**: NREL SRRL BMS, Golden, 2018–2023. Measured planes: 40° south and four vertical planes.

`site_slc.py` selects the site through `UTAH_SITE` (`slc` or `golden`). The folders `data/` and `results/` are created inside `verification/`. The package (`bipv_chain`, `models`, `config`) is read from the repository root; set `BIPV_CHAIN_PATH` to use another copy. The scripts were written for PowerShell (`*.ps1`) and also run under bash.

## 1. Inputs

```
cd verification/scripts
python download_solrad.py ...          # SOLRAD SLC, 1 min
python download_midc.py ...            # NREL SRRL BMS, 1 min
cd baseline
python prepare_baseline_inputs.py site pvgis era5 modis mcclear     # UTAH_SITE=slc, then UTAH_SITE=golden
```

`prepare_baseline_inputs.py` reads the station file of the article (`BIPV_DATA_RAW`, for its format only) and downloads the products for the site. CAMS and ERA5 downloads need a free ADS/CDS account (`cdsapi`).

## 2. Salt Lake City (separation; level-1 reference)

```
# pipeline series with G_h = DNI cos Z + D_h and component-wise QC (Text S2)
python ../../../scripts/slc_suma_componentes_v1.py --utah-index .. --anios 2022 2023 --entrada suma --salida ../results/slc_suma
# N0 separation vs measured D_h, N1 chains vs level-1 reference, transposition with measured components
python ../../../scripts/verificacion_slc_v2.py --trabajo ../results/slc_suma/2022/_trabajo ../results/slc_suma/2023/_trabajo --pipeline ../../.. --salida ../results/SLC --qc componentes
python ../../../scripts/tablas_slc_v2.py --entrada ../results/SLC --salida ../results/SLC
python ../../../scripts/figuras_slc_v2.py --figura s9 --entrada ../results/SLC --salida ../results/SLC
```

## 3. Golden (measured planes)

```
$env:UTAH_SITE = "golden"           # bash: export UTAH_SITE=golden
.\run_golden_all.ps1 -Only baseline  # 1-min pipeline series with BMS G_h (2018-2023)
.\run_golden_all.ps1 -Only planes    # chains, consensus and ranking against the measured planes (MODIS and measured albedo)
python golden_consensus_summary.py   # Table 5 (GLD block), Table S5
python golden_median_position.py; python golden_reference_composition.py; python golden_albedo.py
```

## 4. Tests added for the submitted version (C1–C3)

```
# C1 thermal offset of the unventilated vertical PSPs: nightly offset correction
python golden_offset_test.py --year 2018 --variants night              # repeat for 2019-2023
python golden_offset_summary.py                                         # Table 5 offset rows, TableS5c
# C2 baselines (ensemble mean, random sub-ensembles, single chains) and C3 daily verification (rank histogram, coverage, CRPS)
python golden_baselines.py --year 2018                                  # repeat for 2019-2023
python golden_baselines_summary.py                                      # Table 5 baseline and daily rows, TableS5d-f
```

Without correction, `golden_offset_test.py` reproduces `golden_measured_planes.py` exactly (same minutes, chains and scores).

## 5. Zenodo files (1-min chain output)

`export_golden_1min.py` and `../../scripts/export_slc_1min.py` write the 1-min files of the Zenodo record. The published files hold model output only: the columns `measured`, `Gh` and `Dh_measured` are removed because the measurements belong to NREL and NOAA. To recompute Table 5 from the Zenodo files, download the BMS data and add the measured planes back:

```
python ../download_midc.py --site BMS --start 2018-01 --end 2023-12
python attach_golden_measured.py --zenodo <verification_1min/GLD> --out <folder>     # UTAH_SITE=golden
```

The result is identical to the output of `export_golden_1min.py`. Table S3 (SLC) compares the chains with the `ref_*` columns and needs no measurement.

