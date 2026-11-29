# bipv_chain — model chain from GHI to PV power (Python port of ChainPV_facadeV7.R)

| Module | What it does |
|---|---|
| `insumos/crudos_smn.py` | Reads the original SMN spreadsheets (three formats; minute rounded) |
| `tiempo.py` | Reads the 1-min GHI file; local time UTC-3 -> `Tm_utc` |
| `insumos/linke.py` | Daily Linke turbidity |
| `insumos/meteo.py` | Air temperature and wind (PVGIS), relative humidity (ERA5), precipitable water, AOD, MODIS albedo |
| `solar/posicion.py` | Solar position, extraterrestrial irradiance, clear sky, air mass, apparent solar time, sun mask |
| `solar/superficies.py` | The five surfaces, angle of incidence, Rb |
| `calidad.py` | Quality filters: Gh <= 1.5·Ics, BSRN physically possible and extremely rare limits |
| `indices.py` | kt, ktp, psi, daily and hourly kt, Kcs, dKtc, Kde |
| `separacion.py` | Ten separation models (Kd_), Dh with the Rayleigh limit and BSRN bound |
| `transposicion.py` | Transposition models (Muneer, Perez, HDKR, Bugler; also Perez–Driesse and isotropic) and Martin & Ruiz IAM -> GTI_, Gc_ |
| `potencia.py` | PV power P_ with SAPM cell temperature (pvlib), Evans efficiency and spectral correction (uses `config/` and `models/`) |
| `pipeline.py` | Run per station and Parquet output |
| `mascaras.py` | 75 % hourly rule and rows common to all chains of each ensemble (K40, K32, ...) |
| `analisis.py` | Metrics against the consensus, rank-sum ranking and Pareto, bootstrap over days, decomposition S1, ranking correlations, exclusion tests |

Mode `produccion` is the one used in the article; `legado_v7` reproduces the original R code (including its errors) and
was used only for the regression test against it. Module, function and column names are in Spanish (see the main README).
