# Which script produces each result

Steps of `run_argentina.bat` are given in brackets. `R` is the results folder (`BIPV_RESULTS`). Without the SMN data,
steps [1]–[7] cannot be run, but every table and figure for the Argentine stations can be regenerated from the aggregated
results of the Zenodo record (`argentina_aggregated/`, copied as `R`) by running step [8] alone; this was checked against
the submitted version (tables: same numbers; figures: same images).

## Main article

| Item | Script(s) | Output (in `R`) |
|---|---|---|
| Table 1 (stations, coverage, k̄t, f_d) | `generar_mascaras_v1.py` [2], `g10_o1_o2_fase3_v1.py` [3], `figuras_paper_v1.py` [8] | `Paper/en/tabla1_estaciones.csv` |
| Table 2 (verification sites) | — (descriptive) | |
| Table 3 (models) | — (descriptive; `figuras_paper_fig12_v1.py` [8] writes `tabla2_modelos.csv`) | |
| Table 4 (technologies) | `config/technologies.py`, `config/mounting.py`; `tablas_latex_v2.py` [8] | `Paper/en/tables_4_6_7_S9_S21_S22.tex` |
| Table 5 (median vs measurements) | GLD: `verification/scripts/baseline/golden_consensus_summary.py`, `golden_offset_summary.py`, `golden_baselines_summary.py` (or the Zenodo 1-min files + `attach_golden_measured.py`); SLC: `scripts/verificacion_slc_v3.py`, `tablas_slc_v2.py` | `verification/results/...` |
| Table 6 (spread, propagation, decomposition) | `analisis_base_fase3_v1.py` [3], `robustez_fase5_v1.py` [7], `componentes_evans_v1.py` [7], `figuras_paper_v1.py` and `tablas_latex_v2.py` [8] | `Paper/en/tables_...tex` |
| Table 7 (downstream components, Q_E, Q_R) | `sp1_espectral_fase4_v1.py`, `sensibilidad_fase4_v1.py` [4], `a2_turbidez_fase4_v1.py` [5], `componentes_evans_v1.py` [7], `tabla7_componentes_v1.py` and `tablas_latex_v2.py` [8] | `Etapa1_revision/`, `Paper/en/tables_...tex` |
| Fig. 1 (chain diagram) | `figuras_paper_fig1_v2.py --out <folder>` (replaces Fig. 1 of `figuras_paper_fig12_v1.py`) | `Fig1_en.png` |
| Fig. 2 (map) | `figuras_paper_fig12_v1.py` [8] (map outlines: `data/sudamerica_ne10m.geojson`) | `Paper/en/fig1_mapa.png` |
| Fig. 4 | `figuras_paper_v3_orientacion.py` [8] (after `tabla7_componentes_v1.py` and `figuras_paper_v1.py`) | `Paper/en/fig4_mapas_nMAE_Gc.png` |
| Figs. 3, 6, 7 | `figuras_paper_v4_subindices.py --resultados <03_Results> --salida <folder>` (same data as `figuras_paper_v3_orientacion.py`, labels with subscripts) | `fig3_propagacion_v4.png`, `fig6_ranking_v4.png`, `fig8_O2_v4.png` (earlier Fig. 7) |
| Fig. 7 (submitted) | `figuras_paper_v5_fig7.py --resultados <03_Results> --salida <folder>` (as `fig8_O2_v4.png`, with larger station codes spread apart by leader lines) | `fig7_O2_v5.png` |
| Fig. 5 (downstream components) | `figura5_componentes_v5.py --resultados <03_Results> --salida <folder>` (same data as Table 7) | `fig5_componentes_v5.png` |

**Submitted figure files.** The scripts above write the figures at 300 dpi. The files submitted to the journal (Figs. 1, 3, 4, 5 and 7) were written at 400 dpi, which gives at least 500 dpi at the published width of 190 mm, by running the same scripts through `scripts/figuras_envio_dpi.py`, which changes only the dpi and, for Figs. 3, 5 and 7, enlarges any text that would print below 7 pt at 190 mm (in Fig. 7 the station codes are already drawn at about 8 pt by `figuras_paper_v5_fig7.py`):

```
python scripts/figuras_envio_dpi.py 400 scripts/figuras_paper_fig1_v2.py --out <folder>
python scripts/figuras_envio_dpi.py 400 --min-pt 7 --keep-rotated-annotations scripts/figuras_paper_v4_subindices.py --resultados <03_Results> --salida <folder>   # Fig. 3
python scripts/figuras_envio_dpi.py 400 --min-pt 7 scripts/figuras_paper_v5_fig7.py --resultados <03_Results> --salida <folder>   # Fig. 7
python scripts/figuras_envio_dpi.py 400 scripts/figuras_paper_v3_orientacion.py --resultados <03_Results> --salida <folder>  # Fig. 4
python scripts/figuras_envio_dpi.py 400 --min-pt 7 scripts/figura5_componentes_v5.py --resultados <03_Results> --salida <folder>   # Fig. 5 (and Fig. S4)
```

Fig. 2 (published at one column, 90 mm) and Fig. 6 (500 dpi in `figuras_paper_v4_subindices.py`) are used as written by their scripts.

## Supplementary material

| Item | Script(s) |
|---|---|
| Text S1, Table S1, low-sun share | `generar_mascaras_v1.py` [2], `fraccion_cosZ_cielo_despejado_v1.py` |
| Text S2, Tables S2–S3, Fig. S1, data file S4 (SLC) | `slc_suma_componentes_v1.py`, `verificacion_slc_v3.py` (as v2, plus the nMAE fields of the summary), then `tablas_slc_v2.py`, `figura_slc_v2_nmae.py` (Fig. S1, panel a), `figuras_slc_v2.py --figura s10` (data file S4); the summaries are also in the Zenodo record (`verification_summary/SLC/`) |
| Text S3, data files S5–S5f (GLD) | `verification/scripts/baseline/golden_*.py` (see `verification/README.md`) |
| Text S4, Fig. S2 (clear sky) | `revision_TL_v1.py`, `contraste_mcclear_v1.py` [5], `figuras_suplementario_grandes_v1.py` [8] |
| Text S5 (Köppen classes, USH) | `koppen_estaciones_v1.py` |
| Text S6, Tables S6–S7, Fig. S3 (Rayleigh limit) | `diagnostico_rayleigh_v1.py`, dataset and analysis without control, `comparacion_I3_v1.py` [6], `figuras_suplementario_v1.py` [8] |
| Text S7, Table S8, data file S9, Fig. S4 (perovskite) | `config/technologies.py` (Table S8); `sensibilidad_fase4_v1.py` [4], `tablas_latex_v2.py` (S9), `figura5_componentes_v5.py` (Fig. S4, `figS4_componentes_perovskita_v5.png`) [8] |
| Text S8 (framework details; separation models vs pvlib) | `bipv_chain/separacion.py`, `bipv_chain/analisis.py` |
| Text S9, data files S10–S12 (robustness) | `robustez_fase5_v1.py` [7], `tablas_robustez_S16_S18_v1.py` (the script also computes a K50 design with Perez–Driesse, which is not used in the article and whose rows are not in `TableS11_decomposition_variants.csv`); isotropic K50 ranking (last paragraph of Text S9): `i2_isotropico_v7_v1.py --datos <folder with bipv_python_v7> --salida <folder>` |
| Data file S18 (thermal model, mounting, wind; efficiency without upper limit, as Table 7) | `tabla_S18_sin_tope_v1.py --resultados <03_Results> --salida <folder>` (after `componentes_evans_v1.py` [7] and `sensibilidad_fase4_v1.py` [4]) |
| Text S10, data files S13, S14, S17, S20, Tables S15, S16, S19, Figs. S5–S8 | `analisis_base_fase3_v1.py`, `c1_agrupado_fase3_v1.py`, `g10_o1_o2_fase3_v1.py` [3], `suplementarios_fase4_v1.py`, `comparacion_manuscrito_v1.py` [6], `figuras_suplementario_v1.py`, `figuras_suplementario_grandes_v1.py` [8]; Fig. S6 (nMAE of P): `figS6_P_nMAE_v1.py --resultados <03_Results> --salida <folder>`; nMAE of Tables S15 and S16: `tablaS15_trimestral_nMAE_v1.py` and `tablaS16_cielo_despejado_nMAE_v1.py` (`--datos <folder with the bipv_python_* datasets> --salida <folder>`; they also write rMAE, which reproduces the earlier values) |
| Text S11, Table S21 (efficiency without cap, energy decomposition) | `componentes_evans_v1.py` [7], `tablas_latex_v2.py` [8] |
| Text S12, Table S22, data file S22 (Huld) | `huld_fase6_v1.py` [7] (PVGIS-5 coefficients by default; the PVGIS-6 rows with `--k-version pvgis6 --etiqueta v7_pvgis6 --salida <03_Results>/Fase6_huld_pvgis6`), `tablas_latex_v2.py` [8] |
| Data files (CSV) of the supplement | written by the scripts above (`Paper/en/suplementario/tablaS*.csv`, `Fase5_robustez/`, `Fase6_huld/`); `traducir_csv_suplemento_v1.py` translates column names and values to English. The files in `data_files/` are the ones submitted. |

## Notes

- `tablas_latex_v2.py` prints the tables as LaTeX text; the article itself was edited in Word, so its tables were filled
  from that output. Internal ids map to the article as: 3 → Table 4, 4 → Table 6, 5 → Table 7, S20 → data file S9,
  S21 → Table S22, S22 → Table S21. Its output also contains rows that were dropped from the submitted tables.
- Fig. S1 of the supplement is panel (a) of the figure written by `figura_slc_v2_nmae.py`, cropped.
- Tags: `v7` is the dataset of the article; `v3`/`v3TL` are the clear-sky variants (Ineichen–Perez with climatological or
  fitted Linke turbidity); `v6sin` is the configuration of `v7` without Rayleigh control (its irradiance stages are
  identical to those of `v7`).
