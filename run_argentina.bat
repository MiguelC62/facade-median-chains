@echo off
rem Reproduces the results of the ten Argentine stations (sections 2-4 of the article and Texts S1, S4-S12).
rem Run from the repository root. Set the three folders below (or define them as environment variables).
rem   BIPV_DATA_RAW : input folder (SMN 1-min irradiance - NOT distributed, request it from SMN -, PVGIS-ERA5,
rem                   McClear, CAMS AOD, MODIS albedo, ERA5 dew point; see docs/INPUTS.md)
rem   BIPV_OUT      : output folder for the 1-min datasets (about 60 GB)
rem   BIPV_RESULTS  : output folder for the results, tables and figures
rem Steps and arguments are those of the run that produced the article (dataset tag v7).
setlocal
cd /d "%~dp0"
if "%PYTHON%"=="" set PYTHON=python
if "%BIPV_DATA_RAW%"=="" set BIPV_DATA_RAW=data-raw
if "%BIPV_OUT%"=="" set BIPV_OUT=output\datasets
if "%BIPV_RESULTS%"=="" set BIPV_RESULTS=output\results
set DR=%BIPV_DATA_RAW%
set MIN=%BIPV_OUT%
set R=%BIPV_RESULTS%
set V7=%MIN%\bipv_python_v7
set LOG=%R%\log_v7.txt
if not exist "%R%" mkdir "%R%"
if not exist "%R%\O3" mkdir "%R%\O3"
if not exist "%R%\Fase4_v7" mkdir "%R%\Fase4_v7"

echo === 1 dataset v7 (base: McClear, CAMS AOD, Rayleigh clipping) === >> "%LOG%"
%PYTHON% scripts\generar_dataset_v1.py --data-raw "%DR%" --salida "%V7%" --etiqueta v7 --modo-rayleigh recortar --cielo-despejado mcclear --aod cams --pvgis-desfase -30 >> "%LOG%" 2>&1
echo === 2 masks and accepted hours === >> "%LOG%"
%PYTHON% scripts\generar_mascaras_v1.py --dataset "%V7%" --data-raw "%DR%" --o3 "%R%\O3\_parciales_v7" --etiqueta v7 >> "%LOG%" 2>&1
copy /Y "%R%\O3\_parciales_v7\O3_*_v7.csv" "%R%\O3\" >> "%LOG%" 2>&1
echo === 3 spread, propagation, decomposition, ranking (K40, K32) === >> "%LOG%"
%PYTHON% scripts\analisis_base_fase3_v1.py --dataset "%V7%" --salida "%R%\Fase3\base_v7" --ensambles K40 K32 K32enK40 --etapas Dh GTI Gc P --boot 1000 --etiqueta v7 >> "%LOG%" 2>&1
%PYTHON% scripts\figuras_fase3_v1.py --base "%R%\Fase3\base_v7" --etiqueta v7 --ensambles K40 K32 >> "%LOG%" 2>&1
%PYTHON% scripts\c1_agrupado_fase3_v1.py --dataset "%V7%" --salida "%R%\Fase3\c1_agrupado_v7" --tareas c1 agrupado --ensambles K40 --etapas Gc P --etiqueta v7 >> "%LOG%" 2>&1
%PYTHON% scripts\c1_agrupado_fase3_v1.py --dataset "%V7%" --salida "%R%\Fase3\c1_agrupado_v7" --tareas agrupado --ensambles K32 --etapas Gc P --etiqueta v7 >> "%LOG%" 2>&1
%PYTHON% scripts\g10_o1_o2_fase3_v1.py --dataset "%V7%" --base "%R%\Fase3\base_v7" --salida "%R%\Fase3\cierre_v7" --data-raw "%DR%" --etiqueta v7 >> "%LOG%" 2>&1
echo === 4 downstream components (spectral, thermal, mounting, wind) === >> "%LOG%"
%PYTHON% scripts\sp1_espectral_fase4_v1.py --dataset "%V7%" --data-raw "%DR%" --salida "%R%\Fase4_v7\SP1" --etiqueta v7 >> "%LOG%" 2>&1
%PYTHON% scripts\sensibilidad_fase4_v1.py --tarea t1 --dataset "%V7%" --salida "%R%\Fase4_v7\T1" --etiqueta v7 >> "%LOG%" 2>&1
%PYTHON% scripts\sensibilidad_fase4_v1.py --tarea t2 --dataset "%V7%" --salida "%R%\Fase4_v7\T2" --etiqueta v7 >> "%LOG%" 2>&1
echo === 5 clear-sky input: Ineichen-Perez with climatological (v3) and fitted (v3TL) Linke turbidity === >> "%LOG%"
%PYTHON% scripts\generar_dataset_v1.py --data-raw "%DR%" --salida "%MIN%\bipv_python_v3" --etiqueta v3 --modo-rayleigh recortar >> "%LOG%" 2>&1
%PYTHON% scripts\generar_mascaras_v1.py --dataset "%MIN%\bipv_python_v3" --data-raw "%DR%" --o3 "%R%\O3\_parciales_v3" --etiqueta v3 >> "%LOG%" 2>&1
%PYTHON% scripts\analisis_base_fase3_v1.py --dataset "%MIN%\bipv_python_v3" --salida "%R%\Fase3\base_v3" --ensambles K40 K32 K32enK40 --etapas Dh GTI Gc P --boot 1000 --etiqueta v3 >> "%LOG%" 2>&1
%PYTHON% scripts\revision_TL_v1.py --dataset "%MIN%\bipv_python_v3" --data-raw "%DR%" --salida "%R%\Fase3\turbidez" >> "%LOG%" 2>&1
rem Linke turbidity fitted to the clear minutes (station x month) used in the article: inputs\TL_ajustada_ensayo_v1.csv
%PYTHON% scripts\generar_dataset_v1.py --data-raw "%DR%" --salida "%MIN%\bipv_python_v3TL" --etiqueta v3TL --modo-rayleigh recortar --tl-ajustada "inputs\TL_ajustada_ensayo_v1.csv" --estaciones BAR BSAS CR NQN RGL USH >> "%LOG%" 2>&1
%PYTHON% scripts\generar_mascaras_v1.py --dataset "%MIN%\bipv_python_v3TL" --data-raw "%DR%" --o3 "%R%\O3\_parciales_v3TL" --etiqueta v3TL --estaciones BAR BSAS CR NQN RGL USH >> "%LOG%" 2>&1
%PYTHON% scripts\analisis_base_fase3_v1.py --dataset "%MIN%\bipv_python_v3TL" --salida "%R%\Fase3\base_v3TL" --estaciones BAR BSAS CR NQN RGL USH --ensambles K40 K32 --etapas Dh GTI Gc P --boot 1000 --etiqueta v3TL >> "%LOG%" 2>&1
rem The article run used v3/v3TL datasets made with the previous CdTe eta_ref (0.14) and --eta-ref-alt thinfilm=0.14;
rem datasets made now use the current eta_ref (0.10), so no rescaling is needed (eta_ref is a constant factor of P).
%PYTHON% scripts\a2_turbidez_fase4_v1.py --base "%V7%" --alt "%MIN%\bipv_python_v3" --nombre-alt v3 --salida "%R%\Fase4_v7\A2" --etiqueta v7 >> "%LOG%" 2>&1
%PYTHON% scripts\a2_turbidez_fase4_v1.py --base "%V7%" --alt "%MIN%\bipv_python_v3TL" --nombre-alt v3TL --salida "%R%\Fase4_v7\A2" --etiqueta v7 >> "%LOG%" 2>&1
copy /Y "inputs\TL_ajustada_ensayo_v1.csv" "%R%\Fase3\turbidez\" >> "%LOG%" 2>&1
%PYTHON% scripts\contraste_mcclear_v1.py --dataset "%MIN%\bipv_python_v3" --data-raw "%DR%" --salida "%R%\Fase3\turbidez" --estaciones NQN MDZ BAR CR RGL USH BSAS LQ PIL TUC >> "%LOG%" 2>&1
echo === 6 supplementary tests (quarters, exclusions, criteria), previous ensemble (K12) === >> "%LOG%"
%PYTHON% scripts\suplementarios_fase4_v1.py --dataset "%V7%" --salida "%R%\Fase4_v7\suplementarios" --tareas i1 i2 r2 --etiqueta v7 >> "%LOG%" 2>&1
%PYTHON% scripts\comparacion_manuscrito_v1.py --dataset "%V7%" --salida "%R%\Fase4_v7\XMS" --etiqueta v7 >> "%LOG%" 2>&1
%PYTHON% scripts\diagnostico_rayleigh_v1.py --data-raw "%DR%" --dataset "%V7%" --salida "%R%\Fase3\rayleigh_v7" >> "%LOG%" 2>&1
rem Rayleigh limit without control (Text S6, Table S7, Fig. S3): same configuration as v7 with --modo-rayleigh ninguno (tag v6sin, as in the article run)
%PYTHON% scripts\generar_dataset_v1.py --data-raw "%DR%" --salida "%MIN%\bipv_python_v6sin" --etiqueta v6sin --modo-rayleigh ninguno --cielo-despejado mcclear --aod cams --pvgis-desfase -30 --serie-base "%V7%\_trabajo" >> "%LOG%" 2>&1
%PYTHON% scripts\generar_mascaras_v1.py --dataset "%MIN%\bipv_python_v6sin" --data-raw "%DR%" --o3 "%R%\O3\_parciales_v6sin" --etiqueta v6sin >> "%LOG%" 2>&1
%PYTHON% scripts\analisis_base_fase3_v1.py --dataset "%MIN%\bipv_python_v6sin" --salida "%R%\Fase3\base_v6sin" --ensambles K40 --etapas Dh GTI Gc P --boot 1000 --etiqueta v6sin >> "%LOG%" 2>&1
%PYTHON% scripts\comparacion_I3_v1.py --fase3 "%R%\Fase3" --base v7 --sin v6sin >> "%LOG%" 2>&1
echo === 7 robustness (Text S9), low-irradiance efficiency (Text S12), efficiency without cap (Text S11) === >> "%LOG%"
%PYTHON% scripts\robustez_fase5_v1.py --dataset "%V7%" --salida "%R%\Fase5_robustez" --k50 --etiqueta v7 >> "%LOG%" 2>&1
%PYTHON% scripts\huld_fase6_v1.py --dataset "%V7%" --salida "%R%\Fase6_huld" --etiqueta v7 >> "%LOG%" 2>&1
%PYTHON% scripts\componentes_evans_v1.py --dataset "%V7%" --salida "%R%\Fase7_evans" --etiqueta v7 >> "%LOG%" 2>&1
echo === 8 figures and tables === >> "%LOG%"
%PYTHON% scripts\figuras_fase4_v1.py --fase4 "%R%\Fase4_v7" --etiqueta v7 >> "%LOG%" 2>&1
rem Table 7 inputs (component effects per station and summary)
%PYTHON% scripts\tabla7_componentes_v1.py --resultados "%R%" --etiqueta v7 >> "%LOG%" 2>&1
rem Tables 1 and 6 inputs (tabla1_estaciones.csv, tabla4_superficies.csv); its figures are then replaced by figuras_paper_v3_orientacion.py
%PYTHON% scripts\figuras_paper_v1.py --resultados "%R%" --idioma en --etiqueta v7 >> "%LOG%" 2>&1
%PYTHON% scripts\figuras_paper_fig12_v1.py --resultados "%R%" --idioma en --etiqueta v7 >> "%LOG%" 2>&1
%PYTHON% scripts\figuras_paper_v3_orientacion.py --resultados "%R%" --salida "%R%\Paper\en" --etiqueta v7 >> "%LOG%" 2>&1
%PYTHON% scripts\figuras_suplementario_v1.py --resultados "%R%" --idioma en --etiqueta v7 >> "%LOG%" 2>&1
rem final supplementary figures (larger font); Fig. S1 needs the SLC results in %R%\SLC
%PYTHON% scripts\figuras_suplementario_grandes_v1.py --resultados "%R%" --etiqueta v7 >> "%LOG%" 2>&1
rem values of Tables 4, 6, 7, S21, S22 and data file S9 (LaTeX text, printed)
%PYTHON% scripts\tablas_latex_v2.py --resultados "%R%" --solo-mostrar > "%R%\Paper\en\tables_4_6_7_S9_S21_S22.tex" 2>> "%LOG%"
findstr /I /C:"Traceback" /C:"Error" "%LOG%"
endlocal
