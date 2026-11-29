# Reproduces the SLC work of 14 Oct 2026 and extends the 1-min baseline to 2015-2022.
# Run from Utah_Index\scripts\baseline in PowerShell:
#     .\run_slc_all.ps1                 (everything of 14 Oct)
#     .\run_slc_all.ps1 -Only baseline  (one block: baseline | ablations | hourly | adapt | plane)
# Blocks added 15 Oct 2026, run only when named (not part of "all"):
#     -Only redo2022        December 2022 McClear now present: redo every 2022 run (1 min, hourly, M1/M3, plane)
#     -Only ablations_multi Ineichen clear-sky ablation 2015-2022 (2023 is in "ablations")
#     -Only a2              reference protocol (reference_flags.py): matched table 2010-2024, site adaptation
#                           with the suspect periods excluded and with the levelled reference, transfer tests
#                           (Golden 2018-2024; Cedar City / Milford 2010-2013 with a pre-GOES-16 SLC fit)
# Every step skips work already done (existing series are not recomputed unless -Redo).
# Surfaces (GTI/P per chain, ~1.9 GB per year) are NOT written: plane_reference.py computes the
# plane values it needs from the series.
param([string]$Only = "all", [switch]$Redo)

$PY = if ($env:PYTHON) { $env:PYTHON } else { "python" }
$RES = "..\..\results"
$NS = "..\..\data\nsrdb"
$YEARS = 2015..2023
# NB: PowerShell names are case-insensitive, so this must not be called $redo (it would hit the -Redo switch)
$redoArgs = @(); if ($Redo) { $redoArgs = @("--redo") }
function Run($what) { if ($Only -eq "all" -or $Only -eq $what) { return $true } else { return $false } }
function RunNamed($what) { return ($Only -eq $what) }

if (Run "baseline") {
    # 1-min baseline (paper pipeline v7 + site adaptations), separation only
    & $PY run_baseline.py --years $YEARS --only-series @redoArgs
    & $PY extra_separation.py --years $YEARS
    & $PY evaluate_baseline.py --years $YEARS
}

if (Run "ablations") {
    # one factor at a time, 2023 (repeat with other years by editing --years)
    & $PY run_baseline.py --years 2023 --only-series --rayleigh invalidar --out $RES\abl_rayleigh_invalidar @redoArgs
    & $PY extra_separation.py --years 2023 --out $RES\abl_rayleigh_invalidar --rayleigh invalidar
    & $PY run_baseline.py --years 2023 --only-series --rayleigh ninguno --out $RES\abl_rayleigh_ninguno @redoArgs
    & $PY extra_separation.py --years 2023 --out $RES\abl_rayleigh_ninguno --rayleigh ninguno
    & $PY run_baseline.py --years 2023 --only-series --clear-sky ineichen --out $RES\abl_clearsky_ineichen @redoArgs
    & $PY extra_separation.py --years 2023 --out $RES\abl_clearsky_ineichen
    & $PY compare_ablations.py --year 2023 --runs baseline=$RES\baseline_slc `
        rayleigh_invalidar=$RES\abl_rayleigh_invalidar rayleigh_ninguno=$RES\abl_rayleigh_ninguno `
        clearsky_ineichen=$RES\abl_clearsky_ineichen --out $RES
}

if (Run "hourly") {
    # hourly input: SOLRAD hourly means and NSRDB hourly GHI (2018-2023, GOES-16 era)
    & $PY run_baseline.py --years 2018 2019 2020 2021 2022 2023 --input solrad1h --only-series --out $RES\h_solrad1h @redoArgs
    & $PY extra_separation.py --years 2018 2019 2020 2021 2022 2023 --out $RES\h_solrad1h
    & $PY run_baseline.py --years 2018 2019 2020 2021 2022 2023 --input nsrdb1h --only-series --out $RES\h_nsrdb1h @redoArgs
    & $PY extra_separation.py --years 2018 2019 2020 2021 2022 2023 --out $RES\h_nsrdb1h --add-nsrdb-dhi
    foreach ($y in 2018..2023) {
        & $PY compare_hourly.py --year $y --runs baseline_1min=$RES\baseline_slc solrad1h=$RES\h_solrad1h `
            nsrdb1h=$RES\h_nsrdb1h --nsrdb-dir $NS\slc --out $RES\hourly
    }
}

if (Run "adapt") {
    # site adaptation of NSRDB GHI (needs results\diffuse_experiments\matched_table.pkl)
    & $PY ..\site_adapt_ghi.py --years 2018-2024
    foreach ($m in "M1", "M3") {
        & $PY run_baseline.py --years 2018 2019 2020 2021 2022 2023 --input nsrdb1h --nsrdb-dir $NS\slc_adapted_$m `
            --only-series --out $RES\h_nsrdb1h_$m @redoArgs
        & $PY extra_separation.py --years 2018 2019 2020 2021 2022 2023 --out $RES\h_nsrdb1h_$m --add-nsrdb-dhi `
            --nsrdb-dir $NS\slc_adapted_$m
    }
}

if (Run "plane") {
    # level-1 plane reference (measured components transposed), per year
    foreach ($y in 2018..2023) {
        & $PY plane_reference.py --year $y --runs baseline_1min=$RES\baseline_slc solrad1h=$RES\h_solrad1h `
            nsrdb1h=$RES\h_nsrdb1h nsrdb1h_M1=$RES\h_nsrdb1h_M1 nsrdb1h_M3=$RES\h_nsrdb1h_M3 --out $RES\plane
    }
}

# ------------------------------------------------------------------ blocks added 15 Oct 2026 (run only when named)
if (RunNamed "redo2022") {
    & $PY run_baseline.py --years 2022 --only-series --redo
    & $PY extra_separation.py --years 2022
    & $PY evaluate_baseline.py --years 2022
    & $PY run_baseline.py --years 2022 --input solrad1h --only-series --out $RES\h_solrad1h --redo
    & $PY extra_separation.py --years 2022 --out $RES\h_solrad1h
    & $PY run_baseline.py --years 2022 --input nsrdb1h --only-series --out $RES\h_nsrdb1h --redo
    & $PY extra_separation.py --years 2022 --out $RES\h_nsrdb1h --add-nsrdb-dhi
    foreach ($m in "M1", "M3") {
        & $PY run_baseline.py --years 2022 --input nsrdb1h --nsrdb-dir $NS\slc_adapted_$m --only-series --out $RES\h_nsrdb1h_$m --redo
        & $PY extra_separation.py --years 2022 --out $RES\h_nsrdb1h_$m --add-nsrdb-dhi --nsrdb-dir $NS\slc_adapted_$m
    }
    & $PY compare_hourly.py --year 2022 --runs baseline_1min=$RES\baseline_slc solrad1h=$RES\h_solrad1h `
        nsrdb1h=$RES\h_nsrdb1h --nsrdb-dir $NS\slc --out $RES\hourly
    & $PY plane_reference.py --year 2022 --runs baseline_1min=$RES\baseline_slc solrad1h=$RES\h_solrad1h `
        nsrdb1h=$RES\h_nsrdb1h nsrdb1h_M1=$RES\h_nsrdb1h_M1 nsrdb1h_M3=$RES\h_nsrdb1h_M3 --out $RES\plane
}

if (RunNamed "ablations_multi") {
    foreach ($y in 2015..2022) {
        & $PY run_baseline.py --years $y --only-series --clear-sky ineichen --out $RES\abl_clearsky_ineichen @redoArgs
        & $PY extra_separation.py --years $y --out $RES\abl_clearsky_ineichen
        & $PY compare_ablations.py --year $y --runs baseline=$RES\baseline_slc clearsky_ineichen=$RES\abl_clearsky_ineichen `
            --out $RES\ablations
    }
}

if (RunNamed "a2") {
    $SC = ".."                                            # scripts folder
    $DE = "$RES\diffuse_experiments"
    $SOL = "..\..\data\solrad\slc"
    # 1. matched NSRDB / SOLRAD hourly table 2010-2024 (3-min SOLRAD before 2015), table only
    & $PY $SC\diffuse_experiments.py --years 2010-2024 --solrad-root $SOL --nsrdb-dir $NS\slc --out $DE `
        --table-name matched_table_2010_2024.pkl --build-only
    # 2. SLC site adaptation (GOES-16 years, LOYO) with the reference protocol, one change at a time
    & $PY $SC\site_adapt_ghi.py --years 2018-2024 --exclude-suspect --out $RES\site_adaptation_susp `
        --nsrdb-out $NS --tag _susp
    & $PY $SC\site_adapt_ghi.py --years 2018-2024 --exclude-suspect --reference-level levelled `
        --out $RES\site_adaptation_lev --nsrdb-out $NS --tag _lev
    # plane energy with the levelled M3 (compare with nsrdb1h_M3 in the same plane tables)
    & $PY run_baseline.py --years 2018 2019 2020 2021 2022 2023 --input nsrdb1h --nsrdb-dir $NS\slc_adapted_M3_lev `
        --only-series --out $RES\h_nsrdb1h_M3_lev @redoArgs
    & $PY extra_separation.py --years 2018 2019 2020 2021 2022 2023 --out $RES\h_nsrdb1h_M3_lev --add-nsrdb-dhi `
        --nsrdb-dir $NS\slc_adapted_M3_lev
    foreach ($y in 2018..2023) {
        & $PY plane_reference.py --year $y --runs baseline_1min=$RES\baseline_slc solrad1h=$RES\h_solrad1h `
            nsrdb1h=$RES\h_nsrdb1h nsrdb1h_M3=$RES\h_nsrdb1h_M3 nsrdb1h_M3_lev=$RES\h_nsrdb1h_M3_lev --out $RES\plane_lev
    }
    # 3. transfer to Golden (GOES-16): SLC fit with the levelled reference
    & $PY $SC\transfer_site_adapt.py transfer --site BMS --target-nsrdb $NS\golden --years 2018-2024 `
        --exclude-suspect --reference-level levelled --out $RES\transfer\BMS_lev
    # 4. pre-GOES-16 transfer: SLC fit on 2010-2017, applied to Cedar City and Milford 2010-2013
    foreach ($lv in "raw", "levelled") {
        foreach ($site in @(@("USEPCC", "cedar"), @("USEPMF", "milford"))) {
            & $PY $SC\transfer_site_adapt.py transfer --site $site[0] --target-nsrdb $NS\$($site[1]) --years 2010-2013 `
                --table $DE\matched_table_2010_2024.pkl --fit-years 2010-2017 --exclude-suspect `
                --reference-level $lv --out $RES\transfer\$($site[0])_$lv
        }
    }
}
