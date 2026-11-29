# Consensus stage at Golden (SRRL BMS): paper pipeline with BMS 1-min GHI, then chains and consensus median
# against the measured planes. Run from Utah_Index\scripts\baseline in PowerShell, after the Golden inputs
# (prepare_baseline_inputs.py site pvgis era5 modis mcclear with $env:UTAH_SITE = "golden"):
#     .\run_golden_all.ps1                  (everything)
#     .\run_golden_all.ps1 -Only baseline   (one block: baseline | hourly | nsrdbcs | planes | albnsrdb | albnsrdbf)
# nsrdbcs: per-pixel inputs for the Utah engine, step 1 - NSRDB hourly GHI with NSRDB's own clear sky in place of
# McClear (run_baseline.py --clear-sky nsrdb; only that changes with respect to h_golden_nsrdb1h).
# albnsrdb: planes again with NSRDB's albedo of the site pixel (--albedo nsrdb, files *_nsrdbalb); golden_albedo.py
# compares the daily albedo series (pipeline, NSRDB, MODIS) with the BMS measured albedo and snow depth.
# Every step skips work already done unless -Redo. Years 2018-2023 (PVGIS-ERA5 ends in 2023).
param([string]$Only = "all", [switch]$Redo)

$PY = if ($env:PYTHON) { $env:PYTHON } else { "python" }
$env:UTAH_SITE = "golden"
$RES = "..\..\results"
$NS = "..\..\data\nsrdb"
$YEARS = 2018..2023
$redoArgs = @(); if ($Redo) { $redoArgs = @("--redo") }
function Run($what) { if ($Only -eq "all" -or $Only -eq $what) { return $true } else { return $false } }

try {
    if (Run "baseline") {
        # 1-min baseline (paper pipeline v7 + site adaptations), separation only; measured DHI evaluation
        & $PY run_baseline.py --years $YEARS --only-series --out $RES\baseline_golden @redoArgs
        & $PY extra_separation.py --years $YEARS --out $RES\baseline_golden
        & $PY evaluate_baseline.py --years $YEARS --out $RES\baseline_golden
    }
    if (Run "hourly") {
        # hourly input: BMS hourly means and NSRDB hourly GHI
        & $PY run_baseline.py --years $YEARS --input solrad1h --only-series --out $RES\h_golden_bms1h @redoArgs
        & $PY extra_separation.py --years $YEARS --out $RES\h_golden_bms1h
        & $PY run_baseline.py --years $YEARS --input nsrdb1h --nsrdb-dir $NS\golden --only-series --out $RES\h_golden_nsrdb1h @redoArgs
        & $PY extra_separation.py --years $YEARS --out $RES\h_golden_nsrdb1h --add-nsrdb-dhi --nsrdb-dir $NS\golden
    }
    if (Run "nsrdbcs") {
        & $PY run_baseline.py --years $YEARS --input nsrdb1h --nsrdb-dir $NS\golden --clear-sky nsrdb --only-series `
            --out $RES\h_golden_nsrdb1h_nsrdbcs @redoArgs
        & $PY extra_separation.py --years $YEARS --out $RES\h_golden_nsrdb1h_nsrdbcs --add-nsrdb-dhi --nsrdb-dir $NS\golden
    }
    if (Run "planes") {
        $extra = @(); if (Test-Path $RES\h_golden_nsrdb1h_nsrdbcs) { $extra = @("nsrdb1h_nsrdbcs=$RES\h_golden_nsrdb1h_nsrdbcs") }
        foreach ($y in $YEARS) {
            foreach ($alb in "pipeline", "measured") {
                & $PY golden_measured_planes.py --year $y --albedo $alb --runs baseline_1min=$RES\baseline_golden `
                    bms1h=$RES\h_golden_bms1h nsrdb1h=$RES\h_golden_nsrdb1h @extra
            }
        }
    }
    if (Run "albnsrdb") {
        $extra = @(); if (Test-Path $RES\h_golden_nsrdb1h_nsrdbcs) { $extra = @("nsrdb1h_nsrdbcs=$RES\h_golden_nsrdb1h_nsrdbcs") }
        foreach ($y in $YEARS) {
            & $PY golden_measured_planes.py --year $y --albedo nsrdb --runs baseline_1min=$RES\baseline_golden `
                bms1h=$RES\h_golden_bms1h nsrdb1h=$RES\h_golden_nsrdb1h @extra
        }
        & $PY golden_consensus_summary.py --albedo nsrdb
        & $PY golden_albedo.py
    }
    if (Run "albnsrdbf") {      # NSRDB albedo with the snow filter (snow only on days with NSRDB mean Ta <= 0 C)
        $extra = @(); if (Test-Path $RES\h_golden_nsrdb1h_nsrdbcs) { $extra = @("nsrdb1h_nsrdbcs=$RES\h_golden_nsrdb1h_nsrdbcs") }
        foreach ($y in $YEARS) {
            & $PY golden_measured_planes.py --year $y --albedo nsrdbf --runs baseline_1min=$RES\baseline_golden `
                bms1h=$RES\h_golden_bms1h nsrdb1h=$RES\h_golden_nsrdb1h @extra
        }
        & $PY golden_consensus_summary.py --albedo nsrdbf
    }
}
finally {
    Remove-Item Env:UTAH_SITE -ErrorAction SilentlyContinue      # back to SLC for the next commands
}
