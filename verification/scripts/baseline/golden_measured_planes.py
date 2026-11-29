"""Consensus stage at Golden: the paper's chains and their consensus median against MEASURED planes.

The BIPV manuscript (1-min data, Argentina, no measured planes) used the median of the K40 chains as the
reference to rank chains. SRRL BMS measures the planes, so here every chain, the consensus median and the
transposition alone are scored against the measurement:

    level "transposition"  measured GHI + QC-valid measured DHI transposed with each family (no separation
                           error): error of the transposition model + measurement
    level "chain"          the pipeline chain (separation of measured GHI x transposition): what the paper ranks
    consensus rows         sep = MEDIAN_K40 (10 paper separation models x Muneer, Perez, HDKR, Bugler) and
                           MEDIAN_ALL (every chain of the run), hour by hour / minute by minute

Planes (BMS):   roof   40 deg south   Global 40-South CMP11 (CMP22 from 2020)   -> pipeline 'optima_norte'
                                                                                    with the tilt set to 40 deg
                south / east / west / north 90 deg   Global 90-<dir> PSP          -> 'vertical_*'
The vertical PSPs are unventilated and not offset-corrected (read a few W/m2 low; same for every chain).
The north plane has a building extension in view since 2011: reported, kept apart in the conclusions.
Albedo: the pipeline's (MODIS + snow fill, as in Utah) or, with --albedo measured, the BMS CMP11 albedo
(hourly median, interpolated), or with --albedo nsrdb the NSRDB albedo of the site pixel (golden_albedo.py compares
the daily series); one value per run, written in the output.

Runs (--runs name=folder, results of run_baseline.py with UTAH_SITE=golden):
    the first one must be the 1-min baseline: scored at 1 min and on hourly means (hours with > 45 valid
    minutes); hourly-input runs (--input solrad1h / nsrdb1h): the chain value at hh:30 against the hourly
    mean of the measured plane over the same hours.
Minutes / hours: sun up (pipeline mask), measured plane valid, measured DHI valid (so that the transposition
level and the chains use the same minutes) and every chain finite. All runs of one resolution share them.

Output: <out>/measured_planes_<year>.csv: run, resolution, albedo, surface, level, sep, fam, subset (all, DJF,
JJA, snow = pipeline albedo > 0.4, month=01..12), n, dE (% energy), rMBE, rMAE, rRMSE (% of the measured mean).

Test of the manuscript method (added 15 Oct 2026): with only GHI measured, the paper ranks the K40 chains
against the consensus median (bipv_chain.analisis.evaluar: rank-sum of MAE + RMSE + |MBE|, ties by MAD).
Here the same function ranks the same 40 chains, on the same minutes, twice: against the consensus median
and against the measured plane. If the median is a good substitute for the measurement the two rankings
agree. Outputs:
    <out>/consensus_rankings_<year>.csv   per chain: rank and MAE/RMSE/MBE vs consensus and vs measured
    <out>/consensus_test_<year>.csv       per run/resolution/surface/subset: Spearman and Kendall between the
        rankings, overlap of the top 1/5/10, measured error (rMAE, rMBE %) of the chain ranked first by the
        consensus vs the truly best chain vs the median chain, and the ratio error-vs-consensus /
        error-vs-measured (how much the consensus under-states the absolute error).

Composition of the consensus (added 15 Oct 2026, golden_reference_composition.py summarises it): 7 of the 10
K40 separation models use the clear sky (Engerer2, Yang4, Yang5, Starke1, Starke3, Paulescu1, DIRINDEX: Kcs, Kde,
dKtc or ghi/dni_clear), 3 do not (BRL, DISC, DIRINT), and the 10 come from 5 lineages (BRL; Engerer2-Yang4-Yang5;
Starke1-Starke3; Paulescu1; DISC-DIRINT-DIRINDEX). A shared input or lineage can pull the plain median. Extra
consensus rows, scored like the others:
    MEDIAN_K40_LIN          median of the 20 (lineage x family) medians: one vote per lineage
    MEDIAN_K40_CS50         weighted median, half of the weight on the 28 clear-sky chains, half on the 12 others
    MEDIAN_K40_DROP_<lin>   K40 median without one lineage (composition band)
consensus_test also ranks the 40 chains against MEDIAN_K40_LIN and MEDIAN_K40_CS50 (column "reference").

Example (PowerShell, from Utah_Index\\scripts\\baseline):
    $env:UTAH_SITE = "golden"
    & $PY golden_measured_planes.py --year 2019 --runs baseline_1min=..\\..\\results\\baseline_golden
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import site_slc as S  # noqa: E402
from compare_ablations import measured_ok  # noqa: E402

sys.path.insert(0, S.BIPV_PATH)
from bipv_chain.solar import superficies  # noqa: E402
from bipv_chain.solar.superficies import geometria_superficie, incidencia  # noqa: E402
from bipv_chain.transposicion import transponer, FAMILIAS  # noqa: E402
from plane_reference import series_with_dh, K40_SEP, K40_FAM  # noqa: E402
from bipv_chain.analisis import evaluar  # noqa: E402

ROOF_TILT = 40.0
superficies._AZIMUT["optima_norte"] = S.ROOF_AZIMUTH                 # A4
superficies.inclinacion_optima = lambda lat: ROOF_TILT                # BMS roof plane
PLANE_COLS = {"optima_norte": ["Global 40-South CMP22 [W/m^2]", "Global 40-South CMP11 [W/m^2]"],
              "vertical_sur": ["Global 90-South PSP [W/m^2]"], "vertical_este": ["Global 90-East PSP [W/m^2]"],
              "vertical_oeste": ["Global 90-West PSP [W/m^2]"], "vertical_norte": ["Global 90-North PSP [W/m^2]"]}
LINEAGES = {"BRL": ["BRL"], "ENG": ["engerer2", "yang4", "yang5"], "STK": ["starke1", "starke3"],
            "PAU": ["Paulescu1"], "DSC": ["DISC", "DIRINT", "DIRINDEX"]}
CLEAR_SKY_USERS = ["engerer2", "yang4", "yang5", "starke1", "starke3", "Paulescu1", "DIRINDEX"]
RANK_REFERENCES = ["MEDIAN_K40", "MEDIAN_K40_LIN", "MEDIAN_K40_CS50"]
SNOW_ALBEDO, SNOW_FILTER_TMEAN_C = 0.4, 0.0     # NSRDB snow filter (option --albedo nsrdbf)
SEASON = {12: "DJF", 1: "DJF", 2: "DJF", 6: "JJA", 7: "JJA", 8: "JJA"}
LABEL_SHIFT_S = -60                                                   # as run_baseline (A2)


def read_planes(year, root):
    """1-min measured planes and albedo of the local year, labelled at the minute start (UTC)."""
    ini = pd.Timestamp(f"{year}-01-01", tz=S.LOCAL_TZ).tz_convert("UTC")
    fin = pd.Timestamp(f"{year + 1}-01-01", tz=S.LOCAL_TZ).tz_convert("UTC")
    parts = []
    for mes in pd.period_range(f"{year - 1}-12", f"{year + 1}-01", freq="M"):
        f = os.path.join(root, f"BMS_{mes}.csv")
        if not os.path.exists(f):
            continue
        cols = pd.read_csv(f, nrows=0).columns
        pick = {k: next((c for c in v if c in cols), None) for k, v in PLANE_COLS.items()}
        use = ["time_utc"] + [c for c in pick.values() if c] + (["Albedo (CMP11)"] if "Albedo (CMP11)" in cols else [])
        d = pd.read_csv(f, usecols=use)
        t = pd.DatetimeIndex(pd.to_datetime(d.pop("time_utc"), utc=True)) + pd.Timedelta(seconds=LABEL_SHIFT_S)
        out = pd.DataFrame(index=t)
        for k, c in pick.items():
            out[k] = pd.to_numeric(d[c], errors="coerce").to_numpy() if c else np.nan
        out["albedo"] = pd.to_numeric(d["Albedo (CMP11)"], errors="coerce").to_numpy() if "Albedo (CMP11)" in d else np.nan
        parts.append(out)
    p = pd.concat(parts)
    p = p[~p.index.duplicated()].sort_index()
    p.index = p.index.astype("datetime64[ns, UTC]")
    return p[(p.index >= ini) & (p.index < fin)]


def gti_all(d, sup, dh_cols, rho):
    """GTI (no IAM: what a pyranometer measures) of every (separation, family) for one surface."""
    s, az = geometria_superficie(sup, S.LAT)
    d = d.copy()
    d["s"], d["azimuth_superficie"] = s, az
    d["theta"], d["Rb"] = incidencia(d["Z"], d["azimuth"], s, az)
    out = {}
    for name, col in dh_cols.items():
        res = transponer(d, d[col].to_numpy(float), familias=FAMILIAS, rho=rho,
                         perez_con_masa_aire=True, perez_tope_12=False)
        for fam, (gti, _) in res.items():
            out[(name, fam)] = np.asarray(gti, float)
    return pd.DataFrame(out, index=d.index)


def weighted_median(X, w):
    """Row-wise weighted median (mid-point of the lower and upper weighted medians)."""
    w = np.asarray(w, float) / np.sum(w)
    o = np.argsort(X, axis=1)
    xs = np.take_along_axis(X, o, axis=1)
    cw = np.cumsum(w[o], axis=1)
    eps = 1e-9
    lo = np.take_along_axis(xs, (cw < 0.5 - eps).sum(1)[:, None], axis=1)[:, 0]
    hi = np.take_along_axis(xs, np.minimum((cw <= 0.5 + eps).sum(1), X.shape[1] - 1)[:, None], axis=1)[:, 0]
    return 0.5 * (lo + hi)


def composition_consensus(g):
    """Consensus variants that limit the weight of a shared input (clear sky) or of a lineage."""
    k40 = [(m, f) for m in K40_SEP for f in K40_FAM]
    X = g[k40].to_numpy(float)
    out = {}
    lin_med = [g[[(m, f) for m in ms]].median(axis=1) for ms in LINEAGES.values() for f in K40_FAM]
    out[("MEDIAN_K40_LIN", "consensus")] = pd.concat(lin_med, axis=1).median(axis=1)
    cs = np.array([m in CLEAR_SKY_USERS for m, _ in k40])
    w = np.where(cs, 0.5 / cs.sum(), 0.5 / (~cs).sum())
    out[("MEDIAN_K40_CS50", "consensus")] = pd.Series(weighted_median(X, w), index=g.index)
    for lin, ms in LINEAGES.items():
        keep = [c for c in k40 if c[0] not in ms]
        out[(f"MEDIAN_K40_DROP_{lin}", "consensus")] = g[keep].median(axis=1)
    return out


def add_consensus(g):
    cons = {}
    k40 = [(m, f) for m in K40_SEP for f in K40_FAM if (m, f) in g.columns]
    if len(k40) == len(K40_SEP) * len(K40_FAM):
        cons[("MEDIAN_K40", "consensus")] = g[k40].median(axis=1)
        cons.update(composition_consensus(g))
    chains = [c for c in g.columns if c[0] != "measured" and not str(c[0]).startswith("MEDIAN")]
    cons[("MEDIAN_ALL", "consensus")] = g[chains].median(axis=1)
    return pd.concat([g, pd.DataFrame(cons, index=g.index)], axis=1)


def score(est, meas, subsets, meta, rows):
    y_all = meas.to_numpy(float)
    for (m, fam) in est.columns:
        x_all = est[(m, fam)].to_numpy(float)
        for sub, mask in subsets.items():
            if mask.sum() < 30:
                continue
            x, y = x_all[mask], y_all[mask]
            e = x - y
            rows.append(dict(**meta, level="transposition" if m == "measured" else "chain", sep=m, fam=fam,
                             subset=sub, n=int(mask.sum()), dE=100 * e.sum() / y.sum(), rMBE=100 * e.mean() / y.mean(),
                             rMAE=100 * np.abs(e).mean() / y.mean(), rRMSE=100 * np.sqrt((e ** 2).mean()) / y.mean()))


def consensus_test(est, meas, subsets, meta, rk_rows, test_rows):
    """Paper ranking (analisis.evaluar) of the K40 chains against the consensus median and against the
    measurement, on the same minutes/hours."""
    k40 = [(m, f) for m in K40_SEP for f in K40_FAM]
    if not all(c in est.columns for c in k40):
        return
    names = [f"{m}_{f}" for m, f in k40]
    X_all = est[k40].to_numpy(float)
    y_all = meas.to_numpy(float)
    # variants recomputed from the 40 chains at this resolution (as evaluar does for MEDIAN_K40)
    comp = composition_consensus(est[k40])
    refs = {r: (None if r == "MEDIAN_K40" else comp[(r, "consensus")].to_numpy(float)) for r in RANK_REFERENCES}
    for (sub, mask), ref in ((sm, r) for sm in subsets.items() for r in refs):
        if mask.sum() < 30:
            continue
        X, y = X_all[mask], y_all[mask]
        # paper: reference = consensus median (MEDIAN_K40 = evaluar's own median); variants: composition-balanced
        tc, cons, _ = evaluar(X, names, cons=None if refs[ref] is None else refs[ref][mask])
        tm, _, _ = evaluar(X, names, cons=y)               # same method, reference = measurement
        tc, tm = tc.set_index("modelo"), tm.set_index("modelo")
        j = tc[["ranking", "MAE", "RMSE", "MBE"]].add_suffix("_cons").join(
            tm[["ranking", "MAE", "RMSE", "MBE"]].add_suffix("_meas"))
        ymean = y.mean()
        for n, r in j.iterrows():
            rk_rows.append(dict(**meta, reference=ref, subset=sub, chain=n, rank_cons=int(r["ranking_cons"]),
                                rank_meas=int(r["ranking_meas"]), MAE_cons=r["MAE_cons"], RMSE_cons=r["RMSE_cons"],
                                MBE_cons=r["MBE_cons"], MAE_meas=r["MAE_meas"], RMSE_meas=r["RMSE_meas"],
                                MBE_meas=r["MBE_meas"]))
        rc, rm = j["ranking_cons"], j["ranking_meas"]
        first_c = rc.idxmin()
        first_m = rm.idxmin()
        e_med = cons - y
        top = lambda k: len(set(rc.nsmallest(k).index) & set(rm.nsmallest(k).index))
        test_rows.append(dict(
            **meta, reference=ref, subset=sub, n=int(mask.sum()),
            spearman=rc.corr(rm, method="spearman"), kendall=rc.corr(rm, method="kendall"),
            top1_same=int(first_c == first_m), top5_overlap=top(5), top10_overlap=top(10),
            first_by_consensus=first_c, its_rank_meas=int(rm[first_c]),
            its_rMAE_meas=100 * j.loc[first_c, "MAE_meas"] / ymean, its_rMBE_meas=100 * j.loc[first_c, "MBE_meas"] / ymean,
            best_by_meas=first_m, best_rMAE_meas=100 * j.loc[first_m, "MAE_meas"] / ymean,
            median_chain_rMAE_meas=100 * j["MAE_meas"].median() / ymean,
            consensus_rMAE_meas=100 * np.abs(e_med).mean() / ymean, consensus_rMBE_meas=100 * e_med.mean() / ymean,
            consensus_rank_among_chains=int((j["MAE_meas"] < np.abs(e_med).mean()).sum()) + 1,
            ratio_MAE_cons_to_meas=float((j["MAE_cons"] / j["MAE_meas"]).median())))


def subsets_for(idx, snow):
    month = pd.DatetimeIndex(idx).tz_convert(S.LOCAL_TZ).month
    seas = pd.Series(month).map(SEASON).fillna("other").to_numpy()
    out = {"all": np.ones(len(idx), bool), "DJF": seas == "DJF", "JJA": seas == "JJA", "snow": np.asarray(snow)}
    for m in range(1, 13):                       # monthly results (the project may report months)
        out[f"month={m:02d}"] = np.asarray(month == m)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--year", type=int, required=True)
    ap.add_argument("--runs", nargs="+", required=True, help="name=folder; the first one must be the 1-min baseline")
    ap.add_argument("--surfaces", nargs="+", default=list(PLANE_COLS))
    ap.add_argument("--albedo", default="pipeline", choices=["pipeline", "measured", "nsrdb", "nsrdbf"],
                    help="pipeline: MODIS + snow fill; measured: BMS CMP11; nsrdb: NSRDB albedo of the site pixel "
                         "(hourly file, value of the clock hour; output files *_nsrdbalb); nsrdbf: NSRDB albedo with "
                         "the snow filter (snow kept only on days with NSRDB daily mean Ta <= 0 C, otherwise the last "
                         "snow-free value; files *_nsrdbfalb)")
    ap.add_argument("--nsrdb-dir", default=os.path.join(S.ROOT, "data", "nsrdb", "golden"))
    ap.add_argument("--bms", default=S.SOLRAD_ROOT)
    ap.add_argument("--out", default=os.path.join(S.ROOT, "results", "golden_measured_planes"))
    a = ap.parse_args()
    if S.SITE != "golden":
        sys.exit("set UTAH_SITE=golden (measured planes exist only at SRRL BMS)")
    runs = dict(r.split("=", 1) for r in a.runs)
    base = list(runs)[0]

    planes = read_planes(a.year, a.bms)
    dhi = measured_ok(runs[base], a.year)                                # QC-valid measured DHI (minutes)
    b = series_with_dh(runs[base], a.year).set_index("Tm_utc")
    b = b[b["mask_solar"].astype(bool)]
    b = b.join(planes, how="inner").join(dhi.rename("Dh_measured"), how="inner")
    alb = planes["albedo"].where((planes["albedo"] > 0) & (planes["albedo"] < 1))
    alb_h = alb.groupby(alb.index.floor("h")).median()
    if a.albedo in ("nsrdb", "nsrdbf"):           # NSRDB albedo, stamped hh:30 -> clock hour hh:00
        fs = [os.path.join(a.nsrdb_dir, f"nsrdb_aggregated_golden_{y}_60min.csv") for y in (a.year - 1, a.year, a.year + 1)]
        n = pd.concat([pd.read_csv(f, usecols=["time_utc", "albedo", "temp_air"]) for f in fs if os.path.exists(f)])
        t = pd.DatetimeIndex(pd.to_datetime(n["time_utc"], utc=True)).floor("h").astype("datetime64[ns, UTC]")
        n.index = t
        n = n[~n.index.duplicated()].sort_index()
        alb_h = n["albedo"].astype(float)
        if a.albedo == "nsrdbf":                  # snow filter (golden_albedo.py: 0 C on the NSRDB daily mean)
            day = n.index.tz_convert(S.LOCAL_TZ).normalize()
            dal = alb_h.groupby(day).median()
            dta = n["temp_air"].groupby(day).mean()
            snow_free = dal.where(dal <= SNOW_ALBEDO).ffill()
            bad = (dal > SNOW_ALBEDO) & (dta > SNOW_FILTER_TMEAN_C)
            fix = pd.Series(np.where(bad, snow_free, np.nan), index=dal.index)
            f_h = fix.reindex(day).to_numpy()
            alb_h = pd.Series(np.where(np.isfinite(f_h), f_h, alb_h.to_numpy()), index=alb_h.index)
    print(f"[{a.year}] 1-min rows with measured planes and DHI: {len(b)}")

    rows, rk_rows, test_rows = [], [], []
    hourly_runs = {k: v for k, v in runs.items() if k != base}
    hs = {k: series_with_dh(v, a.year) for k, v in hourly_runs.items()}
    for sup in a.surfaces:
        d = b[b[sup].notna() & (b[sup] > -10)]
        rho = d["Albedo_MODIS"].to_numpy(float)
        if a.albedo != "pipeline":
            rho = alb_h.reindex(d.index.floor("h")).interpolate(limit=3).fillna(pd.Series(rho, index=d.index.floor("h"))).to_numpy(float)
        seps = sorted(c[3:] for c in d.columns if c.startswith("Dh_") and c != "Dh_measured")
        g = gti_all(d.reset_index(), sup, {"measured": "Dh_measured", **{m: f"Dh_{m}" for m in seps}}, rho)
        g.index = d.index
        g = add_consensus(g)
        ok = np.isfinite(g.to_numpy()).all(axis=1)
        g, meas, dd = g[ok], d.loc[ok, sup], d[ok]
        meta = dict(run=base, resolution="1min", albedo=a.albedo, surface=sup)
        sub1 = subsets_for(g.index, dd["Albedo_MODIS"] > 0.4)
        score(g, meas, sub1, meta, rows)
        consensus_test(g, meas, sub1, meta, rk_rows, test_rows)
        # hourly means over full hours of the same minutes (> 45 valid minutes)
        hour = g.index.floor("h")
        cnt = pd.Series(1, index=g.index).groupby(hour).sum()
        full = cnt[cnt > 45].index
        sel = hour.isin(full)
        gh = g[sel].groupby(hour[sel]).mean()
        mh = meas[sel].groupby(hour[sel]).mean()
        snow_h = dd.loc[sel, "Albedo_MODIS"].groupby(hour[sel]).mean() > 0.4
        gh.index = mh.index = snow_h.index = gh.index + pd.Timedelta(minutes=30)
        common = gh.index
        est_h = {}
        for k, s in hs.items():                                         # hourly-input runs: value at hh:30
            s = s[s["mask_solar"].astype(bool)].copy()
            s["Tm_utc"] = pd.to_datetime(s["Tm_utc"], utc=True).astype("datetime64[ns, UTC]")
            s = s.set_index("Tm_utc")
            s = s.loc[s.index.intersection(common)]
            rh = s["Albedo_MODIS"].to_numpy(float) if a.albedo == "pipeline" else \
                alb_h.reindex(s.index.floor("h")).interpolate(limit=3).fillna(s["Albedo_MODIS"]).to_numpy(float)
            sp = sorted(c[3:] for c in s.columns if c.startswith("Dh_"))
            e = gti_all(s.reset_index(), sup, {m: f"Dh_{m}" for m in sp}, rh)
            e.index = s.index
            e = add_consensus(e)
            e = e[np.isfinite(e.to_numpy()).all(axis=1)]
            est_h[k] = e
            common = common.intersection(e.index)
        subh = subsets_for(common, snow_h.loc[common])
        meta = dict(run=base, resolution="1h_mean", albedo=a.albedo, surface=sup)
        score(gh.loc[common], mh.loc[common], subh, meta, rows)
        consensus_test(gh.loc[common], mh.loc[common], subh, meta, rk_rows, test_rows)
        for k, e in est_h.items():
            meta = dict(run=k, resolution="1h_input", albedo=a.albedo, surface=sup)
            score(e.loc[common], mh.loc[common], subh, meta, rows)
            consensus_test(e.loc[common], mh.loc[common], subh, meta, rk_rows, test_rows)
        print(f"[{a.year}] {sup}: {ok.sum()} minutes, {len(common)} common hours", flush=True)

    out = pd.DataFrame(rows)
    os.makedirs(a.out, exist_ok=True)
    tag = {"pipeline": "", "measured": "_measalb", "nsrdb": "_nsrdbalb", "nsrdbf": "_nsrdbfalb"}[a.albedo]
    f = os.path.join(a.out, f"measured_planes_{a.year}{tag}.csv")
    out.round(3).to_csv(f, index=False)
    pd.DataFrame(rk_rows).round(3).to_csv(os.path.join(a.out, f"consensus_rankings_{a.year}{tag}.csv"), index=False)
    tt = pd.DataFrame(test_rows)
    tt.round(3).to_csv(os.path.join(a.out, f"consensus_test_{a.year}{tag}.csv"), index=False)
    cols = ["resolution", "surface", "subset", "spearman", "top5_overlap", "first_by_consensus", "its_rank_meas",
            "its_rMAE_meas", "best_rMAE_meas", "median_chain_rMAE_meas", "consensus_rMAE_meas", "ratio_MAE_cons_to_meas"]
    print(tt[(tt["subset"] == "all") & (tt["reference"] == "MEDIAN_K40")][cols].round(2).to_string(index=False))
    t = out[(out["subset"] == "all") & (out["resolution"] == "1min")]
    for sup, g in t.groupby("surface"):
        ch = g[(g["level"] == "chain") & g["sep"].isin(K40_SEP) & g["fam"].isin(K40_FAM)].sort_values("rMAE")
        med = g[g["sep"] == "MEDIAN_K40"].iloc[0]
        tr = g[(g["level"] == "transposition")].set_index("fam")["rMAE"].round(1).to_dict()
        rank = int((ch["rMAE"] < med["rMAE"]).sum()) + 1
        print(f"{sup}: K40 median rMAE {med['rMAE']:.1f} % dE {med['dE']:+.1f} % (rank {rank}/40); best chain "
              f"{ch.iloc[0]['sep']}_{ch.iloc[0]['fam']} {ch.iloc[0]['rMAE']:.1f} %; transposition only {tr}")
    print(f"-> {f}")


if __name__ == "__main__":
    main()
