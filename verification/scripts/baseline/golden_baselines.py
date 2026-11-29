"""C2 and C3 (23 Nov 2026), Golden, 1 min, MODIS albedo, raw measured planes
(same minutes as golden_measured_planes.py).

C2  baselines for "the median as an estimate": the K40 mean; medians of random sub-ensembles of n chains
    (n = 4, 8, 12, 20; 60 draws each, fixed seed; the obstructed north plane is skipped); single chains are in measured_planes_<year>.csv.
C3  is the range across chains a usable uncertainty band? On daily energy: rank of the measurement among the 40
    chains (0..40 -> rank histogram), coverage of the range / P10-P90 / IQR, CRPS of the 40-member ensemble
    (empirical, fair) and MAE of the median, and the spread-skill relation (daily |error of the median| vs daily
    standard deviation of the chains).
Output: results/golden_baselines/{subsets,daily_rank,daily_scores}_<year>.csv
Run: UTAH_SITE=golden PYTHONPATH=/tmp/pylib python3 golden_baselines.py --year 2019
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import golden_measured_planes as G  # noqa: E402
S = G.S
NS, NDRAW, SEED = (4, 8, 12, 20), 60, 20261123


def crps_ens(X, y):
    """Fair CRPS of an ensemble X (rows: cases, cols: members) for observations y."""
    m = X.shape[1]
    t1 = np.abs(X - y[:, None]).mean(axis=1)
    Xs = np.sort(X, axis=1)
    i = np.arange(1, m + 1)
    t2 = (2 * ((2 * i - m - 1) * Xs).sum(axis=1)) / (m * (m - 1))      # E|X-X'| (fair)
    return t1 - 0.5 * t2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", type=int, required=True)
    ap.add_argument("--base", default=os.path.join(S.ROOT, "results", "baseline_golden"))
    ap.add_argument("--out", default=os.path.join(S.ROOT, "results", "golden_baselines"))
    a = ap.parse_args()
    rng = np.random.default_rng(SEED + a.year)
    planes = G.read_planes(a.year, S.SOLRAD_ROOT)
    dhi = G.measured_ok(a.base, a.year)
    b = G.series_with_dh(a.base, a.year).set_index("Tm_utc")
    b = b[b["mask_solar"].astype(bool)].join(planes, how="inner").join(dhi.rename("Dh_measured"), how="inner")
    k40 = [(m, f) for m in G.K40_SEP for f in G.K40_FAM]
    sub_rows, rank_rows, score_rows = [], [], []
    for sup in [x for x in G.PLANE_COLS if x != "vertical_norte"]:
        d = b[b[sup].notna() & (b[sup] > -10)]
        rho = d["Albedo_MODIS"].to_numpy(float)
        g = G.gti_all(d.reset_index(), sup, {f"{m}": f"Dh_{m}" for m in G.K40_SEP}, rho)
        g.index = d.index
        X = g[k40].to_numpy(float)
        ok = np.isfinite(X).all(axis=1)
        X, y, idx = X[ok], d[sup].to_numpy(float)[ok], d.index[ok]
        ym = y.mean()
        def sc(e): return dict(nMAE=100 * np.abs(e).mean() / ym, dE=100 * e.sum() / y.sum())
        med = np.median(X, axis=1)
        sub_rows.append(dict(year=a.year, surface=sup, ensemble="K40_median", n=40, draw=0, **sc(med - y)))
        sub_rows.append(dict(year=a.year, surface=sup, ensemble="K40_mean", n=40, draw=0, **sc(X.mean(axis=1) - y)))
        for n in NS:
            for k in range(NDRAW):
                cols = rng.choice(40, n, replace=False)
                sub_rows.append(dict(year=a.year, surface=sup, ensemble="random_median", n=n, draw=k,
                                     **sc(np.median(X[:, cols], axis=1) - y)))
        # daily energy (Wh m-2 of the valid minutes; same minutes for chains and measurement)
        day = pd.DatetimeIndex(idx).tz_convert(S.LOCAL_TZ).normalize()
        Xd = pd.DataFrame(X, index=day).groupby(level=0).sum() / 60
        yd = pd.Series(y, index=day).groupby(level=0).sum() / 60
        cnt = pd.Series(1, index=day).groupby(level=0).sum()
        keep = cnt[cnt >= 240].index                                     # days with >= 4 h of valid minutes
        Xd, yd = Xd.loc[keep].to_numpy(), yd.loc[keep].to_numpy()
        rank = (Xd < yd[:, None]).sum(axis=1)                            # 0..40
        for r, c in zip(*np.unique(rank, return_counts=True)):
            rank_rows.append(dict(year=a.year, surface=sup, rank=int(r), days=int(c)))
        q = np.quantile(Xd, [0, .1, .25, .75, .9, 1], axis=1)
        medd = np.median(Xd, axis=1)
        score_rows.append(dict(year=a.year, surface=sup, days=len(yd), mean_daily_meas=yd.mean(),
                               cov_range=np.mean((q[0] <= yd) & (yd <= q[5])), cov_p10_90=np.mean((q[1] <= yd) & (yd <= q[4])),
                               cov_iqr=np.mean((q[2] <= yd) & (yd <= q[3])),
                               crps_ens=crps_ens(Xd, yd).mean(), mae_median=np.abs(medd - yd).mean(),
                               spread_sd=Xd.std(axis=1, ddof=1).mean(),
                               spread_skill_corr=np.corrcoef(Xd.std(axis=1, ddof=1), np.abs(medd - yd))[0, 1]))
        print(f"[{a.year}] {sup}: {len(y)} min, {len(yd)} days", flush=True)
    os.makedirs(a.out, exist_ok=True)
    pd.DataFrame(sub_rows).round(4).to_csv(os.path.join(a.out, f"subsets_{a.year}.csv"), index=False)
    pd.DataFrame(rank_rows).to_csv(os.path.join(a.out, f"daily_rank_{a.year}.csv"), index=False)
    pd.DataFrame(score_rows).round(4).to_csv(os.path.join(a.out, f"daily_scores_{a.year}.csv"), index=False)


if __name__ == "__main__":
    main()
