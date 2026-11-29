"""C1 (23 Nov 2026): thermal offset of the unventilated vertical PSPs at Golden.

The vertical PSPs of SRRL BMS are unventilated and not offset-corrected, so they read low. This script repeats the
1-min part of golden_measured_planes.py (same minutes, chains, consensus and ranking) with the measured vertical
planes corrected in two ways, and writes the results next to the base ones:

    night   offset of each day = mean of the median readings of the night before and the night after
            (sun more than 10 deg below the horizon); measured_corr = measured - offset  (offset < 0)
    fixed10 bound: a constant daytime offset of -10 W/m2 (order of the clear-sky offsets reported for
            unventilated PSPs; Dutton et al. 2001)

The 40-deg plane (CMP11/CMP22, thermopile with lower offset) is not corrected. Albedo: pipeline (MODIS).
Output: results/golden_offset/{measured_planes,consensus_test,consensus_rankings}_<year>_<variant>.csv and
offsets_<year>.csv (median night offset and its share of the daytime mean, per plane).
Run (bash, Linux VM):  UTAH_SITE=golden PYTHONPATH=/tmp/pylib python3 golden_offset_test.py --year 2019
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import golden_measured_planes as G  # noqa: E402
S = G.S
import pvlib  # noqa: E402

VERT = ["vertical_sur", "vertical_este", "vertical_oeste", "vertical_norte"]


def night_offsets(planes):
    sp = pvlib.solarposition.get_solarposition(planes.index, S.LAT, S.LON, altitude=S.ALT, method="nrel_numpy")
    night = sp["apparent_elevation"].to_numpy() < -10
    loc = planes.index.tz_convert(S.LOCAL_TZ)
    key = (loc - pd.Timedelta(hours=12)).normalize()            # a night belongs to the evening date
    day = loc.normalize()
    out = {}
    for sup in VERT:
        v = planes.loc[night, sup]
        v = v[(v > -50) & (v < 20)]
        kn = pd.Series(key[night], index=planes.index[night]).loc[v.index]
        n = v.groupby(kn.to_numpy()).median()
        prev = n.reindex(day - pd.Timedelta(days=1)).to_numpy()  # night ending this morning
        nxt = n.reindex(day).to_numpy()                          # night starting this evening
        out[sup] = pd.Series(np.nanmean(np.vstack([prev, nxt]), axis=0), index=planes.index)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", type=int, required=True)
    ap.add_argument("--base", default=os.path.join(S.ROOT, "results", "baseline_golden"))
    ap.add_argument("--out", default=os.path.join(S.ROOT, "results", "golden_offset"))
    ap.add_argument("--variants", nargs="+", default=["night", "fixed10"], help="raw is always used to select minutes")
    a = ap.parse_args()
    planes = G.read_planes(a.year, S.SOLRAD_ROOT)
    offs = night_offsets(planes)
    dhi = G.measured_ok(a.base, a.year)
    b0 = G.series_with_dh(a.base, a.year).set_index("Tm_utc")
    b0 = b0[b0["mask_solar"].astype(bool)]
    orows = []
    for variant in ["raw"] + a.variants:
        p = planes.copy()
        for sup in VERT:
            if variant == "night":
                p[sup] = p[sup] - offs[sup].fillna(offs[sup].median())
            elif variant == "fixed10":
                p[sup] = p[sup] + 10.0
        b = b0.join(p, how="inner").join(dhi.rename("Dh_measured"), how="inner")
        rows, rk, tt = [], [], []
        for sup in list(G.PLANE_COLS):
            d = b[b[sup].notna() & (b[sup] > -10)]
            if variant == "raw":    # minutes are chosen on the raw reading, as in the base script
                keep_idx = d.index
                orows.append(dict(year=a.year, surface=sup, n=len(d),
                                  night_offset_median=float(offs[sup].reindex(d.index).median()) if sup in offs else 0.0,
                                  day_mean_raw=float(planes.loc[d.index, sup].mean())))
            else:
                d = b.loc[b.index.isin(G_keep[sup])]
                d = d[d[sup].notna()]
            if variant == "raw":
                G_keep[sup] = d.index
                continue                      # raw = base results (golden_measured_planes); only selects minutes
            rho = d["Albedo_MODIS"].to_numpy(float)
            seps = sorted(c[3:] for c in d.columns if c.startswith("Dh_") and c != "Dh_measured")
            g = G.gti_all(d.reset_index(), sup, {"measured": "Dh_measured", **{m: f"Dh_{m}" for m in seps}}, rho)
            g.index = d.index
            g = G.add_consensus(g)
            ok = np.isfinite(g.to_numpy()).all(axis=1)
            g, meas, dd = g[ok], d.loc[ok, sup], d[ok]
            meta = dict(run="baseline_1min", resolution="1min", albedo="pipeline", surface=sup, variant=variant)
            sub = {k: v for k, v in G.subsets_for(g.index, dd["Albedo_MODIS"] > 0.4).items() if k in ("all", "DJF", "JJA")}
            G.score(g, meas, sub, meta, rows)
            G.consensus_test(g, meas, sub, meta, rk, tt)
            print(f"[{a.year}] {variant} {sup}: {ok.sum()} min, measured mean {meas.mean():.1f}", flush=True)
        os.makedirs(a.out, exist_ok=True)
        if variant == "raw":
            continue
        pd.DataFrame(rows).round(3).to_csv(os.path.join(a.out, f"measured_planes_{a.year}_{variant}.csv"), index=False)
        pd.DataFrame(tt).round(3).to_csv(os.path.join(a.out, f"consensus_test_{a.year}_{variant}.csv"), index=False)
        pd.DataFrame(rk).round(3).to_csv(os.path.join(a.out, f"consensus_rankings_{a.year}_{variant}.csv"), index=False)
    pd.DataFrame(orows).round(3).to_csv(os.path.join(a.out, f"offsets_{a.year}.csv"), index=False)


G_keep = {}
if __name__ == "__main__":
    main()
