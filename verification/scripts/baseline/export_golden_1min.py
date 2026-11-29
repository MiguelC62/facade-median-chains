"""Export the 1-min output of the 40 chains at Golden (NREL SRRL BMS), as used in Table 5 and Text S3.

For each year and plane: the minutes of golden_measured_planes.py (sun up, measured plane and measured DHI valid,
every chain finite), MODIS albedo, global tilted irradiance WITHOUT angular losses (what a pyranometer measures):
    time_utc, measured (uncorrected PSP / CMP), consensus_K40 (median of the 40 chains),
    <Separation>_<Transposition> for the 40 chains,
    ref_<transposition> = measured G_h and D_h transposed with each model (no separation error).
Horizontal file per year: time_utc, Gh, Dh_measured, Dh_<model> for the 10 separation models.
Output: <out>/GLD_<year>_<plane>.parquet and GLD_<year>_horizontal.parquet (float32).
Run: UTAH_SITE=golden python export_golden_1min.py --year 2019 --out <folder>
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import golden_measured_planes as G  # noqa: E402
S = G.S
PLANE = {"optima_norte": "roof40S", "vertical_sur": "verticalS_equator", "vertical_este": "verticalE",
         "vertical_oeste": "verticalW", "vertical_norte": "verticalN_pole_obstructed"}
SEPN = {"BRL": "BRL", "engerer2": "Engerer2", "starke1": "Starke1", "starke3": "Starke3", "yang4": "Yang4", "yang5": "Yang5",
        "DIRINDEX": "DIRINDEX", "Paulescu1": "Paulescu1", "DISC": "DISC", "DIRINT": "DIRINT"}
FAMN = {"muneer": "Muneer", "perez": "Perez", "hdkr": "HDKR", "bugler": "Bugler"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--year", type=int, required=True)
    ap.add_argument("--base", default=os.path.join(S.ROOT, "results", "baseline_golden"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--surfaces", nargs="+", default=list(G.PLANE_COLS))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    planes = G.read_planes(a.year, S.SOLRAD_ROOT)
    dhi = G.measured_ok(a.base, a.year)
    b = G.series_with_dh(a.base, a.year).set_index("Tm_utc")
    b = b[b["mask_solar"].astype(bool)].join(planes, how="inner").join(dhi.rename("Dh_measured"), how="inner")
    k40 = [(m, f) for m in G.K40_SEP for f in G.K40_FAM]
    hz = None
    for sup in a.surfaces:
        d = b[b[sup].notna() & (b[sup] > -10)]
        rho = d["Albedo_MODIS"].to_numpy(float)
        seps = sorted(c[3:] for c in d.columns if c.startswith("Dh_") and c != "Dh_measured")   # as golden_measured_planes
        g = G.gti_all(d.reset_index(), sup, {"measured": "Dh_measured", **{m: f"Dh_{m}" for m in seps}}, rho)
        g.index = d.index
        g = G.add_consensus(g)
        X = g[k40]
        ok = np.isfinite(g.to_numpy()).all(axis=1)          # same minutes as Table 5
        out = pd.DataFrame({"time_utc": d.index[ok], "measured": d.loc[ok, sup].to_numpy(),
                            "consensus_K40": g[("MEDIAN_K40", "consensus")].to_numpy()[ok]})
        for m, f in k40:
            out[f"{SEPN[m]}_{FAMN[f]}"] = g[(m, f)].to_numpy()[ok]
        for f in G.K40_FAM:
            out[f"ref_{FAMN[f]}"] = g[("measured", f)].to_numpy()[ok]
        for c in out.columns[1:]:
            out[c] = out[c].astype("float32")
        out.to_parquet(os.path.join(a.out, f"GLD_{a.year}_{PLANE[sup]}.parquet"), index=False)
        print(f"[{a.year}] {sup}: {len(out)} min", flush=True)
        if hz is None:
            hz = pd.DataFrame({"time_utc": d.index, "Gh": d["Gh"].to_numpy(), "Dh_measured": d["Dh_measured"].to_numpy()})
            for m in G.K40_SEP:
                hz[f"Dh_{SEPN[m]}"] = d[f"Dh_{m}"].to_numpy()
            for c in hz.columns[1:]:
                hz[c] = hz[c].astype("float32")
            hz.to_parquet(os.path.join(a.out, f"GLD_{a.year}_horizontal.parquet"), index=False)


if __name__ == "__main__":
    main()
