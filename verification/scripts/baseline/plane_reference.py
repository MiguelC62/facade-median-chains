"""Level-1 reference for plane irradiance and power at SLC: measured components transposed.

SOLRAD measures GHI and DHI. Transposing the measured DHI (with the measured GHI) through the SAME
transposition family, IAM, spectral correction and power model as each chain gives the plane
irradiance and power with perfect separation. The difference chain - reference is the error that
separation (and, for hourly runs, the hourly/satellite input) propagates to the plane. It does not
measure the transposition error itself (that needs measured planes: SRRL Golden).

Reference: computed at 1 min from the 1-min baseline series (measured GHI and QC-valid measured DHI,
same geometry and albedo), then averaged per clock hour over hours with > 45 valid minutes
(labelled hh:30). Every run is compared on the same hours:
    1-min runs: hourly mean of the chain over the same minutes as the reference;
    hourly runs: the chain value at hh:30 (the model saw hourly data).

Output (<out>/plane_reference_<year>.csv): run, surface, sep (separation model), fam (transposition),
var (GTI or P_<technology>), subset (all/DJF/JJA), n_hours, dE (% of energy), rMAE (% hourly).

Consensus rows (added 15 Oct 2026, phase D): for every run, surface and variable, the hour-by-hour
median of the chains, scored like a chain (fam = "consensus"):
    sep = MEDIAN_K40  the 40 chains of the paper (10 separation models x Muneer, Perez, HDKR, Bugler)
    sep = MEDIAN_ALL  every chain the run has (added separation models, Perez-Driesse, Liu-Jordan)
Level-1 reference of a consensus row: the hour-by-hour median of the reference over the same
transposition families (measured components transposed with each family), so the row isolates the
separation error of the consensus, as for a single chain. The rows of the individual chains are unchanged.

Example:
  & $PY plane_reference.py --year 2023 --runs baseline_1min=..\\..\\results\\baseline_slc ^
      solrad1h=..\\..\\results\\h_solrad1h nsrdb1h=..\\..\\results\\h_nsrdb1h
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import site_slc as S  # noqa: E402
from compare_ablations import load, measured_ok, SEASON  # noqa: E402

sys.path.insert(0, S.BIPV_PATH)
from bipv_chain import pipeline  # noqa: E402
from bipv_chain.solar import superficies  # noqa: E402
from bipv_chain.solar.superficies import SUPERFICIES, geometria_superficie, incidencia  # noqa: E402
from bipv_chain.transposicion import transponer, FAMILIAS  # noqa: E402
from bipv_chain.potencia import potencia  # noqa: E402

HALF = pd.Timedelta(minutes=30)
K40_SEP = ["BRL", "engerer2", "starke1", "starke3", "DIRINDEX", "Paulescu1", "yang4", "yang5", "DISC", "DIRINT"]
K40_FAM = ["muneer", "perez", "hdkr", "bugler"]
superficies._AZIMUT["optima_norte"] = S.ROOF_AZIMUTH   # A4


def series_with_dh(folder, year):
    tr = os.path.join(folder, str(year), "_trabajo")
    d = pd.read_parquet(os.path.join(tr, f"serie_{S.STATION}_produccion.parquet"))
    d["Tm_utc"] = pd.to_datetime(d["Tm_utc"], utc=True).astype("datetime64[ns, UTC]")
    ex = load(folder, year)                       # Dh of paper + added models, indexed by Tm_utc
    extra = [c for c in ex.columns if c.startswith("Dh_") and c not in d.columns]
    d = d.join(ex[extra], on="Tm_utc")
    return d


def chain_outputs(d, sup, dh_cols):
    """GTI and P of every (separation, family, technology) for one surface. Returns dict of arrays."""
    from models.spectral import spectral_modifier
    s, az = geometria_superficie(sup, S.LAT)
    d = d.copy()
    d["s"], d["azimuth_superficie"] = s, az
    d["theta"], d["Rb"] = incidencia(d["Z"], d["azimuth"], s, az)
    rho = d["Albedo_MODIS"].to_numpy()
    fac = {cod: spectral_modifier(d, clave, apply_spectral=True).to_numpy() for cod, clave in pipeline.TEC[sup]}
    out = {}
    for name, col in dh_cols.items():
        res = transponer(d, d[col].to_numpy(float), familias=FAMILIAS, rho=rho,
                         perez_con_masa_aire=True, perez_tope_12=False)
        for fam, (gti, gc) in res.items():
            out[(name, fam, "GTI")] = np.asarray(gti, float)
            for cod, clave in pipeline.TEC[sup]:
                out[(name, fam, f"P_{cod}")] = np.asarray(potencia(
                    gc, d["Ta"], d["wind_speed"], d["mask_solar"], clave, modo="produccion",
                    factor_espectral=fac[cod]), float)
    return out


def hourly(values, tm, minutes_index):
    """Hourly means at hh:30. 1-min series: mean over the reference minutes; hourly: as is."""
    x = pd.DataFrame(values, index=tm)
    if (tm.minute != 30).any():
        x = x.reindex(minutes_index)
        g = x.groupby(x.index.floor("h"))
        h = g.mean().where(g.count() == g.size().to_numpy()[:, None])
        h.index = h.index + HALF
        return h
    return x


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--year", type=int, required=True)
    ap.add_argument("--runs", nargs="+", required=True, help="name=folder; the first one must be the 1-min baseline")
    ap.add_argument("--surfaces", nargs="+", choices=SUPERFICIES, default=list(SUPERFICIES))
    ap.add_argument("--out", default=os.path.join(S.ROOT, "results"))
    a = ap.parse_args()
    runs = dict(r.split("=", 1) for r in a.runs)
    base = list(runs)[0]

    dhi = measured_ok(runs[base], a.year)                         # QC-valid measured DHI (minutes)
    b = series_with_dh(runs[base], a.year).set_index("Tm_utc")
    b = b[b["mask_solar"].astype(bool)]
    ref_min = b.reindex(dhi.index).dropna(subset=["Gh"])
    ref_min = ref_min.assign(Dh_measured=dhi.reindex(ref_min.index).to_numpy())
    cnt = ref_min.groupby(ref_min.index.floor("h")).size()
    hours = cnt[cnt > 45].index
    ref_min = ref_min[ref_min.index.floor("h").isin(hours)]
    minutes_index = ref_min.index
    print(f"Reference: {len(minutes_index)} minutes in {len(hours)} hours")

    series = {k: series_with_dh(v, a.year) for k, v in runs.items()}
    rows = []
    for sup in a.surfaces:
        r = chain_outputs(ref_min.reset_index(), sup, {"measured": "Dh_measured"})
        ref_h = hourly({(f, v): r[("measured", f, v)] for (_, f, v) in r}, minutes_index, minutes_index)
        res_h = {}
        for k, s in series.items():
            s = s[s["mask_solar"].astype(bool)].reset_index(drop=True)
            seps = sorted(c[3:] for c in s.columns if c.startswith("Dh_"))
            o = chain_outputs(s, sup, {m: f"Dh_{m}" for m in seps})
            res_h[k] = hourly(o, pd.DatetimeIndex(s["Tm_utc"]), minutes_index)
        common = ref_h.dropna().index
        for k, h in res_h.items():
            common = common.intersection(h.dropna().index)
        season = pd.Series(common.tz_convert(S.LOCAL_TZ).month, index=common).map(SEASON).fillna("other")
        print(f"[{sup}] common hours: {len(common)}")
        for k, h in res_h.items():
            h = h.reindex(common)
            cons = {}
            for var in sorted({c[2] for c in h.columns}):
                k40 = [(m, f, var) for m in K40_SEP for f in K40_FAM if (m, f, var) in h.columns]
                if len(k40) == len(K40_SEP) * len(K40_FAM):
                    cons[("MEDIAN_K40", "consensus", var)] = h[k40].median(axis=1)
                cons[("MEDIAN_ALL", "consensus", var)] = h[[c for c in h.columns if c[2] == var]].median(axis=1)
            h = pd.concat([h, pd.DataFrame(cons, index=h.index)], axis=1)
            for (m, fam, var) in h.columns:
                if fam == "consensus":       # reference of the consensus: median of the reference over the same families
                    fams = K40_FAM if m == "MEDIAN_K40" else sorted({f for (f, v) in ref_h.columns if v == var})
                    ref = ref_h[[(f, var) for f in fams]].median(axis=1).reindex(common)
                else:
                    ref = ref_h[(fam, var)].reindex(common)
                for sub, mask in [("all", np.ones(len(common), bool)), ("DJF", (season == "DJF").to_numpy()),
                                  ("JJA", (season == "JJA").to_numpy())]:
                    x, y = h[(m, fam, var)].to_numpy()[mask], ref.to_numpy()[mask]
                    rows.append(dict(run=k, surface=sup, sep=m, fam=fam, var=var, subset=sub, n_hours=int(mask.sum()),
                                     dE=100 * (x.sum() - y.sum()) / y.sum(),
                                     rMAE=100 * np.abs(x - y).mean() / y.mean()))
    out = pd.DataFrame(rows)
    os.makedirs(a.out, exist_ok=True)
    f = os.path.join(a.out, f"plane_reference_{a.year}.csv")
    out.round(3).to_csv(f, index=False)
    g = out[(out["var"] == "GTI") & (out["subset"] == "all")]
    print(g.groupby(["surface", "run"])["dE"].describe()[["min", "50%", "max"]].round(2))
    print(f"-> {f}")


if __name__ == "__main__":
    main()
