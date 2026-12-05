"""v3 (5 Dec 2026): as v2, and the summary SLC_N1_resumen.csv also carries the nMAE equivalents of every rMAE field
(nMAE = MAE / mean of the reference), so that the article and its supplement can use nMAE only.

Verification with measurements at Salt Lake City (SOLRAD, 1 min), v2 (18 Nov 2026): copy of verificacion_slc_v1.py with
--qc componentes (per-component control of slc_suma_componentes_v1.py, without closure filter; decision C1) and --meses.
With --qc cierre it reproduces v1. Use --qc componentes with the work folders of slc_suma_componentes_v1.py
(Gh = DNI cos Z + DHI as input and as reference).

Text of v1:
Verification with measurements at Salt Lake City (SOLRAD, 1 min): extra site of the BIPV paper.

What it evaluates, with the protocol of the paper (75 % rule, common rows, 1-min metrics, consensus = median):
  N0  Separation: Dh of the 10 models against the measured DHI (accuracy) and against the K10 median (consensus).
  N1  Plane: Gc of the 40 chains (measured GHI as only input) against the level-1 reference = measured DHI and GHI
      transposed with the SAME family (perfect separation). Isolates the error that the separation propagates
      to the plane; it does not measure the error of the transposition itself (that needs measured planes).
  T   Transposition with measured components: spread between the 4 families with perfect separation, compared
      with the total spread of the K40 ensemble (S1 decomposition of the paper).
  K   Starke3 class: B (map of Beck et al. 2023, 0.1° and 1 km) against D (neighbours at 0.1°) with the measured DHI.

Inputs: <trabajo> folders of the base run of the paper pipeline at SLC (Utah_Index/results/baseline_slc/
<year>/_trabajo: serie_SLC_produccion.parquet with Gh = SOLRAD GHI, and solrad_measured.parquet), code
paper-v7 (`--pipeline`). Site adaptations: roof facing south (azimuth 180), local day MST, tp = 4, Köppen B
(see run_log.json of each year).

Output (--salida): SLC_N0_separacion.csv, SLC_N1_cadenas.csv, SLC_N1_resumen.csv, SLC_T_transposicion.csv,
SLC_K_starke3.csv, SLC_cobertura.csv.

Usage: python verificacion_slc_v1.py --trabajo <2022/_trabajo> <2023/_trabajo> --pipeline <bipv_chain_pipeline>
         --salida <folder>
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

LAT, LON, ALT = 40.77220, -111.95495, 1288
TZ_LOCAL = "Etc/GMT+7"
SEPS = ["BRL", "engerer2", "starke1", "starke3", "yang4", "yang5", "DIRINDEX", "Paulescu1", "DISC", "DIRINT"]
FAMS = ["muneer", "perez", "hdkr", "bugler"]
# pipeline surface -> role in the northern hemisphere (in the paper, southern hemisphere, N is the equator-facing one)
SUPS = {"optima_norte": "Roof (equator-facing)", "vertical_sur": "Equator-facing facade (S)",
        "vertical_este": "E facade", "vertical_oeste": "W facade", "vertical_norte": "Pole-facing facade (N)"}
EQUIV_PAPER = {"optima_norte": "Roof", "vertical_sur": "Facade N", "vertical_este": "Facade E",
               "vertical_oeste": "Facade W", "vertical_norte": "Facade S"}
SEASON = {12: "DJF", 1: "DJF", 2: "DJF", 6: "JJA", 7: "JJA", 8: "JJA"}


def dhi_medida_ok(me, se):
    """QC of the measured DHI (as in Utah_Index/scripts/baseline/compare_ablations.measured_ok)."""
    d = se[["Tm_utc", "cosZ", "Ion"]].merge(me, on="Tm_utc")
    mu, s0 = d["cosZ"].clip(lower=0), d["Ion"]
    ok = (d[["ghi_flag", "dni_flag", "dhi_flag"]].fillna(1) == 0).all(axis=1)
    ok &= d["dhi"].between(-4, 0.95 * s0 * mu ** 1.2 + 50) & d["dni"].between(-4, s0)
    ok &= ((d["ghi"] - d["dhi"] - d["dni"] * mu).abs() <= np.maximum(0.08 * d["ghi"], 15)) | (d["ghi"] < 50)
    return d.loc[ok, ["Tm_utc", "dhi"]]


def dhi_medida_ok_componentes(me, se):
    """Minutes with the per-component control (column qc_comp of slc_suma_componentes_v1.py), without closure."""
    d = se[["Tm_utc"]].merge(me, on="Tm_utc")
    ok = d["qc_comp"].astype(bool) & np.isfinite(d["dhi"])
    return d.loc[ok, ["Tm_utc", "dhi"]]


def horas_aceptadas(tm_validos, solsep, mascara_solar):
    """> 75 % valid minutes over the minutes with sun of the UTC hour (mascaras.horas_aceptadas)."""
    tm = pd.DatetimeIndex(tm_validos)
    grilla = pd.date_range(tm.min().floor("h"), tm.max().ceil("h"), freq="1min", inclusive="left")
    sp = solsep(grilla, LAT, LON, 3.0, ALT, modo="produccion")
    sol, _ = mascara_solar(sp["Z"], sp["Ioh"])
    den = pd.Series(sol.astype(int), index=grilla).groupby(grilla.floor("h")).sum()
    num = pd.Series(1, index=tm).groupby(tm.floor("h")).sum().reindex(den.index, fill_value=0)
    frac = (num / den.where(den > 0)).fillna(0.0)
    return frac > 0.75


def metricas(X, R, nombres):
    """Metrics of each column of X against the reference R (vector or matrix of the same shape), with the
    normalization and rank-sum ranking of analisis.evaluar (rMAE = MAE / median of the reference)."""
    R = np.broadcast_to(R[:, None] if R.ndim == 1 else R, X.shape)
    E = X - R
    mae, rmse, mbe = np.abs(E).mean(0), np.sqrt((E * E).mean(0)), E.mean(0)
    med, media = np.median(R, 0), R.mean(0)
    df = pd.DataFrame({"modelo": nombres, "MAE": mae, "RMSE": rmse, "MBE": mbe,
                       "rMAE": 100 * mae / med, "nMAE": 100 * mae / media, "rRMSE": 100 * rmse / med, "nMBE": 100 * mbe / media,
                       "dE": 100 * (X.sum(0) - R.sum(0)) / R.sum(0)})
    r = lambda v: pd.Series(v).rank(method="min").to_numpy()
    df["score"] = r(mae) + r(rmse) + r(np.abs(mbe))
    df = df.sort_values(["score", "MAE"], kind="stable").reset_index(drop=True)
    df["ranking"] = np.arange(1, len(df) + 1)
    return df


def spearman(a, b):
    return float(pd.Series(a).rank().corr(pd.Series(b).rank()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--trabajo", nargs="+", required=True)
    ap.add_argument("--pipeline", required=True)
    ap.add_argument("--salida", required=True)
    ap.add_argument("--qc", choices=["cierre", "componentes"], default="cierre")
    ap.add_argument("--meses", nargs="+", type=int, default=None, help="only those local months (test)")
    ap.add_argument("--superficies", nargs="+", default=None, help="only those pipeline surfaces (for time)")
    a = ap.parse_args()
    sys.path.insert(0, a.pipeline)
    from bipv_chain.analisis import descomposicion_s1
    from bipv_chain.separacion import starke3, dh_filtrada
    from bipv_chain.solar import superficies
    from bipv_chain.solar.posicion import solsep, mascara_solar
    from bipv_chain.transposicion import transponer
    superficies._AZIMUT["optima_norte"] = 180            # roof facing the equator (adaptation A4)
    os.makedirs(a.salida, exist_ok=True)

    partes = []
    for tr in a.trabajo:
        se = pd.read_parquet(os.path.join(tr, "serie_SLC_produccion.parquet"))
        me = pd.read_parquet(os.path.join(tr, "solrad_measured.parquet"))
        for x in (se, me):
            x["Tm_utc"] = pd.to_datetime(x["Tm_utc"], utc=True).astype("datetime64[ns, UTC]")
        se = se[se["mask_solar"].astype(bool)]
        acept = horas_aceptadas(se["Tm_utc"], solsep, mascara_solar)
        se = se[acept.reindex(se["Tm_utc"].dt.floor("h")).fillna(False).to_numpy(bool)]
        n_eleg = len(se)
        if a.meses:
            se = se[se["Tm_utc"].dt.tz_convert(TZ_LOCAL).dt.month.isin(a.meses).to_numpy()]
            n_eleg = len(se)
        filtro = dhi_medida_ok_componentes if a.qc == "componentes" else dhi_medida_ok
        se = se.merge(filtro(me, se), on="Tm_utc")
        partes.append(se)
        print(f"{tr}: eligible {n_eleg}, with valid measured DHI {len(se)}")
    d = pd.concat(partes, ignore_index=True)
    dh_cols = [f"Dh_{s}" for s in SEPS]
    d = d[np.isfinite(d[dh_cols].to_numpy()).all(1)].reset_index(drop=True)
    estacion = d["Tm_utc"].dt.tz_convert(TZ_LOCAL).dt.month.map(SEASON).fillna("otra").to_numpy()
    subsets = {"all": np.ones(len(d), bool), "DJF": estacion == "DJF", "JJA": estacion == "JJA"}
    cobertura = [dict(etapa="Dh", n_minutos=len(d), n_dias=d["Tm_utc"].dt.tz_convert(TZ_LOCAL).dt.date.nunique(),
                      Gh_medio=d["Gh"].mean(), DHI_medida_media=d["dhi"].mean(),
                      fraccion_difusa=d["dhi"].sum() / d["Gh"].sum())]

    # ---- N0: separation
    filas = []
    X = d[dh_cols].to_numpy(float)
    for sub, m in subsets.items():
        cons = np.median(X[m], 1)
        exa = metricas(X[m], d["dhi"].to_numpy(float)[m], SEPS).add_prefix("med_").rename(columns={"med_modelo": "modelo"})
        con = metricas(X[m], cons, SEPS).add_prefix("cons_").rename(columns={"cons_modelo": "modelo"})
        t = exa.merge(con, on="modelo")
        mc = metricas(cons[:, None], d["dhi"].to_numpy(float)[m], ["MEDIANA_K10"]).add_prefix("med_").rename(
            columns={"med_modelo": "modelo"})
        t = pd.concat([t, mc], ignore_index=True)
        t["subset"], t["n"] = sub, int(m.sum())
        t["spearman_med_vs_cons"] = spearman(exa.set_index("modelo").loc[SEPS, "med_ranking"],
                                             con.set_index("modelo").loc[SEPS, "cons_ranking"])
        filas.append(t)
    n0 = pd.concat(filas, ignore_index=True)
    n0.round(4).to_csv(os.path.join(a.salida, "SLC_N0_separacion.csv"), index=False)

    # ---- K: Starke3 with class D
    kd_d = starke3(d, "D")
    dh_d = dh_filtrada(kd_d, d["Gh"], d["Z"], d["cosZ"], d["Ion"], ALT, "recortar")
    ok = np.isfinite(dh_d)
    k = metricas(np.column_stack([d["Dh_starke3"].to_numpy(float)[ok], dh_d[ok]]), d["dhi"].to_numpy(float)[ok],
                 ["starke3_B", "starke3_D"])
    k["n"] = int(ok.sum())
    k.round(4).to_csv(os.path.join(a.salida, "SLC_K_starke3.csv"), index=False)

    # ---- N1 and T: plane
    rho = d["Albedo_MODIS"].to_numpy(float)
    nombres = [f"{s}_{f}" for f in FAMS for s in SEPS]
    res_cad, res_sum, res_t = [], [], []
    for sup, etq in SUPS.items():
        if a.superficies and sup not in a.superficies:
            continue
        s, az = superficies.geometria_superficie(sup, LAT)
        g = d.copy()
        g["s"], g["azimuth_superficie"] = s, az
        g["theta"], g["Rb"] = superficies.incidencia(g["Z"], g["azimuth"], s, az)
        ref = transponer(g, d["dhi"].to_numpy(float), familias=FAMS, rho=rho)
        Rf = {f: np.asarray(ref[f][1], float) for f in FAMS}            # reference Gc per family
        Xc = np.empty((len(d), len(nombres)))
        for j, sep in enumerate(SEPS):
            r = transponer(g, d[f"Dh_{sep}"].to_numpy(float), familias=FAMS, rho=rho)
            for i, f in enumerate(FAMS):
                Xc[:, i * len(SEPS) + j] = np.asarray(r[f][1], float)
        Rm = np.column_stack([Rf[f] for f in FAMS for _ in SEPS])          # reference of the same family
        okp = np.isfinite(Xc).all(1) & np.isfinite(Rm).all(1)
        cobertura.append(dict(etapa=f"Gc {sup}", n_minutos=int(okp.sum())))
        for sub, m0 in subsets.items():
            m = m0 & okp
            X, R = Xc[m], Rm[m]
            cons = np.median(X, 1)
            ref_cons = np.median(np.column_stack([Rf[f][m] for f in FAMS]), 1)
            exa = metricas(X, R, nombres).add_prefix("med_").rename(columns={"med_modelo": "cadena"})
            con = metricas(X, cons, nombres).add_prefix("cons_").rename(columns={"cons_modelo": "cadena"})
            t = exa.merge(con, on="cadena")
            t.insert(0, "superficie", sup)
            t["papel"], t["equivalente_paper"], t["subset"], t["n"] = etq, EQUIV_PAPER[sup], sub, int(m.sum())
            res_cad.append(t)
            # K40 median against the reference (median of the 4 references) and its place among the chains
            mc = metricas(cons[:, None], ref_cons, ["MEDIANA_K40"]).iloc[0]
            mejor_que = int((exa["med_MAE"] > mc["MAE"]).sum())
            rho_s = spearman(exa.set_index("cadena").loc[nombres, "med_ranking"],
                             con.set_index("cadena").loc[nombres, "cons_ranking"])
            # transposition with measured components: spread between families (perfect separation)
            Rt = np.column_stack([Rf[f][m] for f in FAMS])
            tt = metricas(Rt, np.median(Rt, 1), FAMS)
            s1 = descomposicion_s1(X, SEPS, FAMS).set_index("componente")["fraccion"]
            res_sum.append(dict(superficie=sup, papel=etq, equivalente_paper=EQUIV_PAPER[sup], subset=sub, n=int(m.sum()),
                                rMAE_mediana_vs_ref=mc["rMAE"], dE_mediana_vs_ref=mc["dE"],
                                cadenas_peores_que_mediana=mejor_que,
                                rMAE_cadena_mediano_vs_ref=float(exa["med_rMAE"].median()),
                                rMAE_mejor_vs_ref=float(exa["med_rMAE"].min()),
                                mejor_cadena_vs_ref=exa.loc[0, "cadena"],
                                rMAE_peor_vs_ref=float(exa["med_rMAE"].max()),
                                rMAE_cadena_mediano_vs_cons=float(con["cons_rMAE"].median()),
                                primera_cadena_cons=con.loc[0, "cadena"],
                                spearman_ref_vs_cons=rho_s,
                                rMAE_transp_medidas_mediano=float(tt["rMAE"].median()),
                                rMAE_transp_medidas_max=float(tt["rMAE"].max()),
                                S1_sep=float(s1["separacion"]), S1_transp=float(s1["transposicion"]),
                                S1_inter=float(s1["interaccion"]),
                                nMAE_mediana_vs_ref=mc["nMAE"],
                                nMAE_cadena_mediano_vs_ref=float(exa["med_nMAE"].median()),
                                nMAE_mejor_vs_ref=float(exa["med_nMAE"].min()),
                                nMAE_peor_vs_ref=float(exa["med_nMAE"].max()),
                                nMAE_cadena_mediano_vs_cons=float(con["cons_nMAE"].median()),
                                nMAE_transp_medidas_mediano=float(tt["nMAE"].median()),
                                nMAE_transp_medidas_max=float(tt["nMAE"].max()),
                                Gc_ref_medio=float(ref_cons.mean())))
            tt.insert(0, "superficie", sup)
            tt["papel"], tt["subset"] = etq, sub
            res_t.append(tt)
    pd.concat(res_cad).round(4).to_csv(os.path.join(a.salida, "SLC_N1_cadenas.csv"), index=False)
    pd.DataFrame(res_sum).round(4).to_csv(os.path.join(a.salida, "SLC_N1_resumen.csv"), index=False)
    pd.concat(res_t).round(4).to_csv(os.path.join(a.salida, "SLC_T_transposicion.csv"), index=False)
    pd.DataFrame(cobertura).round(4).to_csv(os.path.join(a.salida, "SLC_cobertura.csv"), index=False)
    print(n0[n0["subset"] == "all"][["modelo", "med_rMAE", "med_nMBE", "med_ranking", "cons_rMAE", "cons_ranking"]]
          .round(2).to_string(index=False))
    print(k.round(2).to_string(index=False))
    print(pd.DataFrame(res_sum).query("subset == 'all'").round(2).T.to_string())


if __name__ == "__main__":
    main()
