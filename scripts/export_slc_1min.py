"""Export the 1-min output of the 40 chains at Salt Lake City (NOAA SOLRAD), as used in Text S2 and Table S3.

Same minutes, inputs and component-wise QC as verificacion_slc_v2.py --qc componentes (G_h = DNI cos Z + D_h).
Per plane: effective irradiance G_c (with angular losses) of the 40 chains, the K40 consensus and the level-1 reference
(measured D_h and G_h transposed with each transposition model): time_utc, consensus_K40, <Separation>_<Transposition>,
ref_<transposition>. Horizontal file: time_utc, Gh, Dh_measured, Dh_<model>.
Output: <out>/SLC_2022-2023_<plane>.parquet and SLC_2022-2023_horizontal.parquet (float32).
Run: python export_slc_1min.py --trabajo <serie/2022/_trabajo> <serie/2023/_trabajo> --pipeline <repo root> --out <folder>
"""
import argparse, os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verificacion_slc_v2 as V  # noqa: E402
PLANE = {"optima_norte": "roof_optimumS", "vertical_sur": "verticalS_equator", "vertical_este": "verticalE",
         "vertical_oeste": "verticalW", "vertical_norte": "verticalN_pole"}
SEPN = {"BRL": "BRL", "engerer2": "Engerer2", "starke1": "Starke1", "starke3": "Starke3", "yang4": "Yang4", "yang5": "Yang5",
        "DIRINDEX": "DIRINDEX", "Paulescu1": "Paulescu1", "DISC": "DISC", "DIRINT": "DIRINT"}
FAMN = {"muneer": "Muneer", "perez": "Perez", "hdkr": "HDKR", "bugler": "Bugler"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--trabajo", nargs="+", required=True)
    ap.add_argument("--pipeline", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--superficies", nargs="+", default=list(PLANE))
    ap.add_argument("--horizontal", action="store_true")
    a = ap.parse_args()
    sys.path.insert(0, a.pipeline)
    from bipv_chain.solar import superficies
    from bipv_chain.solar.posicion import solsep, mascara_solar
    from bipv_chain.transposicion import transponer
    superficies._AZIMUT["optima_norte"] = 180
    os.makedirs(a.out, exist_ok=True)
    partes = []
    for tr in a.trabajo:
        se = pd.read_parquet(os.path.join(tr, "serie_SLC_produccion.parquet"))
        me = pd.read_parquet(os.path.join(tr, "solrad_measured.parquet"))
        for x in (se, me):
            x["Tm_utc"] = pd.to_datetime(x["Tm_utc"], utc=True).astype("datetime64[ns, UTC]")
        se = se[se["mask_solar"].astype(bool)]
        acept = V.horas_aceptadas(se["Tm_utc"], solsep, mascara_solar)
        se = se[acept.reindex(se["Tm_utc"].dt.floor("h")).fillna(False).to_numpy(bool)]
        partes.append(se.merge(V.dhi_medida_ok_componentes(me, se), on="Tm_utc"))
    d = pd.concat(partes, ignore_index=True)
    d = d[np.isfinite(d[[f"Dh_{s}" for s in V.SEPS]].to_numpy()).all(1)].reset_index(drop=True)
    tag = "2022-2023"
    if a.horizontal:
        hz = pd.DataFrame({"time_utc": d["Tm_utc"], "Gh": d["Gh"], "Dh_measured": d["dhi"]})
        for s in V.SEPS:
            hz[f"Dh_{SEPN[s]}"] = d[f"Dh_{s}"]
        for c in hz.columns[1:]:
            hz[c] = hz[c].astype("float32")
        hz.to_parquet(os.path.join(a.out, f"SLC_{tag}_horizontal.parquet"), index=False)
    rho = d["Albedo_MODIS"].to_numpy(float)
    for sup in a.superficies:
        s, az = superficies.geometria_superficie(sup, V.LAT)
        g = d.copy()
        g["s"], g["azimuth_superficie"] = s, az
        g["theta"], g["Rb"] = superficies.incidencia(g["Z"], g["azimuth"], s, az)
        ref = transponer(g, d["dhi"].to_numpy(float), familias=V.FAMS, rho=rho)
        cols = {}
        for sep in V.SEPS:
            r = transponer(g, d[f"Dh_{sep}"].to_numpy(float), familias=V.FAMS, rho=rho)
            for f in V.FAMS:
                cols[f"{SEPN[sep]}_{FAMN[f]}"] = np.asarray(r[f][1], float)
        X = np.column_stack(list(cols.values()))
        R = np.column_stack([np.asarray(ref[f][1], float) for f in V.FAMS])
        ok = np.isfinite(X).all(1) & np.isfinite(R).all(1)
        out = pd.DataFrame({"time_utc": d["Tm_utc"][ok].to_numpy(), "consensus_K40": np.median(X[ok], 1)})
        for k, v in cols.items():
            out[k] = v[ok]
        for j, f in enumerate(V.FAMS):
            out[f"ref_{FAMN[f]}"] = R[ok, j]
        for c in out.columns[1:]:
            out[c] = out[c].astype("float32")
        out.to_parquet(os.path.join(a.out, f"SLC_{tag}_{PLANE[sup]}.parquet"), index=False)
        print(f"{sup}: {len(out)} min", flush=True)


if __name__ == "__main__":
    main()
