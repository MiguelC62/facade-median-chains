"""Data file TableS18_thermal_by_station.csv of article v2.2 (28 Nov 2026), with the efficiency WITHOUT upper limit
(Fase7_evans), as Table 7 and Fig. 5. The cell temperature and the wind, which do not depend on the efficiency cap,
come from the thermal test of Fase4_v7 (T2).

    python scripts/tabla_S18_sin_tope_v1.py --resultados <BIPV-Project/03_Results> --salida <folder>
"""
import argparse, os
import pandas as pd

SUP = {"optima_norte": "roof", "vertical_norte": "facade_N", "vertical_este": "facade_E",
       "vertical_oeste": "facade_W", "vertical_sur": "facade_S"}
TEC = {"simono": "mono-Si", "tandem": "Si-perovskite_tandem", "thinfilm": "CdTe", "perovskite": "perovskite"}
VAR = {"montaje_alt": "alternative_mounting", "termico_off": "Tc_25C", "viento0": "zero_wind"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultados", required=True); ap.add_argument("--salida", required=True)
    ap.add_argument("--etiqueta", default="v7")
    a = ap.parse_args(); R, et = a.resultados, a.etiqueta
    c7 = pd.read_csv(os.path.join(R, "Fase7_evans", f"R7_componentes_{et}.csv"))
    c7 = c7[c7.variante.isin(VAR)]
    t2 = pd.read_csv(os.path.join(R, "Fase4_v7", "T2", f"F4_T2_{et}.csv"))
    k = ["estacion", "superficie", "tecnologia", "variante"]
    d = c7.merge(t2[k + ["n_minutos", "Tc_media_pond", "viento_medio", "viento_T1_medio", "viento_T2_medio", "viento_T3_medio"]],
                 on=k, how="left")
    out = pd.DataFrame({
        "station": d.estacion, "surface": d.superficie.map(SUP), "technology": d.tecnologia.map(TEC),
        "n_minutes": d.n_minutos, "variant": d.variante.map(VAR),
        "dE_consensus_pct": d.dE_consenso_pct.round(3), "Q_E": d.QE.round(3), "Q_R": d.QR.round(3),
        "spearman_vs_base": d.spearman_vs_base.round(3), "same_first_chain": d.misma_primera.astype(bool),
        "Tc_mean_weighted_C": d.Tc_media_pond.round(2), "wind_mean_m_s": d.viento_medio.round(2),
        "wind_tercile1_mean_m_s": d.viento_T1_medio.round(2), "wind_tercile2_mean_m_s": d.viento_T2_medio.round(2),
        "wind_tercile3_mean_m_s": d.viento_T3_medio.round(2)})
    order = {v: i for i, v in enumerate(["alternative_mounting", "Tc_25C", "zero_wind"])}
    out = out.sort_values(["station", "surface", "technology", "variant"], key=lambda s: s.map(order) if s.name == "variant" else s)
    os.makedirs(a.salida, exist_ok=True)
    out.to_csv(os.path.join(a.salida, "TableS18_thermal_by_station.csv"), index=False)
    print("written:", len(out), "rows")


if __name__ == "__main__":
    main()
