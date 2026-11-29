"""Table 7 of the article and its per-station table: effect of each downstream component on the consensus energy,
compared with the inter-chain spread in energy (Q_E, Q_R), for the four technologies.

Rebuilds Etapa1_revision/tabla5_por_estacion_v7.csv and tabla5_unificada_v7.csv (the inputs of tablas_latex_v2.py,
figuras_paper_v2_nmae.py and figuras_paper_v3_orientacion.py) from the outputs of the Phase 3 and Phase 4 scripts:

  Fase4_v7/{T1,T2,SP1,A2}/F4_<exp>_v7.csv   dE = change of the consensus energy (dE_mediana_pct); rMAEs = rMAE of P of
                                            the base (rMAE_mediana_base of T1, the same for every component)
  Fase3/base_v7/F3_metricas_ranking_v7.csv  energy bias of each chain (nMBE of P, K40): Bs = median |nMBE| over the 40
                                            chains (typical chain), rango = max - min of nMBE (range across chains)
  Fase3/base_v7/F3_P1_v7.csv                nMAEs = nMAE of P (median over chains, K40)

Per station: QE = |dE| / Bs, QR = |dE| / rango, Qn = |dE| / nMAEs. Components: T1 iam_off, T2 termico_off / montaje_alt /
viento0, SP1 off / aod_tl, A2 v3 / v3TL (clear-sky input; v3TL only at the six stations with adjusted TL).
Summary (tabla5_unificada): over the stations without LQ, n, median and quartiles of dE and QE, medians of QR and Qn,
and medians of Bs, rango and nMAEs. The T1/T2/SP1 rows of Table 7 are then replaced by those of componentes_evans_v1.py
(Evans without the eta_ref cap) in tablas_latex_v2.py and figuras_paper_v2_nmae.py.

    python scripts/tabla7_componentes_v1.py --resultados <03_Results> [--etiqueta v7] [--comparar <folder with the old files>]
"""
import argparse, os
import numpy as np, pandas as pd

COMPONENTES = [("T1", "iam_off"), ("T2", "termico_off"), ("T2", "montaje_alt"), ("T2", "viento0"),
               ("SP1", "off"), ("SP1", "aod_tl"), ("A2", "v3"), ("A2", "v3TL")]
CLAVE = ["estacion", "superficie", "tecnologia"]


def escala_energia(R, et):
    m = pd.read_csv(os.path.join(R, "Fase3", f"base_{et}", f"F3_metricas_ranking_{et}.csv"),
                    usecols=["estacion", "superficie", "ensamble", "etapa", "nMBE"])
    m = m[(m.ensamble == "K40") & m.etapa.str.startswith("P_")]
    g = (m.groupby(["estacion", "superficie", "etapa"]).nMBE
         .agg(Bs=lambda x: x.abs().median(), rango=lambda x: x.max() - x.min()).reset_index())
    p = pd.read_csv(os.path.join(R, "Fase3", f"base_{et}", f"F3_P1_{et}.csv"))
    p = p[(p.ensamble == "K40") & p.etapa.str.startswith("P_")][["estacion", "superficie", "etapa", "nMAE_mediana"]]
    g = g.merge(p.rename(columns={"nMAE_mediana": "nMAEs"}), on=["estacion", "superficie", "etapa"])
    g["tecnologia"] = g.etapa.str.replace("P_", "", regex=False)
    return g.drop(columns="etapa")


def por_estacion(R, et):
    esc = escala_energia(R, et)
    # rMAEs: rMAE of P of the base (median over chains), taken from T1 for every component
    t1 = pd.read_csv(os.path.join(R, f"Fase4_{et}", "T1", f"F4_T1_{et}.csv"))
    esc = esc.merge(t1.groupby(CLAVE).rMAE_mediana_base.first().rename("rMAEs").reset_index(), on=CLAVE, how="left")
    filas = []
    for exp, var in COMPONENTES:
        d = pd.read_csv(os.path.join(R, f"Fase4_{et}", exp, f"F4_{exp}_{et}.csv"))
        d = d[d.variante == var]
        if exp == "A2":
            d = d[d.etapa.str.startswith("P_")].assign(tecnologia=lambda x: x.etapa.str.replace("P_", "", regex=False))
        d = d[CLAVE + ["dE_mediana_pct"]].rename(columns={"dE_mediana_pct": "dE"})
        d = d.merge(esc, on=CLAVE, how="left")
        d.insert(0, "variante", var); d.insert(0, "exp", exp)
        filas.append(d)
    t = pd.concat(filas, ignore_index=True)
    a = t.dE.abs()
    t["QE"], t["QR"], t["Qn"] = a / t.Bs, a / t.rango, a / t.nMAEs
    return t[["exp", "variante", "estacion", "superficie", "tecnologia", "dE", "Bs", "rango", "rMAEs", "nMAEs", "QE", "QR", "Qn"]]


def unificada(t):
    t = t[t.estacion != "LQ"]
    q = lambda p: (lambda x: x.quantile(p))
    g = t.groupby(["exp", "variante", "superficie", "tecnologia"], sort=False)
    u = g.agg(n=("dE", "size"), dE_med=("dE", "median"), dE_q25=("dE", q(0.25)), dE_q75=("dE", q(0.75)),
              QE_med=("QE", "median"), QE_q25=("QE", q(0.25)), QE_q75=("QE", q(0.75)), QR_med=("QR", "median"),
              Qn_med=("Qn", "median"), Bs=("Bs", "median"), rango=("rango", "median"), nMAEs=("nMAEs", "median"))
    return u.reset_index()


def comparar(nuevo, viejo, clave):
    v = pd.read_csv(viejo)
    m = nuevo.merge(v, on=clave, how="outer", suffixes=("", "_old"), indicator=True)
    print(f"{os.path.basename(viejo)}: rows new {len(nuevo)}, old {len(v)}, unmatched {int((m._merge != 'both').sum())}")
    for c in [c for c in v.columns if c not in clave]:
        if c in nuevo:
            dif = np.nanmax(np.abs(m[c].to_numpy(float) - m[c + "_old"].to_numpy(float)))
            print(f"   {c:8s} max |new - old| = {dif:.3g}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultados", required=True)
    ap.add_argument("--etiqueta", default="v7")
    ap.add_argument("--comparar", help="folder with previous tabla5_*.csv files (check only)")
    a = ap.parse_args()
    out = os.path.join(a.resultados, "Etapa1_revision"); os.makedirs(out, exist_ok=True)
    t = por_estacion(a.resultados, a.etiqueta); u = unificada(t)
    if a.comparar:
        comparar(t, os.path.join(a.comparar, f"tabla5_por_estacion_{a.etiqueta}.csv"), ["exp", "variante", "estacion", "superficie", "tecnologia"])
        comparar(u, os.path.join(a.comparar, f"tabla5_unificada_{a.etiqueta}.csv"), ["exp", "variante", "superficie", "tecnologia"])
    t.to_csv(os.path.join(out, f"tabla5_por_estacion_{a.etiqueta}.csv"), index=False)
    u.to_csv(os.path.join(out, f"tabla5_unificada_{a.etiqueta}.csv"), index=False)
    print("written:", out)


if __name__ == "__main__":
    main()
