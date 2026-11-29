"""Tables S12 and S13 of the supplement (SLC verification site) in LaTeX, from the outputs of verificacion_slc_v2.py.
18 Nov 2026: with the sum-of-components reference (decision C1), the tables are generated with this script instead of
being written by hand (those of v1.5 were written once from verificacion_slc_v1.py). Same format as v1.5.
Usage: python tablas_slc_v2.py --entrada <verif_C> --salida <tablas_S12_S13.tex>
"""
import argparse
import os
import numpy as np
import pandas as pd

NOM = {"yang5": "Yang5", "yang4": "Yang4", "Paulescu1": "Paulescu1", "starke3": "Starke3", "starke1": "Starke1",
       "DIRINDEX": "DIRINDEX", "DIRINT": "DIRINT", "DISC": "DISC", "engerer2": "Engerer2", "BRL": "BRL"}
SUPS = [("Roof", "Roof (S)"), ("Facade N", "Fa\\c{c}ade S (equator)"), ("Facade E", "Fa\\c{c}ade E"),
        ("Facade W", "Fa\\c{c}ade W"), ("Facade S", "Fa\\c{c}ade N (pole)")]
AJ = "\\providecommand{\\ajustar}[1]{\\sbox0{#1}\\ifdim\\wd0>\\linewidth\\resizebox{\\linewidth}{!}{\\usebox0}\\else\\usebox0\\fi}"
f1 = lambda v: f"${v:.1f}$"
f2 = lambda v: f"${v:.2f}$"


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--entrada", required=True); ap.add_argument("--salida", required=True)
    a = ap.parse_args(); e = a.entrada
    n0 = pd.read_csv(os.path.join(e, "SLC_N0_separacion.csv"))
    k = pd.read_csv(os.path.join(e, "SLC_K_starke3.csv")).set_index("modelo")
    n1 = pd.read_csv(os.path.join(e, "SLC_N1_resumen.csv"))
    al, dj, jj = (n0[n0.subset == s].set_index("modelo") for s in ("all", "DJF", "JJA"))
    sp = {s: n0[n0.subset == s].spearman_med_vs_cons.iloc[0] for s in ("all", "DJF", "JJA")}
    n = int(al["n"].iloc[0])
    filas = []
    for m in al.drop("MEDIANA_K10").sort_values("med_ranking").index:
        r = al.loc[m]
        filas.append(f"{NOM[m]} & {f1(r.med_nMAE)} & {f1(r.med_nMBE)} & {int(r.med_ranking)} & {f1(r.cons_rMAE)} & "
                     f"{int(r.cons_ranking)} & {f1(dj.loc[m, 'med_nMAE'])} & {f1(jj.loc[m, 'med_nMAE'])} \\\\")
    r = al.loc["MEDIANA_K10"]
    filas += ["\\addlinespace",
              f"K10 median & {f1(r.med_nMAE)} & {f1(r.med_nMBE)} & -- & -- & -- & {f1(dj.loc['MEDIANA_K10', 'med_nMAE'])} & "
              f"{f1(jj.loc['MEDIANA_K10', 'med_nMAE'])} \\\\",
              f"Starke3, group D & {f1(k.loc['starke3_D', 'nMAE'])} & {f1(k.loc['starke3_D', 'nMBE'])} & -- & -- & -- & -- & -- \\\\"]
    nn = f"{n:,}".replace(",", "\\,")
    t12 = ["%% TABLA:SLC_sep inicio (tablas_slc_v2.py sobre verificacion_slc_v2.py --qc componentes; Table S12)",
           "\\setcounter{table}{11}", "\\begin{table}[!htbp]\\centering",
           "\\caption{Verification site (Salt Lake City, 2022--2023): accuracy of the separation models against the measured diffuse "
           f"irradiance and agreement with the K10 consensus ({nn} minutes; input $G_\\mathrm{{h}}$ = DNI$\\,\\cos Z$ + DHI with a "
           "quality control by component, Text~S4). nMAE and nMBE: normalised by the mean measured value; rMAE: against the K10 median, "
           "normalised by its median, as in the rest of the work. Rank: rank-sum criterion of the main text (MAE, RMSE and $|$bias$|$). "
           f"Spearman correlation between both rankings: {sp['all']:.2f} (DJF {sp['DJF']:.2f}, JJA {sp['JJA']:.2f}).}}\\label{{tab:S-slc-sep}}",
           AJ, "\\ajustar{\\footnotesize\\setlength{\\tabcolsep}{4pt}%", "\\begin{tabular}{lrrrrrrr}", "\\toprule",
           "Model & \\multicolumn{3}{c}{Against the measurement} & \\multicolumn{2}{c}{Against the consensus} & \\multicolumn{2}{c}{nMAE by season (\\%)} \\\\",
           " & nMAE (\\%) & nMBE (\\%) & Rank & rMAE (\\%) & Rank & DJF & JJA \\\\", "\\midrule"] + filas + \
          ["\\bottomrule", "\\end{tabular}}", "\\end{table}", "%% TABLA:SLC_sep fin"]
    g = {(r.equivalente_paper, r.subset): r for r in n1.itertuples()}
    filas = []
    for key, nom in SUPS:
        r, d, j = g[(key, "all")], g[(key, "DJF")], g[(key, "JJA")]
        s1 = f"${100 * r.S1_sep:.0f}$/${100 * r.S1_transp:.0f}$/${100 * r.S1_inter:.0f}$"
        filas.append(f"{nom} & {f1(r.rMAE_mediana_vs_ref)} & {f1(r.dE_mediana_vs_ref)} & {int(r.cadenas_peores_que_mediana)} & "
                     f"{f1(r.rMAE_cadena_mediano_vs_ref)} & ${r.rMAE_mejor_vs_ref:.1f}$--${r.rMAE_peor_vs_ref:.1f}$ & "
                     f"{f2(r.spearman_ref_vs_cons)} & {f2(d.spearman_ref_vs_cons)} & {f2(j.spearman_ref_vs_cons)} & "
                     f"{f1(r.rMAE_transp_medidas_mediano)} & {f1(r.rMAE_cadena_mediano_vs_cons)} & {s1} \\\\")
    t13 = ["%% TABLA:SLC_plano inicio (tablas_slc_v2.py sobre verificacion_slc_v2.py --qc componentes; Table S13)",
           "\\setcounter{table}{12}", "\\begin{table}[!htbp]\\centering",
           "\\caption{Verification site: effective irradiance of the K40 ensemble against the level-1 reference (measured $D_\\mathrm{h}$ "
           "and $G_\\mathrm{h}$ = DNI$\\,\\cos Z$ + DHI transposed with the same transposition model as each chain). Columns: rMAE and "
           "energy difference of the K40 median against the median of the four references; number of chains with a larger rMAE than the "
           "median; rMAE of the median chain and range; Spearman correlation between the ranking against the reference and that against "
           "the consensus (whole period, DJF, JJA); spread of the four transposition models applied to the measured components (median "
           "rMAE against their median); spread of the ensemble around its consensus (median rMAE); shares of separation, transposition "
           "and interaction in the inter-chain spread (\\%).}\\label{tab:S-slc-plane}",
           AJ, "\\ajustar{\\footnotesize\\setlength{\\tabcolsep}{3pt}%", "\\begin{tabular}{lrrrrrrrrrrr}", "\\toprule",
           "Surface & \\multicolumn{3}{c}{K40 median} & \\multicolumn{2}{c}{Chains, rMAE (\\%)} & \\multicolumn{3}{c}{Spearman} & "
           "\\multicolumn{2}{c}{Spread (\\%)} & S1 (\\%) \\\\",
           " & rMAE (\\%) & $\\Delta E$ (\\%) & Worse & Median & Range & All & DJF & JJA & Meas. comp. & Ensemble & sep./tra./int. \\\\",
           "\\midrule"] + filas + ["\\bottomrule", "\\end{tabular}}", "\\end{table}", "%% TABLA:SLC_plano fin"]
    with open(a.salida, "w", encoding="utf-8") as fh:
        fh.write("\n".join(t12) + "\n\n" + "\n".join(t13) + "\n")
    print("written", a.salida)


if __name__ == "__main__":
    main()
