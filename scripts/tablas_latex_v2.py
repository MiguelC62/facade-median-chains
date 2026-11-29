# -*- coding: utf-8 -*-
"""tablas_latex_v2.py — Tables 3, 4 and 5 of manuscript v1.4 and Table S20 of the supplement.

Replaces tablas_latex_v1.py for those tables (the others are still taken from v1, which is imported):
  - Table 3: mono-Si (roof) and CdTe (façades) only; the perovskite technologies go to Table S19 (fixed text in supplementary.tex).
  - Table 4: nMAE as main metric, Rs with nMAE and R_sep (propagation of the separation with fixed transposition).
  - Table 5: Delta E, Q_E and Q_R per station and then median (nine stations), mono-Si / CdTe only.
  - Table S20: the same Table 5 for the perovskite-Si tandem (roof) and the perovskite (façades).

Inputs (all in 03_Results):
  Fase3/base_v7/F3_P1_v7.csv                 consensus, nMAE, rMAE and Rs per station, surface and stage
  Paper/en/tabla4_superficies.csv            MAE of Gc, S1 fractions and Spearman between stages (they do not depend on the normalization)
  Fase5_robustez/R5_resumen_v7.csv           R_sep (block A)
  Etapa1_revision/tabla5_unificada_v7.csv    Delta E, Q_E, Q_R, B_s and range
  Fase6_huld/R6_huld_v7.csv                  Huld row of Table 5 (sensitivity test, 9 Nov 2026)
  Fase7_evans/R7_*_v7.csv                    Evans without the eta_ref cap: rows T1/T2/SP1 of Tables 5 and S20, nMAE of P and Rs P/Gc of
                                             Table 4, energy decomposition and robust spread (Table S22)

Usage:
    python scripts/tablas_latex_v2.py --resultados <...>/03_Results         --main <...>/06_PaperDraft/en/v1.4_etapa1/main.tex [--sup <...>/supplementary.tex] [--solo-mostrar]
"""
import argparse
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tablas_latex_v1 as V1  # noqa: E402

SUP, SUP_EN, num, tabular, tabla = V1.SUP, V1.SUP_EN, V1.num, V1.tabular, V1.tabla
TEC_A = {"optima_norte": "simono", "otras": "thinfilm"}
TEC_B = {"optima_norte": "tandem", "otras": "perovskite"}
P_ETAPA = {"optima_norte": "P_simono", "otras": "P_thinfilm"}


def _tec(m, s):
    return m.get(s, m["otras"])


# ------------------------------------------------------------------ Table 3
TABLA3 = [r for r in V1.TABLA3 if r[0] in ("Mono-Si", "CdTe PV glass")]


def tabla3():
    filas = [" & ".join(r[:9]) + f" & \\citet{{{r[9]}}} \\\\" for r in TABLA3]
    cab = ["Technology & Surface & $\\eta_\\mathrm{ref}$ & $\\gamma$ & Mounting & $a$ & $b$ & $\\Delta T$ & Spectral & Source \\\\",
           " & & & (\\%\\,K$^{-1}$) & & & (s\\,m$^{-1}$) & ($^\\circ$C) & coeff. & \\\\"]
    nota = ("$a$, $b$ and $\\Delta T$: coefficients of the Sandia thermal model \\citep{king2004sapm}. Alternative "
            "mounting of the sensitivity test: integrated roof without rear ventilation and ventilated fa\\c{c}ade. Spectral "
            "coefficients from \\citet{caballero2018spectral}. Perovskite-based technologies: Table~S19.")
    return tabla(tabular("llccllllll", cab, filas, "\\scriptsize", "2pt"),
                 "Technologies and mounting configurations.", "tab:tech", nota)



# ------------------------------------------------------------------ Phase 7 (Evans without cap)
def _r7(R, nombre, et="v7"):
    return pd.read_csv(os.path.join(R, "Fase7_evans", f"R7_{nombre}_{et}.csv"))


def _t4p(R, et="v7"):
    """Median over the ten stations of the nMAE of P and Rs P/Gc with the main technology of each surface."""
    d = _r7(R, "tabla4P", et)
    d = d[d.tecnologia.isin(["simono", "thinfilm"])]
    return d.groupby("superficie")[["nMAE_P", "Rs_P_Gc"]].median()


def _anova_e(R, et="v7"):
    a = _r7(R, "anova_energia", et)
    a = a[(a.estacion != "LQ") & (a.variable == "P")]
    return a.groupby(["escala", "superficie"])[["separacion", "transposicion", "interaccion"]].median()

# ------------------------------------------------------------------ Table 4
def tabla4(R, et="v7"):
    p = pd.read_csv(os.path.join(R, "Fase3", f"base_{et}", f"F3_P1_{et}.csv"))
    p = p[p.ensamble == "K40"]
    t4 = pd.read_csv(os.path.join(R, "Paper", "en", "tabla4_superficies.csv")).set_index("superficie")
    r5 = pd.read_csv(os.path.join(R, "Fase5_robustez", f"R5_resumen_{et}.csv"))
    rsep = r5[(r5.bloque == "A") & (r5.cantidad == "R_sep_nMAE_GTI")].set_index("superficie")["mediana"]

    def med(etapa, col, s):
        e = P_ETAPA.get(s, P_ETAPA["otras"]) if etapa == "P" else etapa
        return p[(p.etapa == e) & (p.superficie == s)][col].median()

    def fila(nombre, f, d):
        return nombre + " & " + " & ".join(num(f(s), d) for s in SUP) + " \\\\"

    filas = [fila("Mean $\\Gc$ of the consensus (\\Wm)", lambda s: med("Gc", "consenso_media", s), 0), "\\addlinespace"]
    t4p = _t4p(R, et)
    for etq, e in (("$\\Dh$", "Dh"), ("GTI", "GTI"), ("$\\Gc$", "Gc"), ("$P$", "P")):
        if e == "P":
            filas.append(fila(f"nMAE of {etq} (\\%)", lambda s: t4p.loc[s, "nMAE_P"], 2))
        else:
            filas.append(fila(f"nMAE of {etq} (\\%)", lambda s, e=e: med(e, "nMAE_mediana", s), 2))
    filas.append(fila("rMAE of $\\Gc$ (\\%)", lambda s: med("Gc", "rMAE_mediana", s), 2))
    filas.append(fila("MAE of $\\Gc$ (\\Wm)", lambda s: t4.loc[s, "MAE_Gc_Wm2"], 1))
    filas.append("\\addlinespace")
    filas.append(fila("$\\Rs$ GTI/$\\Dh$", lambda s: med("GTI", "R_s_nMAE", s), 2))
    filas.append(fila("$R_\\mathrm{sep}$ GTI/$\\Dh$", lambda s: rsep[s], 2))
    filas.append(fila("$\\Rs$ $\\Gc$/GTI", lambda s: med("Gc", "R_s_nMAE", s), 2))
    filas.append(fila("$\\Rs$ $P$/$\\Gc$", lambda s: t4p.loc[s, "Rs_P_Gc"], 2))
    filas.append("\\addlinespace")
    for nombre, c in (("separation", "S1_separacion"), ("transposition", "S1_transposicion"), ("interaction", "S1_interaccion")):
        filas.append(fila(f"Fraction due to {nombre}", lambda s, c=c: t4.loc[s, c], 2))
    ae = _anova_e(R, et)
    for nombre, c in (("separation", "separacion"), ("transposition", "transposicion")):
        filas.append(fila(f"Fraction of the energy bias due to {nombre}", lambda s, c=c: ae.loc[("periodo", s), c], 2))
    filas.append("\\addlinespace")
    filas.append(fila("Spearman $\\Dh$--$\\Gc$", lambda s: t4.loc[s, "R1_spearman_Dh-Gc"], 2))
    filas.append(fila("Spearman $\\Gc$--$P$", lambda s: t4.loc[s, "R1_spearman_Gc-P"], 2))
    cab = ["Quantity & " + " & ".join(SUP_EN[s] for s in SUP) + " \\\\"]
    return tabla(tabular("lrrrrr", cab, filas),
                 "Summary by surface (K40, median across stations): consensus irradiance, inter-chain spread at each stage, "
                 "propagation ratios (with nMAE), decomposition of the spread of $\\Gc$ at the minute scale and of the energy bias of "
                 "$P$ over the period (two-way ANOVA of the $10\\times4$ matrix of biases, nine stations; interaction not shown) and rank "
                 "correlation between stages. "
                 "$R_\\mathrm{sep}$: propagation of separation alone, with the transposition model fixed (median across the four "
                 "transposition models; Text~S6). $P$: mono-Si on the roof and CdTe glass on the fa\\c{c}ades. "
                 "Fa\\c{c}ade N faces the equator.", "tab:surfaces")


# ------------------------------------------------------------------ Tables 5 and S20
COMP = [("T1", "iam_off", "Angular losses off"), ("T2", "termico_off", "Thermal model off"),
        ("T2", "montaje_alt", "Alternative mounting"), ("T2", "viento0", "Zero wind"),
        ("SP1", "off", "Spectral correction off"), ("SP1", "aod_tl", "AOD inverted from $T_\\mathrm{L}$"),
        ("A2", "v3", "Clear sky, climatological $T_\\mathrm{L}$"), ("A2", "v3TL", "Clear sky, adjusted $T_\\mathrm{L}^{\\,a}$")]
NOTA5 = ("Thermal model off: $T_\\mathrm{c} = 25\\,^\\circ$C; $T_\\mathrm{L}$: Linke turbidity of the Ineichen--Perez clear-sky "
         "model (base: McClear). $\\Delta E$: median across nine stations (La Quiaca reported separately in Tables~S8 and~S9). "
         "$B_s$: median across stations of the median across chains of the absolute energy bias of $P$; $W_s$: median across "
         "stations of the range of that bias across chains. $Q_E = |\\Delta E| / B_s$ and $Q_R = |\\Delta E| / W_s$ are "
         "calculated at each station and their median is given. The clear-sky tests compare two complete datasets on their "
         "common minutes. $^a$ Six stations. $^b$ \\citet{huld2011power} with generic PVGIS-5 coefficients instead of the "
         "temperature-only efficiency; illustrative, extrapolated below 200~\\Wm{} (Text~S8).")


def _filas5(R, tec, et="v7", con_escala=True):
    """T1/T2/SP1 of the Phase 7 run (Evans without cap); A2 (clear sky) from tabla5_unificada."""
    d = pd.read_csv(os.path.join(R, "Etapa1_revision", f"tabla5_unificada_{et}.csv"))
    d = d.set_index(["exp", "variante", "superficie", "tecnologia"])
    r7 = _r7(R, "resumen", et)
    r7 = r7[r7.bloque == "componentes"].set_index(["variante", "superficie", "tecnologia", "cantidad"])["mediana"]
    ds = _r7(R, "dispersion", et)
    ds = ds[(ds.estacion != "LQ") & (ds.variable == "P") & (ds.base == "sin_tope")]
    ds = ds.groupby(["superficie", "tecnologia"])[["Bs", "Ws"]].median()
    filas = []
    if con_escala:
        filas.append("$B_s$ (\\%) & " + " & ".join(num(ds.loc[(s, _tec(tec, s)), "Bs"]) for s in SUP) + " \\\\")
        filas.append("$W_s$ (\\%) & " + " & ".join(num(ds.loc[(s, _tec(tec, s)), "Ws"], 1) for s in SUP) + " \\\\")
        filas.append("\\addlinespace")
    for exp, var, etq in COMP:
        cel = []
        for s in SUP:
            k = _tec(tec, s)
            if exp == "A2":
                r = d.loc[(exp, var, s, k)]
                dE, qe, qr = r["dE_med"], r["QE_med"], r["QR_med"]
            else:
                dE, qe, qr = (r7.loc[(var if var != "off" else "espectral_off", s, k, c)]
                              for c in ("dE_consenso_pct", "QE", "QR"))
            sg = "+" if dE > 0 else ""
            cel.append(f"${sg}{dE:.2f}$ ({qe:.2f}; {qr:.2f})")
        filas.append(etq + " & " + " & ".join(cel) + " \\\\")
    if tec is TEC_A:
        filas.append(_fila_huld(R, et))
    return filas


def _fila_huld(R, et="v7"):
    """Huld (PVGIS-5) instead of Evans: Delta E of the consensus, Q_E and Q_R per station (without LQ) and median."""
    h = pd.read_csv(os.path.join(R, "Fase6_huld", f"R6_huld_{et}.csv"))
    h = h[h.estacion != "LQ"]
    b = h[h.variante == "base"].set_index(["estacion", "superficie"])
    v = h[h.variante == "huld"].set_index(["estacion", "superficie"])
    q = pd.DataFrame({"dE": v.dE_consenso_vs_base_pct,
                      "QE": v.dE_consenso_vs_base_pct.abs() / b.sesgo_tipico_pct,
                      "QR": v.dE_consenso_vs_base_pct.abs() / b.rango_energia_pct}).groupby("superficie").median()
    cel = []
    for s in SUP:
        r = q.loc[s]
        sg = "+" if r["dE"] > 0 else ""
        cel.append(f"${sg}{r['dE']:.2f}$ ({r['QE']:.2f}; {r['QR']:.2f})")
    return "Low-irradiance efficiency (Huld, generic)$^b$ & " + " & ".join(cel) + " \\\\"


def tabla5(R):
    cab = ["Component changed & " + " & ".join(SUP_EN[s] for s in SUP) + " \\\\"]
    return tabla(tabular("lccccc", cab, _filas5(R, TEC_A), "\\scriptsize", "2pt"),
                 "Sensitivity to downstream components: change in the energy of the consensus, $\\Delta E$ (\\%), and, in "
                 "parentheses, its ratio to the energy bias of a typical chain ($Q_E$) and to the energy range across the 40 "
                 "chains ($Q_R$), by surface (mono-Si on the roof, CdTe PV glass on the fa\\c{c}ades; perovskite-based "
                 "technologies in Table~S20). Fa\\c{c}ade N faces the equator.", "tab:components", NOTA5)


def tablaS20(R):
    cab = ["Component changed & " + " & ".join(SUP_EN[s] for s in SUP) + " \\\\"]
    cuerpo = tabular("lccccc", cab, _filas5(R, TEC_B), "\\footnotesize", "2pt")
    return tabla(cuerpo, "As Table~5 of the main article, for the perovskite--Si tandem (roof) and perovskite (fa\\c{c}ades): "
                 "change in the energy of the consensus, $\\Delta E$ (\\%), and, in parentheses, $Q_E$ and $Q_R$. Nine stations "
                 "(without LQ); clear sky with adjusted $T_\\mathrm{L}$: six stations.", "tab:S-comp-perov")


NOMBRE_EST = {"BAR": "BAR", "BSAS": "BSAS", "CR": "CR", "LQ": "LQ", "MDZ": "MDZ", "NQN": "NQN", "PIL": "PIL",
              "RGL": "RGL", "TUC": "TUC", "USH": "USH"}


def tablaS21(R, et="v7"):
    """Huld per station: Rs P/Gc with Huld and, in parentheses, Delta E of the consensus (%)."""
    h = pd.read_csv(os.path.join(R, "Fase6_huld", f"R6_huld_{et}.csv"))
    v = h[h.variante == "huld"].set_index(["estacion", "superficie"])
    filas = []
    for e in sorted(v.index.get_level_values(0).unique()):
        filas.append(NOMBRE_EST.get(e, e) + " & " + " & ".join(
            f"{v.loc[(e, s), 'Rs_P_Gc']:.2f} (${v.loc[(e, s), 'dE_consenso_vs_base_pct']:.1f}$)" for s in SUP) + " \\\\")
    filas.append("\\addlinespace")

    def med(var, col, d=2):
        g = h[h.variante == var].groupby("superficie")[col].median()
        return " & ".join(num(g[s], d) for s in SUP)
    filas += ["Median, base & " + med("base", "Rs_P_Gc") + " \\\\",
              "Median, Huld & " + med("huld", "Rs_P_Gc") + " \\\\",
              "Median, Huld at 25\\,$^\\circ$C & " + med("huldG", "Rs_P_Gc") + " \\\\",
              "Median, Huld, consensus $\\Gc < 200$~\\Wm & " + med("huld", "bajaG_Rs_P_Gc") + " \\\\",
              "\\addlinespace",
              "nMAE of $P$ (\\%), base & " + med("base", "nMAE_P") + " \\\\",
              "nMAE of $P$ (\\%), Huld & " + med("huld", "nMAE_P") + " \\\\",
              "Energy range across chains (\\%), base & " + med("base", "rango_energia_pct", 1) + " \\\\",
              "Energy range across chains (\\%), Huld & " + med("huld", "rango_energia_pct", 1) + " \\\\",
              "Spearman with the base ranking, Huld & " + med("huld", "spearman_vs_base") + " \\\\"]
    cab = ["Station & " + " & ".join(SUP_EN[s] for s in SUP) + " \\\\"]
    return tabla(tabular("lccccc", cab, filas, "\\footnotesize", "3pt"),
                 "Low-irradiance efficiency \\citep{huld2011power}: ratio of the inter-chain spread of $P$ to that of $\\Gc$ "
                 "($R_s$ $P$/$\\Gc$, nMAE) and, in parentheses, change in the energy of the consensus with respect to the base "
                 "model (\\%), by station and surface; below, medians across the ten stations. Mono-Si (PVGIS-5 `csi' "
                 "coefficients) on the roof and CdTe (`cdte') on the fa\\c{c}ades. Huld at 25\\,$^\\circ$C: only the "
                 "irradiance dependence, applied to the base power.", "tab:S-huld")


def tablaS22(R, et="v7"):
    """Robust spread between chains (energy bias, %) and energy decomposition, median of nine stations."""
    ds = _r7(R, "dispersion", et)
    ds = ds[(ds.estacion != "LQ") & (ds.base != "tope")]
    ds = ds[ds.variable.isin(["Gc", "P"]) & ((ds.variable == "Gc") | (ds.base == "sin_tope"))]
    ds = ds[ds.tecnologia.isna() | ds.tecnologia.isin(["simono", "thinfilm"])]
    g = ds.groupby(["variable", "superficie"])[["Bs", "Ws", "IQR", "P10_P90", "SD", "Ws_sin_bugler"]].median()
    a = _r7(R, "anova_energia", et)
    a = a[(a.estacion != "LQ") & ((a.variable == "Gc") | a.tecnologia.isin(["simono", "thinfilm"]))]
    a = a.groupby(["variable", "escala", "superficie"])[["separacion", "transposicion", "interaccion"]].median()
    filas = []
    for v, etq in (("Gc", "$\\Gc$"), ("P", "$P$")):
        filas.append("\\multicolumn{6}{l}{\\emph{Energy bias across the 40 chains, " + etq + "}} \\\\")
        for c, n, d in (("Bs", "$B_s$: median absolute bias (\\%)", 2), ("Ws", "$W_s$: range (\\%)", 1),
                        ("Ws_sin_bugler", "Range without Bugler (\\%)", 1), ("IQR", "Interquartile range (\\%)", 2),
                        ("P10_P90", "P10--P90 range (\\%)", 2), ("SD", "Standard deviation (\\%)", 2)):
            filas.append(n + " & " + " & ".join(num(g.loc[(v, s), c], d) for s in SUP) + " \\\\")
        for esc, n in (("periodo", "over the period"), ("mes", "month by month")):
            for c, m in (("separacion", "separation"), ("transposicion", "transposition"), ("interaccion", "interaction")):
                filas.append(f"Share due to {m}, {n} & " + " & ".join(
                    num(a.loc[(v, esc, s), c], 2) for s in SUP) + " \\\\")
        filas.append("\\addlinespace")
    cab = ["Quantity & " + " & ".join(SUP_EN[s] for s in SUP) + " \\\\"]
    return tabla(tabular("lccccc", cab, filas[:-1], "\\footnotesize", "3pt"),
                 "Dispersion of the energy bias across the 40 chains and its decomposition, for $\\Gc$ and for $P$ (mono-Si on the "
                 "roof, CdTe on the fa\\c{c}ades; efficiency without the cap at $\\eta_\\mathrm{ref}$). Median across nine "
                 "stations. The bias is that of the energy of each chain with respect to the consensus. Shares: two-way ANOVA "
                 "of the $10\\times4$ matrix of biases (separation $\\times$ transposition); `over the period' uses the biases of "
                 "the whole period and `month by month' pools the sums of squares of the monthly biases.", "tab:S-dispersion")


# internal table ids -> numbering of the submitted article (v2.0)
ARTICULO = {"3": "Table 4", "4": "Table 6", "5": "Table 7", "S20": "Table S9 (data file)", "S21": "Table S22", "S22": "Table S21"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultados", required=True, help="folder 03_Results")
    ap.add_argument("--main"); ap.add_argument("--sup")
    ap.add_argument("--solo-mostrar", action="store_true", help="prints the tables without writing the .tex files")
    a = ap.parse_args()
    R = a.resultados
    tm = [("3", "tab:tech", tabla3()), ("4", "tab:surfaces", tabla4(R)), ("5", "tab:components", tabla5(R))]
    ts = [("S20", "tab:S-comp-perov", tablaS20(R)), ("S21", "tab:S-huld", tablaS21(R)), ("S22", "tab:S-dispersion", tablaS22(R))]
    if a.solo_mostrar:
        for i, _, b in tm + ts:
            print(f"%% ---- {i}   (numbering of the submitted article: {ARTICULO[i]})\n{b}\n")
        return
    if a.main:
        print("manuscript"); V1.procesar(a.main, tm)
    if a.sup:
        print("supplement"); V1.procesar(a.sup, ts)


if __name__ == "__main__":
    main()
