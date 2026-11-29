# -*- coding: utf-8 -*-
"""tablas_latex_v1.py — writes the tables of the manuscript and of the supplement in LaTeX.

Reads the .csv files of 03_Results/Paper/<idioma>/ (those produced by figuras_paper_v1.py,
figuras_paper_fig12_v1.py and figuras_suplementario_v1.py) and replaces, inside
main.tex and supplementary.tex, the blocks of each table.

The first time it replaces the provisional placeholder (\\begin{table}...\\label{tab:X}\\end{table});
from then on each table sits between the lines
    %% TABLA:<id> inicio      and      %% TABLA:<id> fin
and the script only touches what is between them. Before writing it saves a copy
of the .tex in _historico/.

Usage:
    python scripts/tablas_latex_v1.py --paper <...>/03_Results/Paper/en         --main <...>/06_PaperDraft/en/main.tex [--sup <...>/supplementary.tex]

Tables 2 and 3 (models and technologies) do not come from a .csv: their text is in this
file (TABLA2, TABLA3), with the bibliography keys.
"""
import argparse
import datetime
import os
import re
import shutil

import pandas as pd

SUP = ["optima_norte", "vertical_norte", "vertical_este", "vertical_oeste", "vertical_sur"]
SUP_EN = {"optima_norte": "Roof", "vertical_norte": "Fa\\c{c}ade N", "vertical_este": "Fa\\c{c}ade E",
          "vertical_oeste": "Fa\\c{c}ade W", "vertical_sur": "Fa\\c{c}ade S"}
NOMBRE = {"BAR": "Bariloche", "BSAS": "Buenos Aires", "CR": "Comodoro Rivadavia", "LQ": "La Quiaca",
          "MDZ": "Mendoza", "NQN": "Neuqu\\'en", "PIL": "Pilar", "RGL": "R\\'{\\i}o Gallegos",
          "TUC": "Tucum\\'an", "USH": "Ushuaia"}
MODELO = {"engerer2": "Engerer2", "starke1": "Starke1", "starke3": "Starke3", "yang4": "Yang4", "yang5": "Yang5"}


def num(x, d=2):
    """Number with d decimals and typographic minus sign."""
    if x is None or (isinstance(x, float) and pd.isna(x)) or x == "":
        return "--"
    s = f"{float(x):.{d}f}"
    if float(s) == 0:
        s = s.lstrip("-")
    return f"${s}$"


def miles(x):
    return f"{int(x):,}".replace(",", "\\,")


def beta_opt(lat):
    """Annual optimal tilt (Chinchilla et al., 2021)."""
    f = abs(lat)
    return 2.904e-5 * f ** 3 - 8.437e-3 * f ** 2 + 1.074 * f + 1.819


def tabular(cols, cab, filas, tam="\\footnotesize", sep="4pt"):
    # The table is built in a box and, only if it is wider than the text, it is scaled down to the text width.
    lin = ["\\providecommand{\\ajustar}[1]{\\sbox0{#1}\\ifdim\\wd0>\\linewidth\\resizebox{\\linewidth}{!}{\\usebox0}\\else\\usebox0\\fi}",
           f"\\ajustar{{{tam}\\setlength{{\\tabcolsep}}{{{sep}}}%", f"\\begin{{tabular}}{{{cols}}}", "\\toprule"]
    lin += cab + ["\\midrule"] + filas + ["\\bottomrule", "\\end{tabular}}"]
    return "\n".join(lin)


def tabla(cuerpo, titulo, etiqueta, nota=None):
    s = f"\\begin{{table}}[!htbp]\\centering\n\\caption{{{titulo}}}\\label{{{etiqueta}}}\n{cuerpo}"
    if nota:
        s += f"\n\n\\vspace{{2pt}}{{\\footnotesize\\parbox{{\\linewidth}}{{{nota}}}}}"
    return s + "\n\\end{table}"


# ------------------------------------------------------------------ manuscrito
def tabla1(paper):
    d = pd.read_csv(os.path.join(paper, "tabla1_estaciones.csv"))
    c = list(d.columns)
    filas = []
    for _, r in d.iterrows():
        per = str(r[c[4]]).replace(" – ", " to ")
        filas.append(" & ".join([
            f"{NOMBRE[r[c[0]]]} ({r[c[0]]})", num(r[c[1]]), num(r[c[2]]), str(int(r[c[3]])),
            num(beta_opt(r[c[1]]), 1), per, str(int(r[c[5]])), num(r[c[6]], 1), miles(r[c[7]]),
            num(r[c[8]]), num(r[c[9]])]) + " \\\\")
    cab = ["Station & Lat. & Lon. & Alt. & $\\beta_\\mathrm{opt}$ & Period & Days & Acc. h & Eligible & "
           "$\\bar{k}_t$ & $f_d$ \\\\",
           " & ($^\\circ$) & ($^\\circ$) & (m) & ($^\\circ$) & & & (\\%) & minutes & & \\\\"]
    return tabla(tabular("lrrrrlrrrrr", cab, filas, "\\scriptsize", "3pt"),
                 "Stations: coordinates, altitude, optimum tilt of the roof ($\\beta_\\mathrm{opt}$), period, days with "
                 "data, accepted sunlit hours, eligible minutes, mean clearness index ($\\bar{k}_t$) and "
                 "energy-weighted diffuse fraction of the consensus ($f_d$).", "tab:stations")


TABLA2 = [
    ("Separation", [
        ("BRL", "ridley2010brl", "$k_t$, AST, $\\alpha$, daily $K_t$, $\\psi$", "no"),
        ("Engerer2", "engerer2015minute,bright2019engerer2", "$k_t$, AST, $Z$, $\\Delta k_{tc}$, $k_{de}$", "yes"),
        ("Starke1", "starke2018starke1", "$k_t$, AST, $\\alpha$, daily $K_t$, $\\psi$, clear-sky index", "yes"),
        ("Starke3", "starke2021starke3", "as Starke1 + hourly $K_t$; coefficients by K\\\"oppen class", "yes"),
        ("Yang4", "yang2022separation", "Engerer2 inputs + hourly diffuse fraction of Engerer2", "yes"),
        ("Yang5", "yang2024yang5", "as Yang4; coefficients by cloud-regime class", "yes"),
        ("DIRINDEX", "perez2002dirindex", "DIRINT + clear-sky $G_\\mathrm{h}$ and beam irradiance", "yes"),
        ("Paulescu1", "paulescu2022semianalytical", "$k_t$, hourly and daily $K_t$, $\\psi$, clear-sky index", "yes"),
        ("DISC", "maxwell1987disc", "$k_t$, air mass", "no"),
        ("DIRINT", "perez1992dirint", "$k_t'$, $Z$, $\\Delta k_t'$ (neighbouring values)", "no")]),
    ("Transposition", [
        ("Muneer", "muneer1990solar", "anisotropic; shaded and sunlit surfaces, overcast and non-overcast sky", "--"),
        ("Perez", "perez1990modeling", "anisotropic; isotropic, circumsolar and horizon components", "--"),
        ("HDKR", "reindl1990tilted", "anisotropic; circumsolar (Hay--Davies) and horizon brightening", "--"),
        ("Bugler", "bugler1977", "anisotropic; isotropic and circumsolar components", "--")]),
]


def tabla2():
    filas = []
    for i, (etapa, ms) in enumerate(TABLA2):
        if i:
            filas.append("\\midrule")
        for j, (m, clave, ent, cs) in enumerate(ms):
            filas.append(f"{etapa if j == 0 else ''} & {m} & \\citet{{{clave}}} & {ent} & {cs} \\\\")
    cab = ["Stage & Model & Reference & Inputs / form & Clear sky \\\\"]
    nota = ("$k_t$: clearness index (1~min); $K_t$: hourly or daily clearness index; AST: apparent solar time; "
            "$\\alpha$: solar elevation; $Z$: zenith angle; $\\psi$: persistence; $\\Delta k_{tc}$: deviation from the "
            "clear-sky clearness index; $k_{de}$: cloud-enhancement fraction; $k_t'$: modified clearness index.")
    return tabla(tabular("llp{0.25\\linewidth}p{0.36\\linewidth}c", cab, filas, "\\scriptsize", "3pt"),
                 "Separation and transposition models, references, inputs and use of clear-sky irradiance.",
                 "tab:models", nota)


TABLA3 = [
    ("Mono-Si", "Roof", "0.20", "0.41", "open rack", "$-3.56$", "$-0.075$", "3", "mono-Si", "skoplaki2009review"),
    ("Perovskite--Si tandem", "Roof", "0.25", "0.21", "open rack", "$-3.56$", "$-0.075$", "3", "mono-Si", "oxfordpv2026centaur"),
    ("CdTe PV glass", "Fa\\c{c}ades", "0.10", "0.21", "insulated back", "$-2.81$", "$-0.0455$", "0", "CdTe", "polysolar_psct"),
    ("Perovskite", "Fa\\c{c}ades", "0.179", "0.12", "insulated back", "$-2.81$", "$-0.0455$", "0", "perovskite", "moot2021temperature"),
]


def tabla3():
    filas = [" & ".join(r[:9]) + f" & \\citet{{{r[9]}}} \\\\" for r in TABLA3]
    cab = ["Technology & Surface & $\\eta_\\mathrm{ref}$ & $\\gamma$ & Mounting & $a$ & $b$ & $\\Delta T$ & Spectral & Source \\\\",
           " & & & (\\%\\,K$^{-1}$) & & & (s\\,m$^{-1}$) & ($^\\circ$C) & coeff. & \\\\"]
    nota = ("$a$, $b$ and $\\Delta T$: coefficients of the Sandia thermal model \\citep{king2004sapm}. Alternative "
            "mounting of the sensitivity test: integrated roof without rear ventilation and ventilated fa\\c{c}ade. Spectral "
            "coefficients from \\citet{caballero2018spectral}; the tandem has no coefficients of its own and uses those of mono-Si.")
    return tabla(tabular("llccllllll", cab, filas, "\\scriptsize", "2pt"),
                 "Technologies and mounting configurations.", "tab:tech", nota)


def tabla4(paper):
    d = pd.read_csv(os.path.join(paper, "tabla4_superficies.csv")).set_index("superficie").loc[SUP]
    filas_def = [
        ("Mean $\\Gc$ of the consensus (\\Wm)", "consenso_media_Gc", 0),
        None,
        ("rMAE of $\\Dh$ (\\%)", "rMAE_Dh", 2), ("rMAE of GTI (\\%)", "rMAE_GTI", 2),
        ("rMAE of $\\Gc$ (\\%)", "rMAE_Gc", 2), ("rMAE of $P$ (\\%)", "rMAE_P", 2),
        ("nMAE of $\\Gc$ (\\%)", "nMAE_Gc", 2), ("MAE of $\\Gc$ (\\Wm)", "MAE_Gc_Wm2", 1),
        None,
        ("$\\Rs$ GTI/$\\Dh$", "R_s_GTI/Dh", 2), ("$\\Rs$ $\\Gc$/GTI", "R_s_Gc/GTI", 2), ("$\\Rs$ $P$/$\\Gc$", "R_s_P/Gc", 2),
        None,
        ("Fraction due to separation", "S1_separacion", 2), ("Fraction due to transposition", "S1_transposicion", 2),
        ("Fraction due to interaction", "S1_interaccion", 2),
        None,
        ("Spearman $\\Dh$--$\\Gc$", "R1_spearman_Dh-Gc", 2), ("Spearman $\\Gc$--$P$", "R1_spearman_Gc-P", 2),
    ]
    filas = []
    for f in filas_def:
        if f is None:
            filas.append("\\addlinespace")
            continue
        filas.append(f[0] + " & " + " & ".join(num(d.loc[s, f[1]], f[2]) for s in SUP) + " \\\\")
    cab = ["Quantity & " + " & ".join(SUP_EN[s] for s in SUP) + " \\\\"]
    return tabla(tabular("lrrrrr", cab, filas),
                 "Summary by surface (K40, median across stations): consensus irradiance, inter-chain spread at each "
                 "stage, propagation ratios, decomposition of the spread of $\\Gc$ and rank correlation between stages.",
                 "tab:surfaces")


COMP = [("T1", "iam_off", "Angular losses off"), ("T2", "termico_off", "Thermal model off"),
        ("T2", "montaje_alt", "Alternative mounting"), ("T2", "viento0", "Zero wind"),
        ("SP1", "off", "Spectral correction off"), ("SP1", "aod_fuente", "AOD inverted from $T_\\mathrm{L}$"),
        ("A2", "v3", "Clear sky, climatological $T_\\mathrm{L}$"), ("A2", "v3TL", "Clear sky, adjusted $T_\\mathrm{L}$")]
TEC = [("A", {"optima_norte": "simono"}, "thinfilm", "Monocrystalline Si (roof) and CdTe PV glass (fa\\c{c}ades)"),
       ("B", {"optima_norte": "tandem"}, "perovskite", "Perovskite--Si tandem (roof) and perovskite (fa\\c{c}ades)")]


def tabla5(paper):
    d = pd.read_csv(os.path.join(paper, "tabla5_componentes.csv"))
    d["dE0"] = d["dE"].str.split(" ").str[0].astype(float)
    d = d.set_index(["exp", "variante", "superficie", "tecnologia"])
    filas = []
    for k, (_, techo, fach, nombre) in enumerate(TEC):
        tec = {s: techo.get(s, fach) for s in SUP}
        if k:
            filas.append("\\midrule")
        filas.append(f"\\multicolumn{{6}}{{l}}{{\\emph{{{nombre}}}}} \\\\")
        filas.append("$\\rMAE_s$ of $P$ (\\%) & " + " & ".join(num(d.loc[("T1", "iam_off", s, tec[s]), "rMAE"]) for s in SUP) + " \\\\")
        filas.append("$B_s$ (\\%) & " + " & ".join(num(d.loc[("T1", "iam_off", s, tec[s]), "sesgo_energia"]) for s in SUP) + " \\\\")
        filas.append("\\addlinespace")
        for exp, var, et in COMP:
            cel = []
            for s in SUP:
                r = d.loc[(exp, var, s, tec[s])]
                sg = "+" if r["dE0"] > 0 else ""
                cel.append(f"${sg}{r['dE0']:.2f}$ ({r['cociente']:.2f}; {r['cociente_energia']:.2f})")
            filas.append(et + " & " + " & ".join(cel) + " \\\\")
    cab = ["Component changed & " + " & ".join(SUP_EN[s] for s in SUP) + " \\\\"]
    nota = ("Thermal model off: $T_\\mathrm{c} = 25\\,^\\circ$C; $T_\\mathrm{L}$: Linke turbidity of the Ineichen--Perez clear-sky model (base: McClear). Medians across stations (La Quiaca reported separately in Table~S8; adjusted turbidity: six stations). "
            "$\\rMAE_s$: median across chains of the rMAE of $P$; $B_s$: median across chains of the absolute energy "
            "bias of $P$; $Q = |\\Delta E| / \\rMAE_s$; $Q_E = |\\Delta E| / B_s$.")
    return tabla(tabular("lccccc", cab, filas, "\\scriptsize", "2pt"),
                 "Sensitivity to downstream components: change in the energy of the consensus, $\\Delta E$ (\\%), and, "
                 "in parentheses, its ratio to the minute-by-minute inter-chain spread ($Q$) and to the energy bias of a "
                 "typical chain ($Q_E$), by surface and technology.", "tab:components", nota)


# ---------------------------------------------------------------- suplementario
def _sup(paper, nombre):
    return pd.read_csv(os.path.join(paper, "suplementario", nombre))


def tablaS2(paper):
    d = _sup(paper, "tablaS2_rayleigh_por_modelo.csv")
    est = list(d.columns[1:])
    filas = [MODELO.get(r["modelo"], r["modelo"]) + " & " + " & ".join(num(r[e], 1) for e in est) + " \\\\"
             for _, r in d.iterrows()]
    return tabla(tabular("l" + "r" * len(est), ["Model & " + " & ".join(est) + " \\\\"], filas),
                 "Percentage of eligible minutes in which the modelled diffuse irradiance falls below the Rayleigh "
                 "limit and is set to it, by separation model and station.", "tab:S2")


def tablaS2b(paper):
    d = _sup(paper, "tablaS2b_I3_resumen.csv").set_index(["config", "superficie"])
    conf = [("v6_K40", "K40, clipping (base)"), ("v6sin_K40", "K40, no control"), ("v6_K32", "K32")]
    filas = []
    for i, (c, et) in enumerate(conf):
        if i:
            filas.append("\\addlinespace")
        for j, s in enumerate(SUP):
            r = d.loc[(c, s)]
            filas.append(" & ".join([et if j == 0 else "", SUP_EN[s], num(r["rMAE_mediana_GTI"]), num(r["rMAE_mediana_Gc"]),
                                     num(r["R_s_rMAE_GTI"]), num(r["R_s_rMAE_Gc"]), num(r["S1_separacion"]),
                                     num(r["S1_transposicion"]), num(r["S1_interaccion"])]) + " \\\\")
    cab = ["Ensemble & Surface & \\multicolumn{2}{c}{rMAE (\\%)} & \\multicolumn{2}{c}{$R_s$} & \\multicolumn{3}{c}{Fraction of the spread} \\\\",
           " & & GTI & $G_\\mathrm{c}$ & GTI/$D_\\mathrm{h}$ & $G_\\mathrm{c}$/GTI & sep. & transp. & inter. \\\\"]
    return tabla(tabular("llrrrrrrr", cab, filas),
                 "Treatment of the Rayleigh limit: spread, propagation ratios and decomposition with clipping (base), "
                 "without control and with the K32 ensemble (median across stations).", "tab:S12")


def tablaS3(paper):
    d = _sup(paper, "tablaS3_cobertura.csv")
    filas = [" & ".join([r["estacion"], str(int(r["dias_con_datos"])), num(r["pct_horas_aceptadas"], 1),
                         miles(r["minutos_validos"]), miles(r["minutos_elegibles"]), num(r["pct_minutos_elegibles"]),
                         num(r["pct_comun_Dh_K10"]), num(r["pct_comun_K40_optima_norte"]),
                         num(r["pct_comun_K40_vertical_sur"])]) + " \\\\" for _, r in d.iterrows()]
    cab = ["Station & Days & Accepted & Valid & Eligible & Eligible & \\multicolumn{3}{c}{Common rows (\\% of eligible)} \\\\",
           " & & hours (\\%) & minutes & minutes & (\\%) & $D_\\mathrm{h}$ (K10) & K40, roof & K40, fa\\c{c}ade S \\\\"]
    return tabla(tabular("lrrrrrrrr", cab, filas),
                 "Coverage by station and rows common to all the chains of each ensemble. The common rows of K32 and of "
                 "the other fa\\c{c}ades are the same as those of K40.", "tab:S3")


def tablaS6(paper):
    d = _sup(paper, "tablaS6_estabilidad_trimestral.csv").set_index(["superficie", "trimestre"])
    tri = [("DEF", "DJF"), ("MAM", "MAM"), ("JJA", "JJA"), ("SON", "SON")]
    filas = []
    for i, s in enumerate(SUP):
        if i:
            filas.append("\\addlinespace")
        for j, (t, te) in enumerate(tri):
            r = d.loc[(s, t)]
            filas.append(" & ".join([SUP_EN[s] if j == 0 else "", te, num(r["rMAE_mediana"]), num(r["spearman_mediana"]),
                                     num(r["spearman_min"]), num(100 * r["misma_primera"], 0), str(int(r["dias_min"]))]) + " \\\\")
    cab = ["Surface & Quarter & rMAE of $G_\\mathrm{c}$ & \\multicolumn{2}{c}{Spearman with the period} & Same first & Min. days \\\\",
           " & & (\\%) & median & minimum & chain (\\%) & \\\\"]
    return tabla(tabular("llrrrrr", cab, filas),
                 "Quarterly stability: inter-chain spread of $G_\\mathrm{c}$ and agreement of the quarterly ranking with "
                 "that of the whole period (K40, median across stations).", "tab:S6")


def tablaS7(paper):
    d = _sup(paper, "tablaS7_cielo_despejado_Gc.csv").set_index(["variante", "grupo", "superficie"])
    bl = [("v3", "sin LQ", "Climatological turbidity, 9 stations"), ("v3", "LQ", "Climatological turbidity, La Quiaca"),
          ("v3TL", "sin LQ", "Adjusted turbidity, 6 stations")]
    filas = []
    for i, (v, g, et) in enumerate(bl):
        if i:
            filas.append("\\addlinespace")
        filas.append(f"\\multicolumn{{8}}{{l}}{{\\emph{{{et}}}}} \\\\")
        for s in SUP:
            r = d.loc[(v, g, s)]
            filas.append(" & ".join([SUP_EN[s], num(r["dE_mediana_pct"]), num(r["dE_min_est"]), num(r["dE_max_est"]),
                                     num(r["rMAE_mediana_base"]), num(r["rMAE_mediana"]), num(r["spearman_base"]),
                                     num(r["spearman_min"])]) + " \\\\")
    cab = ["Surface & \\multicolumn{3}{c}{$\\Delta E$ of the consensus (\\%)} & \\multicolumn{2}{c}{rMAE of $G_\\mathrm{c}$ (\\%)} & \\multicolumn{2}{c}{Spearman with base} \\\\",
           " & median & min. & max. & McClear & variant & median & min. \\\\"]
    return tabla(tabular("lrrrrrrr", cab, filas),
                 "Sensitivity to the clear-sky input ($G_\\mathrm{c}$, K40): Ineichen--Perez with climatological and with "
                 "adjusted Linke turbidity against McClear (base).", "tab:S7")


def tablaS10(paper):
    a = _sup(paper, "tablaS10a_I1_perez_driesse.csv").set_index("superficie")
    b = _sup(paper, "tablaS10b_I2_liu_jordan.csv").set_index("superficie")
    c = _sup(paper, "tablaS10c_R2_criterios.csv")
    fa = [" & ".join([SUP_EN[s], num(a.loc[s, "dE_perezd_mediana_pct"]), num(a.loc[s, "dE_perezd_max_abs_pct"]),
                      num(a.loc[s, "spearman_K40_K40d"], 3), num(b.loc[s, "sesgo_lj_vs_consenso_K40_mediana_pct"]),
                      num(b.loc[s, "pos_lj_K50_mediana"], 1), num(b.loc[s, "dcons_K50_pct"]),
                      num(b.loc[s, "spearman_K40_K50"])]) + " \\\\" for s in SUP]
    ca = ["Surface & \\multicolumn{3}{c}{Perez--Driesse instead of Perez} & \\multicolumn{4}{c}{Adding the isotropic model (K50)} \\\\",
          " & $\\Delta E$ (\\%) & max.\\ $|\\Delta E|$ & Spearman & bias (\\%) & position & $\\Delta$ consensus (\\%) & Spearman \\\\"]
    met = {"ranksum_MAD": "Rank sum, ties by MAD", "MAE_RMSE": "Rank sum of MAE and RMSE", "solo_MAE": "MAE only",
           "solo_RMSE": "RMSE only", "TOPSIS": "TOPSIS", "Pareto": "Pareto set (same first chain inside)"}
    c = c.set_index("metodo").loc[list(met)]
    fc = [" & ".join([met[m], num(r["spearman_mediana"]), num(r["spearman_min"]), num(100 * r["misma_primera"], 0)]) + " \\\\"
          for m, r in c.iterrows()]
    cc = ["Criterion & Spearman (median) & Spearman (min.) & Same first chain (\\%) \\\\"]
    cuerpo = tabular("lrrrrrrr", ca, fa) + "\n\n\\vspace{8pt}\n" + tabular("lrrr", cc, fc)
    return tabla(cuerpo,
                 "Supplementary tests on $G_\\mathrm{c}$ (median across stations). Top: continuous reformulation of the Perez "
                 "model in place of Perez, and addition of the ten chains with the isotropic model (bias of those chains "
                 "against the K40 consensus, their median position among 50 chains, change of the consensus and rank "
                 "correlation of the 40 common chains). Bottom: agreement of alternative ranking criteria with the "
                 "rank-sum criterion of this work.", "tab:S10")


# -------------------------------------------------------------------- escritura
def reemplazar(tex, ident, etiqueta, bloque):
    ini, fin = f"%% TABLA:{ident} inicio", f"%% TABLA:{ident} fin"
    nuevo = f"{ini}\n{bloque}\n{fin}"
    if ini in tex:
        return re.sub(re.escape(ini) + r".*?" + re.escape(fin), lambda m: nuevo, tex, flags=re.S), True
    pat = re.compile(r"\\begin\{table\}(?:(?!\\begin\{table\}).)*?\\label\{" + re.escape(etiqueta) + r"\}.*?\\end\{table\}", re.S)
    if pat.search(tex):
        return pat.sub(lambda m: nuevo, tex, count=1), True
    return tex, False


def procesar(ruta, tablas):
    with open(ruta, encoding="utf-8") as f:
        tex = f.read()
    orig = tex
    for ident, etiqueta, bloque in tablas:
        tex, ok = reemplazar(tex, ident, etiqueta, bloque)
        print(f"  {ident:4s} {'ok' if ok else 'NOT FOUND (' + etiqueta + ')'}")
    if tex != orig:
        hist = os.path.join(os.path.dirname(ruta), "_historico")
        os.makedirs(hist, exist_ok=True)
        base, ext = os.path.splitext(os.path.basename(ruta))
        shutil.copy2(ruta, os.path.join(hist, f"{base}_{datetime.datetime.now():%Y%m%d_%H%M%S}{ext}"))
        with open(ruta, "w", encoding="utf-8", newline="\n") as f:
            f.write(tex)
        print(f"  written {ruta}")
    else:
        print(f"  unchanged {ruta}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--paper", required=True, help="folder 03_Results/Paper/en")
    ap.add_argument("--main", help="main.tex")
    ap.add_argument("--sup", help="supplementary.tex")
    a = ap.parse_args()
    if a.main:
        print("manuscrito")
        procesar(a.main, [("1", "tab:stations", tabla1(a.paper)), ("2", "tab:models", tabla2()),
                          ("3", "tab:tech", tabla3()), ("4", "tab:surfaces", tabla4(a.paper)),
                          ("5", "tab:components", tabla5(a.paper))])
    if a.sup:
        print("suplementario")
        procesar(a.sup, [("S2", "tab:S2", tablaS2(a.paper)), ("S12", "tab:S12", tablaS2b(a.paper)),
                         ("S3", "tab:S3", tablaS3(a.paper)), ("S6", "tab:S6", tablaS6(a.paper)),
                         ("S7", "tab:S7", tablaS7(a.paper)), ("S10", "tab:S10", tablaS10(a.paper))])


if __name__ == "__main__":
    main()
