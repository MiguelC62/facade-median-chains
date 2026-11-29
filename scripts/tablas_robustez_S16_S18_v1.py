import pandas as pd, numpy as np, sys, os
d=sys.argv[1]; out=sys.argv[2]
S=['optima_norte','vertical_norte','vertical_este','vertical_oeste','vertical_sur']
SN=dict(zip(S,['roof','facade_N','facade_E','facade_W','facade_S']))
rd=lambda f: pd.read_csv(os.path.join(d,f))
A=rd('R5_A_prop_sep_v7.csv'); C=rd('R5_C_anova_v7.csv'); D=rd('R5_D_bloques_v7.csv')
E=rd('R5_E_ventanas_v7.csv'); F=rd('R5_F_reflejada_v7.csv'); G=rd('R5_G_escalas_v7.csv'); B=rd('R5_B_linajes_v7.csv')
f1=lambda x:f"${x:.2f}$"; p=lambda x:f"${x:.1f}$"; rng=lambda a,b,fmt="{:.2f}":f"${fmt.format(a)}$--${fmt.format(b)}$"
rows16=[]; csv16=[]
def add(lbl,vals,key):
    rows16.append(lbl+" & "+" & ".join(vals)+r" \\"); 
a=A[A.variable=='GTI']; m=a.groupby(['superficie','estacion']).R_sep_nMAE.median()
add(r"$R_\mathrm{sep}$ GTI/$\Dh$, median",[f1(m[s].median()) for s in S],0)
add(r"\quad range across stations",[rng(m[s].min(),m[s].max()) for s in S],0)
for fam,nm in [('muneer','Muneer'),('perez','Perez'),('hdkr','HDKR'),('bugler','Bugler')]:
    x=a[a.familia==fam].groupby('superficie').R_sep_nMAE.median(); add(r"\quad with "+nm,[f1(x[s]) for s in S],0)
mm=a.groupby(['superficie','estacion']).R_sep_MAE.median(); add(r"MAE ratio GTI/$\Dh$",[f1(mm[s].median()) for s in S],0)
rows16.append(r"\midrule")
g=G[G.variable=='Gc']; t=g.groupby(['superficie','escala']).nMAE_mediana_cadenas.median()
for e,nm in [('1min','1 min'),('hora','hour'),('dia','day'),('mes','month')]:
    add(r"nMAE of $\Gc$, "+nm+r" (\%)",[p(t[(s,e)]) for s in S],0)
add(r"Typical energy bias, period (\%)",[p(t[(s,'periodo')]) for s in S],0)
t2=g.groupby(['superficie','escala']).nMAE_max_cadenas.median()
add(r"Energy range across chains (\%)",[p(t2[(s,'periodo')]) for s in S],0)
rows16.append(r"\midrule")
fm=F.groupby('superficie')
add(r"Ground-reflected share of GTI (\%)",[p(fm.fraccion_reflejada_pct.median()[s]) for s in S],0)
add(r"\quad range across stations",[rng(fm.fraccion_reflejada_pct.min()[s],fm.fraccion_reflejada_pct.max()[s],"{:.1f}") for s in S],0)
add(r"$\Delta E$, albedo $+0.1$ (\%)",[p(fm['dE_albedo_mas_0.1_pct'].median()[s]) for s in S],0)
add(r"nMAE of GTI, albedo $-0.1$ / base / $+0.1$ (\%)",[f"${fm.nMAE_GTI_albedo_menos_01.median()[s]:.1f}$/${fm.nMAE_GTI_base.median()[s]:.1f}$/${fm.nMAE_GTI_albedo_mas_01.median()[s]:.1f}$" if False else f"{fm['nMAE_GTI_albedo_menos_0.1'].median()[s]:.1f}/{fm['nMAE_GTI_base'].median()[s]:.1f}/{fm['nMAE_GTI_albedo_mas_0.1'].median()[s]:.1f}" for s in S],0)
open(os.path.join(out,'tablaS16_filas.tex'),'w').write("\n".join(rows16)+"\n")
# S17 decomposition: separation share %
rows=[]
def sep(df): return df[df.componente=='separacion']
def it(df): return df[df.componente=='interaccion']
b=C[(C.diseno=='base')&(C.ensamble=='K40')]
x=sep(b).set_index(['superficie','estacion']).fraccion_suma*100
rows.append(("Base, pooled sum of squares",[f"${x[s].median():.0f}$ ({x[s].min():.0f}--{x[s].max():.0f})" for s in S]))
x=sep(b).set_index(['superficie','estacion']).fraccion_media_minutos*100
rows.append(("Base, mean of minute shares",[f"${x[s].median():.0f}$ ({x[s].min():.0f}--{x[s].max():.0f})" for s in S]))
lo=sep(C[C.diseno=='sin_separacion']).groupby(['superficie','excluido']).fraccion_suma.median()*100
rows.append(("One separation model left out",[f"{lo[s].min():.0f}--{lo[s].max():.0f}" for s in S]))
lt=sep(C[C.diseno=='sin_transposicion']).groupby(['superficie','excluido']).fraccion_suma.median()*100
rows.append(("One transposition model left out",[f"{lt[s].min():.0f}--{lt[s].max():.0f}" for s in S]))
rows.append(("\\quad without Bugler",[f"${lt[(s,'bugler')]:.0f}$" for s in S]))
bal=sep(C[C.diseno=='balanceado_4x4'])
q=bal.groupby(['superficie','estacion']).fraccion_suma.quantile([.05,.5,.95]).unstack().groupby('superficie').median()*100
rows.append(("Balanced 4$\\times$4 designs (200), median (5--95\\%)",[f"${q.loc[s,0.5]:.0f}$ ({q.loc[s,0.05]:.0f}--{q.loc[s,0.95]:.0f})" for s in S]))
for ens,nm in [('K50_I1','K50, + Perez--Driesse'),('K50_I2_LJ','K50, + isotropic')]:
    x=sep(C[(C.diseno=='base')&(C.ensamble==ens)]).groupby('superficie').fraccion_suma.median()*100
    rows.append((nm,[f"${x[s]:.0f}$" for s in S]))
ia=it(C).groupby('superficie').fraccion_suma
rows.append(("Interaction, any variant (max.)",[f"${ia.max()[s]*100:.0f}$" for s in S]))
open(os.path.join(out,'tablaS17_filas.tex'),'w').write("\n".join(l+" & "+" & ".join(v)+r" \\" for l,v in rows)+"\n")
# ranking robustness numbers
D['w']=D.pos_p95-D.pos_p05
print('D width median chain (median stations):'); print(D.groupby(['superficie','remuestreo','estacion']).w.median().groupby(['superficie','remuestreo']).median().unstack())
print(D.groupby(['superficie','remuestreo','estacion']).empate_con_primera.sum().groupby(['superficie','remuestreo']).median().unstack())
print(D[D.ranking==1].groupby(['superficie','remuestreo']).frac_primera.median().unstack())
w=E[E.ventana=='12_meses']; per=E[E.ventana=='periodo'][['superficie','estacion','primera']].rename(columns={'primera':'p0'}); w=w.merge(per)
print('E min spearman', w.groupby(['superficie','estacion']).spearman_vs_periodo.min().groupby('superficie').agg(['median','min']))
print('E same first', w.assign(s=w.primera==w.p0).groupby('superficie').s.mean())
bb=B[B.variable=='Gc']
for r in ['R1_linaje','centroide_media']:
    x=bb[bb.referencia==r]; print(r, x.dE_vs_R0_pct.abs().median().round(2), x.dE_vs_R0_pct.abs().max().round(2), x.spearman_vs_R0.median().round(2), x.spearman_vs_R0.min().round(2), x.misma_primera.mean().round(2), x.top5_comunes.median())
x=bb[bb.referencia.str.startswith('sin_')]; print('loLineage', x.dE_vs_R0_pct.abs().median().round(2), x.dE_vs_R0_pct.abs().max().round(2), x.spearman_vs_R0.median().round(2), x.spearman_vs_R0.min().round(2), x.misma_primera.mean().round(2))
print(x.groupby('superficie').dE_vs_R0_pct.agg(lambda s:s.abs().max()))
# data csvs
A.to_csv(os.path.join(out,'TableS16a_separation_propagation.csv'),index=False)
G.to_csv(os.path.join(out,'TableS16b_time_scales.csv'),index=False)
F.to_csv(os.path.join(out,'TableS16c_ground_reflected.csv'),index=False)
c2=C.copy(); c2.to_csv(os.path.join(out,'TableS17_decomposition_variants.csv'),index=False)
pd.concat([B.assign(test='lineage'),]).to_csv(os.path.join(out,'TableS18a_lineages.csv'),index=False)
D.drop(columns='w').to_csv(os.path.join(out,'TableS18b_block_bootstrap.csv'),index=False)
E.to_csv(os.path.join(out,'TableS18c_12month_windows.csv'),index=False)
