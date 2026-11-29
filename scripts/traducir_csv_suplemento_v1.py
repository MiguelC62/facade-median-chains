import pandas as pd, re, sys, os
src, dst = sys.argv[1], sys.argv[2]
os.makedirs(dst, exist_ok=True)
SUP={'optima_norte':'roof','vertical_norte':'facade_N','vertical_este':'facade_E','vertical_oeste':'facade_W','vertical_sur':'facade_S'}
SEP={'brl':'BRL','engerer2':'Engerer2','starke1':'Starke1','starke3':'Starke3','yang4':'Yang4','yang5':'Yang5','dirindex':'DIRINDEX','paulescu1':'Paulescu1','disc':'DISC','dirint':'DIRINT'}
TR={'muneer':'Muneer','perez':'Perez','hdkr':'HDKR','bugler':'Bugler','perezd':'PerezDriesse','lj':'Isotropic'}
TEC={'simono':'mono-Si','thinfilm':'CdTe','tandem':'tandem','perovskite':'perovskite'}
def chain(x):
    if not isinstance(x,str): return x
    p=x.split('_')
    if p[0] in ('Gc','P','GTI','Dh'): p=p[1:]
    if len(p)>=2 and p[0].lower() in SEP and p[1].lower() in TR: return SEP[p[0].lower()]+'_'+TR[p[1].lower()]
    return x
COLS={'estacion':'station','superficie':'surface','familia':'transposition_model','tecnologia':'technology','variante':'variant',
 'nMAE_sep_plano':'nMAE_sep_plane','MAE_sep_plano_Wm2':'MAE_sep_plane_Wm2','escala':'scale','n_valores':'n_values',
 'nMAE_mediana_cadenas':'nMAE_median_chains','nMAE_max_cadenas':'nMAE_max_chains','n_minutos':'n_minutes','albedo_medio':'albedo_mean',
 'fraccion_reflejada_pct':'ground_reflected_share_pct','dE_albedo_mas_0.1_pct':'dE_albedo_plus_0.1_pct','nMAE_GTI_albedo_mas_0.1':'nMAE_GTI_albedo_plus_0.1',
 'nMAE_GTI_albedo_menos_0.1':'nMAE_GTI_albedo_minus_0.1','ensamble':'ensemble','diseno':'design','excluido':'excluded','componente':'component',
 'fraccion_suma':'share_pooled_SS','fraccion_media_minutos':'share_mean_of_minutes','referencia':'consensus_variant','primera':'first_chain',
 'misma_primera':'same_first_chain','top5_comunes':'top5_common','modelo':'chain','remuestreo':'resampling','frac_primera':'frac_first',
 'empate_con_primera':'tied_with_first','ventana':'window','desde':'from','hasta':'to','nMAE_mediana':'nMAE_median',
 'spearman_vs_periodo':'spearman_vs_period','sesgo_tipico_pct':'typical_bias_pct','rango_energia_pct':'energy_range_pct',
 'dE_consenso_vs_base_pct':'dE_consensus_vs_base_pct','control_P_base_recalculada_pct':'control_base_P_recomputed_pct',
 'eta_relativa_consenso':'relative_efficiency_consensus','dE_vs_R0_pct':'dE_vs_base_pct','spearman_vs_R0':'spearman_vs_base',
 'ranking':'rank','n_dias':'n_days'}
VAL={'separacion':'separation','transposicion':'transposition','interaccion':'interaction','sin_separacion':'leave_one_separation_out',
 'sin_transposicion':'leave_one_transposition_out','balanceado_4x4':'balanced_4x4','dias':'days','bloques_7d':'blocks_7d',
 'periodo':'period','12_meses':'12_months','hora':'hour','dia':'day','mes':'month','R0_K40':'K40','R1_linaje':'lineage_median',
 'centroide_media':'mean','huldG':'huld_25C','K50_I1':'K50_PerezDriesse','K50_I2_LJ':'K50_isotropic','P_simono':'P_mono-Si','P_thinfilm':'P_CdTe','sin_BRL':'without_BRL','sin_ENG':'without_Engerer2-Yang4-Yang5','sin_STK':'without_Starke1-Starke3','sin_PAU':'without_Paulescu1','sin_DSC':'without_DISC-DIRINT-DIRINDEX'}
for f in sorted(os.listdir(src)):
    if not f.endswith('.csv'): continue
    d=pd.read_csv(os.path.join(src,f))
    if f.startswith(('TableS16','TableS17','TableS18','TableS21')):
        d=d.rename(columns=lambda c: re.sub('^bajaG_','lowG_',COLS.get(c,c)).replace('fraccion_energia','energy_share'))
        for c in d.columns:
            if not pd.api.types.is_numeric_dtype(d[c]) and not pd.api.types.is_bool_dtype(d[c]):
                d[c]=d[c].map(lambda v: SUP.get(v, VAL.get(v, TEC.get(v, v))) if isinstance(v,str) else v)
                if c in ('chain','first_chain'): d[c]=d[c].map(chain)
                if c=='transposition_model': d[c]=d[c].map(lambda v: TR.get(v,v))
                if c=='excluded': d[c]=d[c].map(lambda v: SEP.get(str(v).lower(), TR.get(str(v).lower(), v)) if isinstance(v,str) else v)
                if c=='consensus_variant': d[c]=d[c].map(lambda v: 'without_'+v[4:] if isinstance(v,str) and v.startswith('sin_') else v)
    d.to_csv(os.path.join(dst,f),index=False)
    print(f, list(d.columns)[:14])
