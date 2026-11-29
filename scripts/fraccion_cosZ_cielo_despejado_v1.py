import pvlib, pandas as pd, numpy as np
st={'BAR':(-41.15,-71.16,841,33.8),'BSAS':(-34.59,-58.48,31,30.1),'CR':(-45.79,-67.47,54,36.1),'LQ':(-22.10,-65.60,3457,21.7),
'MDZ':(-32.89,-68.87,822,29.0),'NQN':(-38.95,-68.15,269,32.6),'PIL':(-31.67,-63.88,335,28.3),'RGL':(-51.61,-69.31,16,38.8),
'TUC':(-26.83,-65.11,450,25.1),'USH':(-54.85,-68.31,33,40.1),'SLC':(40.77,-111.95,1288,33.6)}
surf={'roof':None,'N':0,'E':90,'S':180,'W':270}
out=[]
t=pd.date_range('2023-01-01','2023-12-31 23:59',freq='1min',tz='UTC')
for k,(la,lo,al,bo) in st.items():
    loc=pvlib.location.Location(la,lo,altitude=al)
    sp=loc.get_solarposition(t)
    cs=loc.get_clearsky(t,model='ineichen',solar_position=sp)
    dni_extra=pvlib.irradiance.get_extra_radiation(t)
    am=pvlib.atmosphere.get_relative_airmass(sp.apparent_zenith)
    day=sp.apparent_zenith<90
    z=sp.apparent_zenith
    for s,az in surf.items():
        if s=='roof': tilt=bo; azs=0 if la<0 else 180
        else:
            tilt=90; azs=az
        g=pvlib.irradiance.get_total_irradiance(tilt,azs,sp.apparent_zenith,sp.azimuth,cs.dni,cs.ghi,cs.dhi,dni_extra=dni_extra,airmass=am,model='perez',albedo=0.2)
        poa=g.poa_global.where(day,0).clip(lower=0)
        tot=poa.sum()
        f85=poa[(z>=84.26)&day].sum()/tot
        fb=g.poa_direct.where(day,0).clip(lower=0)
        fb85=fb[(z>=84.26)&day].sum()/tot
        lab={'N':'equator' if la<0 else 'pole','S':'pole' if la<0 else 'equator'}.get(s,s)
        out.append(dict(station=k,surface=s,facing=lab,frac_energy_Zge85_pct=100*f85,frac_beam_Zge85_pct=100*fb85))
d=pd.DataFrame(out); d.to_csv('z8426_clearsky.csv',index=False)
print(d.pivot(index='station',columns='surface',values='frac_energy_Zge85_pct').round(2))
