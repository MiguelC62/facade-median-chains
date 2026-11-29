"""Full pipeline per station (Phase 1, step 9): raw SMN -> Parquet dataset.

"produccion" mode (decisions D0-D12):
  D0  SMN time as local UTC-3 -> UTC            D1  AST with correct EoT
  D3  raw MODIS albedo in the transposition     D3b albedo_fuente column
  D10 psi and DIRINT/DIRINDEX with contiguous minutes
  D11 no invalidation by family, no 1/99 clipping
  D12 Perez: epsilon >= 6.2 in bin 8            Perez with air mass in Delta
  Tandem/perovskite with the current parameters of config/technologies.py
  6 families (lj included), P with spectral correction (Caballero)

It runs in short steps (each fits in a few minutes):
  python -m bipv_chain.pipeline serie      <EST> <dir_trabajo>
  python -m bipv_chain.pipeline superficie <EST> <superficie> <dir_trabajo>

Output: <dir_trabajo>/<EST>/techo/optima_norte.parquet and <EST>/fachada/vertical_*.parquet
(partitioned Parquet dataset: pd.read_parquet("<EST>/fachada") reads the 4 façades),
plus chain_manifest_v1.csv. They are then copied as they are to the final folder.
"""

import glob
import os
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from .tiempo import leer_smn
from .insumos.linke import tl_por_fila
from .insumos import meteo as M
from .solar.posicion import solsep, mascara_solar
from .solar.superficies import SUPERFICIES, geometria_superficie, incidencia
from .calidad import filtros_ghi
from .indices import calcular_indices
from .separacion import separar, dh_filtrada, MODELOS
from .transposicion import transponer, FAMILIAS
from .potencia import potencia

VERSION = "bipv_chain-produccion-v7"   # paper base: v6 (McClear + Rayleigh clipping + CAMS AOD + corrected PVGIS hour) with CdTe eta_ref = 0.10
MODO_RAYLEIGH = "recortar"   # base v3/v4: Dh = min(RL, Gh); "invalidar" = v1/v2; set by generar_dataset_v1.py
TL_AJUSTADA = {}   # {station: 12 monthly TL}: adjusted-TL test (v3TL, A2); empty = climatology
CIELO_DESPEJADO = "mcclear"   # base v4: Ics, Icsd, ghi_clear and dni_clear from CAMS McClear; "ineichen" = v1–v3
AOD_FUENTE = "cams"   # base v5: AOD500 from CAMS (McClear verbose, datos_CAMS_verbose); "tl" = Kasten inversion of the TL (v1–v4)
PVGIS_DESFASE_MIN = -30   # v6: PVGIS-ERA5 labels HH:30 the ERA5 value of HH:00; 0 = v1–v5
ALFA_ANGSTROM = 1.3   # AOD500 = AOD550·(550/500)^alfa
RAIZ_DATOS = os.environ.get("BIPV_DATA_RAW", os.path.expanduser("~/mnt/data-raw"))
# 1-min GHI of the SMN. Production: SMN_total_v2.csv, rebuilt from the original xlsx files
# (scripts/construir_smn_total_v2.py). Legacy: the SMN_total.csv used by V7 (regression only).
ARCHIVO_SMN = {"produccion": "datos_SMN/CVShorarios/crudos_filtrados/SMN_total_v2.csv",
               "legado_v7": "datos_SMN/CVShorarios/crudos_filtrados/SMN_total.csv"}


def fijar_raiz_datos(ruta):
    global RAIZ_DATOS
    RAIZ_DATOS = ruta

# Technologies by surface type and code without underscore (D6)
TEC = {"optima_norte": [("simono", "si_mono"), ("tandem", "tandem_si_perovskita")]}
TEC.update({s: [("thinfilm", "thin_film"), ("perovskite", "perovskite")]
            for s in SUPERFICIES if s.startswith("vertical")})
BASE_K40 = ("muneer", "perez", "hdkr", "bugler")

COLS_SERIE = ["Tm_utc", "LUGAR", "Gh", "Ta", "wind_speed", "HR", "PW", "AOD", "AOD_TL", "TL",
              "Albedo_MODIS", "albedo_fuente", "Z", "azimuth", "AST", "Ion", "Ioh", "Ics", "Icsd",
              "ghi_clear", "dni_clear", "AM", "AM_abs", "cosZ", "mask_solar",
              "kt", "ktp", "psi", "kt_daily", "kt_hora", "Kcs", "dKtc", "Kde"]


def parametros(est):
    p = pd.read_csv(os.path.join(RAIZ_DATOS, "datos_SMN/parametros_estaciones_tp.csv"))
    p.columns = [c.strip() for c in p.columns]
    return p.set_index("nombre").loc[est].to_dict()


def _ruta_pvgis(est):
    f = glob.glob(os.path.join(RAIZ_DATOS, f"datos_PVGIS/horizontal/{est}_*.csv"))
    if len(f) != 1:
        raise ValueError(f"PVGIS of {est}: expected 1 file, found {f}")
    return f[0]


def _aplicar_mcclear(sp, tm, est):
    """Replaces the Ineichen–Perez clear sky (TL) with CAMS McClear (1 min, W m-2).

    McClear labels each minute by its start (time_ref UT); it is matched with the measured minute.
    Ics = McClear ghi_clear, bounded to [0, Ioh] as in solsep; Icsd = bhi_clear;
    dni_clear = McClear dni_clear. A minute without McClear keeps Ineichen and is flagged in the
    auxiliary column _mcclear_ok; serie() removes it from mask_solar (v5: McClear only)."""
    import glob
    fs = sorted(glob.glob(os.path.join(RAIZ_DATOS, "datos_CAMS", f"mcclear_{est}_*.csv")))
    if not fs:
        raise FileNotFoundError(f"{est}: no McClear in datos_CAMS")
    mc = pd.concat([pd.read_csv(f, index_col=0, parse_dates=True) for f in fs])
    mc.index = pd.DatetimeIndex(mc.index).tz_convert("UTC")
    mc = mc[~mc.index.duplicated()].reindex(pd.DatetimeIndex(tm).tz_convert("UTC"))
    ok = mc["ghi_clear"].notna().to_numpy()
    sp = sp.copy()
    ioh = sp["Ioh"].to_numpy()
    ghi = np.where(ok, mc["ghi_clear"].to_numpy(), sp["ghi_clear"].to_numpy())
    sp["ghi_clear"] = np.maximum(ghi, 0)
    sp["Ics"] = np.minimum(np.maximum(ghi, 0), np.maximum(ioh, 0))
    sp["dni_clear"] = np.where(ok, mc["dni_clear"].to_numpy(), sp["dni_clear"].to_numpy())
    sp["Icsd"] = np.where(ok, mc["bhi_clear"].to_numpy(), sp["Icsd"].to_numpy())
    sp["_mcclear_ok"] = ok
    print(f"[{est}] McClear on {ok.mean() * 100:.2f} % of the minutes ({(~ok).sum()} without McClear)", flush=True)
    return sp


def _aod500_cams(tm, est):
    """CAMS AOD500 per minute: sum of the per-species AOD550 of McClear verbose (datos_CAMS_verbose)
    brought to 500 nm with Ångström, AOD550·(550/500)^ALFA_ANGSTROM. NaN where there is no data."""
    import glob
    fs = sorted(glob.glob(os.path.join(RAIZ_DATOS, "datos_CAMS_verbose", f"mcclear_{est}_*.csv")))
    if not fs:
        raise FileNotFoundError(f"{est}: no McClear verbose in datos_CAMS_verbose")
    esp = ["BC", "DU", "SS", "OR", "SU", "NI", "AM", "SO"]
    cols = {"Unnamed: 0"} | {f"AOD {e}" for e in esp}
    m = pd.concat([pd.read_csv(f, index_col=0, parse_dates=True, usecols=lambda c: c in cols) for f in fs])
    m.index = pd.DatetimeIndex(m.index).tz_convert("UTC")
    m = m[~m.index.duplicated()]
    a550 = m.sum(1, min_count=1).reindex(pd.DatetimeIndex(tm).tz_convert("UTC")).to_numpy(float)
    print(f"[{est}] CAMS AOD on {np.isfinite(a550).mean() * 100:.3f} % of the minutes", flush=True)
    return a550 * (550 / 500) ** ALFA_ANGSTROM


def serie(est, trabajo, modo="produccion"):
    """Stages 1-3 + inputs, one row per valid minute (independent of the surface)."""
    par = parametros(est)
    lat, lon, alt = par["latitud"], par["longitud"], par["elevacion"]
    cache = os.path.join(trabajo, f"smn_{est}_{modo}.parquet")
    if os.path.exists(cache):
        d = pd.read_parquet(cache)
    else:
        d = leer_smn(os.path.join(RAIZ_DATOS, ARCHIVO_SMN[modo]), modo=modo, lugares=[est])
        d.to_parquet(cache)
    d = d.sort_values("Tm_utc", kind="stable").reset_index(drop=True)
    tm = pd.DatetimeIndex(d["Tm_utc"])
    pv = M.leer_pvgis(_ruta_pvgis(est), desfase_min=PVGIS_DESFASE_MIN if modo == "produccion" else 0)
    er = M.leer_era5_hr(os.path.join(RAIZ_DATOS, f"datos_ERA5/era5_RH_{est}.csv"))
    d["Ta"] = M.interpolar_ta(tm, pv)
    d["wind_speed"] = M.asignar_viento(tm, pv)
    d["HR"] = M.interpolar_hr(tm, er)
    d["PW"] = M.calcular_pw(d["Ta"], d["HR"])
    d["TL"] = tl_por_fila(tm, os.path.join(RAIZ_DATOS, "turbidez/LinkeTurbidities.h5"), lat, lon,
                          tl_mes=TL_AJUSTADA.get(est) if modo == "produccion" else None)
    sp = solsep(tm, lat, lon, d["TL"].to_numpy(), alt, modo=modo)
    if CIELO_DESPEJADO == "mcclear" and modo == "produccion":
        sp = _aplicar_mcclear(sp, tm, est)
    sp.index = d.index
    d = pd.concat([d, sp], axis=1)
    d["mask_solar"], d["cosZ"] = mascara_solar(d["Z"], d["Ioh"])
    if "_mcclear_ok" in d.columns:   # v5: minutes without McClear are left out of the valid ones (RGL: 6)
        d["mask_solar"] = d["mask_solar"] & d.pop("_mcclear_ok").to_numpy(bool)
    d = filtros_ghi(d)
    d = calcular_indices(d, modo=modo)
    d["AOD_TL"] = M.calcular_aod(d["TL"], d["AM_abs"], d["PW"])
    if AOD_FUENTE == "cams" and modo == "produccion":
        aod = _aod500_cams(d["Tm_utc"], est)
        d["AOD"] = aod
        sin = ~np.isfinite(aod) & d["mask_solar"].to_numpy(bool)
        if sin.any():   # without CAMS AOD: left out of the valid ones (not mixed with the TL AOD)
            print(f"[{est}] {sin.sum()} valid minutes without CAMS AOD: excluded", flush=True)
            d.loc[sin, "mask_solar"] = False
    else:
        d["AOD"] = d["AOD_TL"]
    alb = M.completar_albedo(M.leer_modis(os.path.join(RAIZ_DATOS, "albedo/modis_albedo_estaciones.csv")), est, pvgis=pv)
    d["Albedo_MODIS"] = M.interpolar_albedo(d["Tm_utc"], alb)
    d["albedo_fuente"] = M.fuente_albedo(d["Tm_utc"], alb)
    fuera = ~d["mask_solar"].astype(bool)
    d.loc[fuera, ["kt", "ktp", "psi"]] = np.nan
    d = separar(d, par["kgc"], par["tp"], modo=modo)
    for m in MODELOS:
        d["Dh_" + m] = dh_filtrada(d["Kd_" + m], d["Gh"], d["Z"], d["cosZ"], d["Ion"], alt,
                                   modo_rayleigh=MODO_RAYLEIGH if modo == "produccion" else "invalidar")
    d = d.rename(columns={"Kd_engerer2h": "aux_Kd_engerer2h"})
    cols = COLS_SERIE + [f"Kd_{m}" for m in MODELOS] + ["aux_Kd_engerer2h"] + [f"Dh_{m}" for m in MODELOS]
    d[cols].to_parquet(os.path.join(trabajo, f"serie_{est}_{modo}.parquet"))
    return len(d)


def serie_desde_base(est, trabajo, serie_base):
    """Series with Dh recomputed with MODO_RAYLEIGH from the series of another dataset (same Kd):
    avoids repeating the geometry and the separation when only the Rayleigh filter changes."""
    par = parametros(est)
    d = pd.read_parquet(serie_base)
    for m in MODELOS:
        d["Dh_" + m] = dh_filtrada(d["Kd_" + m], d["Gh"], d["Z"], d["cosZ"], d["Ion"], par["elevacion"],
                                   modo_rayleigh=MODO_RAYLEIGH)
    d.to_parquet(os.path.join(trabajo, f"serie_{est}_produccion.parquet"))
    smn = os.path.join(os.path.dirname(serie_base), f"smn_{est}_produccion.parquet")
    if os.path.exists(smn):   # the masks use their period for the hourly grid
        import shutil
        shutil.copyfile(smn, os.path.join(trabajo, f"smn_{est}_produccion.parquet"))
    return len(d)


def superficie(est, sup, trabajo, modo="produccion", salida=None):
    par = parametros(est)
    d = pd.read_parquet(os.path.join(trabajo, f"serie_{est}_{modo}.parquet"))
    s, az = geometria_superficie(sup, par["latitud"])
    d.insert(2, "superficie", sup)
    d.insert(3, "s", s)
    d.insert(4, "azimuth_superficie", az)
    d["theta"], d["Rb"] = incidencia(d["Z"], d["azimuth"], s, az)
    rho = d["Albedo_MODIS"].to_numpy()
    nuevas = {}
    fac = {}
    from models.spectral import spectral_modifier
    for cod, clave in TEC[sup]:
        fac[cod] = spectral_modifier(d, clave, apply_spectral=True).to_numpy()
    for m in MODELOS:
        res = transponer(d, d["Dh_" + m].to_numpy(), familias=FAMILIAS, rho=rho,
                         perez_con_masa_aire=True, perez_tope_12=False)
        for fam, (gti, gc) in res.items():
            nuevas[f"GTI_{m}_{fam}"] = gti.astype("float32")
            nuevas[f"Gc_{m}_{fam}"] = gc.astype("float32")
            for cod, clave in TEC[sup]:
                nuevas[f"P_{m}_{fam}_{cod}"] = potencia(
                    gc, d["Ta"], d["wind_speed"], d["mask_solar"], clave,
                    modo="produccion", factor_espectral=fac[cod]).astype("float32")
    orden = ([f"GTI_{m}_{f}" for f in FAMILIAS for m in MODELOS] + [f"Gc_{m}_{f}" for f in FAMILIAS for m in MODELOS]
             + [f"P_{m}_{f}_{c}" for c, _ in TEC[sup] for f in FAMILIAS for m in MODELOS])
    flo = [c for c in d.columns if d[c].dtype == "float64" and c not in ("s", "azimuth_superficie")]
    d[flo] = d[flo].astype("float32")
    out = pd.concat([d, pd.DataFrame({k: nuevas[k] for k in orden}, index=d.index)], axis=1)
    grupo = "techo" if sup == "optima_norte" else "fachada"
    t = pa.Table.from_pandas(out, preserve_index=False)
    t = t.replace_schema_metadata({**(t.schema.metadata or {}), b"bipv_version": VERSION.encode(),
                                   b"modo": modo.encode(), b"estacion": est.encode(), b"grupo": grupo.encode(),
                                   b"superficie": sup.encode()})
    destino = os.path.join(salida or trabajo, est, grupo)
    os.makedirs(destino, exist_ok=True)
    pq.write_table(t, os.path.join(destino, f"{sup}.parquet"), compression="zstd", row_group_size=200_000)
    return out.shape


def manifiesto():
    filas = []
    for fam in FAMILIAS:
        for m in MODELOS:
            filas.append(dict(cadena=f"{m}_{fam}", separacion=m, transposicion=fam,
                              en_base_K40=fam in BASE_K40, en_I1=fam in ("perez", "perezd") or fam in BASE_K40,
                              en_suplementario_LJ=fam == "lj" or fam in BASE_K40))
    return pd.DataFrame(filas)


def ensamblar(est, trabajo, salida, modo="produccion", solo=None):
    os.makedirs(salida, exist_ok=True)
    grupos = {"techo": ["optima_norte"], "fachada": [s for s in SUPERFICIES if s.startswith("vertical")]}
    if solo:
        grupos = {solo: grupos[solo]}
    rutas = []
    for grupo, sups in grupos.items():
        destino = os.path.join(salida, f"{est}_{grupo}_v1.parquet")
        w = None
        for sup in sups:
            t = pq.read_table(os.path.join(trabajo, f"sup_{est}_{sup}_{modo}.parquet"))
            meta = {b"bipv_version": VERSION.encode(), b"modo": modo.encode(), b"estacion": est.encode(),
                    b"grupo": grupo.encode()}
            t = t.replace_schema_metadata({**(t.schema.metadata or {}), **meta})
            if w is None:
                w = pq.ParquetWriter(destino, t.schema, compression="zstd")
            w.write_table(t, row_group_size=200_000)
        w.close()
        rutas.append(destino)
    manifiesto().to_csv(os.path.join(salida, "chain_manifest_v1.csv"), index=False)
    return rutas


if __name__ == "__main__":
    paso = sys.argv[1]
    if paso == "serie":
        print(serie(sys.argv[2], sys.argv[3]))
    elif paso == "superficie":
        print(superficie(sys.argv[2], sys.argv[3], sys.argv[4]))
    elif paso == "ensamblar":
        print(ensamblar(sys.argv[2], sys.argv[3], sys.argv[4], solo=sys.argv[5] if len(sys.argv) > 5 else None))
