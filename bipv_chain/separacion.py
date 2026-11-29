"""Ten diffuse/direct separation models (Kd_) and Dh filters.

Replica of ChainPV_facadeV7.R: BRL, Starke1, Starke3, Engerer2, Yang4,
Yang5, DISC, DIRINT, DIRINDEX, Paulescu1 (l. 605-1190),
validate_diffuse_fraction (l. 1746) and the Dh block of
Transposicion_core (Rayleigh filter and BSRN bound, l. 2680-2715).

Fidelity to V7 worth knowing:
  * It is computed on the STACKED table of the 5 surfaces (same series
    repeated 5 times, in the order of SUPERFICIES). This only matters for
    DIRINT and DIRINDEX: their delta kt' uses the previous and next row of the
    table, so at the boundary between two surfaces the neighbour belongs to another
    surface. The other models give the same in the 5 copies.
  * Before separation, kt, ktp and psi are set to NA where mask_solar is false.
  * Kd_engerer2h = hourly mean (UTC hour of Tm) of Kd_engerer2; used by
    Yang4 and Yang5 (it is not a model of the ensemble).
  * Starke1 and Paulescu1 use CSI = Ics / 277.78; Starke3 uses Ics in W m-2.
  * Starke3 picks coefficients by Köppen (`kgc`); Yang5 by `tp`.
"""

import numpy as np
import pandas as pd

MODELOS = ("BRL", "engerer2", "starke1", "starke3", "DIRINDEX", "Paulescu1",
           "yang4", "yang5", "DISC", "DIRINT")


def _col(d, c):
    return d[c].to_numpy(dtype=float)


def _logistica(arg):
    with np.errstate(over="ignore"):
        return 1 / (1 + np.exp(arg))


# ------------------------------------------------------------------ logistic
def brl(d):
    b = (-5.38, 6.63, 0.006, -0.007, 1.75, 1.31)
    alpha = 90 - _col(d, "Z")
    return _logistica(b[0] + b[1] * _col(d, "kt") + b[2] * _col(d, "AST") + b[3] * alpha
                      + b[4] * _col(d, "kt_daily") + b[5] * _col(d, "psi"))


def starke1(d):
    p = (-6.70407, 6.99137, -0.00048, 0.03839, 3.36003, 1.97891, -0.96758,
         0.15623, -4.21938, -0.00207, -0.06604, 2.12613, 2.56515, 1.62075)
    kt, ast, alpha = _col(d, "kt"), _col(d, "AST"), 90 - _col(d, "Z")
    ktd, psi, csi, kcs = _col(d, "kt_daily"), _col(d, "psi"), _col(d, "Ics") / 277.78, _col(d, "Kcs")
    a1 = p[0] + p[1] * kt + p[2] * ast + p[3] * alpha + p[4] * ktd + p[5] * psi + p[6] * csi
    a2 = p[7] + p[8] * kt + p[9] * ast + p[10] * alpha + p[11] * ktd + p[12] * psi + p[13] * csi
    K = _logistica(a1)
    with np.errstate(invalid="ignore"):
        u = (kcs >= 1.05) & (kt > 0.65)
    K[u] = _logistica(a2[u])
    return K


_STARKE3 = {
    "A": (0.29566, -3.64571, -0.00353, -0.01721, 1.71190, 0.79448, 0.00271, 1.38097,
          -7.00586, 6.35348, -0.00087, 0.00308, 2.89595, 1.13655, -0.00130, 2.75815),
    "B": (-1.74630, -2.20055, 0.01182, -0.03489, 2.46116, 0.70287, 0.00329, 2.30316,
          -6.53133, 6.63995, 0.01318, -0.01043, 1.73562, 0.85521, -0.00030, 2.63141),
    "C": (-0.08300, -3.14711, 0.00176, -0.03354, 1.40264, 0.81353, 0.00343, 1.95109,
          -7.28853, 7.15225, 0.00384, 0.02535, 2.35926, 0.83439, -0.00327, 3.19723),
    "D": (0.67867, -3.79515, -0.00176, -0.03487, 1.33611, 0.76322, 0.00353, 1.82346,
          -7.90856, 7.63779, 0.00145, 0.10784, 2.00908, 1.12723, -0.00889, 3.72947),
    "E": (0.51643, -5.32887, -0.00196, -0.07346, 1.60640, 0.74681, 0.00543, 3.53205,
          -11.70755, 10.84760, 0.00759, 0.53397, 1.76082, 0.41495, -0.03513, 6.04835),
}


def starke3(d, kgc):
    p = _STARKE3[str(kgc).strip().upper()]
    kt, ast, alpha = _col(d, "kt"), _col(d, "AST"), 90 - _col(d, "Z")
    ktd, psi, csi, kth, kcs = (_col(d, c) for c in ("kt_daily", "psi", "Ics", "kt_hora", "Kcs"))
    a_cee = p[0] + p[1] * kt + p[2] * ast + p[3] * alpha + p[4] * ktd + p[5] * psi + p[6] * csi + p[7] * kth
    a_oth = p[8] + p[9] * kt + p[10] * ast + p[11] * alpha + p[12] * ktd + p[13] * psi + p[14] * csi + p[15] * kth
    a_cee[~np.isfinite(a_cee)] = np.nan
    a_oth[~np.isfinite(a_oth)] = np.nan
    K = _logistica(a_oth)
    with np.errstate(invalid="ignore"):
        cee = ~np.isnan(kcs) & ~np.isnan(kt) & (kcs >= 1.05) & (kt > 0.75)
    K[cee] = _logistica(a_cee[cee])
    K[~np.isfinite(K)] = np.nan
    return K


def engerer2(d):
    C, b0, b1, b2, b3, b4, b5 = 0.042336, -3.7912, 7.5479, -0.010036, 0.003148, -5.3146, 1.7073
    e = b0 + b1 * _col(d, "kt") + b2 * _col(d, "AST") + b3 * _col(d, "Z") + b4 * _col(d, "dKtc")
    e = np.where(np.isnan(e), np.inf, e)          # V7: exponente NA -> Inf
    return C + (1 - C) * _logistica(e) + b5 * _col(d, "Kde")


def _yang(d, C, b0, b1, b2, b3, b4, b5, b6):
    arg = (b0 + b1 * _col(d, "kt") + b2 * _col(d, "AST") + b3 * _col(d, "Z")
           + b4 * _col(d, "dKtc") + b6 * _col(d, "Kd_engerer2h"))
    return C + (1 - C) * _logistica(arg) + b5 * _col(d, "Kde")


def yang4(d):
    return _yang(d, 0.0361, -0.5744, 4.3184, -0.0011, 0.0004, -4.7952, 1.4414, -2.8396)


_YANG5 = {  # tp: (C, b0, b1, b2, b3, b4, b5, b6)
    1: (0.131047425, -4.267395518, 7.680511140, 0.005399573, 0.017484478, 0.915902661, 0.521761178, -1.688185184),
    2: (-0.01614172, -3.33037519, 5.72307441, 0.01295824, 0.01230061, -0.96482793, 0.94203658, -1.68332469),
    3: (-2.747523e-01, 3.608535e-01, 3.986924e-01, 4.789620e-03, 3.871555e-04, -1.020264e+01, 2.124752e+00, -1.784547e+00),
    4: (-0.010948960, -0.921287782, 3.650149139, 0.007674206, 0.004936045, -3.764652421, 1.364819177, -2.118672147),
    5: (0.042971966, -1.644372959, 4.718078475, 0.014623824, 0.007453108, -3.352233222, 1.251921688, -2.364771589),
}


def yang5(d, tp):
    return _yang(d, *_YANG5[int(tp)])


def paulescu1(d):
    Kt, Kth, Ktd, psi, Kcs = (_col(d, c) for c in ("kt", "kt_hora", "kt_daily", "psi", "Kcs"))
    Gcs = _col(d, "Ics") / 277.78
    with np.errstate(divide="ignore", invalid="ignore"):
        Kde = np.maximum(1 - 1 / Kcs, 0)
        dK = Kt * (1 / Kcs - 1)
        num = (1 + 7.217 * Kcs * Kt * dK ** 2 - 0.656 * np.sqrt(Kcs) * Kt ** 2 + 7.947 * Kde
               + 0.187 * Gcs - 2.747 * Kt ** 2 * Kth ** 3 - 15.379 * Kt * psi * dK ** 3)
        den = 1 + 1.655 * Kcs * dK ** 3 + 14.008 * (Ktd * Kt) ** 3 + 17.477 * Kde + 0.16 * Gcs
        return np.minimum(np.maximum(num / den, 0), 1)


# ------------------------------------------------------- DISC / DIRINT / DIRINDEX
def _coef_dirint():
    from pvlib.irradiance import _get_dirint_coeffs   # identical to dirint_coeffs of V7
    c = _get_dirint_coeffs()
    assert c.shape == (6, 6, 7, 5)
    return c


_DIRINT = None


def _disc_kn(kt, am, max_am=12):
    am = np.minimum(am, max_am)
    nub = kt <= 0.6
    a = np.where(nub, 0.512 + kt * (-1.56 + kt * (2.286 - 2.222 * kt)),
                 -5.743 + kt * (21.77 + kt * (-27.49 + 11.56 * kt)))
    b = np.where(nub, 0.37 + 0.962 * kt, 41.4 + kt * (-118.5 + kt * (66.05 + 31.9 * kt)))
    c = np.where(nub, -0.28 + kt * (0.932 - 2.048 * kt),
                 -47.01 + kt * (184.2 + kt * (-222.0 + 73.81 * kt)))
    with np.errstate(over="ignore", invalid="ignore"):
        dkn = a + b * np.exp(c * am)
    knc = 0.866 + am * (-0.122 + am * (0.0121 + am * (-0.000653 + 1.4e-05 * am)))
    return knc - dkn


def _malo(Z, ghi, dni, max_Z=85):
    """R three-valued logic: bad = (Z>85)|(GHI<0)|(DNI<0)."""
    with np.errstate(invalid="ignore"):
        cierto = (Z > max_Z) | (ghi < 0) | (~np.isnan(dni) & (dni < 0))
    desconocido = ~cierto & (np.isnan(dni) | np.isnan(ghi) | np.isnan(Z))
    dni = np.where(cierto, 0.0, dni)
    return np.where(desconocido, np.nan, dni)


def _disc_core(ghi, d):
    I0, Z, am = _col(d, "Ion"), _col(d, "Z"), _col(d, "AM_abs")
    cz = np.maximum(np.cos(Z * np.pi / 180), 0.065)
    kt = np.minimum(np.maximum(ghi / (I0 * cz), 0), 1)
    dni = _disc_kn(kt, am) * I0
    return _malo(Z, ghi, dni), kt, am


def _kd_desde_dni(ghi, dni, Z, piso_cero=False):
    dhi = ghi - dni * np.cos(Z * np.pi / 180)
    if piso_cero:
        dhi = np.maximum(dhi, 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(ghi > 5, dhi / ghi, 0.0)


def disc(d):
    ghi = _col(d, "Gh")
    dni, _, _ = _disc_core(ghi, d)
    return _kd_desde_dni(ghi, dni, _col(d, "Z"))


def _bins(kp, Z, dk):
    def b(x, cortes, cierre_der=False):
        out = np.zeros(len(x), dtype=int)
        for i, (lo, hi) in enumerate(zip(cortes[:-1], cortes[1:]), start=1):
            ult = cierre_der and i == len(cortes) - 1
            with np.errstate(invalid="ignore"):
                out[(x >= lo) & ((x <= hi) if ult else (x < hi))] = i
        return out
    kb = b(kp, [0, 0.24, 0.4, 0.56, 0.7, 0.8, 1], cierre_der=True)
    zb = b(Z, [0, 25, 40, 55, 70, 80, np.inf])
    with np.errstate(invalid="ignore"):
        zb[Z >= 80] = 6
    db = b(dk, [0, 0.015, 0.035, 0.07, 0.15, 0.3, 1], cierre_der=True)
    return kb, zb, db


def _vecinos(kp, d, por_minuto):
    if not por_minuto:
        return np.append(kp[1:], np.nan), np.insert(kp[:-1], 0, np.nan)
    tm = pd.DatetimeIndex(d["Tm_utc"]).tz_convert("UTC")
    s = pd.Series(kp, index=tm)
    s = s[~s.index.duplicated()]
    return (s.reindex(tm + pd.Timedelta(minutes=1)).to_numpy(),
            s.reindex(tm - pd.Timedelta(minutes=1)).to_numpy())


def _dirint_dni(ghi, d, por_minuto=False):
    global _DIRINT
    if _DIRINT is None:
        _DIRINT = _coef_dirint()
    dni_disc, kt, am = _disc_core(ghi, d)
    with np.errstate(invalid="ignore", divide="ignore"):
        fac = 1.031 * np.exp(-1.4 / (0.9 + 9.4 / am)) + 0.1
        kp = np.minimum(np.maximum(kt / fac, 0), 1)
    sig, ant = _vecinos(kp, d, por_minuto)
    dd = np.vstack([np.abs(kp - sig), np.abs(kp - ant)])
    with np.errstate(invalid="ignore"):
        n = (~np.isnan(dd)).sum(0)
        dk = np.where(n > 0, np.nansum(dd, 0) / np.maximum(n, 1), np.nan)
    Z = _col(d, "Z")
    kb, zb, db = _bins(kp, Z, dk)
    wb = np.full(len(kp), 5)                       # without dew point: w = -1
    sin_bin = (kb == 0) | (zb == 0) | (db == 0)
    coef = _DIRINT[np.maximum(kb, 1) - 1, np.maximum(zb, 1) - 1, np.maximum(db, 1) - 1, wb - 1]
    coef = np.where(sin_bin, np.nan, coef)
    return _malo(Z, ghi, dni_disc * coef)


def dirint(d, por_minuto=False):
    ghi = _col(d, "Gh")
    return _kd_desde_dni(ghi, _dirint_dni(ghi, d, por_minuto), _col(d, "Z"))


def dirindex(d, por_minuto=False):
    ghi, Z = _col(d, "Gh"), _col(d, "Z")
    dni_r = _dirint_dni(ghi, d, por_minuto)
    dni_cs = _dirint_dni(_col(d, "ghi_clear"), d, por_minuto)
    with np.errstate(invalid="ignore", divide="ignore"):
        dni = np.where(~np.isfinite(dni_cs) | (dni_cs <= 0), 0.0, _col(d, "dni_clear") * dni_r / dni_cs)
        dni = np.where(~np.isnan(dni) & (dni < 0), 0.0, dni)
    dni = _malo(Z, ghi, dni)
    return _kd_desde_dni(ghi, dni, Z, piso_cero=True)


# --------------------------------------------------------------- orchestration
def validar_kd(kd):
    kd = np.asarray(kd, dtype=float).copy()
    kd[~np.isfinite(kd)] = np.nan
    with np.errstate(invalid="ignore"):
        kd[(kd < 0) | (kd > 1)] = np.nan
    return kd


def separar(apilado, kgc, tp, modo="legado_v7"):
    """legado_v7: `apilado` = table of the 5 surfaces (stage 2 repeated per
    surface, in order), to reproduce the DIRINT edge effect.
    produccion: a single series (one row per minute), neighbours per minute (D10).
    Returns a copy with Kd_<model> and Kd_engerer2h."""
    pm = modo != "legado_v7"
    d = apilado.copy()
    fuera = ~d["mask_solar"].astype(bool).to_numpy()
    d.loc[fuera, ["kt", "ktp", "psi"]] = np.nan

    def guardar(nombre, kd):
        kd = validar_kd(kd)
        kd[fuera] = np.nan
        d["Kd_" + nombre] = kd

    guardar("BRL", brl(d))
    guardar("engerer2", engerer2(d))
    guardar("starke1", starke1(d))
    guardar("starke3", starke3(d, kgc))
    guardar("DIRINDEX", dirindex(d, pm))
    guardar("Paulescu1", paulescu1(d))
    hora = pd.DatetimeIndex(d["Tm_utc"]).tz_convert("UTC").floor("h")
    d["Kd_engerer2h"] = d.groupby([d["LUGAR"].to_numpy(), hora])["Kd_engerer2"].transform("mean").to_numpy()
    guardar("yang4", yang4(d))
    guardar("yang5", yang5(d, tp))
    guardar("DISC", disc(d))
    guardar("DIRINT", dirint(d, pm))
    return d


def limite_rayleigh(Z, elevacion):
    """Long & Shi (2008) / QCRad, with pressure estimated from elevation."""
    Z = np.asarray(Z, dtype=float)
    mu0 = np.cos(np.radians(Z))
    mu0 = np.where(Z > 90, 0.0, mu0)
    P = 1013 * (1 - elevacion / 44300) ** 5.256
    return (209.3 * mu0 - 708.3 * mu0 ** 2 + 1128.7 * mu0 ** 3 - 911.2 * mu0 ** 4
            + 287.85 * mu0 ** 5 + 0.046725 * mu0 * P)


MODOS_RAYLEIGH = ("invalidar", "recortar", "ninguno")


def dh_filtrada(kd, Gh, Z, cosZ, Ion, elevacion, modo_rayleigh="invalidar"):
    """Dh = clip(Kd*Gh, 0, Gh) with Rayleigh filter and BSRN bound (NA if it fails).

    modo_rayleigh:
      invalidar  Dh < RL - 1 -> NA (V7 and datasets v1/v2)
      recortar   Dh < RL - 1 -> Dh = min(RL, Gh) (projection onto the physical limit, dataset v3)
      ninguno    no Rayleigh test (trial)
    The violation condition is that of QCRad: Gh > 50, Dh/Gh < 0.8 and Dh < RL - 1."""
    if modo_rayleigh not in MODOS_RAYLEIGH:
        raise ValueError(f"modo_rayleigh must be one of {MODOS_RAYLEIGH}")
    Gh = np.asarray(Gh, float)
    with np.errstate(invalid="ignore"):
        Dh = np.minimum(np.maximum(np.asarray(kd, float) * Gh, 0), Gh)
        RL = limite_rayleigh(Z, elevacion)
        frac = Dh / np.maximum(Gh, 1e-6)
        viola = (Gh > 50) & (frac < 0.8) & (Dh < (RL - 1))     # NA -> left untouched
        if modo_rayleigh == "invalidar":
            Dh = np.where(viola, np.nan, Dh)
        elif modo_rayleigh == "recortar":
            Dh = np.where(viola, np.minimum(RL, Gh), Dh)
        cz = np.maximum(np.asarray(cosZ, float), 1e-3)
        sup = 0.75 * np.asarray(Ion, float) * cz ** 1.2 + 30
        ok = np.isfinite(Dh) & (Dh >= -2) & (Dh <= sup)
    return np.where(ok, Dh, np.nan)
