"""Solar position, extraterrestrial irradiance, air mass and clear sky.

Replica of `solsep()` (ChainPV_facadeV7.R, l. 204-315) and of the functions
of the R package `insol` 1.2.2 that it uses (JD, sunvector, hourangle, declination,
eqtime, sunpos), transcribed from its source code.

Differences by mode (D1):
  * AST, "legado_v7": V7 computes the equation of time (Lamm, 1981) with
    sweep(angle, 2, coef, "*"), i.e. it multiplies the coefficients by the
    ANGLE instead of by its cosine/sine. The result is a straight line
    (~ -0.59 min per day of year, down to -3.6 h in December). It also applies
    the time-zone correction tz = -3 to times that are already UTC (+3 h). With the
    V7 date reading (local digits taken as UTC) that +3 h compensates
    by chance; the equation-of-time error does not.
  * AST, "produccion": AST = UTC time + lon/15 + EoT (Lamm with cos/sin).

Everything else is identical in both modes.
"""

import numpy as np
import pandas as pd

from .. import validar_modo

CONSTANTE_SOLAR = 1366.1
RHO_V7 = 0.2

# Lamm (1981), Solar Energy 26, 465: rows (i, a_i, b_i); EoT in hours.
_LAMM = np.array([
    [0, 0.00020870, 0.0],
    [1, 0.0092869, -0.12229],
    [2, -0.052258, -0.15698],
    [3, -0.0013077, -0.0051602],
    [4, -0.0021867, -0.0029823],
    [5, -0.00015100, -0.00023463],
])


# ---------------------------------------------------------------- insol 1.2.2
def jd(tm_utc):
    """insol::JD: Julian day from a UTC DatetimeIndex."""
    seg = pd.DatetimeIndex(tm_utc).as_unit("ns").asi8 / 1e9
    return seg / 86400.0 + 2440587.5


def _eqtime_insol(j):
    jdc = (j - 2451545.0) / 36525.0
    sec = 21.448 - jdc * (46.8150 + jdc * (0.00059 - jdc * 0.001813))
    e0 = 23.0 + (26.0 + sec / 60.0) / 60.0
    ecc = 0.016708634 - jdc * (0.000042037 + 0.0000001267 * jdc)
    oblcorr = e0 + 0.00256 * np.cos(np.radians(125.04 - 1934.136 * jdc))
    y = np.tan(np.radians(oblcorr) / 2) ** 2
    l0 = 280.46646 + jdc * (36000.76983 + jdc * 0.0003032)
    l0 = np.mod(l0 - 360 * np.floor_divide(l0, 360), 360)
    rl0 = np.radians(l0)
    gmas = np.radians(357.52911 + jdc * (35999.05029 - 0.0001537 * jdc))
    eq = (y * np.sin(2 * rl0) - 2.0 * ecc * np.sin(gmas)
          + 4.0 * ecc * y * np.sin(gmas) * np.cos(2 * rl0)
          - 0.5 * y ** 2 * np.sin(4 * rl0) - 1.25 * ecc ** 2 * np.sin(2 * gmas))
    return np.degrees(eq) * 4


def _declinacion_insol(j):
    T = (j - 2451545) / 36525.0
    eps = ((23 + 26 / 60.0 + 21.448 / 3600.0) - (46.8150 / 3600.0) * T
           - (0.00059 / 3600.0) * T ** 2 + (0.001813 / 3600.0) * T ** 3)
    L0 = 280.46645 + 36000.76983 * T + 0.0003032 * T ** 2
    M = 357.52910 + 35999.05030 * T - 0.0001559 * T ** 2 - 0.00000048 * T ** 3
    C = ((1.914600 - 0.004817 * T - 0.000014 * T ** 2) * np.sin(np.radians(M))
         + (0.019993 - 0.000101 * T) * np.sin(2 * np.radians(M))
         + 0.000290 * np.sin(3 * np.radians(M)))
    Omega = 125.04452 - 1934.136261 * T + 0.0020708 * T ** 2 + T ** 3 / 450000
    lam = L0 + C - 0.00569 - 0.00478 * np.sin(np.radians(Omega))
    return np.degrees(np.arcsin(np.sin(np.radians(eps)) * np.sin(np.radians(lam))))


def _angulo_horario_insol(j, lon, huso=0):
    hora = np.mod((j - np.floor(j)) * 24 + 12, 24)
    dlon = (lon - huso * 15) * 24.0 / 360.0
    return np.pi * (((hora + dlon + _eqtime_insol(j) / 60) / 12.0) - 1.0)


def posicion_solar_insol(j, lat, lon):
    """insol::sunvector(jd, lat, lon, 0) + insol::sunpos(): (azimuth, zenith) in degrees.

    Azimuth: north = 0, east = 90 (clockwise). No refraction, centre of the disc.
    """
    w = _angulo_horario_insol(j, lon, 0)
    d = np.radians(_declinacion_insol(j))
    la = np.radians(lat)
    svx = -np.sin(w) * np.cos(d)
    svy = np.sin(la) * np.cos(w) * np.cos(d) - np.cos(la) * np.sin(d)
    svz = np.cos(la) * np.cos(w) * np.cos(d) + np.sin(la) * np.sin(d)
    azimut = np.degrees(np.pi - np.arctan2(svx, svy))
    cenit = np.degrees(np.arccos(svz))
    return azimut, cenit


# ---------------------------------------------------------- equation of time
def ecuacion_tiempo_lamm(dn, modo="produccion"):
    """Lamm (1981) EoT in minutes. dn = day of year (0 = 1 January 00:00 UTC)."""
    ang = 2 * np.pi * np.outer(dn, _LAMM[:, 0]) / 365.25
    if modo == "legado_v7":
        termino = ang * _LAMM[:, 1] + ang * _LAMM[:, 2]      # V7 error
    else:
        termino = np.cos(ang) * _LAMM[:, 1] + np.sin(ang) * _LAMM[:, 2]
    return termino.sum(axis=1) * 60


# ------------------------------------------------------------------- solsep()
def solsep(tm_utc, lat, lon, TL, alt, modo="produccion", huso_v7=-3):
    """Replica of solsep(). Returns a DataFrame with the V7 columns.

    tm_utc : tz-aware DatetimeIndex in UTC (see tiempo.parsear_fecha_smn).
    TL     : Linke turbidity per row (array) or scalar.
    alt    : station elevation (m).
    """
    validar_modo(modo)
    tm = pd.DatetimeIndex(tm_utc)
    if tm.tz is None:
        raise ValueError("tm_utc must be tz-aware (UTC).")
    tm = tm.tz_convert("UTC")
    n = len(tm)
    TL = np.broadcast_to(np.asarray(TL, dtype=float), (n,)).astype(float)

    j = jd(tm)
    azi, zen = posicion_solar_insol(j, lat, lon)

    hh = tm.hour.to_numpy()
    mm = tm.minute.to_numpy()
    dn = (tm.dayofyear.to_numpy() - 1) + (hh + mm / 60) / 24

    gamma = 2 * np.pi * dn / 365
    re = (1.000110 + 0.034221 * np.cos(gamma) + 0.001280 * np.sin(gamma)
          + 0.000719 * np.cos(2 * gamma) + 0.000077 * np.sin(2 * gamma))
    Ion = CONSTANTE_SOLAR * re
    cosz = np.maximum(np.cos(np.radians(zen)), 0.1)
    Ioh = Ion * cosz

    eot = ecuacion_tiempo_lamm(dn, modo)
    if modo == "legado_v7":
        corr = 4 * (lon - huso_v7 * 15)
    else:
        corr = 4 * lon
    AST = np.mod(((hh * 60 + mm) + eot + corr) / 60, 24)

    daytime = zen < 87.5

    with np.errstate(invalid="ignore"):
        AM = 1 / (cosz + 0.50572 * (96.07995 - zen) ** (-1.6364))
    presion = 101325 * (1 - 2.25577e-5 * alt) ** 5.25588
    AM_abs = AM * presion / 101325
    AM = np.where(zen >= 90, np.nan, AM)

    fh1 = np.exp(-alt / 8000)
    fh2 = np.exp(-alt / 1250)
    cg1 = 0.0000509 * alt + 0.868
    cg2 = 0.0000392 * alt + 0.0387

    Ics = cg1 * Ion * cosz * np.exp(-cg2 * AM_abs * (fh1 + fh2 * (TL - 1)))
    ghi_clear = np.maximum(Ics, 0)            # clip(Ics, lo = 0), before modifying Ics
    sin_am = (cosz <= 0) | np.isnan(AM)
    Ics = np.where(sin_am, 0.0, Ics)
    Ics = np.minimum(np.maximum(Ics, 0), Ioh)

    b = 0.664 + 0.163 / fh1
    BncI = b * Ion * np.exp(-0.09 * AM_abs * (TL - 1))
    BncI2 = ghi_clear * (1 - (0.1 - 0.2 * np.exp(-TL)) / (0.1 + 0.882 / fh1)) / np.maximum(cosz, 1e-6)
    BncI2 = np.maximum(BncI2, 0)

    Icsd = BncI * cosz
    Icsd = np.where(sin_am, 0.0, Icsd)

    dni_clear = np.maximum(np.minimum(BncI, BncI2), 0)
    ghi_clear = np.where(daytime, ghi_clear, 0.0)
    dni_clear = np.where(daytime, dni_clear, 0.0)

    return pd.DataFrame({
        "rho": RHO_V7, "azimuth": azi, "Z": zen, "Ion": Ion, "Ioh": Ioh,
        "Ics": Ics, "Icsd": Icsd, "AST": AST, "AM": AM, "AM_abs": AM_abs,
        "ghi_clear": ghi_clear, "dni_clear": dni_clear,
    })


def mascara_solar(Z, Ioh):
    """mask_solar of generar_archivo_datos(): Z < 85, Ioh > 20, cosZ > 0.10."""
    Z = np.asarray(Z, dtype=float)
    cosZ = np.cos(np.pi / 180 * Z)
    return (Z < 85) & (np.asarray(Ioh) > 20) & (cosZ > 0.10), cosZ
