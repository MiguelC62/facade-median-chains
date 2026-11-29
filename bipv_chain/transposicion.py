"""Transposition to the plane (6 families) and Martin & Ruiz (2001) IAM.

Replica of Transposicion_core() (ChainPV_facadeV7.R, l. 2657-2804) and of
Muneer2, Perez3 (+load.Perez.par), PerezDriesse, HDKR_Rd, Bugler_Rd,
IAM_MR, IAM_dif, IAM_ref, calcular_Dc_seguro.

For each separation model and family:
    Bh  = max(Gh - Dh, 0)
    DNI = min(Bh / max(cosZ, 1e-3), Ion), >= 0
    Ic  = max(DNI * max(cos θ, 0), 0)
    Dc  = Rd * Dh   (0 if Dh == 0)
    Dg  = Gh * 0.5 * rho * (1 - cos s)
    GTI = Ic + Dc + Dg                         (without IAM)
    Gc  = IAM(θ)·Ic + IAM_d(s)·Dc + IAM_r(s)·Dg (with IAM)

V7 particularities that are reproduced:
  * Classic Perez: in V7 epsilon >= 12 falls in no bin -> Rd = NA ->
    Gc NA (unless Dh = 0). D12: `perez_tope_12=True` reproduces it (regression);
    in production (False) epsilon >= 6.2 goes to bin 8, as in Perez (1990) and pvlib.
  * Muneer uses ktp, which is NA where mask_solar is false.
  * Perez–Driesse computes its own air mass (Kasten–Young) from Z.
  * Air mass in the Perez Delta: the current ChainPV_facadeV7.R uses
    Delta = Dh·AM/Ion (correction of 25 Sep). The V7 output of BAR
    (batch_01, 24 Sep) was produced BEFORE that correction, with Delta = Dh/Ion.
    `perez_con_masa_aire=False` reproduces that output (regression only).
"""

import numpy as np
from scipy.interpolate import BSpline

FAMILIAS = ("muneer", "perez", "perezd", "hdkr", "bugler", "lj")
AR_MR = 0.16


# ------------------------------------------------------------------------- IAM
def iam_mr(theta_deg, ar=AR_MR):
    c = np.cos(np.radians(np.asarray(theta_deg, dtype=float)))
    cs = np.maximum(c, 1e-6)
    iam = (1 - np.exp(-cs / ar)) / (1 - np.exp(-1 / ar))
    return np.where(c <= 0, 0.0, iam)


def iam_difusa(s_deg, ar=AR_MR):
    return iam_mr(59.7 - 0.1388 * s_deg + 0.001497 * s_deg ** 2, ar)


def iam_suelo(s_deg, ar=AR_MR):
    return iam_mr(90 - 0.5788 * s_deg + 0.002693 * s_deg ** 2, ar)


# --------------------------------------------------------------------- models
def rd_muneer(Gh, Dh, Ioh, ktp, Rb, s_deg, Z, azimut, azimut_sup):
    s = np.radians(s_deg)
    alfa = np.radians(90 - Z)
    Rd = np.full(len(Gh), np.nan)
    ok = np.isfinite(Gh) & np.isfinite(Dh) & np.isfinite(Ioh) & np.isfinite(ktp) & np.isfinite(Rb) & np.isfinite(s)
    AI = np.clip((Gh - Dh) / np.maximum(0.1, Ioh), 0, 1)
    steven = np.sin(s) - s * np.cos(s) - np.pi * np.sin(s / 2) ** 2
    iso = np.cos(s / 2) ** 2
    anis = (0.04 - 0.82 * AI - 2.0260 * AI ** 2) * steven
    with np.errstate(invalid="ignore"):
        c1 = ok & (ktp < 0.3)
        c2 = ok & (ktp >= 0.3)
        c3 = c2 & (np.abs(alfa) < 0.1)
    Rd[c1] = (iso + 0.25227 * steven)[c1] if np.ndim(s) else iso + 0.25227 * steven
    v2 = AI * Rb + (1 - AI) * (iso + anis)
    Rd[c2] = v2[c2]
    den = 0.1 - 0.008 * alfa
    den = np.where(np.abs(den) < 1e-6, 1e-6, den)
    dg = np.radians(azimut_sup - azimut)
    v3 = AI * (np.sin(s) * np.cos(dg) / den) + (1 - AI) * (iso + anis)
    Rd[c3] = v3[c3]
    return Rd


_PEREZ90 = np.array([
    [-0.008, 0.588, -0.062, -0.060, 0.072, -0.022],
    [0.130, 0.683, -0.151, -0.019, 0.066, -0.029],
    [0.330, 0.487, -0.221, 0.055, -0.064, -0.026],
    [0.568, 0.187, -0.295, 0.109, -0.152, -0.014],
    [0.873, -0.392, -0.362, 0.226, -0.462, 0.001],
    [1.133, -1.237, -0.412, 0.288, -0.823, 0.056],
    [1.060, -1.600, -0.359, 0.264, -1.127, 0.131],
    [0.678, -0.327, -0.250, 0.156, -1.377, 0.251]])
_EPS_BORDES = np.array([1, 1.065, 1.23, 1.5, 1.95, 2.8, 4.5, 6.2, 12])


def rd_perez(Dh, DNI, Z, AM, Ion, Rb, s_deg, con_masa_aire=True, tope_12=False):
    zr = np.radians(Z)
    with np.errstate(invalid="ignore", divide="ignore"):
        eps = ((Dh + DNI) / Dh + 1.041 * zr ** 3) / (1 + 1.041 * zr ** 3)
    eps = np.where(np.isfinite(eps), eps, np.nan)
    delta = (Dh * AM if con_masa_aire else Dh) / np.maximum(Ion, 1e-6)
    b = np.searchsorted(_EPS_BORDES, eps, side="right") - 1      # [lo, hi)
    if not tope_12:
        b = np.where(b > 7, 7, b)                                  # epsilon >= 6,2 -> bin 8
    en_bin = (b >= 0) & (b <= 7) & ~np.isnan(eps)
    P = np.full((len(Dh), 6), np.nan)
    P[en_bin] = _PEREZ90[b[en_bin]]
    F1 = np.maximum(P[:, 0] + delta * P[:, 1] + zr * P[:, 2], 0)   # pmax(NA,0) = NA
    F1 = np.where(np.isnan(P[:, 0] + delta * P[:, 1] + zr * P[:, 2]), np.nan, F1)
    F2 = P[:, 3] + delta * P[:, 4] + zr * P[:, 5]
    s = np.radians(s_deg)
    return (1 - F1) * 0.5 * (1 + np.cos(s)) + F1 * Rb + F2 * np.sin(s)


_DR_NUDOS = np.array([0, 0, 0, 0.061, 0.187, 0.333, 0.487, 0.643, 0.778, 0.839, 1, 1, 1])
_DR_COEF = np.array([
    [-0.053, +0.529, -0.028, -0.071, +0.061, -0.019],
    [-0.008, +0.588, -0.062, -0.060, +0.072, -0.022],
    [+0.131, +0.770, -0.167, -0.026, +0.106, -0.032],
    [+0.328, +0.471, -0.216, +0.069, -0.105, -0.028],
    [+0.557, +0.241, -0.300, +0.086, -0.085, -0.012],
    [+0.861, -0.323, -0.355, +0.240, -0.467, -0.008],
    [+1.212, -1.239, -0.444, +0.305, -0.797, +0.047],
    [+1.099, -1.847, -0.365, +0.275, -1.132, +0.124],
    [+0.544, +0.157, -0.213, +0.118, -1.455, +0.292],
    [+0.544, +0.157, -0.213, +0.118, -1.455, +0.292]])
_SPL = [BSpline(_DR_NUDOS, _DR_COEF[:, j], 2, extrapolate=True) for j in range(6)]


def _f_driesse(j, zeta):
    out = np.full(len(zeta), np.nan)
    ok = np.isfinite(zeta)
    out[ok] = _SPL[j](np.clip(zeta[ok], 0, 1))
    return out


def rd_perez_driesse(Dh, DNI, Z, Ion, theta, s_deg):
    zc = np.minimum(Z, 90)
    with np.errstate(invalid="ignore", divide="ignore"):
        am = 1 / (np.cos(np.radians(zc)) + 0.50572 * (96.07995 - zc) ** (-1.6364))
        am_max = 1 / (np.cos(np.radians(90)) + 0.50572 * (96.07995 - 90) ** (-1.6364))
        am = np.where(Z >= 90, am_max, am)
        delta = Dh / (Ion / am)
        zeta = DNI / (Dh + DNI)
        zeta = np.where(Dh == 0, 0.0, zeta)
        kt = 1.041 * np.radians(Z) ** 3
        zeta = zeta / (1 - kt * (zeta - 1))
    zr = np.radians(Z)
    F1 = _f_driesse(0, zeta) + _f_driesse(1, zeta) * delta + _f_driesse(2, zeta) * zr
    F2 = _f_driesse(3, zeta) + _f_driesse(4, zeta) * delta + _f_driesse(5, zeta) * zr
    F1 = np.minimum(np.maximum(F1, 0), 0.9)
    A = np.maximum(np.cos(np.radians(theta)), 0)
    B = np.maximum(np.cos(zr), np.cos(np.radians(85)))
    s = np.radians(s_deg)
    Rd = 0.5 * (1 - F1) * (1 + np.cos(s)) + F1 * A / B + F2 * np.sin(s)
    return np.maximum(Rd, 0)


def rd_hdkr(Gh, Dh, DNI, Bh, Ion, Rb, s_deg):
    with np.errstate(invalid="ignore", divide="ignore"):
        Ai = np.clip(DNI / np.maximum(Ion, 1e-6), 0, 1)
        Ai = np.where(np.isfinite(Ai), Ai, 0.0)
        f = np.sqrt(np.clip(Bh / np.maximum(Gh, 1e-6), 0, 1))
        f = np.where(np.isfinite(f), f, 0.0)
    s = np.radians(s_deg)
    Rd = Ai * Rb + (1 - Ai) * (1 + np.cos(s)) / 2 * (1 + f * np.sin(s / 2) ** 3)
    return np.where(np.isfinite(Rd), Rd, np.nan)


def rd_bugler(Dh, Bh, s_deg, Rb):
    s = np.radians(s_deg)
    with np.errstate(invalid="ignore", divide="ignore"):
        Rd = (1 + np.cos(s)) / 2 * (1 - 0.05 * Bh / Dh) + 0.05 * (Bh / Dh) * Rb
    return np.where(np.isfinite(Rd), Rd, np.nan)


def rd_lj(s_deg, n):
    return np.full(n, (1 + np.cos(np.radians(s_deg))) / 2) if np.ndim(s_deg) == 0 else (1 + np.cos(np.radians(s_deg))) / 2


# ------------------------------------------------------------------ orchestration
def transponer(d, Dh, familias=FAMILIAS, rho=None, perez_con_masa_aire=True, perez_tope_12=False):
    """d: stacked table with Gh, Z, cosZ, AM, Ion, Ioh, ktp, theta, Rb, s,
    azimuth, azimuth_superficie and rho (or scalar/array `rho`).
    Dh: filtered diffuse horizontal of a separation model.
    Returns {family: (GTI, Gc)}."""
    g = lambda c: d[c].to_numpy(dtype=float)
    Gh, Z, Ion, theta, Rb, s = g("Gh"), g("Z"), g("Ion"), g("theta"), g("Rb"), g("s")
    rho = g("rho") if rho is None else np.broadcast_to(np.asarray(rho, float), Gh.shape)
    cosZ = np.maximum(g("cosZ"), 1e-3)
    cos_t = np.maximum(np.cos(np.radians(theta)), 0)
    Dg = Gh * 0.5 * rho * (1 - np.cos(np.radians(s)))
    i_dir, i_d, i_r = iam_mr(theta), iam_difusa(s), iam_suelo(s)

    Dh = np.asarray(Dh, float)
    Bh = np.maximum(Gh - Dh, 0)
    Bh = np.where(np.isnan(Dh), np.nan, Bh)
    DNI = np.minimum(Bh / np.maximum(cosZ, 1e-6), Ion)
    DNI = np.where(~np.isnan(DNI) & (DNI < 0), 0.0, DNI)
    Ic = np.maximum(DNI * cos_t, 0)
    Ic = np.where(np.isnan(DNI), np.nan, Ic)

    rd = {
        "muneer": lambda: rd_muneer(Gh, Dh, g("Ioh"), g("ktp"), Rb, s, Z, g("azimuth"), g("azimuth_superficie")),
        "perez": lambda: rd_perez(Dh, DNI, Z, g("AM"), Ion, Rb, s, perez_con_masa_aire, perez_tope_12),
        "perezd": lambda: rd_perez_driesse(Dh, DNI, Z, Ion, theta, s),
        "hdkr": lambda: rd_hdkr(Gh, Dh, DNI, Bh, Ion, Rb, s),
        "bugler": lambda: rd_bugler(Dh, Bh, s, Rb),
        "lj": lambda: rd_lj(s, len(Gh)),
    }
    out = {}
    for fam in familias:
        Dc = rd[fam]() * Dh
        Dc = np.where(~np.isnan(Dh) & (Dh == 0), 0.0, Dc)
        out[fam] = (Ic + Dc + Dg, i_dir * Ic + i_d * Dc + i_r * Dg)
    return out
