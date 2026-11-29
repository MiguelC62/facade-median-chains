"""Geometry of the 5 surfaces and angle of incidence.

Replica of slope(), geometria_superficie() and calcular_geometria_superficie()
(ChainPV_facadeV7.R, l. 319-397). Azimuth: north = 0, east = 90, south = 180,
west = 270.
"""

import numpy as np

SUPERFICIES = ("optima_norte", "vertical_norte", "vertical_este",
               "vertical_sur", "vertical_oeste")

_AZIMUT = {"optima_norte": 0, "vertical_norte": 0, "vertical_este": 90,
           "vertical_sur": 180, "vertical_oeste": 270}


def inclinacion_optima(lat):
    """slope(lat) of V7 (polynomial fit in latitude)."""
    return 0.00002904 * abs(lat) ** 3 - 0.008437 * lat ** 2 + 1.074 * abs(lat) + 1.819


def geometria_superficie(superficie, lat):
    """(s, azimuth_superficie) in degrees."""
    if superficie not in _AZIMUT:
        raise ValueError(f"Unknown surface: {superficie}")
    s = inclinacion_optima(lat) if superficie == "optima_norte" else 90.0
    return s, _AZIMUT[superficie]


def incidencia(Z, azimut_sol, s, azimut_sup):
    """(theta in degrees, Rb). Rb = max(cos θ / cos Z, 0) if cos Z > 0; otherwise 0."""
    Z = np.radians(np.asarray(Z, dtype=float))
    As = np.radians(np.asarray(azimut_sol, dtype=float))
    b = np.radians(s)
    Ap = np.radians(azimut_sup)
    cos_t = np.cos(Z) * np.cos(b) + np.sin(Z) * np.sin(b) * np.cos(As - Ap)
    cos_t = np.clip(cos_t, -1, 1)
    theta = np.degrees(np.arccos(cos_t))
    cosZ = np.cos(Z)
    with np.errstate(divide="ignore", invalid="ignore"):
        Rb = np.where(cosZ > 0, np.maximum(cos_t / cosZ, 0), 0.0)
    return theta, Rb
