"""AC power per chain and technology (P_<sep>_<fam>_<tec>).

Uses the modules of the production stage that already exists in Python
(config/technologies.py, config/mounting.py, models/thermal.py,
models/efficiency.py): SAPM through pvlib, Tc validation and Evans.

Edge rules (replica of calcular_potencia_FV() of V7, l. 2032-2160):
  * Gc not finite or < 0 -> NA.
  * Valid if mask_solar & Gc > 0: P = Gc · η_Evans(Tc) · 0.95 (area 1 m²).
  * Gc == 0 or mask_solar false -> NA   ("legado_v7" mode).
  * Wind NA, not finite or < 0 -> 2 m/s.
In "produccion" mode, as in models/pv_chain.py, Gc == 0 gives P = 0
(no light, no power) instead of NA; the rest is the same.

No spectral correction: V7 (R) does not apply it. In production it is enabled with
`espectral=True` (Caballero et al., 2018, models/spectral.py).
"""

import numpy as np
import pandas as pd

from config.technologies import TECHNOLOGIES
from config.mounting import MOUNTING
from models import thermal, efficiency

# V7 (R) names -> keys of config/technologies.py
TEC_V7 = {"silicio": "si_mono", "tandem_si_perovskita": "tandem_si_perovskita",
          "pelicula": "thin_film", "perovskita": "perovskite"}
INVERSOR = 0.95

# The V7 output of BAR (batch_01, 24 Sep) was produced with the PREVIOUS
# tandem and perovskite parameters (those still default in procesar_main_minutes()).
# The current script and config/technologies.py use the new ones (Oxford PV Centaur;
# Moot et al., 2021). For the regression only:
PARAMETROS_SALIDA_V7_24SEP = {"tandem_si_perovskita": (0.27, 0.0025), "perovskite": (0.18, 0.0025)}
VIENTO_FALLBACK = 2.0


def potencia(gc, ta, viento, mask_solar, tecnologia, modo="produccion", factor_espectral=None,
             eta_beta=None, montaje=None, tc_fija=None):
    """montaje: MOUNTING key instead of that of the technology (T2); tc_fija: constant Tc in °C,
    e.g. 25 = thermal model OFF (T2). By default, production behaviour unchanged."""
    tec = dict(TECHNOLOGIES[tecnologia])
    if eta_beta is not None:
        tec["eta_ref"], tec["beta"] = eta_beta
    mnt = MOUNTING[montaje or tec["mounting"]]
    gc = np.asarray(gc, dtype=float)
    gc_l = np.where(np.isfinite(gc) & (gc >= 0), gc, np.nan)
    if factor_espectral is not None:
        gc_l = gc_l * np.asarray(factor_espectral, float)
    ws = np.asarray(viento, dtype=float)
    ws = np.where(np.isfinite(ws) & (ws >= 0), ws, VIENTO_FALLBACK)
    ta = np.asarray(ta, dtype=float)
    tc = np.asarray(thermal.cell_temperature(gc_l, ta, ws, mnt), dtype=float)
    tc = thermal.validate_cell_temperature(tc, ta, gc_l).to_numpy()
    if tc_fija is not None:
        tc = np.full_like(tc, float(tc_fija))
    eff = efficiency.evans_efficiency(tec["eta_ref"], tec["beta"], tc).to_numpy()
    eff = np.clip(eff, 0, 1)
    m = np.asarray(mask_solar, dtype=bool)
    with np.errstate(invalid="ignore"):
        valido = m & (gc_l > 0)
    p = np.where(valido, gc_l * eff * INVERSOR, np.nan)
    if modo == "produccion":
        with np.errstate(invalid="ignore"):
            p = np.where(m & (gc_l == 0), 0.0, p)
    return p
