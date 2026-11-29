"""
Cell temperature: Sandia model (SAPM).

Instead of reimplementing the formula of King et al. (2004), the code calls
`pvlib.temperature.sapm_cell` directly, which already implements it and is
independently validated and cited. This is deliberate (see work
plan, §3, rule 1): it reduces own code to maintain and makes the result
more defensible as a comparison ("we use pvlib") than a
hand-made reimplementation.

Functional replica of `Tcell_SAPM()` + `validate_cell_temp_sapm()` in
ChainPV_facadeV4.R (lines ~1979-2108).
"""

import numpy as np
import pandas as pd
import pvlib


def cell_temperature(poa_global, temp_air, wind_speed, mounting_params):
    """
    Cell temperature (°C) through pvlib.temperature.sapm_cell.

    Parameters
    ----------
    poa_global, temp_air, wind_speed : array-like
        Effective irradiance on the array plane (W/m2), ambient
        temperature (°C) and wind speed (m/s).
    mounting_params : dict
        Must have the keys "a", "b", "deltaT" (see config/mounting.py).

    Returns
    -------
    pandas.Series : cell temperature without validation (may fall
        below temp_air in edge cases; see `validate_cell_temperature`).
    """
    return pvlib.temperature.sapm_cell(
        poa_global=poa_global,
        temp_air=temp_air,
        wind_speed=wind_speed,
        a=mounting_params["a"],
        b=mounting_params["b"],
        deltaT=mounting_params["deltaT"],
    )


def validate_cell_temperature(Tcell, temp_air, poa_global, poa_threshold=1.0):
    """
    Minimal physical checks, replica of `validate_cell_temp_sapm()` in R:

    1. No radiation (poa_global < poa_threshold) -> Tc = Ta.
    2. Tc cannot be lower than Ta.

    Unlike the old NOCT method, an upper limit (Ta+40, 85°C, etc.) is
    deliberately NOT clipped: high Tc values under certain
    conditions are valid information on the behaviour of the
    model, not an error to hide.
    """
    Tcell = pd.Series(Tcell).astype(float).reset_index(drop=True)
    temp_air = pd.Series(temp_air).astype(float).reset_index(drop=True)
    poa_global = pd.Series(poa_global).astype(float).reset_index(drop=True)

    result = Tcell.copy()

    no_rad_mask = poa_global.notna() & temp_air.notna() & (poa_global < poa_threshold)
    result[no_rad_mask] = temp_air[no_rad_mask]

    too_low_mask = result.notna() & temp_air.notna() & (result < temp_air)
    result[too_low_mask] = temp_air[too_low_mask]

    return result
