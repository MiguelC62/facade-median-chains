"""
Evans thermal efficiency model:

    eta(Tc) = eta_ref * (1 - beta * (Tc - 25))

Exact replica of `Evans()` in ChainPV_facadeV4.R (lines ~2112-2139),
clipped to [0, eta_ref].
"""

import numpy as np
import pandas as pd


def evans_efficiency(eta_ref, beta, Tcell):
    """
    Parameters
    ----------
    eta_ref : float
        Nominal efficiency of the technology (25°C).
    beta : float
        Temperature coefficient (fraction per °C, positive = loss with
        temperature, same convention as `coef_temp` in R).
    Tcell : array-like
        Validated cell temperature (°C).

    Returns
    -------
    pandas.Series
    """
    Tcell = pd.Series(Tcell).astype(float)
    eff = eta_ref * (1 - beta * (Tcell - 25))
    return eff.clip(lower=0.0, upper=eta_ref)
