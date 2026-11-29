"""
Spectral correction -- model of Caballero et al. (2018), through
pvlib.spectrum.spectral_factor_caballero.

    Caballero, J.A., Fernández, E., Theristis, M., Almonacid, F.,
    Nofuentes, G. "Spectral Corrections Based on Air Mass, Aerosol
    Optical Depth and Precipitable Water for PV Performance Modeling."
    IEEE Journal of Photovoltaics 2018, 8(2), 552-558.
    doi:10.1109/jphotov.2017.2787019

Chosen instead of First Solar (AM+PW) because it DOES use AOD -- which we
already compute (Phase 4) -- and because it has a direct coefficient for
'perovskite', which First Solar does not offer.

KNOWN LIMITATION, documented on purpose (not hidden): the model asks for
`aod500` (aerosol optical depth specifically at 500 nm).
Our AOD (Kasten/Ineichen inversion of the Linke turbidity,
see ERA5_HR_PW_AOD.R) is BROADBAND, not spectrally resolved at a
single wavelength. The quantities are related but not
identical -- it is used anyway as the best approximation available with
our data, but any result that depends strongly on this factor
must report this caveat.

There is no Caballero coefficient for tandem devices (2 junctions) --
see config/technologies.py, field "source_spectral" of
tandem_si_perovskita, for the provisional approximation adopted.
"""

import pandas as pd
import pvlib

from config.technologies import TECHNOLOGIES


def spectral_modifier(data, technology_name, apply_spectral=False):
    """
    Multiplicative factor M on poa_global (M=1 -> no spectral
    correction, behaviour of Phases 1-3).

    Parameters
    ----------
    data : pandas.DataFrame
        Must have the columns "PW" (cm), "AM_abs" (dimensionless) and
        "AOD" (dimensionless, broadband -- see known limitation above)
        when apply_spectral=True. These columns already come computed
        from R (Phase 4) -- this function does not compute them, it only reads them.
    technology_name : str
        Key of config.technologies.TECHNOLOGIES.
    apply_spectral : bool
        If False (default), returns 1.0 for all rows.

    Returns
    -------
    pandas.Series aligned with `data.index`.
    """
    if not apply_spectral:
        return pd.Series(1.0, index=data.index)

    requeridas = {"PW", "AM_abs", "AOD"}
    faltantes = requeridas - set(data.columns)
    if faltantes:
        raise KeyError(
            f"Missing columns for the spectral model: {faltantes}. "
            f"Have the Phase 4 changes in R "
            f"(ERA5_HR_PW_AOD.R) and the updated inspect_csv_columns.py "
            f"been run?"
        )

    module_type = TECHNOLOGIES[technology_name].get("spectral_module_type")
    if module_type is None:
        raise KeyError(
            f"Technology '{technology_name}' has no "
            f"'spectral_module_type' defined in config/technologies.py"
        )

    factor = pvlib.spectrum.spectral_factor_caballero(
        precipitable_water=data["PW"],
        airmass_absolute=data["AM_abs"],
        aod500=data["AOD"],
        module_type=module_type,
    )

    return pd.Series(factor, index=data.index)