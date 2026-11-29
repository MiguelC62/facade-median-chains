"""
Coefficients of the Sandia thermal model (SAPM) by mounting type.

Source: King, D.L., Boyson, W.E., Kratochvil, J.A. (2004),
"Photovoltaic Array Performance Model", SAND2004-3535, Sandia National
Laboratories.

Exact replica of `SAPM_coef` in ChainPV_facadeV4.R (lines ~2064-2072),
so that Python and R use literally the same numbers.

    Tm = poa_global * exp(a + b * wind_speed) + temp_air
    Tc = Tm + (poa_global / 1000) * deltaT
"""

MOUNTING = {
    "vidrio_vidrio_rack": {
        "a": -3.47,
        "b": -0.0594,
        "deltaT": 3,
        "source": "King, Boyson & Kratochvil (2004), SAND2004-3535, "
                  "Table 1 - vidrio/vidrio, rack abierto",
    },
    "vidrio_vidrio_techo": {
        "a": -2.98,
        "b": -0.0471,
        "deltaT": 1,
        "source": "King, Boyson & Kratochvil (2004), SAND2004-3535, "
                  "Table 1 - vidrio/vidrio, montaje en techo",
    },
    "rack_techo": {
        # = vidrio_polimero_rack in R. Used by si_mono and
        # tandem_si_perovskita on the optimal roof (same mounting that
        # the roof had with the old NOCT method).
        "a": -3.56,
        "b": -0.0750,
        "deltaT": 3,
        "source": "King, Boyson & Kratochvil (2004), SAND2004-3535, "
                  "Table 1 - vidrio/polímero, rack abierto",
    },
    "fachada_aislada": {
        # = vidrio_polimero_espalda_aislada in R. Used by thin_film and
        # perovskite on the 4 vertical surfaces: BIPV / flush with the
        # surface, no rear ventilation.
        "a": -2.81,
        "b": -0.0455,
        "deltaT": 0,
        "source": "King, Boyson & Kratochvil (2004), SAND2004-3535 - "
                  "vidrio/polímero, espalda aislada (BIPV, sin flujo de "
                  "aire trasero)",
    },
    "fachada_aislada_dtu": {
        # SAME a/b as fachada_aislada (still valid according to
        # King et al.) -- only deltaT changes, recalibrated with data
        # measured on a real BIPV façade, not with the default roof/rack
        # values that King et al. give as a generic reference.
        "a": -2.81,
        "b": -0.0455,
        "deltaT": 0.5,
        "source": "DTU (Kong et al./similar), estudio de validación de "
                  "SAPM en fachada BIPV vertical con configuración "
                  "aislada: deltaT recalibrado a partir de datos "
                  "medidos in situ (promedio 0.5°C vs. el 0°C default "
                  "de King et al. para esa configuración).",
    },
}