"""
Parameters per PV technology: reference efficiency, temperature
coefficient (Evans model), associated mounting and surfaces where it applies.

Replica of `tecnologias_pv` in ChainPV_facadeV4.R (lines ~2581-2622).

IMPORTANT (traceability criterion, section 6 of the work plan):
every numerical value must have its `source_eta` / `source_beta`. If the
value is provisional (inherited from R, not checked against the literature or
a datasheet), the field says "PENDIENTE" explicitly instead of
being omitted.

Status (2 Oct 2026): the four technologies have a
source. thin_film = CdTe PV glass for BIPV (Polysolar PS-CT-72):
eta_ref changed from 0.14 to 0.10; beta did not change. Since eta_ref is a constant
factor of P, the relative metrics (rMAE, dE %, rankings) do not change.
"""

TECHNOLOGIES = {
    "si_mono": {
        "eta_ref": 0.20,
        "beta": 0.0041,
        "mounting": "rack_techo",
        "surfaces": ["optima_norte"],
        "spectral_module_type": "monosi",
        "source_eta": "Valor representativo de mono-Si (Skoplaki & "
                       "Palyvos, 2009, revisión); sin módulo comercial "
                       "concreto. Ver referencias_v2.bib "
                       "(skoplaki2009review).",
        "source_beta": "Valor representativo de mono-Si (Skoplaki & "
                        "Palyvos, 2009, revisión). Ver referencias_v2.bib "
                        "(skoplaki2009review).",
        "source_spectral": "Caballero et al. (2018), coeficiente "
                            "'monosi' directo -- ver referencias.bib "
                            "(caballero2018spectral).",
    },
    "tandem_si_perovskita": {
        "eta_ref": 0.250,
        "beta": 0.0021,
        "mounting": "rack_techo",
        "surfaces": ["optima_norte"],
        "spectral_module_type": "monosi",
        "source_eta": "Oxford PV Centaur 2LT, datasheet de fabricante "
                       "(junio 2026): 540W, 25.0% eficiencia (bin "
                       "510-540W, 72 celdas). Ver referencias.bib "
                       "(oxfordpv2026centaur).",
        "source_beta": "Oxford PV Centaur 2LT, datasheet de fabricante: "
                        "coeficiente de temperatura Pmax = -0.21 ± 0.03 "
                        "%/°C. Ver referencias.bib (oxfordpv2026centaur).",
        "source_spectral": "PENDIENTE -- Caballero et al. (2018) no tiene "
                            "coeficiente para tándem (dispositivo de 2 "
                            "uniones apiladas). Se usa 'monosi' como "
                            "aproximación provisional (la subcelda de "
                            "silicio domina la absorción en el rojo/IR "
                            "cercano), a reemplazar si se consigue un "
                            "ajuste específico de tándem.",
    },
    "thin_film": {
        "eta_ref": 0.10,
        "beta": 0.0021,
        "mounting": "fachada_aislada",
        "surfaces": [
            "vertical_norte", "vertical_sur",
            "vertical_este", "vertical_oeste",
        ],
        "spectral_module_type": "cdte",
        "source_eta": "Polysolar PS-CT-72, vidrio FV de CdTe para BIPV "
                       "(hoja de datos del fabricante): 72 W en "
                       "1200 x 600 mm (0,72 m2), 10 % de transparencia "
                       "-> 100 W/m2, 10,0 %. Hasta el 2-oct-2026 era 0.14 "
                       "(provisional, sin fuente); los datasets v1-v6 "
                       "se generaron con 0.14: su P_thinfilm es la de "
                       "este valor multiplicada por 1.4 (factor "
                       "constante). Ver referencias_v2.bib "
                       "(polysolar_psct).",
        "source_beta": "Polysolar PS-CT, hoja de datos del fabricante: "
                        "coeficiente de temperatura de Pmpp = -0.21 %/K. "
                        "Ver referencias_v2.bib (polysolar_psct).",
        "source_spectral": "Caballero et al. (2018), coeficiente 'cdte' "
                            "-- ver referencias.bib. Si la tecnología de "
                            "capa delgada final es CIGS o a-Si en vez de "
                            "CdTe, Caballero también tiene coeficientes "
                            "'cigs' y 'asi' directos -- cambiar acá si "
                            "corresponde.",
    },
    "perovskite": {
        "eta_ref": 0.179,
        "beta": 0.0012,
        "mounting": "fachada_aislada",
        "surfaces": [
            "vertical_norte", "vertical_sur",
            "vertical_este", "vertical_oeste",
        ],
        "spectral_module_type": "perovskite",
        "source_eta": "Moot et al. (2021), ACS Energy Letters 6(5), "
                       "2038-2047: 17.9% -- eficiencia de módulo "
                       "(record NREL en el momento de publicación, no "
                       "una celda de laboratorio), usada por los "
                       "propios autores en su cálculo de energy yield. "
                       "LÍMITE: es un módulo de referencia bibliográfica, "
                       "no un datasheet comercial (a diferencia de "
                       "tandem_si_perovskita) -- la perovskita standalone "
                       "todavía no tiene producto comercial equivalente. "
                       "Ver referencias.bib (moot2021temperature).",
        "source_beta": "Moot et al. (2021): TPCE = -0.12 %/°C promedio "
                        "(arquitectura NiOx/triple cation), el mismo "
                        "valor que los autores usan en su propio cálculo "
                        "de energy yield -- no el 'campeón' de -0.08%/°C "
                        "(mejor caso puntual), para no sobreestimar. "
                        "LÍMITE: medido a nivel celda/mini-dispositivo de "
                        "laboratorio, no módulo comercial. Ver "
                        "referencias.bib (moot2021temperature).",
        "source_spectral": "Caballero et al. (2018), coeficiente "
                            "'perovskite' directo -- ver referencias.bib.",
    },
}