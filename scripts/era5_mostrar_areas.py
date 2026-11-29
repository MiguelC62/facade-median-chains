"""
Step 1 of the manual workflow: prints, for each regional group of
stations, the box [north, west, south, east] and the list of years to
type in the CDS web form (https://cds.climate.copernicus.eu/
-> "ERA5 hourly data on single levels from 1940 to present").

Fill in GRUPOS below with the 10 real stations, grouped by
geographic proximity (3-4 groups, not 10).

Usage:
    python scripts/era5_mostrar_areas.py
"""

# ------------------------------------------------------------------
# Fill in with the 10 real stations (lat/lon from the "Listado de
# Estaciones Meteorológicas del SMN"), grouped by proximity.
# ------------------------------------------------------------------
# ------------------------------------------------------------------
# The 10 real stations (from parametros_estaciones_tp.csv), grouped
# by real geographic proximity -- not by a generic north/centre/south
# band. 4 groups, each with a compact box:
# ------------------------------------------------------------------
GRUPOS = {
    "noa": {
        # Jujuy/Tucumán -- lat span ~4.7°, lon span ~0.5° (very compact)
        "estaciones": {
            "LQ":  {"lat": -22.1038,   "lon": -65.60125,  "anios": ["2022", "2023"]},
            "TUC": {"lat": -26.83377, "lon": -65.1068,   "anios": ["2017", "2018"]},
        },
        "margen_grados": 0.3,
    },
    "centro_este": {
        # Córdoba/Buenos Aires -- lat span ~2.9°, lon span ~5.4°
        "estaciones": {
            "PIL":  {"lat": -31.6681,   "lon": -63.882,   "anios": ["2022", "2023"]},
            "BSAS": {"lat": -34.590171, "lon": -58.48368, "anios": ["2022", "2023"]},
        },
        "margen_grados": 0.3,
    },
    "cuyo_neuquen": {
        # Mendoza/Neuquén -- lat span ~6.1°, lon span ~0.7° (very compact)
        "estaciones": {
            "MDZ": {"lat": -32.894739, "lon": -68.872784, "anios": ["2023", "2024"]},
            "NQN": {"lat": -38.9516,   "lon": -68.1474,   "anios": ["2018", "2019"]},
        },
        "margen_grados": 0.3,
    },
    "patagonia": {
        # Bariloche a Ushuaia -- lat span ~13.7°, lon span ~3.7°
        "estaciones": {
            "BAR": {"lat": -41.14884,  "lon": -71.1628,   "anios": ["2018", "2019"]},
            "CR":  {"lat": -45.78784,  "lon": -67.468844, "anios": ["2022", "2023"]},
            "RGL": {"lat": -51.612078, "lon": -69.305858, "anios": ["2022", "2023"]},
            "USH": {"lat": -54.847713, "lon": -68.307876, "anios": ["2022", "2023"]},
        },
        "margen_grados": 0.3,
    },
}


def calcular_area_grupo(estaciones, margen_grados):
    lats = [e["lat"] for e in estaciones.values()]
    lons = [e["lon"] for e in estaciones.values()]
    return {
        "norte": max(lats) + margen_grados,
        "oeste": min(lons) - margen_grados,
        "sur": min(lats) - margen_grados,
        "este": max(lons) + margen_grados,
    }


def main():
    for nombre_grupo, grupo in GRUPOS.items():
        estaciones = grupo["estaciones"]
        area = calcular_area_grupo(estaciones, grupo["margen_grados"])
        anios_union = sorted({a for e in estaciones.values() for a in e["anios"]})

        print(f"\n{'=' * 60}")
        print(f"GROUP: {nombre_grupo}  (stations: {list(estaciones)})")
        print(f"{'=' * 60}")
        print("Geographical area (sub-region), paste as is in ALL the "
              "requests of this group:")
        print(f"  Norte: {area['norte']:.2f}")
        print(f"  Oeste: {area['oeste']:.2f}")
        print(f"  Sur:   {area['sur']:.2f}")
        print(f"  Este:  {area['este']:.2f}")
        print("Variables (always the same): 2m temperature, "
              "2m dewpoint temperature")
        print(f"\nONE REQUEST PER YEAR (do not combine years -- CDS rejects large "
              f"NetCDF requests with 'Request too large. Cost X over Y limit'):")
        for anio in anios_union:
            print(f"  · Year {anio}, all months/days/hours -> save as "
                  f"data/era5_raw/era5_grupo_{nombre_grupo}_{anio}.nc")
        print(f"\nIf ANY single year also gives 'Request too large': "
              f"split it into 2 half-years (same year, months 01-06 and 07-12) and "
              f"save as "
              f"era5_grupo_{nombre_grupo}_<year>_S1.nc / _S2.nc "
              f"-- era5_procesar_descargas.py already looks for and combines those "
              f"two if the full-year file does not exist.")


if __name__ == "__main__":
    main()
