"""bipv_chain: Python port of ChainPV_facadeV7.R (Phase 1, BIPV_chain).

Conventions (decisions D0-D9):
  * Internal time always in UTC (column `Tm_utc`).
  * `modo="produccion"` applies the agreed corrections.
  * `modo="legado_v7"` reproduces V7 as it is (including its errors) and is only
    used in the regression test, to show code equivalence.
"""

MODOS = ("produccion", "legado_v7")


def validar_modo(modo):
    if modo not in MODOS:
        raise ValueError(f"modo must be one of {MODOS}, not {modo!r}")
    return modo
