"""Runs a figure script with every savefig forced to a given dpi (9 Dec 2026).

The submitted Figs. 1, 3, 4, 5 and 7 were made this way at 400 dpi, so that they reach >= 500 dpi at the published
width of 190 mm (Elsevier artwork guide: colour figures with lines and text). Data, layout and fonts are those of the
called script; only the pixel count changes.

    python scripts/figuras_envio_dpi.py 400 scripts/<figure script>.py <its arguments>
"""
import os
import runpy
import sys

D = float(sys.argv[1])
script = sys.argv[2]
sys.argv = [script] + sys.argv[3:]

import matplotlib  # noqa: E402
matplotlib.use("Agg")
from matplotlib.figure import Figure  # noqa: E402

_savefig = Figure.savefig


def _savefig_dpi(self, *a, **k):
    k["dpi"] = D
    return _savefig(self, *a, **k)


Figure.savefig = _savefig_dpi
sys.path.insert(0, os.path.dirname(os.path.abspath(script)))
runpy.run_path(script, run_name="__main__")
