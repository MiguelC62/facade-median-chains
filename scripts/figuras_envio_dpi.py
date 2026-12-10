"""Runs a figure script with every savefig forced to a given dpi and, optionally, a minimum printed font size (9 Dec 2026).

The submitted Figs. 1, 3, 4, 5 and 7 were made this way at 400 dpi, so that they reach >= 500 dpi at the published
width of 190 mm (Elsevier artwork guide: colour figures with lines and text). With --min-pt, every text of the figure
that would print smaller than that size at a width of 190 mm is enlarged to it (Figs. 3, 5 and 7: --min-pt 7); the
other texts, the data and the layout rules are those of the called script. --keep-rotated-annotations leaves vertical
annotations at their size (the station codes of Fig. 7, which would overlap if enlarged).

    python scripts/figuras_envio_dpi.py 400 [--min-pt 7] [--keep-rotated-annotations] scripts/<figure script>.py <its arguments>
"""
import os
import runpy
import sys

D = float(sys.argv[1])
args = sys.argv[2:]
MIN_PT = None
SKIP_ROT = False
while args[0].startswith("--"):
    if args[0] == "--min-pt":
        MIN_PT = float(args[1]); args = args[2:]
    elif args[0] == "--keep-rotated-annotations":
        SKIP_ROT = True; args = args[1:]
    else:
        raise SystemExit("unknown option " + args[0])
script = args[0]
sys.argv = [script] + args[1:]
WIDTH_IN = 190 / 25.4

import matplotlib  # noqa: E402
matplotlib.use("Agg")
from matplotlib.figure import Figure  # noqa: E402
from matplotlib.text import Text  # noqa: E402

_savefig = Figure.savefig


def _savefig_dpi(self, *a, **k):
    k["dpi"] = D
    if MIN_PT:
        for _ in range(2):  # the layout can change the width once the texts grow
            self.canvas.draw()
            r = self.canvas.get_renderer()
            w = self.get_tightbbox(r).width if k.get("bbox_inches") == "tight" else self.get_figwidth()
            floor = MIN_PT * w / WIDTH_IN
            axis_labels = {id(ax.yaxis.label) for ax in self.axes} | {id(ax.xaxis.label) for ax in self.axes}
            for t in self.findobj(Text):
                if SKIP_ROT and t.get_rotation() % 180 == 90 and id(t) not in axis_labels:
                    continue
                if t.get_visible() and t.get_text().strip() and t.get_fontsize() < floor:
                    t.set_fontsize(floor)
    return _savefig(self, *a, **k)


Figure.savefig = _savefig_dpi
sys.path.insert(0, os.path.dirname(os.path.abspath(script)))
runpy.run_path(script, run_name="__main__")
