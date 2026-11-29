"""S figures with larger font and black text (author's request, 7 Nov 2026, comment in supplementary.tex).

Does not touch the drawing functions: before saving each figure it enlarges all text according to the figure width (so
that, printed at page width, it is ~7.5 pt or more) and turns grey text and marks black; white or
coloured text (e.g. figures inside the map cells) is left as it is.

    python scripts/figuras_suplementario_grandes_v1.py --resultados <BIPV-Project/03_Results> --etiqueta v7

Output: <resultados>/Paper/en/suplementario/ (the same S figures as figuras_suplementario_v1.py and figS_SLC_verificacion.png).
Does not regenerate tables.
"""
import argparse
import colorsys
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.figure as mfig    # noqa: E402
import matplotlib.colors as mcol    # noqa: E402
from matplotlib.text import Text    # noqa: E402

ANCHO_PAGINA, OBJETIVO, BASE = 6.3, 7.5, 9.0
_guardar = mfig.Figure.savefig


def _gris(c):
    r, g, b, _ = mcol.to_rgba(c)
    h, l, s = colorsys.rgb_to_hls(r, g, b)
    return s < 0.25 and l < 0.85


def _ajustar(fig):
    if getattr(fig, "_letra_ajustada", False):
        return
    w = fig.get_size_inches()[0]
    k = min(1.7, max(1.2, OBJETIVO * w / (BASE * ANCHO_PAGINA)))
    ticks = set()
    for ax in fig.axes:
        for eje, nombre in ((ax.xaxis, "x"), (ax.yaxis, "y")):
            for mayor in (True, False):
                tl = eje.get_ticklabels(minor=not mayor)
                ticks.update(tl)
                if tl:
                    ax.tick_params(axis=nombre, which="major" if mayor else "minor",
                                   labelsize=tl[0].get_fontsize() * k, colors="black", labelcolor="black")
    for t in fig.findobj(Text):
        if t in ticks or not t.get_text():
            continue
        ax = t.axes
        en_datos = ax is not None and t.get_transform() == ax.transData
        if en_datos and ax.images:          # figures inside the cells of a map
            kk = 1.0
        elif en_datos:
            kk = min(k, 1.15)
        else:
            kk = k
        t.set_fontsize(t.get_fontsize() * kk)
        if _gris(t.get_color()):
            t.set_color("black")
    # axis labels and titles that no longer fit once enlarged: shrunk until they fit
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    for ax in fig.axes:
        caja = ax.get_window_extent(r)
        for t, lado, lim in ((ax.yaxis.label, "height", caja.height * 1.02), (ax.xaxis.label, "width", caja.width * 1.1),
                             (ax.title, "width", caja.width * 1.05), (ax._left_title, "width", caja.width * 1.05)):
            if t.get_text():
                e = getattr(t.get_window_extent(r), lado)
                if e > lim:
                    t.set_fontsize(t.get_fontsize() * lim / e)
        if ax.images:                       # maps: column labels rotated so that they do not overlap
            for t in ax.get_xticklabels():
                t.set_rotation(30)
                t.set_ha("right")
    fig._letra_ajustada = True


def savefig(self, *a, **k):
    _ajustar(self)
    return _guardar(self, *a, **k)


mfig.Figure.savefig = savefig
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figuras_suplementario_v1 as fs   # noqa: E402
import figura_slc_v1 as fslc            # noqa: E402
import figuras_paper_v1 as fp           # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--resultados", required=True)
    ap.add_argument("--etiqueta", default="v7")
    a = ap.parse_args()
    out = os.path.join(a.resultados, "Paper", "en", "suplementario")
    fs.figuras(a.resultados, a.etiqueta, fp.T["en"], out)
    fs.figuras_extra(a.resultados, a.etiqueta, "en", fp.T["en"], out)
    slc = os.path.join(a.resultados, "SLC")   # outputs of verificacion_slc_v2.py (or the Zenodo verification_summary/SLC)
    if os.path.exists(os.path.join(slc, "SLC_N0_separacion.csv")):
        sys.argv = ["figura_slc_v1.py", "--entrada", slc, "--salida", os.path.join(out, "figS_SLC_verificacion.png")]
        fslc.main()
    else:
        print("no SLC results in", slc, "- Fig. S1 skipped (see figuras_slc_v2.py)")
    print("done", out)


if __name__ == "__main__":
    main()
