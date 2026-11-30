"""Paper figure style: the shared look for everything exported to paper_figures/.

The rules this encodes are written out in paper_figures/CONVENTIONS.md. It builds on
genes/convergence/plot_theme.py (white panel, grey grid, no frame, no bold, the green
family) and fixes what the paper needs on top: page widths, one font and one set of
font sizes at final print size, panel letters, and how files are written.

Usage, inside the notebook's paper-figure cell:

    import paper_style as PS
    with PS.style():
        fig, axes = plt.subplots(1, 2, figsize=(PS.FULL_W, 2.6))
        ...
        PS.panel(axes[0], 'A'); PS.panel(axes[1], 'B')
        PS.save(fig, 'truvari_event_collapse_sensitivity', 'truvari_event_collapse')

`style()` is a context manager, so the notebook's own exploratory plots keep the
working theme.
"""
from __future__ import annotations
import contextlib
import os
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt

G = "/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection"
sys.path.insert(0, f"{G}/genes/convergence")
import plot_theme as TH  # noqa: E402

OUT = f"{G}/notebooks/paper_figures"

# -- page geometry (inches), from paper_figures/paper_measures.pdf ---------------------------
MM = 1 / 25.4
FULL_W = 174 * MM   # full page width (2 columns), 174 mm
HALF_W = 86 * MM    # half page width (1 column), 86 mm
MAX_H = 261 * MM    # 3/2 x 174 mm: about a full page, the practical ceiling

# -- type, at final print size (pt) ---------------------------------------------------------
FONT = ["Helvetica", "Nimbus Sans", "Arial", "DejaVu Sans"]   # PDF: Helvetica by name (core font, not embedded); PNG: Nimbus Sans
SIZE = 7         # every text: axis labels, ticks, legends, in-panel text (smaller only exceptionally)
TICK = 7
LEGEND = 7
LETTER = 8       # panel letters, bold

# -- marks ----------------------------------------------------------------------------------
LW = 1.0         # lines to highlight (data)
THIN = 0.5       # lines to de-emphasise; the only other width allowed
MS = 3.5         # markers on lines
REF_LW = THIN    # reference lines (dotted / dashed)


def rc() -> dict:
    """The full rcParams set: the working theme, rescaled to print size."""
    with mpl.rc_context():
        TH.apply(SIZE)
        base = {k: mpl.rcParams[k] for k in mpl.rcParams if not k.startswith("backend")}
    base.update({
        "font.family": "sans-serif", "font.sans-serif": FONT,
        "font.size": SIZE, "axes.labelsize": SIZE,
        "xtick.labelsize": TICK, "ytick.labelsize": TICK,
        "legend.fontsize": LEGEND, "legend.title_fontsize": LEGEND,
        "lines.linewidth": LW, "lines.markersize": MS,
        "grid.linewidth": THIN, "axes.linewidth": THIN, "patch.linewidth": THIN,
        "lines.markeredgewidth": THIN,
        "mathtext.fontset": "custom", "mathtext.rm": FONT[0], "mathtext.it": f"{FONT[0]}:italic",   # p, r in italic
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.major.width": THIN, "ytick.major.width": THIN,
        "axes.labelpad": 3,
        "figure.dpi": 150,
        "pdf.fonttype": 42, "ps.fonttype": 42,
        # PDF text set in the PDF core font Helvetica (metrics from its AFM), not embedded: Illustrator uses the installed
        # Helvetica, no substituted-font highlighting. Core fonts carry WinAnsi only: no true minus (ticks use an en dash,
        # below) and no >=, <=; save() warns about any such character.
        "pdf.use14corefonts": True, "axes.unicode_minus": False,
        "savefig.dpi": 300,
    })
    return base


@contextlib.contextmanager
def style():
    import matplotlib.ticker as mticker
    old = mticker.Formatter.__dict__["fix_minus"]          # the raw attribute (a staticmethod), so restoring keeps it one
    mticker.Formatter.fix_minus = staticmethod(lambda s: s.replace("-", "\u2013"))   # minus on ticks: en dash (WinAnsi)
    try:
        with mpl.rc_context(rc()):
            yield
    finally:
        mticker.Formatter.fix_minus = old


def check_text(fig) -> list:
    """Text the Helvetica core font cannot show (outside WinAnsi / cp1252); drawn as '?' in the PDF."""
    bad = []
    for t in fig.findobj(mpl.text.Text):
        s = t.get_text()
        try: s.encode("cp1252")
        except UnicodeEncodeError: bad.append(s)
    return sorted(set(bad))


def panel(ax, letter: str) -> None:
    """Panel letter, outside the top-left corner of the axes so it never sits on data."""
    ax.annotate(letter, (0, 1), xycoords="axes fraction", xytext=(-24, 6),
                textcoords="offset points", ha="left", va="bottom",
                fontsize=LETTER, fontweight="bold", color="black", annotation_clip=False)


def letter(fig, x_in: float, y_in: float, L: str) -> None:
    """Panel letter at (x, y) inches from the figure's top-left corner (assembled multi-row figures)."""
    W, H = fig.get_size_inches()
    fig.text(x_in / W, 1 - y_in / H, L, fontsize=LETTER, fontweight="bold", color="black", ha="left", va="top")


def save(fig, folder: str, name: str, tight: bool = True) -> None:
    """Write <OUT>/<folder>/<name>.pdf and .png (300 dpi). tight=False keeps the exact figure size (assembled
    page-width figures, laid out in inches)."""
    d = f"{OUT}/{folder}"
    os.makedirs(d, exist_ok=True)
    fig.canvas.draw()
    bad = check_text(fig)
    if bad: print(f"WARNING {folder}/{name}: not in Helvetica's WinAnsi set (shows as '?' in the PDF): {bad}")
    for ext in ("pdf", "png"):
        if tight: fig.savefig(f"{d}/{name}.{ext}", bbox_inches="tight", pad_inches=0.02)
        else: fig.savefig(f"{d}/{name}.{ext}")
