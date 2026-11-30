"""Defense slide style for Chapter 3, matched to the Chapter 2 slide figures
(/global/scratch/users/tbellg/gea_grene-net/defense_slides/): 16:9 frames (13.33 x 7.5 in), Arial / Helvetica, black
axes, no grid, no titles (the slide carries the title; the top of every frame is left free for it), SVG with editable
text + PNG at 200 dpi. Builds are frames with an identical layout, so flipping between slides works as an animation.

Files go to defense_slides/<topic>/ and are pushed with push_to_drive.sh to the defense Drive folder
chapter 3/defense_figures/<topic>/.
"""
import logging
import os

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

HERE = os.path.dirname(os.path.abspath(__file__))
G = os.path.dirname(HERE)                                   # analysis/grenenet_selection
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)   # Arial absent on the cluster: PNG uses Nimbus Sans
plt.rcParams.update({"font.family": ["Arial", "Helvetica", "Nimbus Sans", "DejaVu Sans"], "svg.fonttype": "none",
                     "pdf.fonttype": 42, "axes.linewidth": 0.9, "axes.edgecolor": "black", "axes.grid": False,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "xtick.direction": "out", "ytick.direction": "out", "xtick.major.size": 4, "ytick.major.size": 4,
                     "xtick.major.width": 0.9, "ytick.major.width": 0.9, "xtick.labelsize": 13, "ytick.labelsize": 13,
                     "axes.labelsize": 16, "axes.labelcolor": "#222222", "xtick.color": "#222222",
                     "ytick.color": "#222222", "text.color": "#222222", "legend.frameon": False,
                     "savefig.transparent": True})
W, H = 13.33, 7.5
TXT, GRAY, LIGHT = "#222222", "#6f6f6f", "#c8c8c8"
CMAP = plt.cm.coolwarm                                      # garden temperature, as in Chapter 2
TNORM = Normalize(6, 22)                                    # garden mean annual temperature (°C): 6.0-21.6 over the 30 gardens


def frame():
    return plt.figure(figsize=(W, H))


def save(fig, topic, name):
    out = os.path.join(HERE, topic)
    os.makedirs(out, exist_ok=True)
    for ext in ("svg", "png"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), dpi=200)
    plt.close(fig)
    print(f"  {topic}/{name}")
