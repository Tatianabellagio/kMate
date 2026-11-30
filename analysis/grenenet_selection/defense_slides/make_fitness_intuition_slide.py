"""Chapter 3 defense slide, what ecotype relative fitness means: two ecotypes starting at the same frequency, one rising and
one falling over three generations, thin lines the replicate plots. A schematic with made-up curves, no data, so the y axis
has no numbers. Drawn after the allele trajectories of Chapter 2; green and brown match the alive and dead plant drawings.
    python defense_slides/make_fitness_intuition_slide.py     (env basic, seconds)
Output: defense_slides/purifying_selection/fitness_intuition_{1,2}.{svg,png}
  1 the two ecotypes; 2 adds the sign of their relative fitness
"""
import os
import sys

import numpy as np
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import slide_style as S  # noqa: E402

TOPIC = "purifying_selection"
UP, DOWN = "#3F9B49", "#8A6A3B"                             # the alive and the dead plant
GEN = np.arange(4)
START, END = 0.5, {UP: 0.78, DOWN: 0.2}
N_PLOTS = 8


def draw(step):
    fig = plt.figure(figsize=(7.2, 5.0))
    a = fig.add_axes([0.1, 0.17, 0.62, 0.76])
    rng = np.random.default_rng(4)
    for x_ in GEN:
        a.axvline(x_, color="0.9", lw=1.0, zorder=0)
    a.axhline(START, color="0.55", lw=1.2, ls=(0, (3, 2)), zorder=1)
    for col, name, sign in ((UP, "Ecotype 1", "fitness > 0"), (DOWN, "Ecotype 2", "fitness < 0")):
        mean = START + (END[col] - START) * (GEN / 3) ** 1.15
        for _ in range(N_PLOTS):
            noise = np.r_[0, np.cumsum(rng.normal(0, 0.016, 3))]
            a.plot(GEN, mean + noise, color=col, lw=1.1, alpha=0.35, zorder=2)
        a.plot(GEN, mean, color=col, lw=3.4, marker="o", ms=9, mec="white", mew=1.0, zorder=3)
        a.text(3.14, mean[-1] + 0.035, name, color=col, fontsize=19, weight="bold", va="center", ha="left", clip_on=False)
        if step == 2:
            a.text(3.14, mean[-1] - 0.05, sign, color=col, fontsize=17, va="center", ha="left", clip_on=False)
    a.set_xlim(-0.15, 3.05); a.set_ylim(0, 1)
    a.set_xticks(GEN); a.set_yticks([])
    a.tick_params(axis="x", labelsize=16, length=0, pad=6)
    for sp in ("left", "bottom"):
        a.spines[sp].set_visible(False)
    a.set_xlabel("Generations", fontsize=19, labelpad=8)
    a.set_ylabel("Ecotype frequency", fontsize=19, labelpad=8)
    S.save(fig, TOPIC, f"fitness_intuition_{step}")


if __name__ == "__main__":
    for s_ in (1, 2):
        draw(s_)
