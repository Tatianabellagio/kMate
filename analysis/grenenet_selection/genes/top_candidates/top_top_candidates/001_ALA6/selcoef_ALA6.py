#!/usr/bin/env python
"""ALA6's selection coefficients, by the showcase candidates' method and functions (selection_coef/run_selcoef.py), without touching that
run's shared tables: the minor allele's s per garden, from the seed mix to each plot's final generation, with plots resampled for the CI.
Writes selection_coef.{csv,png,pdf} in this folder. env: kmate. Run through run_ALA6.sbatch."""
import os, sys
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "selection_coef"))
import run_selcoef as R                                          # noqa: E402

FOLDER = os.path.basename(HERE)
R.TH.apply()
cfg = R.unit_cfg(FOLDER)
F, p0 = R.final_pools(cfg)
allele = R.G.freq_label(cfg)
T = pd.DataFrame([R.site_estimates(F, p0, int(s)) for s in sorted(F.site.unique())]).assign(folder=FOLDER, sym=cfg["sym"], unit=cfg["unit"], variant=cfg["label_short"], allele=allele, axis=cfg["axis"])
T["clim"] = T.site.map(R.CLIM[cfg["axis"]]); T["bio1"] = T.site.map(R.CLIM.bio1)
assert T.clim.notna().all() and len(T) == F.site.nunique() == 30
R._write_csv(T, f"{HERE}/selection_coef.csv")
fig, ax = R.plt.subplots(figsize=(4.2, 3.2))
R.plot_unit(ax, T, cfg["axis"], f"{cfg['sym']}  {cfg['label_short']}\n{allele}")
ax.set_ylabel("selection coefficient s per generation")
ax.legend(fontsize=6.5, frameon=False, loc="lower right")
for ext in ("png", "pdf"):
    R.lib.save_unlinked(fig, f"{HERE}/selection_coef.{ext}", dpi=200, bbox_inches="tight")
print(T.sort_values("s")[["site", "clim", "n_plots", "p0", "p_final", "s", "s_lo", "s_hi"]].round(3).to_string(index=False))
