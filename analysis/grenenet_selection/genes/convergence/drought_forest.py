#!/usr/bin/env python
"""Drought response of a candidate's gene across published Arabidopsis drought RNA-seq -- one forest per gene.

Reads drought_meta.py's outputs (results/drought_meta.csv, results/drought_units.csv.gz; the VanBuren-lab compendium,
data/vanburen2024). One row per study unit (BioProject x tissue x Col-0 / other accessions): drought - control in
log2(TPM + 1) with its 95% CI, coloured by tissue; the random-effects pooled estimate (DerSimonian-Laird) at the
bottom. The pooled log2 fold change, its CI, BH q (over expressed genes), and the number of units where the gene is up
/ down at p < 0.05 are printed in the panel.

A gene gets a figure when it has a drought signal: expressed in the compendium (mean TPM 1 or more), pooled 95% CI
excluding 0, q < 0.05. Note that drought moves much of the transcriptome (more than half of the expressed genes reach
q < 0.05), so the size and the consistency of the change, not q, are what separate genes.

Usage: PY drought_forest.py [SYM ...]   (default: every folder in top_candidates/top_top_candidates)
Writes <candidate folder>/drought.{png,pdf,csv}. env: basic. Compute node, < 1 min.
"""
import os, sys, json, glob
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plot_theme as TH                                          # noqa: E402
from dapseq_binding import find_folder                           # noqa: E402

TH.apply()
RES = f"{HERE}/results"
TOPTOP = os.path.abspath(f"{HERE}/../top_candidates/top_top_candidates")
TISCOL = {"leaf": TH.TISSUE["leaf"], "root": TH.TISSUE["root"], "seedling": "#6A9E5A", "whole_plant": "#7A7A7A",
          "silique": "#B48EAD", "inflorescence": TH.TISSUE["flower"]}


def fmt(p):
    return "n.a." if not np.isfinite(p) else (f"{p:.2g}" if p >= 1e-3 else f"{p:.1e}")


def main(args):
    M = pd.read_csv(f"{RES}/drought_meta.csv").set_index("gene")
    U = pd.read_csv(f"{RES}/drought_units.csv.gz")
    folders = [find_folder(a) for a in args] or sorted(glob.glob(f"{TOPTOP}/*/"))
    for folder in folders:
        folder = folder.rstrip("/")
        c = json.load(open(f"{folder}/candidate.json")); g = c["gene"]
        if g not in M.index:
            print(f"  {c['sym']:<10} {g} not in the compendium"); continue
        m = M.loc[g]
        signal = bool(m.expressed) and (m.lo > 0 or m.hi < 0) and m.q < 0.05
        print(f"  {c['sym']:<10} {g} lfc {m.lfc:+.2f} [{m.lo:+.2f}, {m.hi:+.2f}] q {fmt(m.q)} up {m.n_up} down {m.n_down}"
              f" mean TPM {m.mean_tpm:.1f} -> {'figure' if signal else 'no drought signal'}")
        if not signal: continue
        d = U[U.gene == g].sort_values("d").reset_index(drop=True)
        if os.path.lexists(f"{folder}/drought.csv"): os.remove(f"{folder}/drought.csv")   # never in place (hard links)
        d.to_csv(f"{folder}/drought.csv", index=False)
        n = len(d)
        fig, a = plt.subplots(figsize=(5.2, 0.17 * n + 1.3))
        y = np.arange(n)
        for i, r in d.iterrows():
            col = TISCOL.get(str(r.tissue), "0.6")
            a.plot([r.d - 1.96 * r.se, r.d + 1.96 * r.se], [i, i], color=col, lw=1.0, alpha=0.8)
            a.scatter([r.d], [i], s=10 + 0.6 * (r.n_control + r.n_drought), color=col, edgecolor="white", lw=0.4, zorder=3,
                      marker="o" if r.p < 0.05 else "o", alpha=1 if r.p < 0.05 else 0.55)
        yp = n + 0.8
        a.fill([m.lo, m.lfc, m.hi, m.lfc], [yp, yp - 0.45, yp, yp + 0.45], color=TH.ACCENT, zorder=3)
        a.axvline(0, color="0.45", lw=0.8, ls=(0, (3, 2)))
        a.set_yticks(list(y) + [yp])
        a.set_yticklabels([f"{r.bioproject} · {('tissue n.a.' if str(r.tissue) == 'nan' else str(r.tissue).replace('_', ' '))} · {'Col-0' if r.ecotype == 'Col-0' else 'other'}"
                           f" ({r.n_control}/{r.n_drought})" for r in d.itertuples()] + ["pooled (random effects)"], fontsize=6.5)
        a.get_yticklabels()[-1].set_color(TH.ACCENT)
        a.set_ylim(yp + 0.9, -0.8)
        a.set_xlabel(f"{c['sym']} drought − control, log2(TPM + 1)")
        TH.grid_only(a, "x")
        TH.note(a, f"pooled {m.lfc:+.2f} [{m.lo:+.2f}, {m.hi:+.2f}], q = {fmt(m.q)}\n"
                   f"up in {int(m.n_up)}, down in {int(m.n_down)} of {n} studies (p < 0.05)".replace("-", "–"),
                x=1.0, y=1.06, ha="right", color=TH.LABEL)
        from matplotlib.lines import Line2D
        tis = [t for t in TISCOL if t in set(d.tissue.astype(str))]
        a.legend(handles=[Line2D([], [], marker="o", ls="", color=TISCOL[t], label=t.replace("_", " ")) for t in tis],
                 loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, fontsize=6.5, handletextpad=0.2, borderaxespad=0.2)
        for ext in ("png", "pdf"):
            if os.path.lexists(f"{folder}/drought.{ext}"): os.remove(f"{folder}/drought.{ext}")
            fig.savefig(f"{folder}/drought.{ext}", dpi=200, bbox_inches="tight")
        plt.close(fig)
        print(f"    wrote {folder}/drought.{{png,pdf,csv}}")


if __name__ == "__main__":
    main(sys.argv[1:])
