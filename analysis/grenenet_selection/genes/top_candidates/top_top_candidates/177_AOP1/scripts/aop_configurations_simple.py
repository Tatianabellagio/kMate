#!/usr/bin/env python
"""Simplified supplementary figure for the GS-AOP 22 kb event (companion of aop_synteny.pdf, which shows the structure).
Two haplotypes only, side by side in each panel: the 22 kb event (Ra-0 type) and the Col-0 gene order (the two rare
configurations, +23.6 kb allele and Caspian rearrangement, 2 founders each, are left to the caption). The event's
frequency change is in the main figure, not here. Same founder sets and tests as aop_configurations.py (which keeps the
full four-configuration version):
  A  aliphatic glucosinolate class of the measured founders (Katz et al. 2021 chemotype calls), share of founders
  B  AOP3 and AOP1 expression (1001T, log2(CPM + 1)), event founders vs Col-0 order founders; Mann-Whitney and the
     lineage control of carrier_expression_test.py (300 control genes, p_emp) printed for the caption
Writes 177_AOP1/aop_configurations_simple.{png,pdf} (a draft: copy to paper_figures/candidate_genes/AOP_region/ once
approved) and prints every number the caption needs.
    KMATE_PANEL=arch3v2 python genes/top_candidates/top_top_candidates/177_AOP1/scripts/aop_configurations_simple.py
Env kmate, compute node, about a minute.
"""
import os, sys
import numpy as np, pandas as pd, pysam, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__)); FOLD = os.path.dirname(HERE)
GS = "/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection"
for p in (f"{GS}/genes/convergence", f"{GS}/genes/dissection", f"{GS}/notebooks", GS):
    if p not in sys.path: sys.path.insert(0, p)
import lib                                                  # noqa: E402
import paper_style as PS                                    # noqa: E402
import carrier_expression_test as CT                        # noqa: E402
OUT = f"{HERE}/out{lib.VSUF}"; OUT0 = f"{HERE}/out"

EV, REF = "22 kb event", "Col-0 gene order"
COL = {EV: "#1F5FA8", REF: "0.45"}
CHEMO = {"alkenyl": "#C0392B", "hydroxyalkyl": "#2E7D32", "methylsulfinyl": "#7D3C98"}

# ---- founder sets, as aop_configurations.py
G = pd.read_csv(f"{OUT}/aop_founder_genotypes.csv")
vf = pysam.VariantFile(lib.panel_vcf("Chr4")); casp = set()
for r in vf.fetch("Chr4", 1341933, 1341934):
    if r.pos != 1341934: continue
    for ai, a in enumerate(r.alts, 1):
        if len(r.ref) == 11867 and len(a) == 28530:
            casp |= {int(s) for s in vf.header.samples if (r.samples[s].get("GT") or (None,))[0] == ai}
called = set(G.founder[G.status != "no_call"])
sets = {EV: set(G.founder[G.status == "carrier"])}
sets[REF] = called - sets[EV] - set(G.founder[G.status == "other_allele"]) - casp
print({k: len(v) for k, v in sets.items()})

# ---- glucosinolate chemotype of measured founders
K = pd.read_csv(f"{OUT0}/aop_chemotype.csv").set_index("founder")
CH = {k: K.reindex(sorted(sets[k])).dropna(subset=["share_hydroxyalkyl"]).chemotype.value_counts() for k in (EV, REF)}
for k in CH: print(k, "chemotypes:", CH[k].to_dict(), "of", len(sets[k]), "founders")

# ---- expression, event vs Col-0 order (Mann-Whitney + lineage control)
GENES = {"AT4G03050": "AOP3", "AT4G03070": "AOP1"}
X = CT.expression(list(GENES)); ctl = CT.control_matrix()
EX = {}
for gid, sym in GENES.items():
    r = X[gid]; a = [f for f in r.index if f in sets[EV]]; b = [f for f in r.index if f in sets[REF]]
    p = CT.mw(r.reindex(a).values, r.reindex(b).values)
    pc = np.array([CT.mw(ctl[c].reindex(a).values, ctl[c].reindex(b).values) for c in ctl.columns]); pc = pc[np.isfinite(pc)]
    EX[sym] = (np.log2(r.reindex(a).values + 1), np.log2(r.reindex(b).values + 1))
    print(f"{sym}: event n={len(a)} median CPM {r.reindex(a).median():.1f}; Col-0 order n={len(b)} median CPM {r.reindex(b).median():.1f}; "
          f"fold {r.reindex(a).median() / r.reindex(b).median():.1f}; MW p = {p:.2g}; lineage p = {(np.sum(pc <= p) + 1) / (len(pc) + 1):.2g}")

# ---- figure: two panels, half page width; each panel's key above it
LAB = {EV: "22 kb event", REF: "reference order"}
with PS.style():
    W, H = PS.HALF_W, 66 * PS.MM
    fig = plt.figure(figsize=(W, H))
    def ax_mm(x, y, w, h): return fig.add_axes([x * PS.MM / W, y * PS.MM / H, w * PS.MM / W, h * PS.MM / H])
    a = ax_mm(13, 11, 24, 38)                                # A chemotype shares
    for i, k in enumerate((EV, REF)):
        n = CH[k].sum(); bot = 0
        for c_, col in CHEMO.items():
            v = CH[k].get(c_, 0) / n; a.bar(i, v, bottom=bot, width=0.7, color=col, lw=0); bot += v
    a.set_xticks([0, 1]); a.set_xticklabels(["22 kb\nevent", "reference\norder"])
    for t, k in zip(a.get_xticklabels(), (EV, REF)): t.set_color(COL[k])
    a.set_ylim(0, 1); a.set_xlim(-0.6, 1.6); a.set_ylabel("Share of founders")
    a.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c in CHEMO.values()], labels=list(CHEMO), frameon=False,
             loc="lower left", bbox_to_anchor=(-0.1, 1.12), handlelength=0.8, handletextpad=0.4, borderaxespad=0)
    PS.panel(a, "A")
    b_ = ax_mm(55, 11, 29, 38)                               # B expression
    rng = np.random.default_rng(0)
    for j, sym in enumerate(GENES.values()):
        for d, (k, v) in zip((-0.2, 0.2), ((EV, EX[sym][0]), (REF, EX[sym][1]))):
            x = j + d
            b_.boxplot(v, positions=[x], widths=0.3, showfliers=False, medianprops=dict(color="0.1", lw=PS.LW),
                       boxprops=dict(color="0.45", lw=PS.THIN), whiskerprops=dict(color="0.45", lw=PS.THIN), capprops=dict(lw=0))
            b_.scatter(x + rng.uniform(-0.08, 0.08, len(v)), v, s=4, color=COL[k], lw=0, alpha=0.8, zorder=3)
    b_.set_xticks(range(len(GENES))); b_.set_xticklabels(list(GENES.values()), style="italic"); b_.set_xlim(-0.55, 1.55)
    b_.set_ylabel("Expression, log2(CPM + 1)")
    b_.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=COL[k], ms=PS.MS) for k in (EV, REF)],
              labels=[LAB[k] for k in (EV, REF)], frameon=False, loc="lower left", bbox_to_anchor=(-0.25, 1.12),
              handletextpad=0.2, borderaxespad=0)
    PS.panel(b_, "B")
    for ext in ("png", "pdf"):
        lib.save_unlinked(fig, f"{FOLD}/aop_configurations_simple.{ext}", dpi=300)
print("wrote", f"{FOLD}/aop_configurations_simple.png")
