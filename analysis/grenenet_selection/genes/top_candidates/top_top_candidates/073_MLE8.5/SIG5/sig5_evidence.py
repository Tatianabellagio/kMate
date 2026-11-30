#!/usr/bin/env python
"""SIG5 (AT5G24120) -- the alternative target of the MLE8.5 locus. This folder's own script (2026-10-13).

The MLE8.5 VANDAL4 insertion (unit 2101755, 10 carriers) sits 1,670 bp upstream of the SIG5 TSS and 314 bp upstream
of MLE8.5, and it is a passenger on a broader haplotype: the lead SNP (Chr5:8,160,120 A>G, SIG5 intron 1; 24 G
founders) contains all 10 insertion carriers and tracks bio15 better (per-garden r 0.806 vs 0.585). MLE8.5 is barely
expressed in rosettes (> 0 CPM in 12 of 507 accessions); SIG5 is expressed in all of them.

  expression.{png,pdf,csv}  1001T rosettes, SIG5 in three groups: non-carriers of the haplotype, haplotype WITHOUT the
                            insertion (G at the lead SNP, no insertion), insertion carriers. Tests against the
                            haplotype non-carriers: Mann-Whitney and the lineage-control p (carrier_expression_test)
                            for (a) insertion carriers, (b) every haplotype carrier, (c) haplotype without insertion.
                            If SIG5 follows the haplotype, (c) moves like (a); if only the insertion acts, (c) does not.
  drought.{png,pdf,csv}     drought - control per study (VanBuren-lab compendium; drought_meta.py), random-effects
                            pooled estimate; MLE8.5 printed alongside for comparison.

Usage: PY sig5_evidence.py   (env kmate, compute node). Other SIG5 outputs here come from the shared scripts run on this
folder: atlas_expression.py (atlas.*), dubin_cold_expression.py (cold_expression.*),
annotate_genes_tair_uniprot.py (function_annotation.csv).
"""
import os, sys, json
import numpy as np, pandas as pd, pysam
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy import stats

FOLDER = os.path.dirname(os.path.abspath(__file__))
_g = FOLDER
while os.path.basename(_g) != "genes": _g = os.path.dirname(_g)
CONV = os.path.join(_g, "convergence")
sys.path.insert(0, CONV)
import carrier_expression_test as CT                             # noqa: E402
import plot_theme as TH                                          # noqa: E402

PARENT = os.path.dirname(FOLDER)                                 # 073_MLE8.5
RES = f"{CONV}/results"
SIG5, MLE = "AT5G24120", "AT5G24130"
C_HAP = TH.TAG
TIS = {"leaf": TH.TISSUE["leaf"], "root": TH.TISSUE["root"], "seedling": "#6A9E5A", "whole_plant": "#7A7A7A",
       "silique": "#B48EAD", "inflorescence": TH.TISSUE["flower"]}


def splits():
    """insertion carriers (event union, as every MLE8.5 panel) and the lead-SNP haplotype (G founders)"""
    cm = json.load(open(f"{PARENT}/candidate.json")); cs = json.load(open(f"{FOLDER}/candidate.json"))
    vf = pysam.VariantFile(f"{CT.PROJ}/panel/arch3/chr5/merged_231_chr5_final.vcf.gz")
    ins, ins_ref = CT.carriers_for(vf, "Chr5", cm["sym"], int(cm["pos"]), int(cm["ref_len"]), int(cm["alt_len"]))
    hap, hap_ref = CT.carriers(vf, "Chr5", int(cs["pos"]), 1, 1)
    assert ins <= hap, "insertion carriers are expected inside the haplotype"
    return ins, hap, hap_ref


def lineage_p(cc, rr, p):
    CTL = CT.control_matrix()
    pc = np.array([CT.mw(CTL[g].reindex(cc).values, CTL[g].reindex(rr).values) for g in CTL.columns])
    pc = pc[np.isfinite(pc)]
    return (np.sum(pc <= p) + 1) / (len(pc) + 1)


def expression(ins, hap, ref):
    v = CT.detected(_cpm(SIG5))
    grp = {"non-carriers": [a for a in v.index if a in ref and np.isfinite(v[a])],
           "haplotype,\nno insertion": [a for a in v.index if a in hap - ins and np.isfinite(v[a])],
           "insertion\ncarriers": [a for a in v.index if a in ins and np.isfinite(v[a])]}
    rr = grp["non-carriers"]; rows = []
    for nm, cc in (("insertion carriers", grp["insertion\ncarriers"]), ("all haplotype carriers", grp["insertion\ncarriers"] + grp["haplotype,\nno insertion"]),
                   ("haplotype, no insertion", grp["haplotype,\nno insertion"])):
        p = CT.mw(v.reindex(cc).values, v.reindex(rr).values)
        rows.append(dict(contrast=f"{nm} vs non-carriers", n=len(cc), n_ref=len(rr), med=np.median(v.reindex(cc)),
                         med_ref=np.median(v.reindex(rr)), fold=np.median(v.reindex(cc)) / np.median(v.reindex(rr)),
                         p_mw=p, p_lineage=lineage_p(cc, rr, p) if np.isfinite(p) else np.nan))
    T = pd.DataFrame(rows); T.to_csv(f"{FOLDER}/expression.csv", index=False)
    print(T.round(4).to_string(index=False))

    fig, a = plt.subplots(figsize=(4.6, 4.0)); rng = np.random.default_rng(0)
    cols = [TH.FAINT, C_HAP, TH.ACCENT]
    for i, (nm, ids) in enumerate(grp.items()):
        y = np.log2(v.reindex(ids).values + 1)
        a.boxplot([y], positions=[i], widths=0.45, showfliers=False, medianprops=dict(color=TH.LABEL, lw=1.4),
                  boxprops=dict(color=TH.MUTED), whiskerprops=dict(color=TH.MUTED), capprops=dict(color=TH.MUTED))
        a.scatter(i + rng.uniform(-0.14, 0.14, len(y)), y, s=14, color=cols[i], alpha=0.8, edgecolor="none", zorder=3)
    a.set_xticks(range(3)); a.set_xticklabels([f"{k}\n(n={len(v_)})" for k, v_ in grp.items()])
    a.set_xlim(-0.6, 2.6); a.set_ylabel("SIG5 expression, log2(CPM + 1)")
    TH.grid_only(a, "y")
    lo_, hi_ = a.get_ylim(); a.set_ylim(lo_, hi_ + 0.35 * (hi_ - lo_))
    f = lambda p: f"{p:.2g}"
    TH.note(a, "\n".join(f"{r.contrast.split(' vs')[0]}: {r.fold:.2f}×, p = {f(r.p_mw)}, lineage p = {f(r.p_lineage)}"
                         for r in T.itertuples()), x=0.98, y=0.99, ha="right", color=TH.LABEL)
    for ext in ("png", "pdf"): fig.savefig(f"{FOLDER}/expression.{ext}", dpi=170, bbox_inches="tight")
    plt.close(fig)


def _cpm(gene):
    """CPM per accession (int ids) for one gene: the project's one expression rule (`CT.expression` = `lib.expression`),
    the same scale as the lineage-control genes (`CT.control_matrix()`)"""
    return CT.expression([gene])[gene]


def drought():
    M = pd.read_csv(f"{RES}/drought_meta.csv").set_index("gene"); U = pd.read_csv(f"{RES}/drought_units.csv.gz")
    for g in (SIG5, MLE):
        if g in M.index:
            m = M.loc[g]
            print(f"  {g}: mean TPM {m.mean_tpm:.1f} expressed {m.expressed}  pooled {m.lfc:+.3f} [{m.lo:+.3f}, {m.hi:+.3f}]"
                  f"  q {m.q:.2g}  up {m.n_up} down {m.n_down} of {m.k_units}  z-percentile {m.z_percentile:.3f}")
        else:
            print(f"  {g}: not in the drought compendium")
    m = M.loc[SIG5]; d = U[U.gene == SIG5].sort_values("d").reset_index(drop=True)
    d.to_csv(f"{FOLDER}/drought.csv", index=False)
    lab = lambda r: f"{r.bioproject} · {str(r.tissue).replace('_', ' ') if isinstance(r.tissue, str) else 'tissue n.a.'} · " \
                    f"{'Col-0' if r.ecotype == 'Col-0' else 'other'} ({r.n_control}/{r.n_drought})"
    fig, a = plt.subplots(figsize=(7.2, 0.2 * len(d) + 1.6))
    for i, r in d.iterrows():
        col = TIS.get(str(r.tissue), "0.6")
        a.plot([r.d - 1.96 * r.se, r.d + 1.96 * r.se], [i, i], color=col, lw=1.2, alpha=0.8)
        a.scatter([r.d], [i], s=10 + 0.6 * (r.n_control + r.n_drought), color=col, lw=0, zorder=3, alpha=1 if r.p < 0.05 else 0.5)
    yp = len(d) + 1
    a.fill([m.lo, m.lfc, m.hi, m.lfc], [yp, yp - 0.5, yp, yp + 0.5], color=TH.ACCENT, lw=0, zorder=3)
    a.axvline(0, color="0.45", lw=0.8, ls=(0, (3, 2)))
    a.set_yticks(list(range(len(d))) + [yp]); a.set_yticklabels([lab(r) for r in d.itertuples()] + ["pooled (random effects)"])
    a.get_yticklabels()[-1].set_color(TH.ACCENT); a.set_ylim(yp + 1, -1)
    a.set_xlabel("SIG5 drought – control, log2(TPM + 1)"); TH.grid_only(a, "x")
    sg = lambda v: f"{v:+.2f}".replace("-", "–")
    TH.note(a, f"pooled {sg(m.lfc)} [{sg(m.lo)}, {sg(m.hi)}], q = {m.q:.2g}\nup in {int(m.n_up)}, down in {int(m.n_down)} "
               f"of {int(m.k_units)} studies (p < 0.05)\n|z| above {100 * m.z_percentile:.0f}% of expressed genes",
            x=0.99, y=1.0, ha="right", color=TH.LABEL)
    tis = [t for t in TIS if t in set(d.tissue.astype(str))]
    a.legend(handles=[Line2D([], [], marker="o", ls="", color=TIS[t], label=t.replace("_", " ")) for t in tis],
             loc="lower left", bbox_to_anchor=(0, 0.08), frameon=False)   # rows sorted by effect: lower left is empty
    for ext in ("png", "pdf"): fig.savefig(f"{FOLDER}/drought.{ext}", dpi=170, bbox_inches="tight")
    plt.close(fig)


def main():
    TH.apply()
    ins, hap, ref = splits()
    print(f"insertion carriers {len(ins)}; haplotype (lead SNP G) {len(hap)}, of which without the insertion {len(hap - ins)}; "
          f"non-carriers {len(ref)}")
    expression(ins, hap, ref)
    drought()
    print(f"wrote {FOLDER}/expression.* and drought.*")


if __name__ == "__main__":
    main()
