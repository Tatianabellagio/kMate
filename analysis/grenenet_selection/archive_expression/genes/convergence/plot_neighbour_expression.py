#!/usr/bin/env python
"""Expression of a NEIGHBOUR gene in carriers vs non-carriers of a candidate's variant, with its lineage control.

`plot_expression.py` tests the gene the candidate is attributed to, using `expr_genes.csv`, an export
that covers only some genes. A variant between two genes can act on the other one, and that gene is
often missing from the export: CYP71B20 sits ~2 kb downstream of the CYP71B21 insertion and is the
only gene in the window whose expression moves. This plots any gene from the genome-wide 1001T
matrix, with the same carrier split as the dossier (`carriers_for`, SV events as the union of their
member alleles). The figure goes into the candidate's own folder so the two genes stay together.

  A  1001T rosette expression, log2 CPM (TG_genes_log2cpm1_nobatch_noMU, the 507-accession set
     that expr_genes.csv covers), one dot per accession, replicates averaged. Accessions at exactly
     0 CPM are kept in plot and test (a raw 0 is real non-expression); counts in the tick labels
  B  lineage control: the SAME carrier split on the 300 random genes in expr_control.csv, read
     from the same matrix. The accent line is the neighbour gene

Numbers are printed, not drawn (as in plot_expression.py).

Usage: PY plot_neighbour_expression.py SYM GENE [--name NAME]
       e.g. plot_neighbour_expression.py CYP71B21 AT3G26180 --name CYP71B20
Writes <candidate folder>/expr_<NAME or GENE>.{png,pdf}.
env: kmate. Compute node, < 1 min.
"""
import os, sys, json, gzip, argparse
import numpy as np, pandas as pd, pysam
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plot_theme as TH                                          # noqa: E402
import carrier_expression_test as CT                             # noqa: E402
from dapseq_binding import find_folder                           # noqa: E402

TH.apply()
MATRIX = f"{CT.EQ}/TG_genes_log2cpm1_nobatch_noMU.tsv.gz"


def load_rows(ids):
    """accession x gene, log2 CPM, for the requested gene ids (replicate samples averaged)."""
    S = pd.read_csv(f"{CT.EQ}/TG_genes_log2_samples.csv")
    acc_of = dict(zip(S["sample"], S.accession))
    rows = {}
    with gzip.open(MATRIX, "rt") as fh:
        cols = [h.strip('"') for h in fh.readline().rstrip("\n").split("\t")]
        for line in fh:
            g = line.split("\t", 1)[0].strip('"')
            if g in ids:
                rows[g] = pd.to_numeric(line.rstrip("\n").split("\t")[1:], errors="coerce")
    cols = cols[-len(next(iter(rows.values()))):]
    M = pd.DataFrame(rows, index=[acc_of[c] for c in cols])
    return M.groupby(level=0).mean()


def pfmt(p):
    return "n.a." if not np.isfinite(p) else (f"{p:.2g}" if p >= 1e-3 else f"{p:.1e}")


def main(sym, gene, name):
    folder = find_folder(sym)
    c = json.load(open(f"{folder}/candidate.json"))
    vf = pysam.VariantFile(f"{CT.PROJ}/panel/arch3/{c['chrom'].lower()}/"
                           f"merged_231_{c['chrom'].lower()}_final.vcf.gz")
    car, ref = CT.carriers_for(vf, c["chrom"], sym, int(c["pos"]), int(c["ref_len"]), int(c["alt_len"]))
    ctl_ids = set(pd.read_csv(f"{CT.EQ}/expr_control.csv", usecols=["id"]).id)
    M = load_rows(ctl_ids | {gene})
    if gene not in M:
        sys.exit(f"{gene} not in {os.path.basename(MATRIX)}")
    nz = [int(((M[gene] == 0) & M.index.isin(x)).sum()) for x in (ref, car)]
    r = M[gene]
    cc = [a for a in r.index if a in car and np.isfinite(r[a])]
    rr = [a for a in r.index if a in ref and np.isfinite(r[a])]
    yc, yr = r.reindex(cc).values, r.reindex(rr).values
    p = CT.mw(yc, yr)
    pc = np.array([CT.mw(M[g].reindex(cc).values, M[g].reindex(rr).values) for g in M.columns if g != gene])
    pc = pc[np.isfinite(pc)]

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.2, 4.0),
                                 gridspec_kw=dict(width_ratios=[1.2, 1], wspace=0.35))
    rng = np.random.default_rng(0)
    for x, y, col in [(0, yr, TH.FAINT), (1, yc, TH.ACCENT)]:
        a1.boxplot([y], positions=[x], widths=0.45, showfliers=False,
                   medianprops=dict(color=TH.LABEL, lw=1.4),
                   boxprops=dict(color=TH.MUTED), whiskerprops=dict(color=TH.MUTED),
                   capprops=dict(color=TH.MUTED))
        a1.scatter(x + rng.uniform(-0.14, 0.14, len(y)), y, s=16, color=col,
                   alpha=0.75, edgecolor="none", zorder=3)
    a1.set_xticks([0, 1])
    # the variant belongs to another gene's dossier, so the ticks name it
    a1.set_xticklabels([f"non-carriers\n(n={len(yr)}; {nz[0]} at 0 CPM)",
                        f"{sym} {c.get('label_short', 'variant')}\ncarriers (n={len(yc)}; {nz[1]} at 0 CPM)"])
    a1.set_ylabel(f"{name} expression (log$_2$ CPM)")
    a1.set_xlim(-0.6, 1.6)
    TH.panel(a1, "A", f"{gene}, 1001T rosettes", y=1.10)
    emp_ = (np.sum(pc <= p) + 1) / (len(pc) + 1) if (np.isfinite(p) and len(pc)) else np.nan
    TH.note(a1, f"Mann-Whitney p = {pfmt(p)}\nlineage-control p = {pfmt(emp_)}", x=0.98, y=0.99, ha="right", color=TH.LABEL)

    out = f"{folder}/expr_{name}"
    if not np.isfinite(p) or not len(pc):
        a2.set_axis_off()
        a2.text(0.5, 0.5, f"not testable:\n{len(yc)} carrier(s) with 1001T expression",
                transform=a2.transAxes, ha="center", va="center", color=TH.MUTED)
    else:
        lp = -np.log10(pc)
        a2.hist(lp, bins=25, color=TH.FAINT, edgecolor="white")
        obs = -np.log10(max(p, 1e-300))
        a2.axvline(obs, color=TH.ACCENT, lw=2)
        a2.set_xlabel("$-\\log_{10}p$, same carrier split")
        a2.set_ylabel("random genes")
        TH.grid_only(a2, "y")
        TH.panel(a2, "B", f"lineage control ({len(pc)} random genes)", y=1.10)
        TH.note(a2, name, x=min(0.98, obs / max(lp.max(), obs) * 0.95), y=0.95,
                color=TH.ACCENT, ha="right")
    for ext in ("png", "pdf"):
        fig.savefig(f"{out}.{ext}", dpi=170, bbox_inches="tight")
    plt.close(fig)

    if np.isfinite(p) and len(pc):
        emp = (np.sum(pc <= p) + 1) / (len(pc) + 1)
        mc, mr = np.median(yc), np.median(yr)
        print(f"  {name} ({gene}) for {sym}: carriers {len(yc)} median {mc:.2f} | non-carriers {len(yr)} "
              f"median {mr:.2f} log2 CPM | fold {2 ** (mc - mr):.2f} | p = {p:.2g} | "
              f"empirical p vs lineage control = {emp:.3f}")
    else:
        print(f"  {name} ({gene}) for {sym}: carriers {len(yc)} | non-carriers {len(yr)} | not testable")
    print(f"  wrote {out}.{{png,pdf}}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("sym", help="candidate symbol with a folder in genes/top_candidates or genes/unranked")
    ap.add_argument("gene", help="AGI of the neighbour gene, e.g. AT3G26180")
    ap.add_argument("--name", help="display / file name (default: the AGI)")
    a = ap.parse_args()
    main(a.sym, a.gene, a.name or a.gene)
