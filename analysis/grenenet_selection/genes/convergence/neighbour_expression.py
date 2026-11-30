#!/usr/bin/env python
"""Is a carrier expression drop regulatory, or is it the haplotype's divergence?

`carrier_expression_test.py` compares carriers of a variant with called non-carriers at the
variant's own gene, against a 300-gene lineage control. That control catches genome-wide
ancestry, and it does not catch the local problem: 1001T expression is RNA-seq quantified
against TAIR10, so reads from a haplotype carrying many substitutions in the transcript map
worse and the gene reads as DOWN-regulated in exactly the founders that carry it. The CRK14
audit made this concrete -- its haplotype carries 109 missense SNPs inside the gene body.

Gene-specificity does NOT settle it, because mapping bias is gene-specific by construction.
What separates the two is whether the apparent fold change tracks SEQUENCE DIVERGENCE:

  regulatory effect   the focal gene moves; divergence across the neighbourhood is
                      unrelated to how much each gene moves
  mapping bias        the drop is proportional to how many haplotype substitutions fall
                      inside each gene's transcript
  local ancestry      every gene in the window moves together, diverged or not

For each gene within +-WIN of the candidate that is in the 1001T export: carrier-vs-
non-carrier fold and Mann-Whitney p (same carrier split as the audit), plus the number of
haplotype variants inside the gene body taken from the audit's rivals table, split into
transcript-altering (CDS / UTR / exon) and other. Spearman of |log fold| against
transcript divergence is printed at the end -- that correlation is the diagnostic.

Usage: python neighbour_expression.py SYM [--win 50000]   (SYM as in audit_candidate.py)
env: kmate. Compute node, < 1 min. Writes results{lib.VSUF}/audit/<SYM>_neighbours.csv.
"""
from __future__ import annotations
import os, sys, argparse
import numpy as np, pandas as pd, pysam
from scipy.stats import mannwhitneyu, spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
sys.path.insert(0, HERE)
import lib                                                       # noqa: E402
from carrier_expression_test import carriers as carrier_split    # noqa: E402
from carrier_expression_test import detected as CT_detected, expression as CT_expression      # noqa: E402
from audit_candidate import CANDIDATES, resolve                  # noqa: E402

OUT = lib.CONV_RESULTS                                           # results{lib.VSUF} (KMATE_PANEL)
AUD = f"{OUT}/audit"
PROJ = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
EQ = f"{PROJ}/data/eqtl"
TX_ALTERING = ("CDS", "5'UTR", "3'UTR", "exon")


def main(sym, win):
    gene, row, _, E = resolve(sym)
    chrom, pos = E.chrom, int(E.pos)
    vf = pysam.VariantFile(lib.panel_vcf(chrom))                    # the panel version's VCF
    car, ref = carrier_split(vf, chrom, pos, int(E.ref_len), int(E.alt_len))
    print(f"{sym} ({gene}) {chrom}:{pos:,}  carriers {len(car)} / non-carriers {len(ref)}")

    genes = lib.load_genes()
    nb = genes[(genes.chrom == chrom) & (genes.end > pos - win) & (genes.start < pos + win)].copy()
    raw = CT_expression(nb.gene)
    nb = nb[nb.gene.isin(raw.columns)]

    R = pd.read_csv(f"{AUD}/{sym}_rivals.csv") if os.path.exists(f"{AUD}/{sym}_rivals.csv") \
        else pd.DataFrame(columns=["pos", "feature"])
    rows = []
    for g in nb.itertuples():
        r = CT_detected(raw[g.gene])        # 0 CPM = not expressed: kept
        cc = [a for a in r.index if a in car and np.isfinite(r[a])]
        rr = [a for a in r.index if a in ref and np.isfinite(r[a])]
        if len(cc) < 3 or len(rr) < 3:
            continue
        inside = R[(R.pos >= g.start) & (R.pos <= g.end)]
        tx_div = int(inside.feature.astype(str).str.startswith(TX_ALTERING).sum())
        p = mannwhitneyu(r.reindex(cc).values, r.reindex(rr).values).pvalue
        rows.append(dict(gene=g.gene, name=g.name, start=g.start, end=g.end,
                         dist_kb=round((max(g.start - pos, pos - g.end, 0)) / 1000, 1),
                         focal=g.gene == gene, n_car=len(cc), n_ref=len(rr),
                         med_car=r.reindex(cc).median(), med_ref=r.reindex(rr).median(),
                         fold=(r.reindex(cc).median() + 1) / (r.reindex(rr).median() + 1),
                         p=p, hap_vars_in_gene=len(inside), tx_divergence=tx_div))
    if not rows:                            # the variant is too rare among the founders with expression
        cols = ["gene", "name", "start", "end", "dist_kb", "focal", "n_car", "n_ref", "med_car", "med_ref", "fold", "p",
                "hap_vars_in_gene", "tx_divergence", "abs_log2_fold"]
        pd.DataFrame(columns=cols).to_csv(f"{AUD}/{sym}_neighbours.csv", index=False)
        print(f"no gene within {win:,} bp has >= 3 carriers and >= 3 non-carriers with expression: nothing to compare")
        return
    D = pd.DataFrame(rows).sort_values("start")
    D["abs_log2_fold"] = np.abs(np.log2(D.fold))
    D.to_csv(f"{AUD}/{sym}_neighbours.csv", index=False)
    print(D[["gene", "name", "dist_kb", "focal", "n_car", "n_ref", "med_car", "med_ref",
             "fold", "p", "hap_vars_in_gene", "tx_divergence"]].round(4).to_string(index=False))

    d = D[D.tx_divergence.notna()]
    if len(d) >= 4:
        rho, pv = spearmanr(d.tx_divergence, d.abs_log2_fold)
        print(f"\n  |log2 fold| vs transcript divergence over {len(d)} genes: "
              f"rho {rho:+.3f}, p {pv:.3f}")
        print("  rho > 0 with the focal gene the most diverged is the mapping-bias picture;")
        print("  a lone focal mover with no divergence trend is the regulatory picture.")
    down = D[(D.p < 0.05) & (D.fold < 1)]
    print(f"  genes in the window down in carriers at p<0.05: {len(down)}/{len(D)}"
          + (f" ({', '.join(down.gene)})" if len(down) else ""))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("sym", help="a CANDIDATES key in audit_candidate.py, or a symbol with a "
                                "results/candidates/<SYM>.json config")
    ap.add_argument("--win", type=int, default=50_000)
    ap.add_argument("--outdir", default=AUD, help="reads <SYM>_rivals.csv from and writes "
                    "<SYM>_neighbours.csv to this dir (default results/audit)")
    a = ap.parse_args()
    AUD = a.outdir
    main(a.sym, a.win)
