#!/usr/bin/env python
"""Per protein-coding gene: how fast-evolving and how TE-like it is. For `sv_cds_genes.ipynb` §6.

Every TAIR10 protein-coding gene (first isoform, `.1`), INCLUDING the TE-derived ones (`te_gene`,
`_te_derived_genes.py`), so the genes the location rule now excludes can be compared with the rest.

Fast-evolving (SNPs of the 231 founders, arch3 panel; called in >= 90% of founders, segregating):
  syn_sites, nonsyn_sites   Nei-Gojobori sites: per coding base, the share of its 3 alternative bases that keep (syn)
                            or change (nonsyn) the amino acid; stop changes count as nonsynonymous
                            (`_coding_sites.py`; a base in two genes' CDS is left out, sites and SNPs alike)
  n_syn, n_nonsyn           segregating SNPs of each kind (reference codon vs the codon carrying the ALT base)
  pi_syn, pi_nonsyn         nucleotide diversity per site, sum over SNPs of 2c(k - c) / (k(k - 1)) / sites
  pnps                      pi_nonsyn / pi_syn (NaN without synonymous diversity)
TE-like:
  te_prot_cov, cds_frac_in_te   from tair10_te_derived_genes.csv (share of the protein aligned to a curated TE protein;
                                share of the CDS inside annotated TAIR10 TE sequence)
  te_frac_2kb, te_frac_50kb     share of [gene start - w, gene end + w] covered by TAIR10 `transposable_element`
                                features (local, and regional: the pericentromeric TE-rich regions are high)
Also: how many passing SV events have a flanking base in the CDS of a TE-derived gene and of no other gene, i.e. the
coding SVs the TE-gene exclusion removed.

Env: kmate (the panel meta needs numpy 2). Compute node. Writes results/sv_adaptive/cds_gene_evolution.csv (one row per gene).
"""
import os, sys
import numpy as np, pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib
import _coding_sites as CS                        # the one coding-site annotation

SA = lib.SV_ADAPTIVE                     # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
N, CALL_MIN = 231, 0.9


def cover(iv, a, b):
    """bp of [a, b] covered by the merged, sorted intervals iv = (starts, ends)."""
    s, e = iv
    i = np.searchsorted(e, a); j = np.searchsorted(s, b, side="right")
    if j <= i: return 0
    return int((np.minimum(e[i:j], b) - np.maximum(s[i:j], a) + 1).clip(0).sum())


def merge(d):
    d = d.sort_values("start"); s, e = [], []
    for a, b in zip(d.start.to_numpy(), d.end.to_numpy()):
        if s and a <= e[-1] + 1: e[-1] = max(e[-1], b)
        else: s.append(a); e.append(b)
    return np.array(s), np.array(e)


def load_cds():
    """(TE-derived gene table, `.1` CDS rows of every protein-coding gene including the TE-derived ones, gene rows, merged
    TE intervals per chromosome)"""
    g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#",
                    names=["chrom", "src", "feat", "start", "end", "score", "strand", "frame", "attr"])
    g = g[g.chrom.isin(lib.CHROMS)]
    TD = pd.read_csv(lib.TE_DERIVED_GENES).set_index("gene")
    genes = g[g.feat == "gene"].assign(gene=lambda d: d.attr.str.extract(r"ID=([^;]+)")[0]).set_index("gene")
    TEIV = {c: merge(d) for c, d in g[g.feat == "transposable_element"].groupby("chrom")}
    return TD, CS.cds_models(te_genes=True), genes, TEIV


def main():
    TD, cds, genes, TEIV = load_cds()
    GL, B, S_sites, N_sites = CS.coding_bases(cds)

    # --- SNPs: per gene, synonymous / nonsynonymous counts and diversity ------------------------------------
    nS = np.zeros(len(GL)); nN = np.zeros(len(GL)); piS = np.zeros(len(GL)); piN = np.zeros(len(GL))
    for C in lib.CHROMS:
        base = lib.var_pa_prefix(C)
        meta = np.load(f"{base}.meta.npz", allow_pickle=True)
        ii, gi, syn, _ = CS.coding_snps(C, meta, B)
        vp = sp.load_npz(f"{base}.var_pa.npz").tocsc()[:, ii]; vc = sp.load_npz(f"{base}.var_called.npz").tocsc()[:, ii]
        c = np.asarray((vp > 0).sum(0)).ravel(); k = np.asarray((vc > 0).sum(0)).ravel()
        ok = (k >= CALL_MIN * N) & (c >= 1) & (c <= k - 1)
        c, k, gi, syn = c[ok], k[ok], gi[ok], syn[ok]
        pi = 2 * c * (k - c) / (k * (k - 1.0))
        np.add.at(nS, gi[syn], 1); np.add.at(nN, gi[~syn], 1)
        np.add.at(piS, gi[syn], pi[syn]); np.add.at(piN, gi[~syn], pi[~syn])
        print(f"[{C}] coding SNPs {syn.size:,} (synonymous {int(syn.sum()):,})", flush=True)

    D = pd.DataFrame({"gene": GL, "syn_sites": S_sites, "nonsyn_sites": N_sites, "n_syn": nS, "n_nonsyn": nN})
    D["pi_syn"] = piS / np.where(S_sites > 0, S_sites, np.nan)
    D["pi_nonsyn"] = piN / np.where(N_sites > 0, N_sites, np.nan)
    D["pnps"] = D.pi_nonsyn / D.pi_syn.where(D.pi_syn > 0)
    D = D.join(TD[["chrom", "cds_len", "te_prot_cov", "cds_frac_in_te", "te_derived", "domesticated", "te_gene"]], on="gene")
    gs = genes.reindex(D.gene)
    for w, col in ((2000, "te_frac_2kb"), (50000, "te_frac_50kb")):
        D[col] = [cover(TEIV[ch], s - w, e + w) / (e - s + 1 + 2 * w) if ch in TEIV else np.nan
                  for ch, s, e in zip(gs.chrom, gs.start, gs.end)]
    D.to_csv(f"{SA}/cds_gene_evolution.csv", index=False)
    print(f"wrote {SA}/cds_gene_evolution.csv ({len(D):,} genes)")
    print("\nmedian per class (te_gene = TE-derived, excluded from the gene models):")
    print(D.groupby("te_gene")[["pi_syn", "pi_nonsyn", "pnps", "te_frac_2kb", "te_frac_50kb"]].median().round(4).to_string())

    # --- the coding SVs the TE-gene exclusion removed --------------------------------------------------------
    C_ = pd.read_csv(f"{SA}/sv_event_catalog.csv", usecols=["key", "chrom", "passes", "context", "flank_left", "flank_right"])
    tecds = cds[cds.gene.isin(set(TD.index[TD.te_gene]))]
    TC = {c: merge(d) for c, d in tecds.groupby("chrom")}
    def inte(ch, p):
        if ch not in TC: return False
        s, e = TC[ch]; i = np.searchsorted(e, p)
        return i < s.size and s[i] <= p
    C_["in_te_gene_cds"] = [inte(ch, l) or inte(ch, r) for ch, l, r in zip(C_.chrom, C_.flank_left, C_.flank_right)]
    X = C_[C_.in_te_gene_cds]
    print(f"\nSV events with a flank in the CDS of a TE-derived gene: {len(X):,} (passing {int(X.passes.sum()):,});"
          f" of these now located in CDS of another gene: {int((X.context == 'CDS').sum()):,}")
    print(X[X.passes].context.value_counts().to_string())


if __name__ == "__main__":
    main()
