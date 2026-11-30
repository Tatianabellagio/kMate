#!/usr/bin/env python
"""At FLC, is the expression effect the INDEL's, or just the haplotype's?

`carrier_expression_test.py` split founders on the 6 bp intron-1 deletion
(Chr5:3,175,803) and found carriers at ~1/3 the FLC expression of non-carriers. But ten
SNPs in the same block are Bonferroni-significant on the same axis, and PanGenie dropped
the whole region, so the indel is genotyped in only 78 of 231 founders while the SNPs are
genotyped in all 231 by the phase-1 short-read panel.

Three splits, same test (Mann-Whitney on 1001T raw counts + the lineage control on 300
random genes), so they are directly comparable:

  indel_78   the deletion, our panel (78 called)      <- what the figure shows
  snp_78     each SNP, our panel, same 78 founders    <- is the indel distinguishable?
  snp_231    each SNP, phase-1 genotypes, all 231     <- same question with ~3x the n

Also reports r2 between the indel and each SNP among the 78, which bounds what any
expression comparison can resolve.

env: kmate. Compute node.
"""
import os, sys
import numpy as np, pandas as pd, pysam
from scipy.stats import mannwhitneyu
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import carrier_expression_test as CE                                   # noqa: E402
PROJ = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
EQ = f"{PROJ}/data/eqtl"
GENE = "AT5G10140"
INDEL = ("Chr5", 3175803, 7, 1)
SNPS = [3170443, 3177330, 3178515, 3178749, 3178835, 3178838, 3178847, 3178855,
        3185704, 3185978]
Z = "/global/scratch/projects/fc_moilab/projects/grenenet-phase1/zenodo/greneNet_final_v1.1"


def snp_carriers_panel(vf, ch, pos):
    car, cal = set(), set()
    for r in vf.fetch(ch, pos - 1, pos):
        if r.pos != pos or len(r.ref) != 1 or any(len(a) != 1 for a in (r.alts or ())):
            continue
        for smp in vf.header.samples:
            g = r.samples[smp].get("GT", (None,))[0]
            if g is not None:
                cal.add(int(smp))
            if g == 1:
                car.add(int(smp))
    return car, cal - car


def snp_carriers_phase1():
    fam = pd.read_csv(Z + ".fam", sep=r"\s+", header=None)[0].astype(int).to_numpy()
    bim = pd.read_csv(Z + ".bim", sep="\t", header=None,
                      names=["chr", "id", "cm", "pos", "a1", "a2"])
    bim["row"] = np.arange(len(bim))
    b5 = bim[(bim["chr"] == 5) & bim.pos.isin(SNPS)].drop_duplicates("pos")
    meta = np.load(f"{PROJ}/panel/arch3/chr5/var_pa_231_arch3_chr5.meta.npz", allow_pickle=True)
    ppos, prl, pal = meta["pos"], meta["ref_len"].astype(int), meta["alt_len"].astype(int)
    N = len(fam); nb = (N + 3) // 4
    LUT = np.array([[{0: 2, 1: np.nan, 2: 1, 3: 0}[(b >> (2 * k)) & 3] for k in range(4)]
                    for b in range(256)], dtype=float)
    out = {}
    with open(Z + ".bed", "rb") as fh:
        fh.read(3)
        for _, r in b5.iterrows():
            fh.seek(3 + r.row * nb)
            g = LUT[np.frombuffer(fh.read(nb), dtype=np.uint8)].ravel()[:N] / 2.0
            k = np.where((ppos == r.pos) & (prl == 1) & (pal == 1))[0]
            oalt = str(meta["alt"][k[0]])
            if r.a1 == oalt: gg = g
            elif r.a2 == oalt: gg = 1 - g
            else: continue
            car = set(fam[np.where(gg > 0.5)[0]]); ref = set(fam[np.where(gg <= 0.5)[0]])
            out[int(r.pos)] = (car, ref)
    return out


def test(car, ref, raw, ctl):
    cc = [a for a in raw.index if a in car and np.isfinite(raw[a])]
    rr = [a for a in raw.index if a in ref and np.isfinite(raw[a])]
    if len(cc) < 3 or len(rr) < 3:
        return dict(n_car=len(cc), n_ref=len(rr), p_gene=np.nan)
    p = mannwhitneyu(raw.reindex(cc).values, raw.reindex(rr).values).pvalue
    pc = np.array([CE.mw(ctl[c].reindex(cc).values, ctl[c].reindex(rr).values)
                   for c in ctl.columns])
    pc = pc[np.isfinite(pc)]
    return dict(n_car=len(cc), n_ref=len(rr),
                med_car=raw.reindex(cc).median(), med_ref=raw.reindex(rr).median(),
                fold=(raw.reindex(cc).median() + 1) / (raw.reindex(rr).median() + 1),
                p_gene=p, p_emp=float((np.sum(pc <= p) + 1) / (len(pc) + 1)))


def main():
    Gx = pd.read_csv(f"{EQ}/expr_genes.csv")
    Cx = pd.read_csv(f"{EQ}/expr_control.csv")
    raw = Gx.pivot_table(index="acc", columns="id", values="raw", aggfunc="mean")[GENE]
    ctl = Cx.pivot_table(index="acc", columns="id", values="value", aggfunc="mean")
    vf = pysam.VariantFile(f"{PROJ}/panel/arch3/chr5/merged_231_chr5_final.vcf.gz")
    icar, iref = CE.carriers(vf, *INDEL)
    rows = [dict(split="indel_78", pos=INDEL[1], **test(icar, iref, raw, ctl))]
    p1 = snp_carriers_phase1()
    ld = []
    for p in SNPS:
        scar, sref = snp_carriers_panel(vf, "Chr5", p)
        rows.append(dict(split="snp_78", pos=p, **test(scar, sref, raw, ctl)))
        if p in p1:
            c2, r2_ = p1[p]
            rows.append(dict(split="snp_231", pos=p, **test(c2, r2_, raw, ctl)))
        both = (icar | iref) & (scar | sref)
        x = np.array([a in icar for a in sorted(both)], float)
        y = np.array([a in scar for a in sorted(both)], float)
        ld.append(dict(pos=p, n_shared=len(both),
                       r2=float(np.corrcoef(x, y)[0, 1] ** 2) if x.std() and y.std() else np.nan))
    D = pd.DataFrame(rows); L = pd.DataFrame(ld)
    pd.set_option("display.width", 200)
    print("LD between the 6 bp deletion and each SNP, among the founders where both are called\n")
    print(L.round(3).to_string(index=False))
    print("\nFLC expression by split (1001T raw counts, carriers vs non-carriers)\n")
    print(D.round(4).to_string(index=False))
    D.to_csv(f"{HERE}/results/flc_indel_vs_snps.csv", index=False)
    L.to_csv(f"{HERE}/results/flc_indel_snp_ld.csv", index=False)
    print(f"\nwrote {HERE}/results/flc_indel_vs_snps.csv, flc_indel_snp_ld.csv")


if __name__ == "__main__":
    main()
