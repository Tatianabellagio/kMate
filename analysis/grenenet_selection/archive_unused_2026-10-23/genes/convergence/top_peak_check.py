#!/usr/bin/env python
"""Is each dossier gene's lead the top peak on its axis, or in the block of the axis's top SNP?

For every gene in genes/top_candidates/*/candidate.json: on the lead's own climate axis (tile_cr50, gen 9, raw LFMM p)
  rank_in_class   rank of the lead unit's -log10 p among all units of its class (sv / smallindel / nonsnp) on that axis
  top_class       the class's own best unit (is the lead it?)
  top_snp         the axis's most significant SNP; its clq block extent (min..max pos of the SNPs carrying that block id)
  lead_in_topsnp_block   lead position inside that extent (same chromosome)
  top_snp_nlp, lead_nlp  and the gap between them
Raw p, lambda not applied. env: kmate. Writes results/top_peak_check.csv.
"""
import os, sys, glob, json
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
GENES = os.path.dirname(HERE)
TILE = os.path.abspath(f"{HERE}/../../r2_gea_nonsnp/phase1_replication/results/multiaxis/tile_cr50")
C = [json.load(open(f)) for f in sorted(glob.glob(f"{GENES}/top_candidates/*/candidate.json"))]
rows = []
for ax in sorted({c["axis"] for c in C}):
    snp = pd.read_csv(f"{TILE}/lfmm_snp_gen9_{ax}.csv", usecols=["chrom", "pos", "block", "pval"])
    snp["nlp"] = -np.log10(snp.pval)
    t = snp.loc[snp.nlp.idxmax()]
    blk = snp[snp.block == t.block]
    ext = (blk.pos.min(), blk.pos.max())
    # genome-wide best SNP per chromosome, for context
    cls_tab = {}
    for cls in ("sv", "smallindel", "nonsnp"):
        d = pd.read_csv(f"{TILE}/lfmm_{cls}_gen9_{ax}.csv")
        d["nlp"] = -np.log10(d.pval)
        cls_tab[cls] = d
    for c in [c for c in C if c["axis"] == ax]:
        cls = {"sv": "sv"}.get(c["vclass"], "smallindel" if c["vclass"] == "smallindel" else "nonsnp")
        d = cls_tab[cls]
        if cls == "sv" and "unit" in d.columns and c.get("unit") is not None:
            m = d[d.unit == c["unit"]]
        else:
            m = d[(d.chrom == c["chrom"]) & (d.pos == c["pos"]) & (d.ref_len == c["ref_len"]) & (d.alt_len == c["alt_len"])]
        if not len(m) and cls != "nonsnp":                       # mnp / odd class: look in the nonsnp scan
            d = cls_tab["nonsnp"]; cls = "nonsnp"
            m = d[(d.chrom == c["chrom"]) & (d.pos == c["pos"]) & (d.ref_len == c["ref_len"]) & (d.alt_len == c["alt_len"])]
        if not len(m):
            rows.append(dict(sym=c["sym"], axis=ax, note="lead not in the scan table")); continue
        m = m.sort_values("nlp").iloc[-1]
        top = d.loc[d.nlp.idxmax()]
        rank = int((d.nlp > m.nlp).sum()) + 1
        same_chr = c["chrom"] == t.chrom
        rows.append(dict(
            sym=c["sym"], axis=ax, lead=f"{c['chrom']}:{c['pos']}", cls=cls, event=c["event"], lead_nlp=round(m.nlp, 2),
            rank_in_class=rank, n_in_class=len(d), is_class_top=bool(rank == 1), class_top_nlp=round(top.nlp, 2),
            top_snp=f"{t.chrom}:{int(t.pos)}", top_snp_nlp=round(t.nlp, 2),
            top_snp_block=f"{int(ext[0])}-{int(ext[1])}",
            lead_in_topsnp_block=bool(same_chr and ext[0] <= c["pos"] <= ext[1]),
            dist_to_top_snp=int(abs(c["pos"] - t.pos)) if same_chr else np.nan,
            lead_in_class_top_chr=bool(c["chrom"] == top.chrom)))
R = pd.DataFrame(rows)
R.to_csv(f"{HERE}/results/top_peak_check.csv", index=False)
pd.set_option("display.width", 250)
print(R.drop(columns=["top_snp_block"]).to_string(index=False))
