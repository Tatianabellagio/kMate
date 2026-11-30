#!/usr/bin/env python
"""What would a bubble-size rule take out of the analyses? Reads only; it applies no rule.

Assigns each production GEA row (lib.GEA_TILE, 22 axes, raw Bonferroni per class x axis) and each SV event of the catalogue to its
graph bubble by position, and reports by the bubble's longest allele: rows, hits, blocks with a hit, lambda, and the burden's coding
events (`passes` = folded MAC >= 2 and call rate >= 90%). A block is "touched" if it has a hit in a big bubble and "lost" only if it
has no hit anywhere else. SV positions are representative alleles, so an event's own bubble is inferred from that position. Also locates
the manuscript's named candidates. env: kmate. Compute node."""
import os, sys
import numpy as np, pandas as pd

GEA = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, GEA)
import lib                                                       # noqa: E402

assert lib.PANEL == "arch3v2"
sys.path.insert(0, f"{os.path.dirname(GEA)}/panel_qc/pangenie_accuracy/big_bubbles")
import bubble_map as M                                           # noqa: E402

AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
CANDS = {"AOP3": "AT4G03050", "CIPK3": "AT2G26980", "AFP2": "AT1G13740", "FLK": "AT3G04610", "FLC": "AT5G10140"}
EXTRA = {"AOP2": ("Chr4", 1351980, 1353854)}                     # TAIR10 pseudogene, in TAIR10_GFF3_genes_transposons.gff only
B = M.load_bubbles()


def chrom_num(s):
    return pd.Series(s).astype(str).str.replace("Chr", "").astype(int).to_numpy()


rows, hits = [], []
for cls in ("snp", "smallindel", "sv"):
    key = idx = None
    for ax in AXES:
        T = pd.read_csv(f"{lib.GEA_TILE}/lfmm_{cls}_gen9_{ax}.csv", usecols=["chrom", "pos", "ref_len", "alt_len", "block", "pval"])
        k = (T.chrom.astype(str) + ":" + T.pos.astype(str) + ":" + T.ref_len.astype(str) + ":" + T.alt_len.astype(str)).to_numpy()
        if key is None:
            key, idx = k, M.bubble_of(chrom_num(T.chrom), T.pos.to_numpy(), B)
            assert (idx >= 0).all(), cls
            bins = B.len_bin.to_numpy()[idx]; alts = B.alt_bin.to_numpy()[idx]
        assert np.array_equal(k, key), (cls, ax)
        thr = .05 / len(T); h = T.pval.to_numpy() < thr
        rows.append(pd.DataFrame({"bin": bins, "alt": alts, "p": T.pval.to_numpy(), "hit": h}).groupby("bin").agg(n=("p", "size"), hits=("hit", "sum"), lam=("p", lambda p: lib.lamgc(p.to_numpy()))).reset_index().assign(cls=cls, axis=ax))
        hits.append(T[h].assign(cls=cls, axis=ax, bin=bins[h], alt=alts[h], bubble=idx[h]))
        print(cls, ax, len(T), flush=True)
R = pd.concat(rows, ignore_index=True); H = pd.concat(hits, ignore_index=True)
H.to_csv(f"{M.RESULTS}/gea_hits_by_bin.csv.gz", index=False)
pd.set_option("display.width", 200); pd.set_option("display.max_rows", 100)
s = R.groupby(["cls", "bin"]).agg(rows=("n", "first"), lam=("lam", "median"), test_hits=("hits", "sum"))
s["hits_per_test"] = s.test_hits / (s.rows * len(AXES))
s = s.join(H.groupby(["cls", "bin"]).agg(blocks=("block", "nunique"), bubbles=("bubble", "nunique"))).fillna(0)
print("\n== GEA by bubble size (arch3v2, 22 axes; lambda is context only)\n", s.reindex(M.LEN_LABELS, level=1).round(5).to_string())
s.to_csv(f"{M.RESULTS}/gea_by_bin.csv")
print("\n== blocks with a hit, if bubbles of at least this size were removed: touched, truly lost, of total")
for cut in M.LEN_LABELS[3:]:
    big = M.LEN_LABELS[M.LEN_LABELS.index(cut):]
    out = {}
    for c in ("snp", "smallindel", "sv"):
        h = H[H.cls == c]; t = set(h.block[h.bin.isin(big)]); rest = set(h.block[~h.bin.isin(big)])
        out[c] = (len(t), len(t - rest), h.block.nunique())
    h = H[H.cls != "snp"]; t = set(h.block[h.bin.isin(big)]); rest = set(h.block[~h.bin.isin(big)])
    out["non-SNP jointly"] = (len(t), len(t - rest), h.block.nunique())
    print(f"  {cut:7s} and larger", out)

E = pd.read_csv(f"{lib.SV_ADAPTIVE}/sv_event_catalog.csv")
i = M.bubble_of(chrom_num(E.chrom), E.pos.to_numpy(), B)
assert (i >= 0).all()
E["bin"] = B.len_bin.to_numpy()[i]
assert E.passes.dtype == bool
P = E[E.passes]
print("\n== SV events by bubble size: catalogue, burden set, coding in the burden set\n",
      pd.DataFrame(dict(all=E.groupby("bin").size(), burden=P.groupby("bin").size(), coding=P[P.context == "CDS"].groupby("bin").size())).reindex(M.LEN_LABELS).fillna(0).astype(int).to_string())

G = lib.load_genes()
spans = {n: (G[G.gene == g].iloc[0].chrom, int(G[G.gene == g].iloc[0].start), int(G[G.gene == g].iloc[0].end)) for n, g in CANDS.items()}
spans.update(EXTRA)
print("\n== named candidates: largest overlapping bubble and hits within 2 kb of the gene")
for name, (ch, st, en) in spans.items():
    c = int(ch.replace("Chr", ""))
    x = H[(H.chrom.astype(str) == ch) & (H.pos >= st - 2000) & (H.pos <= en + 2000)]
    y = B[(B.chrom == c) & (B.end >= st) & (B.pos <= en)]
    print(f"  {name:6s} {ch}:{st}-{en} largest bubble {int(y.max_allele_len.max()) if len(y) else 0:,} bp, {int(y.n_alts.max()) if len(y) else 0} alleles; hits by class and bin", x.groupby(["cls", "bin"]).size().to_dict() if len(x) else {})
