#!/usr/bin/env python
"""Every bubble PanGenie skips (an allele contains N): its size, panel records, founders called, genes, and overlap with the GEA
candidate genes. Answers whether other bubbles are like FLC (important genes left long-read-only). env: kmate. Read-only.
-> results/n_bubbles/n_bubbles.csv (one row per N bubble), n_bubble_genes.csv (gene x bubble)"""
import json, os, sys
import numpy as np, pandas as pd, scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, GEA)
import lib                                                       # noqa: E402

OUT = f"{HERE}/results/n_bubbles"; os.makedirs(OUT, exist_ok=True)
BUB = f"{os.path.dirname(GEA)}/panel_qc/pangenie_accuracy/big_bubbles/results/bubble_intervals.csv.gz"
FLOOR = 116

B = pd.read_csv(BUB)
N = B[B.is_n].copy().reset_index(drop=True)
N["chrom"] = "Chr" + N.chrom.astype(str)
N["span"] = N.end - N.pos
rows = []
for c in lib.CHROMS:
    base = lib.var_pa_prefix(c)
    m = np.load(f"{base}.meta.npz", allow_pickle=True)
    pos = m["pos"].astype(int)
    nc = np.asarray(sp.load_npz(f"{base}.var_called.npz").sum(0)).ravel()
    x = N[N.chrom == c]
    for i, r in x.iterrows():
        a, b = np.searchsorted(pos, r.pos), np.searchsorted(pos, r.end)
        rows.append(dict(i=i, records=b - a, median_called=float(np.median(nc[a:b])) if b > a else np.nan,
                         pass_floor=int((nc[a:b] >= FLOOR).sum())))
N = N.join(pd.DataFrame(rows).set_index("i"))
g = lib.load_genes()
sym = json.load(open(f"{lib.CONV_RESULTS_SHARED}/gene_symbols_cache.json"))
G = []
for i, r in N.iterrows():
    h = g[(g.chrom == r.chrom) & (g.start < r.end) & (g.end > r.pos)]
    for _, k in h.iterrows():
        s = sym.get(k.gene)
        G.append(dict(bubble=i, chrom=r.chrom, bubble_pos=r.pos, span=r.span, gene=k.gene, symbol=s if isinstance(s, str) else (s or {}).get("symbol", "") if isinstance(s, dict) else ""))
G = pd.DataFrame(G)
N["genes"] = N.index.map(G.groupby("bubble").size()).fillna(0).astype(int)
N.to_csv(f"{OUT}/n_bubbles.csv", index=False); G.to_csv(f"{OUT}/n_bubble_genes.csv", index=False)
print(f"N bubbles: {len(N):,} | span total {N.span.sum()/1e6:.2f} Mb | records {N.records.sum():,} "
      f"(passing the {FLOOR} floor: {N.pass_floor.sum():,}) | genes {G.gene.nunique():,}")
print("by chromosome:", N.groupby("chrom").size().to_dict())
print("span quantiles (bp):", N.span.quantile([.1, .5, .9, .99]).round().to_dict(), "| >=10 kb:", int((N.span >= 1e4).sum()))
print("median called per bubble, quantiles:", N.median_called.quantile([.1, .5, .9]).to_dict())
print("bubbles with >= 1 gene:", int((N.genes > 0).sum()))
print("symbol cache entry example:", list(sym.items())[:2])
