#!/usr/bin/env python
"""Content class of every SV event -- gene x TE -- for the gene-aware burden check and the cargo notebook.

Five classes, insertions and deletions alike, from what the event adds (insertion: the inserted sequence) or removes
(deletion: the deleted Col-0 sequence):

    geneTE     carries a gene AND some TE sequence
    gene       carries a gene, no TE sequence
    TE         no gene, >= 50% TE
    partialTE  no gene, TE >= 10% and < 50%
    other      no gene, TE < 10% (simple repeat: >= 50% simple repeat / low complexity; else nothing identified)

"Some TE" means at least TE_FLOOR = 10% of the sequence masked as TE (a few masked bp do not make a TE SV); a simple
repeat needs at least SIMPLE_MIN = 50% of the sequence simple repeat / low complexity (as TE needs 50% for "TE").

TE content: the classification of the event's representative record (graffite/sv_repeat_class_events.csv, span_te;
`_te_classify.py`).

A gene is a protein-coding gene that is not the TE's own. TE-derived "protein-coding" genes (`_te_derived_genes.py`,
`te_gene`) never count, on any path; organellar (ATCG/ATMG) copies do.
- Insertions, read from the annotation of a carrier's 1001G+ assembly (`_insertion_asm_genes.py`, the per-event call):
  a carried TAIR10 gene (Liftoff, >= 50% of its CDS inside the insertion, any relation), or a Helixer-only gene whose
  protein's best match is a non-TE Col-0 protein-coding gene (`_helixer_only_protein_check.py`, protein_class
  "non-TE paralogue"). Insertions not placed in any carrier have no gene call (`gene_called` = False) and are
  classified by TE content alone.
- Deletions: a TAIR10 protein-coding gene with >= 50% of its CDS (union over isoforms) inside the REF allele's span
  (pos .. pos + len(REF) - 1, as the catalog's landing site and the TE classification of the deleted sequence). Col-0 has no Helixer annotation, and every Col-0 gene is annotated, so there is no "unannotated" deletion gene.

Counting every gene model instead (transposases included) turns intact autonomous TEs into "gene + TE" (566 passing
TE insertions), so that class would mean "full-length TE" rather than "a TE carrying a host gene"; it is not used.

Three labels per event:
  content   the 5 classes above (burden model 3, `burden/build_tables.py`)
  cls       the 8 classes of `sv_insertion_cargo_repeatmasker.ipynb` (1c) and the GEA cargo layer
            (`genes/convergence/gea_sv_cargo_data.py`): known gene + TE, known gene no TE, unannotated gene + TE,
            unannotated gene no TE, TE, partial TE, simple repeat, nothing identified. A known gene (a carried TAIR10
            gene; for a deletion, a Col-0 gene) wins over an unannotated one (a Helixer-only non-TE paralogue).
  cls5      the same with the four gene classes pooled ("carries a gene"): TE, partial TE, carries a gene, simple
            repeat, nothing identified -- the groups of the main figures (`_sv_classic_sfs.py`, Fig 3).

Env: basic. Writes results/sv_adaptive/sv_event_gcargo.csv (one row per event: key, kind, passes, content, cls, cls5,
gene, gene_kind, gene_called, span_te, span_simple).
"""
import os, sys
from collections import defaultdict
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib
from _insertion_asm_genes import _union, cds_inside, CARRIED

SA = lib.SV_ADAPTIVE                     # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
CLS8 = ["TE", "partial TE", "known gene + TE", "unannotated gene + TE", "known gene, no TE", "unannotated gene, no TE",
        "simple repeat", "nothing identified"]                     # display order: TE first, then genes, then no TE
CLS5 = {"TE": "TE", "partial TE": "partial TE", "known gene + TE": "carries a gene", "unannotated gene + TE": "carries a gene",
        "known gene, no TE": "carries a gene", "unannotated gene, no TE": "carries a gene", "simple repeat": "simple repeat",
        "nothing identified": "nothing identified"}                 # the 5 groups of the main figures (Fig 3)


TE_FLOOR = 0.10                 # minimum TE share for "some TE" (partial TE, gene + TE)
SIMPLE_MIN = 0.50               # minimum simple-repeat share for "simple repeat"

def main():
    C = pd.read_csv(f"{SA}/sv_event_catalog.csv", usecols=["key", "chrom", "pos", "kind", "size_bp", "passes"])
    EV = pd.read_csv(f"{SA}/graffite/sv_repeat_class_events.csv", usecols=["rep_key", "span_te", "span_simple"]) \
        .rename(columns={"rep_key": "key"})
    C = C.merge(EV, on="key", how="left")
    assert C.span_te.notna().all(), "events without a repeat class"
    # insertions
    W = pd.concat([pd.read_csv(f"{SA}/asm_genes/insertion_asm_genes_Chr{i}.csv", dtype={"asm": str}) for i in range(1, 6)])
    TD = pd.read_csv(lib.TE_DERIVED_GENES)
    HP = pd.read_csv(f"{SA}/helixer_only_proteins.csv")
    hx = HP.groupby("key").protein_class.agg(lambda c: (c == "non-TE paralogue").any()).to_dict()
    TES = set(TD.gene[TD.te_gene])
    lo_ok = W.lo_genes.fillna("").map(lambda s: any(g and g not in TES for g in s.split(";")))   # organellar genes are never in TES
    W["gene_called"] = W.mapped == True
    W["gene_kind"] = np.select([lo_ok & W.gene_called, W.key.map(hx).fillna(False).astype(bool) & W.gene_called],
                               ["known", "unannotated"], "")         # a known gene wins over an unannotated one
    W["gene"] = W.gene_kind != ""
    ins = C[C.kind == "ins"].merge(W[["key", "gene", "gene_kind", "gene_called"]], on="key", how="left")
    ins["gene_kind"] = ins.gene_kind.fillna("")
    ins["gene"] = ins.gene.fillna(False).astype(bool)
    ins["gene_called"] = ins.gene_called.fillna(False).astype(bool)
    # deletions: TAIR10 protein-coding genes inside the deleted span
    g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#", usecols=[0, 2, 3, 4, 8],
                    names=["chrom", "feat", "start", "end", "attr"])
    c = g[g.feat == "CDS"].copy()
    c["gene"] = c.attr.str.extract(r"Parent=([^;,]+)")[0].str.replace(r"\.\d+$", "", regex=True)
    gcds = {gid: (d.chrom.iloc[0], _union(list(zip(d.start, d.end)))) for gid, d in c.groupby("gene")}
    byc = defaultdict(list)
    for gid, (ch, iv) in gcds.items():
        byc[ch].append((iv[0][0], iv[-1][1], iv, sum(e - s + 1 for s, e in iv), gid))
    idx = {}
    for ch, v in byc.items():
        v.sort(); st = np.array([x[0] for x in v]); idx[ch] = (v, st, max(x[1] - x[0] for x in v))
    RL = pd.read_csv(f"{SA}/graffite/sv_repeat_class_records.csv", usecols=["key", "seq_len"]).set_index("key").seq_len
    dele = C[C.kind == "del"].copy()
    dele["ref_len"] = dele.key.map(RL)                 # the whole REF, as the catalog's landing site and the TE class
    assert dele.ref_len.notna().all()
    hit = []
    for r in dele.itertuples():
        lo, hi = r.pos, r.pos + int(r.ref_len) - 1     # the REF span: a replacement's ALT need not be a 1-bp anchor
        v, st, ml = idx[r.chrom]
        i0, i1 = np.searchsorted(st, lo - ml, "left"), np.searchsorted(st, hi, "right")
        hit.append(any(e >= lo and cds_inside(iv, lo, hi) / tot >= CARRIED and gid not in TES for s, e, iv, tot, gid in v[i0:i1]))
    dele["gene"] = hit; dele["gene_called"] = True; dele["gene_kind"] = np.where(dele.gene, "known", "")
    D = pd.concat([ins, dele], ignore_index=True)
    hte = D.span_te >= TE_FLOOR                                      # some TE: at least TE_FLOOR of the sequence
    D["content"] = np.select([D.gene & hte, D.gene, D.span_te >= .5, hte],
                             ["geneTE", "gene", "TE", "partialTE"], "other")
    # the 8 classes of sv_insertion_cargo_repeatmasker.ipynb (1c): the gene classes split into known and unannotated,
    # the no-gene, no-TE class split into simple repeat and nothing identified
    kn, un, te = D.gene_kind == "known", D.gene_kind == "unannotated", hte
    D["cls"] = np.select([kn & te, kn, un & te, un, D.span_te >= .5, te, D.span_simple >= SIMPLE_MIN],
                         ["known gene + TE", "known gene, no TE", "unannotated gene + TE", "unannotated gene, no TE", "TE",
                          "partial TE", "simple repeat"], "nothing identified")
    D["cls5"] = D.cls.map(CLS5)
    D[["key", "kind", "passes", "content", "cls", "cls5", "gene", "gene_kind", "gene_called", "span_te", "span_simple"]] \
        .to_csv(f"{SA}/sv_event_gcargo.csv", index=False)
    P = D[D.passes]
    print(f"wrote {SA}/sv_event_gcargo.csv: {len(D):,} events ({len(P):,} passing)")
    print(f"passing insertions without a gene call (not placed): {int((~P.gene_called).sum()):,} of {int((P.kind == 'ins').sum()):,}\n")
    print("PASSING EVENTS by content class\n"); print(pd.crosstab(P.content, P.kind, margins=True).to_string())
    print("\nALL EVENTS by class (8)\n"); print(pd.crosstab(D.cls, D.kind, margins=True).reindex(CLS8 + ["All"]).to_string())


if __name__ == "__main__":
    main()
