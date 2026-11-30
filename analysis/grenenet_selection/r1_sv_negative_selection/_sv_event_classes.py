#!/usr/bin/env python
"""ONE table of the classes every SV analysis groups events by -- location, content, size and reading frame -- so no
notebook or burden build re-derives them.

Per SV event (`sv_event_catalog.csv` order, every event, `passes` kept as a column):
  loc       where it lands: the catalog's flanking-base flags, first match wins, CDS > UTR > intron > promoter >
            intergenic (the content models' cascade; the reference-TE layer is not used -- for the six-context view
            with it, use the catalog's `context`)
  span_te   fraction of the SV's sequence (inserted, or deleted Col-0) masked as TE (`sv_event_gcargo.csv`)
  te        span_te >= 0.5 -- TE content, as in every burden model
  content   the 5 gene x TE classes of `_sv_gcargo_classes.py` (geneTE, gene, TE, partialTE, other)
  cls       its 8 content classes (known gene + TE, ..., nothing identified)
  te_superfamily, te_family   the TE superfamily / family covering most of the SV's sequence (GraffiTE-protocol
            RepeatMasker run, `graffite/sv_repeat_class_events.csv` top_superfamily / top_family; empty without a TE hit).
            The LTR split (superfamily starting "LTR") and the ONSEN flag (family ATCOPIA78) of the content burden
            variants are read from here (added 2026-10-14, until then re-derived inside `_sv_burden_cargo_build.py`).
  size_bp   the catalog's length;  large = size_bp >= 500 (the size split)
  inframe   size_bp % 3 == 0 (whole codons; a frameshift otherwise)
  frame     reading-frame state, only where length mod 3 IS a reading-frame change: I (in-frame) / F (frameshift) when
            the variable segment lies inside ONE coding exon -- both flanking bases (catalog flank_left / flank_right of the
            representative record) inside the same TAIR10 CDS feature of a non-TE-derived gene -- AND every record of
            the event has the same length mod 3 == 0 status (Truvari merges records whose sizes are only >= 95% similar);
            U (undefined) otherwise: a deletion running past the exon or removing genes, an insertion at an exon boundary,
            records that disagree. Added 2026-10-10 (audit of the cargo12r frame model: 63% of non-TE "frameshift" coding
            deletions ran past their exon, and 34% of multi-record coding events had records disagreeing on frame).
  replacement  both alleles carry sequence of their own: in the event's representative record the shorter allele, less its
            1-bp anchor, is at least REPL_MIN = 50% as long as the longer one (e.g. a 19,485 bp REF against a 19,376 bp ALT
            of different sequence). Insertion / deletion is decided by net length and content is read from the longer
            allele, as for every event (the usual convention); these are flagged, not re-classified -- 15 of the 18,397
            passing events, too few to move any burden term.
Env: basic. Writes results/sv_adaptive/sv_event_classes.csv.
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib

OUT = lib.SV_ADAPTIVE           # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
SIZE_CUT = 500
REPL_MIN = 0.5
LOCS = ["cds", "utr", "intron", "promoter", "intergenic"]


def frame_state(E, rl):
    """I / F / U per event (docstring): the segment inside one coding exon AND the event's records agree on length mod 3."""
    g = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#",
                    names=["chrom", "src", "feat", "start", "end", "score", "strand", "frame", "attr"])
    g = g[(g.feat == "CDS") & g.chrom.isin(lib.CHROMS)]
    tes = set(pd.read_csv(lib.TE_DERIVED_GENES).query("te_gene").gene)   # TE-derived: not genes
    g = g[~g.attr.str.extract(r"Parent=([^;,]+)")[0].str.replace(r"\.\d+$", "", regex=True).isin(tes)]
    ch = E.key.str.split("|").str[0].to_numpy(); L = E.flank_left.to_numpy(np.int64); R = E.flank_right.to_numpy(np.int64)
    inside = np.zeros(len(E), bool)
    for C in lib.CHROMS:
        m = np.where(ch == C)[0]; d = g[g.chrom == C].sort_values("start")
        if not len(m) or not len(d): continue
        s, emax = d.start.to_numpy(), np.maximum.accumulate(d.end.to_numpy())   # a CDS feature starting <= L reaching >= R
        j = np.searchsorted(s, L[m], side="right") - 1; ok = j >= 0
        inside[m[ok]] = emax[j[ok]] >= R[m][ok]
    Rr = pd.read_csv(f"{OUT}/graffite/sv_repeat_class_records.csv", usecols=["event_key", "size_bp"])
    Ev = pd.read_csv(f"{OUT}/graffite/sv_repeat_class_events.csv", usecols=["event_key", "rep_key"]).set_index("rep_key").event_key
    agree = (Rr.size_bp % 3 == 0).groupby(Rr.event_key).nunique().eq(1)
    ag = E.key.map(Ev).map(agree)
    assert ag[E.passes.astype(bool)].notna().all(), "passing events without their records' sizes"
    return np.where(inside & ag.fillna(False).astype(bool).to_numpy(), np.where(E.size_bp % 3 == 0, "I", "F"), "U")


def main():
    CAT = pd.read_csv(f"{OUT}/sv_event_catalog.csv", usecols=["key", "pos", "kind", "size_bp", "passes", "L_CDS", "L_UTR", "L_intron", "L_promoter",
                                                       "flank_left", "flank_right"])
    GC = pd.read_csv(f"{OUT}/sv_event_gcargo.csv", usecols=["key", "span_te", "content", "cls"])
    E = CAT.merge(GC, on="key", how="left", validate="1:1")
    RC = pd.read_csv(f"{OUT}/graffite/sv_repeat_class_events.csv", usecols=["rep_key", "top_superfamily", "top_family"])
    RC = RC.rename(columns={"rep_key": "key", "top_superfamily": "te_superfamily", "top_family": "te_family"})
    E = E.merge(RC, on="key", how="left", validate="1:1")
    assert E.loc[E.passes.astype(bool), "span_te"].notna().all(), "passing events without a TE classification"
    f = lambda c: E[c].fillna(False).astype(bool).to_numpy()
    E["loc"] = np.select([f("L_CDS"), f("L_UTR"), f("L_intron"), f("L_promoter")], LOCS[:4], "intergenic")
    E["te"] = E.span_te >= 0.5
    E["large"] = E.size_bp >= SIZE_CUT
    E["inframe"] = E.size_bp % 3 == 0
    # replacement: lengths of the representative record (key = "Chr|panel record"), anchor base removed from both alleles
    rl, al = np.zeros(len(E), np.int64), np.zeros(len(E), np.int64)
    ch = E.key.str.split("|").str[0].to_numpy(); rec = E.key.str.split("|").str[1].astype(int).to_numpy()
    for C in lib.CHROMS:
        m = ch == C; meta = np.load(f"{lib.var_pa_prefix(C)}.meta.npz", allow_pickle=True)
        rl[m] = meta["ref_len"][rec[m]]; al[m] = meta["alt_len"][rec[m]]
    assert (np.abs(al - rl) == E.size_bp.to_numpy()).all(), "representative-record lengths do not match the catalog sizes"
    sh, lg = np.minimum(rl, al) - 1, np.maximum(rl, al) - 1
    E["replacement"] = sh >= REPL_MIN * lg
    E["frame"] = frame_state(E, rl)
    E = E[["key", "kind", "passes", "size_bp", "loc", "span_te", "te", "content", "cls", "te_superfamily", "te_family",
           "large", "inframe", "frame", "replacement"]]
    E.to_csv(f"{OUT}/sv_event_classes.csv", index=False)
    P = E[E.passes.astype(bool)]
    print(f"wrote {OUT}/sv_event_classes.csv: {len(E):,} events ({len(P):,} passing)\n\npassing events, location x TE content:")
    print(pd.crosstab(P["loc"], P.te).reindex(LOCS).to_string())
    print("\npassing coding events, TE content x frame state (I in-frame, F frameshift, U undefined):")
    print(pd.crosstab(P.loc[P["loc"] == "cds", "te"], P.loc[P["loc"] == "cds", "frame"]).to_string())
    print(f"\nreplacements (shorter allele >= {REPL_MIN:.0%} of the longer): {int(E.replacement.sum()):,} of {len(E):,} events, "
          f"{int(P.replacement.sum())} of {len(P):,} passing")


if __name__ == "__main__":
    main()
