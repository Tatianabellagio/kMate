#!/usr/bin/env python
"""Attach the INSERTED-SEQUENCE content class to every tested insertion in `sv_purging_annotated{TAG}.csv`, plus
log size, log own carriers and a TE-derived flag -- the input of the size / TE section of sv_purging_fixed.ipynb
and sv_purging_fixed_allele.ipynb.

Content comes from the project's one TE / content classification (RepeatMasker + RepBase, `_te_classify.py`;
carrier-assembly gene calls, `_sv_gcargo_classes.py`), at the EVENT level:
  record key "Chr|rec" -> event_key (graffite/sv_repeat_class_records.csv) -> rep_key (graffite/
  sv_repeat_class_events.csv) -> sv_event_gcargo.csv (keyed on the catalog key = rep_key).
Columns added:
  event_key     the Truvari event the record belongs to
  ev_cls        the 8 classes of sv_event_gcargo.csv `cls` (TE, partial TE, known gene + TE, ...)
  ev_cls5       the same with the four gene classes pooled ("carries a gene"; `cls5`)
  gene_called   False = insertion not placed in any carrier assembly; its gene content is unknown and it is
                classified by TE content alone
  span_te       fraction of the event's representative sequence masked as TE
  top_family    RepBase family covering most of the representative sequence ("" = no TE)
  te            1 if span_te >= 0.5. A binary TE-derived flag on sequence content alone: `ev_cls == "TE"` also
                requires "no gene", and genes are only called for placed insertions, so that flag would mix
                assembly placement into TE content and send mostly-TE gene-carrying insertions to "other".
                0.5 is the threshold that defines the TE class, so every ev_cls TE insertion has te = 1.
`cls` in the input is the variant class (insertion / deletion / indel), hence the ev_ prefix.

Join: af_store non-SNP row (`afrow`; for events the representative allele, i.e. the member with most
carriers) -> arch3 panel record index -> key "Chr|rec".
Env: basic. SV_TAG selects the run (e.g. _rec2, _event2). Writes sv_purging_insertions{TAG}_seqclass.csv.
"""
import os, sys
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib

OUT = f"{lib.GEA}/r1_sv_negative_selection/results/sv_adaptive"
TAG = os.environ.get("SV_TAG", "")
CLS8 = ["TE", "partial TE", "known gene + TE", "unannotated gene + TE", "known gene, no TE", "unannotated gene, no TE",
        "simple repeat", "nothing identified"]          # display order of _sv_gcargo_classes.py


def event_content(keys):
    """Record keys "Chr|rec" -> event content class (one row per input key, in order)."""
    R = pd.read_csv(f"{OUT}/graffite/sv_repeat_class_records.csv", usecols=["key", "event_key"])
    E = pd.read_csv(f"{OUT}/graffite/sv_repeat_class_events.csv", usecols=["event_key", "rep_key", "top_family"])
    G = pd.read_csv(f"{OUT}/sv_event_gcargo.csv", usecols=["key", "cls", "cls5", "gene_called", "span_te"]) \
        .rename(columns={"key": "rep_key", "cls": "ev_cls", "cls5": "ev_cls5"})
    X = pd.DataFrame({"key": list(keys)}).merge(R, on="key", how="left").merge(E, on="event_key", how="left") \
        .merge(G, on="rep_key", how="left")
    X["top_family"] = X.top_family.fillna("")
    X["te"] = (X.span_te >= 0.5).astype(int)
    return X[["key", "event_key", "ev_cls", "ev_cls5", "gene_called", "span_te", "top_family", "te"]]


def record_keys(I):
    """af_store non-SNP row -> arch3 panel record key "Chr|rec"."""
    idx = np.load(f"{lib.AF_STORE}/index_nonsnp.npz"); ch = idx["chrom"].astype("U5")
    off, o = {}, 0
    for C in lib.CHROMS:
        off[C] = o; o += int((ch == C).sum())
    rec = np.zeros(len(I), np.int64)
    for C in lib.CHROMS:
        m = np.load(f"{lib.PROJ}/panel/arch3/{C.lower()}/var_pa_231_arch3_{C.lower()}.meta.npz", allow_pickle=True)
        nonsnp = np.where(~((m["ref_len"] == 1) & (m["alt_len"] == 1)))[0]
        s = (I.chrom == C).to_numpy(); rec[s] = nonsnp[I.afrow.to_numpy()[s] - off[C]]
    return rec


def main():
    V = pd.read_csv(f"{OUT}/sv_purging_annotated{TAG}.csv")
    I = V[(V.cls == "insertion") & V.origin.isin(["cold-specific", "shared", "warm-specific"])].copy()
    I["key"] = I.chrom + "|" + pd.Series(record_keys(I), index=I.index).astype(str)
    I = I.merge(event_content(I.key), on="key", how="left")
    print(f"content class missing: {int(I.ev_cls.isna().sum())} of {len(I)}")
    I["lsize"] = np.log10(I.size_bp); I["lcar"] = np.log10(I.n_carriers)
    I.to_csv(f"{OUT}/sv_purging_insertions{TAG}_seqclass.csv", index=False)
    print(pd.crosstab(I.origin, I.ev_cls).reindex(columns=CLS8).fillna(0).astype(int).to_string())
    print(f"\nTE-derived (span_te >= 0.5) by origin:\n{I.groupby('origin').te.mean().round(3).to_string()}")
    print(f"[wrote] {OUT}/sv_purging_insertions{TAG}_seqclass.csv")


if __name__ == "__main__":
    main()
