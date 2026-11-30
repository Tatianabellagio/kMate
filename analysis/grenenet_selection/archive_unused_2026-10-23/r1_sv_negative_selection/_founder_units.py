#!/usr/bin/env python
"""Per-chromosome panel with SVs as Truvari EVENTS, for the founder-level scripts (`_founder_*.py`).

`load_chrom(ch)` returns the same things those scripts read from panel/arch3 (founders, pos, ref_len, alt_len, var_pa,
var_called as founders x columns CSR), with one change: every SV record (|alt_len - ref_len| > 50) is replaced by its
EVENT (`arch3_event_map.npz`, Truvari collapse defaults, within a bubble and type). A founder carries an event if it
carries any member allele and is called at it if called at any member (the union rule of `_build_event_units.py`);
the event's pos / ref_len / alt_len are those of its most-carried member (as `qc/_build_panel_stats_nb.py`). SNP and
short-indel records (<= 50 bp) are returned unchanged. Column order: non-SV records, then events.

Which unit the `_founder_*` scripts use is set by the environment: FOUNDER_UNIT=events (default: records, the original
behaviour); outputs then carry the suffix `_events` (`suffix()`), so both versions sit side by side. FOUNDER_UNIT=bubbles
does the same with whole pangenome bubbles (`arch3_bubble_map.npz`: every SV allele of a bubble merged; suffix `_bubbles`).

Which allele a founder is counted for: FOUNDER_COUNT=nonref (default: the non-Col-0 allele, so "insertion load" is
sequence the founder has and Col-0 lacks) or FOUNDER_COUNT=minor, the burden models' rule (`_sv_burden_build.counted`):
per column, the allele at frequency <= 0.5 among the called founders (the non-Col-0 allele, else Col-0's, i.e. called
and not carrying it; ties -> non-Col-0), for SNPs, short variants and SV events alike. Suffix `_minor` added.
"""
import os, sys
import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib

HERE = os.path.dirname(os.path.abspath(__file__))
SA = f"{HERE}/results/sv_adaptive"
SV_BP = 50
LONGREAD_78 = f"{lib.GEA}/r3_persite_gwas/results/sv_snp_ld_v2/longread_founders_78.txt"


def count():
    c = os.environ.get("FOUNDER_COUNT", "nonref")
    assert c in ("nonref", "minor"), c
    return c


def minor_flip(vp, vc):
    """Burden COUNT=minor: per column, the carriers of the allele at frequency <= 0.5 among the called founders."""
    P = vp.astype(np.float64).tocsc(); Q = vc.astype(np.float64).tocsc()
    assert (P - Q).max() <= 0, "a founder carries an allele where it is not called"
    c = np.asarray(P.sum(0)).ravel(); k = np.asarray(Q.sum(0)).ravel(); mn = c <= k / 2
    f = np.flatnonzero(~mn)                                     # only these columns flip: build Q - P for them alone
    B = (Q[:, f] - P[:, f]).tocoo()
    A = (P @ sp.diags(mn.astype(np.float64))
         + sp.csc_matrix((B.data, (B.row, f[B.col])), shape=P.shape)).tocsr()
    A.eliminate_zeros()
    assert (np.asarray(A.sum(0)).ravel() <= k / 2 + 1e-9).all()
    return A.astype(np.int8), vc


def unit():
    u = os.environ.get("FOUNDER_UNIT", "records")
    assert u in ("records", "events", "bubbles"), u
    return u


def suffix():
    return {"records": "", "events": "_events", "bubbles": "_bubbles"}[unit()] + ("_minor" if count() == "minor" else "")


def longread_founders():
    """The 78 founders genotyped from their own long-read assemblies (the cactus side of the panel). Not the 80 of
    data/founder_split_cactus_pg.json: 5772 and 9947 have assemblies but are PanGenie-genotyped in the panel."""
    s = set(l.strip() for l in open(LONGREAD_78) if l.strip()); assert len(s) == 78
    return s


def load_chrom(ch):
    cl = ch.lower(); base = f"{lib.PROJ}/panel/arch3/{cl}/var_pa_231_arch3_{cl}"
    meta = np.load(f"{base}.meta.npz", allow_pickle=True)
    founders = meta["founders"].astype("U6")
    pos = meta["pos"].astype(np.int64); rl = meta["ref_len"].astype(np.int64); al = meta["alt_len"].astype(np.int64)
    vp = sp.load_npz(f"{base}.var_pa.npz").tocsr(); vc = sp.load_npz(f"{base}.var_called.npz").tocsr()
    if unit() == "records":
        if count() == "minor": vp, vc = minor_flip(vp, vc)
        return founders, pos, rl, al, vp, vc
    # events: Truvari events; bubbles: every allele of a pangenome bubble merged into one unit (arch3_bubble_map.npz)
    EM = np.load(f"{SA}/arch3_{'event' if unit() == 'events' else 'bubble'}_map.npz")
    cols = EM[f"{ch}_rec"]; evid = EM[f"{ch}_bubble"]
    sv = np.abs(al - rl) > SV_BP
    assert np.array_equal(np.sort(cols), np.where(sv)[0]), "event map records must be the > 50 bp records"
    n_ev = int(evid.max()) + 1
    Mm = sp.csr_matrix((np.ones(evid.size), (np.arange(evid.size), evid)), shape=(evid.size, n_ev))
    vpc, vcc = vp.tocsc(), vc.tocsc()
    EvP = ((vpc[:, cols] @ Mm) > 0).astype(np.int8).tocsr()
    EvC = ((vcc[:, cols] @ Mm) > 0).astype(np.int8).tocsr()
    ac = np.asarray(vpc[:, cols].sum(0)).ravel()
    order = np.lexsort((np.arange(cols.size), -ac, evid))          # per event: most-carried member first
    first = order[np.r_[True, np.diff(evid[order]) != 0]]; assert first.size == n_ev
    rep = cols[first]
    keep = np.where(~sv)[0]
    VP = sp.hstack([vpc[:, keep], EvP]).tocsr(); VC = sp.hstack([vcc[:, keep], EvC]).tocsr()
    if count() == "minor": VP, VC = minor_flip(VP, VC)
    return (founders, np.r_[pos[keep], pos[rep]], np.r_[rl[keep], rl[rep]], np.r_[al[keep], al[rep]], VP, VC)
