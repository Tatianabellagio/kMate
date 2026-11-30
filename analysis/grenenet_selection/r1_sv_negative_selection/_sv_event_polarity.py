#!/usr/bin/env python
"""Frequency-based description of every SV event, with no ancestral/derived call and no thresholds.

An SV is a presence/absence polymorphism of a segment; insertion vs deletion only says which allele Col-0 carries.
The only direction used is frequency: the MINOR allele (presence or absence) and the folded frequency (maf).

Per event (sv_event_catalog.csv; n_carriers = founders carrying the non-Col-0 allele):
  f_nonref       n_carriers / n_called
  call_rate      n_called / N_FOUNDERS (231)
  presence       the allele that has the segment: the non-Col-0 allele of an insertion, the Col-0 allele of a deletion
  presence_freq  f_nonref (ins) or 1 - f_nonref (del);  presence_n  n_carriers (ins) or n_called - n_carriers (del)
  presence_bio1  mean origin bio1 (lib.founder_climate(), the one founder-climate table; identical to the bio1 column of
                 the arch3 founder_burden_event.csv this read before) of the founders carrying the presence allele, from
                 the panel version's genotype matrices (lib.var_pa_prefix; for a deletion: founders called and not
                 carrying it)
  minor_allele   "presence" if presence_freq <= 0.5, else "absence" (ties -> presence);  maf = min(presence_freq, 1 - presence_freq)
No frequency cut-off defines a class. The output holds every event; filter on call_rate downstream (the burden and GEA
use 0.5 or 0.9). The printed summary is repeated at call_rate >= 0, 0.5 and 0.9.

TSD check (diagnostic only; it defines nothing): a target-site duplication means the segment arose by transposition,
so among TSD-PASS events the minor allele is expected to be presence for insertions. For deletions it need not be: a
TSD says how an old TE first arrived, while the polymorphism seen now can be a rare later loss of a near-fixed TE.
TSDs were tested only within GraffiTE's scope (indel-typed records with a single OneCode copy and OneCode span > 0.8),
so untested is not evidence of anything.

Panel version from KMATE_PANEL (lib.py): every input and the output are in the panel's SV layer lib.SV_ADAPTIVE
(results/sv_adaptive for arch3, results/sv_adaptive_arch3v2 for arch3v2). Events and their keys come from the
catalogue and arch3_event_map.npz (Truvari events; key = the event's first record, never chrom:pos).
Inputs: sv_event_catalog.csv, arch3_event_map.npz, sv_event_gcargo.csv (`_sv_gcargo_classes.py`),
$GRAFFITE_DIR/sv_repeat_class_events.csv (`_te_classify.py`), the panel's var_pa / var_called matrices,
lib.founder_climate(). Env: kmate. Compute node. Env GRAFFITE_DIR (default graffite).
Writes lib.SV_ADAPTIVE/sv_event_polarity.csv.
Usage: KMATE_PANEL=arch3v2 python r1_sv_negative_selection/_sv_event_polarity.py
"""
import os, sys
import numpy as np, pandas as pd
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib

SA = lib.SV_ADAPTIVE                  # the panel version's SV layer (KMATE_PANEL; arch3: results/sv_adaptive)
lib.check_version_dir(SA, "SV layer")
GD = os.environ.get("GRAFFITE_DIR", "graffite")
N_FOUNDERS = 231
CALL_RATES = [0.0, 0.5, 0.9]
MINORS = ["presence", "absence"]
CLS5 = ["TE", "partial TE", "carries a gene", "simple repeat", "nothing identified"]


def presence_carriers(keys):
    """Per event key: founders carrying the PRESENCE allele (an insertion's non-Col-0 allele, a deletion's Col-0 allele;
    called and not carrying the deletion), their number and mean origin bio1. Events as in the burden builds: Truvari
    events (arch3_event_map.npz), carriers = union over the event's alleles, key = the event's first record."""
    EM = np.load(f"{SA}/arch3_event_map.npz")
    B1 = lib.founder_climate().bio1; B1.index = B1.index.astype(str)
    want, out = set(keys), {}
    for C in lib.CHROMS:
        base = lib.var_pa_prefix(C)
        meta = np.load(f"{base}.meta.npz", allow_pickle=True)
        b1 = B1.reindex([str(x) for x in meta["founders"]]).to_numpy(float); assert not np.isnan(b1).any()
        dl = meta["alt_len"].astype(np.int64) - meta["ref_len"].astype(np.int64)
        vp = sp.load_npz(f"{base}.var_pa.npz").tocsc(); vc = sp.load_npz(f"{base}.var_called.npz").tocsc()
        rec2e = pd.Series(EM[f"{C}_bubble"], index=EM[f"{C}_rec"])
        for kind, m in (("ins", dl > 50), ("del", -dl > 50)):
            cols = np.where(m)[0]; e = rec2e.reindex(cols).to_numpy()
            ue, li = np.unique(e.astype(np.int64), return_inverse=True); li = li.ravel()
            first = np.full(ue.size, -1, np.int64)
            for j in range(cols.size - 1, -1, -1):
                first[li[j]] = j
            ek = np.array([f"{C}|{r}" for r in cols[first]]); sel = np.flatnonzero(np.isin(ek, list(want)))
            if not sel.size:
                continue
            M = sp.csr_matrix((np.ones(cols.size), (li, np.arange(cols.size))), shape=(ue.size, cols.size))[sel]
            Pf = ((M @ (vp[:, cols] > 0).astype(np.float64).T.tocsr()) > 0).astype(np.float64)
            Qf = ((M @ (vc[:, cols] > 0).astype(np.float64).T.tocsr()) > 0).astype(np.float64)
            Pr = Pf if kind == "ins" else (Qf - Pf)                    # carriers of the presence allele
            n = np.asarray(Pr.sum(1)).ravel(); mb = np.asarray(Pr @ b1).ravel() / np.maximum(n, 1)
            out.update({k: (int(a), (b if a > 0 else np.nan)) for k, a, b in zip(ek[sel], n, mb)})
    return pd.DataFrame.from_dict(out, orient="index", columns=["presence_n_check", "presence_bio1"])


def report(D, min_rate):
    D = D[D.call_rate >= min_rate]
    print(f"\n=== events with call_rate >= {min_rate} ({len(D):,} events) ===")
    print("\n(a) minor allele x kind"); print(pd.crosstab(D.minor_allele, D.kind, margins=True).reindex(MINORS + ["All"]).to_string())
    print("\n(a) minor allele x cls5 (insertions and deletions pooled)")
    print(pd.crosstab(D.minor_allele, D.cls5, margins=True).reindex(index=MINORS + ["All"], columns=CLS5 + ["All"]).to_string())
    print("\n(a) maf (folded frequency) quantiles by kind")
    print(D.groupby("kind").maf.quantile([.1, .25, .5, .75, .9]).unstack().round(4).to_string())
    print("\n(b) whole-TE share (% cargo == te_full) by minor allele")
    print(D.groupby("minor_allele").cargo.apply(lambda s: 100 * (s == "te_full").mean()).reindex(MINORS).round(1).to_string())
    T = D[D.rep_tsd_status == "PASS"]
    print(f"\n(c) TSD diagnostic (defines nothing): {len(T):,} TSD-PASS events")
    for k, g in T.groupby("kind"):
        print(f"    {k}: n = {len(g):,}; % minor allele = presence {100 * (g.minor_allele == 'presence').mean():.1f}; "
              f"median presence_freq {g.presence_freq.median():.3f}; % presence_freq >= 0.95 {100 * (g.presence_freq >= 0.95).mean():.1f}")
    print("    caveat: TSDs were tested only within GraffiTE's scope (indel-typed records, single OneCode copy, "
          "OneCode span > 0.8); untested events say nothing.")


def main():
    C = pd.read_csv(f"{SA}/sv_event_catalog.csv", usecols=["key", "kind", "size_bp", "n_carriers", "n_called", "passes"])
    G = pd.read_csv(f"{SA}/sv_event_gcargo.csv", usecols=["key", "content", "cls5", "gene", "span_te"])
    E = pd.read_csv(f"{SA}/{GD}/sv_repeat_class_events.csv",
                    usecols=["rep_key", "rep_tsd_status", "n_records_tsd_pass", "n_records_tsd_tested", "any_replacement",
                             "cargo", "top_div"]).rename(columns={"rep_key": "key"})
    D = C.merge(G, on="key", how="left").merge(E, on="key", how="left")
    assert len(D) == len(C) and D.cls5.notna().all() and D.cargo.notna().all(), "events missing a class"
    f = D.n_carriers / D.n_called
    ins = D.kind == "ins"
    D["call_rate"] = D.n_called / N_FOUNDERS
    D["presence_freq"] = np.where(ins, f, 1 - f)
    D["presence_n"] = np.where(ins, D.n_carriers, D.n_called - D.n_carriers).astype(int)
    D["minor_allele"] = np.where(D.presence_freq <= 0.5, "presence", "absence")
    D["maf"] = np.minimum(D.presence_freq, 1 - D.presence_freq)
    for r in CALL_RATES:
        report(D, r)
    PC = presence_carriers(D.key)
    D = D.join(PC, on="key")
    assert (D.presence_n_check == D.presence_n).all(), "presence carriers disagree with the catalog counts"
    cols = ["key", "kind", "passes", "size_bp", "n_called", "call_rate", "presence_n", "presence_freq", "presence_bio1",
            "minor_allele", "maf", "content", "cls5", "span_te", "cargo", "any_replacement", "rep_tsd_status",
            "n_records_tsd_pass"]
    D[cols].to_csv(f"{SA}/sv_event_polarity.csv", index=False)
    print(f"\nwrote {SA}/sv_event_polarity.csv ({len(D):,} events)")


if __name__ == "__main__":
    main()
