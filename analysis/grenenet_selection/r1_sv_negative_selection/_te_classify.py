#!/usr/bin/env python
"""Repeat / TE classification of every SV record (>= 50 bp) in the arch3 panel, and of every SV event.

Masking (`_submit_te_mask.sh`): RepeatMasker with GraffiTE's settings (`-s`, low-complexity masking on) and the
RepBase A. thaliana library (`telib/repbase_athrep.rm.lib`, 1,136 consensus sequences), run once on every SV allele
(`_te_mask_prep.py`): the whole ALT of an insertion, the whole REF of a deletion. The library choice is documented in
`te_library_choice.ipynb`.

Spans, from the raw RepeatMasker .out, as the union of hit intervals over the allele (`seq_len`):
  span_te       TE classes (everything except Simple_repeat / Low_complexity / Satellite)
  span_simple   Simple_repeat + Low_complexity + Satellite
  span_any      any repeat
cargo on span_te: te_full >= 0.80 (GraffiTE's pME filter is > 0.80), te_most >= 0.50,
te_partial >= 0.20, te_trace > 0, non_te.

TSDs (`_submit_graffite.sh`, GraffiTE with the flank fix): GraffiTE searches only its own candidates, indel-typed
single-copy records whose OneCode span is > 0.80, so `tsd_status` is `not_tested` for everything else
(replacements, Helitrons, multi-copy and partial-TE records). That is not evidence that a TSD is absent.

Replacement records (hprc_type COMPLEX, or unshared_bp > 0): the classified allele includes the sequence that
replaces the other allele; for those with > 50 unshared bp on both alleles the class describes the longer one only.

Events: arch3_event_map.npz (Truvari collapse defaults); the representative record is the first by (position,
record), as truvari --keep first. The 1,383 records of exactly 50 bp are outside the event map (> 50 bp) and have no
event.

Env: basic. Writes results/sv_adaptive/graffite/sv_repeat_class_records.csv and sv_repeat_class_events.csv.
"""
import glob, gzip, os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lib                                  # KMATE_PANEL picks the panel version
OUT = lib.SV_ADAPTIVE                       # the panel version's SV layer (arch3: results/sv_adaptive)
G = f"{OUT}/graffite"
CHROMS = [f"Chr{i}" for i in range(1, 6)]
NON_TE = {"Simple_repeat", "Low_complexity", "Satellite"}


def read_out(path):
    """RepeatMasker .out -> DataFrame of hits"""
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 11 or not f[0].isdigit():
                continue                                    # header / blank / "no repetitive sequences" lines
            rows.append((f[4], int(f[5]), int(f[6]), f[9], f[10], float(f[1])))
    return pd.DataFrame(rows, columns=["id", "qs", "qe", "family", "rmclass", "div"])


def union_bp(h):
    """length of the union of 1-based closed intervals, per id"""
    h = h.sort_values(["id", "qs"])
    ids, qs, qe = h.id.to_numpy(), h.qs.to_numpy(), h.qe.to_numpy()
    out = {}
    cur, cs, ce, tot = None, 0, -1, 0
    for k, a, b in zip(ids, qs, qe):
        if k != cur:
            if cur is not None:
                out[cur] = tot + ce - cs + 1
            cur, cs, ce, tot = k, a, b, 0
        elif a <= ce + 1:
            ce = max(ce, b)
        else:
            tot += ce - cs + 1
            cs, ce = a, b
    if cur is not None:
        out[cur] = tot + ce - cs + 1
    return pd.Series(out, dtype=np.int64)


def unshared(r, a):
    """bases of the shorter allele not covered by the prefix/suffix it shares with the longer one"""
    s, L = (r, a) if len(r) < len(a) else (a, r)
    p = 0
    while p < len(s) and s[p] == L[p]:
        p += 1
    q = 0
    while q < len(s) - p and s[-1 - q] == L[-1 - q]:
        q += 1
    return len(s) - p - q


def main():
    # --- records: the sites VCF, with the HPRC annotate_vcf type (INS / DEL / COMPLEX) read from the panel ID --------
    vt = {}
    for i, ch in enumerate(CHROMS, 1):
        n = 0
        with gzip.open(lib.panel_vcf(f"chr{i}"), "rt") as fh:
            for line in fh:
                if line[0] == "#":
                    continue
                f = line.split("\t", 5)
                if "," not in f[4] and "<" not in f[4] and abs(len(f[4]) - len(f[3])) >= 50:
                    vt[f"{ch}_{n}"] = f[2].split("-")[2]
                n += 1
    recs = []
    for line in open(f"{G}/sv_sites.vcf"):
        if line[0] == "#":
            continue
        c, p, i, r, a = line.split("\t", 5)[:5]
        recs.append((i, c, int(p), "ins" if len(a) > len(r) else "del", abs(len(a) - len(r)),
                     max(len(r), len(a)), vt[i], unshared(r.upper(), a.upper())))
    assert len(recs) == len(vt), (len(recs), len(vt))
    R = pd.DataFrame(recs, columns=["id", "chrom", "pos", "kind", "size_bp", "seq_len", "hprc_type", "unshared_bp"])
    R["key"] = R.id.str.replace("_", "|", n=1)
    R["rec"] = R.id.str.split("_").str[1].astype(int)
    print(f"{len(R):,} SV records; hprc_type {R.hprc_type.value_counts().to_dict()}", flush=True)

    # --- masking: every record exactly once ----------------------------------------------------------------------
    chunks = sorted(glob.glob(f"{G}/mask/chunk_*"))
    seen, H = set(), []
    for d in chunks:
        ids = [l[1:].strip() for l in open(f"{d}/indels.fa") if l[0] == ">"]
        assert os.path.exists(f"{d}/repeatmasker_dir/indels.fa.out"), f"{d} not finished"
        assert seen.isdisjoint(ids), f"{d}: records masked twice"
        assert os.path.getmtime(f"{d}/repeatmasker_dir/indels.fa.out") > os.path.getmtime(f"{d}/indels.fa"), f"{d}: .out older than its FASTA"
        h = read_out(f"{d}/repeatmasker_dir/indels.fa.out")
        assert set(h.id) <= set(ids), f"{d}: hits for records not in this chunk"
        seen.update(ids); H.append(h)
    assert seen == set(R.id), f"{len(set(R.id) - seen)} records never masked"
    H = pd.concat(H, ignore_index=True)
    print(f"{len(chunks)} chunks, {len(H):,} RepeatMasker hits; classes {H.rmclass.value_counts().head(12).to_dict()}", flush=True)

    H["is_te"] = ~H.rmclass.isin(NON_TE)
    te = H[H.is_te]
    R = R.set_index("id")
    R["span_any"] = union_bp(H).reindex(R.index).fillna(0) / R.seq_len
    R["te_bp"] = union_bp(te).reindex(R.index).fillna(0).astype(int)
    R["span_te"] = R.te_bp / R.seq_len
    R["span_simple"] = union_bp(H[~H.is_te]).reindex(R.index).fillna(0) / R.seq_len
    R["helitron_bp"] = union_bp(te[te.rmclass == "RC/Helitron"]).reindex(R.index).fillna(0).astype(int)
    # the TE family covering the most of the allele (union bp per family), its class and lowest divergence
    fb = union_bp(te.assign(id=te.id + "\t" + te.family)).rename("fam_bp").reset_index()
    fb[["id", "family"]] = fb["index"].str.split("\t", expand=True)
    top = fb.sort_values(["id", "fam_bp", "family"], ascending=[True, False, True]).drop_duplicates("id").set_index("id")
    sf = te.groupby(["id", "family"]).agg(superfamily=("rmclass", "first"), div=("div", "min"))
    ix = pd.MultiIndex.from_arrays([top.index, top.family])
    R["top_family"] = top.family.reindex(R.index).fillna("")
    R["top_family_frac"] = top.fam_bp.reindex(R.index).fillna(0) / R.seq_len
    R["top_superfamily"] = pd.Series(sf.superfamily.reindex(ix).to_numpy(), index=top.index).reindex(R.index).fillna("")
    R["top_div"] = pd.Series(sf["div"].reindex(ix).to_numpy(), index=top.index).reindex(R.index)
    R["n_te_families"] = te.groupby("id").family.nunique().reindex(R.index).fillna(0).astype(int)
    for c in ("span_any", "span_te", "span_simple", "top_family_frac"):
        R[c] = R[c].clip(upper=1.0)
    R["cargo"] = np.select([R.span_te >= 0.8, R.span_te >= 0.5, R.span_te >= 0.2, R.span_te > 0],
                           ["te_full", "te_most", "te_partial", "te_trace"], "non_te")
    # what covers most of the allele: TE, simple / low complexity / satellite, or nothing in the library
    R["dominant"] = np.select([(R.span_te >= R.span_simple) & (R.span_te >= 1 - R.span_any),
                               R.span_simple >= 1 - R.span_any], ["te", "simple"], "unmasked")

    # --- TSDs from GraffiTE -------------------------------------------------------------------------------------
    # the TSD columns do not enter any class, so the tables can be written before GraffiTE has finished
    # (tsd_status "not_run") and rewritten once it has
    tsd_f = f"{G}/run/3_TSD_search/TSD_summary.txt"
    if os.path.exists(tsd_f):
        TS = pd.read_csv(tsd_f, sep="\t", header=None, usecols=[0, 11, 12, 13],
                         names=["id", "tsd_5p", "tsd_3p", "tsd_status"]).drop_duplicates("id").set_index("id")
        R["tsd_status"] = TS.tsd_status.reindex(R.index).fillna("not_tested")
        ok = R.tsd_status == "PASS"
        R["tsd_seq"] = np.where(ok, TS.tsd_5p.reindex(R.index), "")
        R["tsd_len"] = np.where(ok, R.tsd_seq.str.len(), 0)
    else:
        print(f"no GraffiTE TSD output yet ({tsd_f}): TSD columns set to not_run", flush=True)
        R["tsd_status"], R["tsd_seq"], R["tsd_len"] = "not_run", "", 0

    # --- events -------------------------------------------------------------------------------------------------
    E = np.load(f"{OUT}/arch3_event_map.npz")
    em = pd.concat([pd.DataFrame(dict(chrom=ch, rec=E[f"{ch}_rec"], event=E[f"{ch}_bubble"])) for ch in CHROMS],
                   ignore_index=True)
    R = R.reset_index().merge(em, on=["chrom", "rec"], how="left")
    R["event_key"] = np.where(R.event.notna(), R.chrom + ":" + R.event.fillna(-1).astype(int).astype(str), "")
    print(f"records without an event: {(R.event_key == '').sum():,} "
          f"(sizes {sorted(R.loc[R.event_key == '', 'size_bp'].unique())[:5]})", flush=True)
    R = R.sort_values(["chrom", "pos", "rec"])
    R["is_rep"] = False
    R.loc[R[R.event_key != ""].drop_duplicates("event_key").index, "is_rep"] = True
    cols = ["key", "id", "chrom", "pos", "kind", "size_bp", "seq_len", "hprc_type", "unshared_bp", "cargo", "dominant",
            "span_te", "span_simple", "span_any", "te_bp", "helitron_bp", "top_family", "top_superfamily",
            "top_family_frac", "top_div", "n_te_families", "tsd_status", "tsd_seq", "tsd_len", "event_key", "is_rep"]
    R = R[cols]
    R.to_csv(f"{G}/sv_repeat_class_records.csv", index=False)

    ev = R[R.event_key != ""].copy()
    rep = ev[ev.is_rep].set_index("event_key")
    ev["same_cargo"] = ev.cargo == ev.event_key.map(rep.cargo)
    ev["same_sf"] = ev.top_superfamily == ev.event_key.map(rep.top_superfamily)
    ev["repl"] = (ev.hprc_type == "COMPLEX") | (ev.unshared_bp > 0)
    ev["tsd_tested"] = ev.tsd_status.isin(["PASS", "FAIL"])
    ev["tsd_pass"] = ev.tsd_status == "PASS"
    g = ev.groupby("event_key")
    EV = rep[["chrom", "pos", "kind", "key", "size_bp", "hprc_type", "cargo", "dominant", "span_te", "span_simple",
              "top_family", "top_superfamily", "top_family_frac", "top_div"]].rename(columns={"key": "rep_key"})
    EV["n_records"] = g.size()
    EV["n_records_te_full"] = g.cargo.apply(lambda s: int((s == "te_full").sum()))
    EV["frac_records_same_cargo"] = g.same_cargo.mean()
    EV["frac_records_same_superfamily"] = g.same_sf.mean()
    EV["any_replacement"] = g.repl.any()
    EV["n_records_tsd_tested"] = g.tsd_tested.sum()
    EV["n_records_tsd_pass"] = g.tsd_pass.sum()
    EV["rep_tsd_status"] = rep.tsd_status
    EV["rep_tsd_len"] = rep.tsd_len
    EV = EV.reset_index()
    EV.to_csv(f"{G}/sv_repeat_class_events.csv", index=False)

    # --- report -------------------------------------------------------------------------------------------------
    print(f"\nwrote {G}/sv_repeat_class_records.csv ({len(R):,} records)")
    print(f"wrote {G}/sv_repeat_class_events.csv ({len(EV):,} events)\n")
    print("RECORDS: cargo x kind"); print(pd.crosstab(R.kind, R.cargo, margins=True).to_string(), "\n")
    print("EVENTS: cargo x kind"); print(pd.crosstab(EV.kind, EV.cargo, margins=True).to_string(), "\n")
    print("EVENTS te_full: top superfamilies")
    print(EV[EV.cargo == "te_full"].groupby("kind").top_superfamily.value_counts().groupby(level=0).head(8).to_string(), "\n")
    print(f"events whose records disagree on cargo class: {(EV.frac_records_same_cargo < 1).sum():,} of "
          f"{(EV.n_records > 1).sum():,} multi-record events")
    print("\nTSDs (records): status x kind"); print(pd.crosstab(R.tsd_status, R.kind, margins=True).to_string())


if __name__ == "__main__":
    main()
