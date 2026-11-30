#!/usr/bin/env python
"""Hidden-variant pool: the below-call-rate-floor SVs / short indels linked to a GEA SNP peak, in gea_pool.csv form, so the whole v2
evidence pipeline (step2 -> step3 -> layers -> step4) runs on them unchanged with V2_DIR pointing at the output folder.

Input : results{lib.VSUF}/snp_peak_hidden_variants/{hidden_variants.csv, snp_peaks.csv}   (snp_peak_hidden_variants.py)
Kept  : hidden variants with founder r2 >= R2_MIN to their peak's lead SNP; a variant linked to several peaks keeps its best link
        (highest r2, then strongest lead SNP).
Unit  : the v2 unit (units.py / nonsnp_event_units.npz) containing the variant's representative panel record (rep_col): an SV event or a
        short-indel record. Coordinates are the UNIT's representative allele (units.info), as in the production pool.
GEA columns: these variants were NOT tested (call-rate floor), so every gea_* field describes the LINKED SNP PEAK: best_nlp = the lead SNP's
        -log10 p, sig_axes / n_axes / clusters = the peak's, lambda = the snp class's per axis (raw_block_significance_lfmm_tile_cr50.csv);
        gea_source = "linked_snp_peak". The link itself (peak, lead SNP, r2, D', founders called, assembly-only, pre-floor p) is in
        hidden_links.csv and is re-attached by hidden_finalize.py.
Out: results{lib.VSUF}/snp_peak_hidden_variants/v2_hidden/{gea_pool.csv, hidden_links.csv}
env: kmate.
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); CONV = os.path.dirname(HERE)
sys.path.insert(0, HERE); sys.path.insert(0, CONV)
import units as UN                                              # noqa: E402
import axis_clusters as ac                                      # noqa: E402
lib = UN.lib

SRC = f"{lib.CONV_RESULTS}/snp_peak_hidden_variants"         # results{lib.VSUF} (KMATE_PANEL)
OUT = os.environ.get("V2_DIR", f"{SRC}/v2_hidden")
LAMTAB = f"{lib.GEA}/r2_gea_nonsnp/phase1_replication/results/multiaxis/raw_block_significance_lfmm_tile_cr50{lib.VSUF}.csv"
R2_MIN = float(os.environ.get("HIDDEN_R2_MIN", 0.5))
LAM_CLEAN = 2.0


def row_to_unit():
    U = UN._units()
    ip, ix = U["indptr"], U["indices"]
    r2u = np.full(int(ix.max()) + 1, -1, np.int64)
    r2u[ix] = np.repeat(np.arange(len(ip) - 1), np.diff(ip))
    return r2u


def main():
    os.makedirs(OUT, exist_ok=True)
    H = pd.read_csv(f"{SRC}/hidden_variants.csv"); P = pd.read_csv(f"{SRC}/snp_peaks.csv")
    H = H[H.r2_lead >= R2_MIN].copy()
    _, _, off, cols, _ = UN._store_index()
    r2u = row_to_unit()
    rows = []
    for r in H.itertuples():
        k = int(np.searchsorted(cols[r.chrom], r.rep_col))
        assert cols[r.chrom][k] == r.rep_col, (r.chrom, r.rep_col)
        rows.append(int(r2u[off[r.chrom] + k]))
    H["unit"] = rows
    assert (H.unit >= 0).all()
    H = H.sort_values(["r2_lead", "lead_nlp"], ascending=False).drop_duplicates("unit")
    cl = ac.clusters()
    lam = pd.read_csv(LAMTAB); lam = lam[(lam.get("model", "lfmm") == "lfmm") & (lam.cls == "snp")].set_index("axis").lam
    Pk = P.set_index("peak")
    I = UN.info(H.unit.values).set_index("unit")
    out = []
    for r in H.itertuples():
        p = Pk.loc[r.peak]; axes = [a for a in str(p.sig_axes).split(",") if a]
        lams = {a: float(lam.get(a, np.nan)) for a in axes}
        clean = min(lams, key=lambda a: lams[a] if np.isfinite(lams[a]) else np.inf)
        u = I.loc[r.unit]; size = abs(int(u.alt_len) - int(u.ref_len))
        out.append(dict(unit=r.unit, chrom=r.chrom, pos=int(u.pos), ref_len=int(u.ref_len), alt_len=int(u.alt_len),
                        MAF=min(r.freq_called, 1 - r.freq_called), best_axis=p.lead_best_axis, best_nlp=p.lead_nlp,
                        best_lam=lams.get(p.lead_best_axis, np.nan), min_lam=np.nanmin(list(lams.values())) if lams else np.nan,
                        block="", n_records=int(u.n_members) if "n_members" in u else r.n_records, n_axes=len(axes),
                        sig_axes=",".join(axes), n_clusters=len({cl.get(a) for a in axes}),
                        sig_clusters=",".join(dict.fromkeys(cl.get(a) for a in axes)), sig_classes="snp(linked)",
                        cleanest_axis=clean, has_clean_axis=bool(np.nanmin(list(lams.values())) < LAM_CLEAN) if lams else False,
                        size=size, vclass="sv" if size > 50 else ("smallindel" if size > 0 else "mnp"), gea_source="linked_snp_peak"))
    G = pd.DataFrame(out)
    G.to_csv(f"{OUT}/gea_pool.csv", index=False)
    keep = ["unit", "peak", "chrom", "lead_pos", "lead_nlp", "peak_axes", "kind", "event_id", "n_records", "dist_to_lead", "n_called",
            "assembly_only", "n_carriers", "freq_called", "n_both", "r2_lead", "dprime_lead", "old_best_nlp", "old_best_axis", "old_sig_axes"]
    H[[c for c in keep if c in H.columns]].rename(columns={c: f"link_{c}" for c in keep if c not in ("unit",)}).to_csv(
        f"{OUT}/hidden_links.csv", index=False)
    print(f"hidden pool: {len(G)} units (r2 >= {R2_MIN}) from {H.peak.nunique()} SNP peaks | "
          + ", ".join(f"{k} {v}" for k, v in G.vclass.value_counts().items()) + f" | wrote {OUT}/gea_pool.csv, hidden_links.csv")


if __name__ == "__main__":
    main()
