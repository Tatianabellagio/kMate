#!/usr/bin/env python
"""build_tagging_masked.py -- how well SNPs tag each short variant (or SV record) of the founder panel.

For every anchor (a panel record of the class asked for, minor-allele count MAC >= --mac-floor) the best r2 with any
candidate SNP within +-50 kb. r2 is pairwise-complete: computed on the founders called at both the anchor and the SNP,
and only when at least int(--min-pair-frac x founders) are jointly called (115 of 231; else the pair is untestable). The
anchor's own ac / an / maf are stored, so stricter anchor filters (MAC, call rate) are applied afterwards in the
notebook (`_build_tagging_masked_nb.py`). SV anchors as Truvari events: `build_tagging_events.py` (same method, imports
the functions here); `--anchor-class sv` (one anchor per SV record) is kept for `genes/convergence/build_snp_tagging.py`.

Two candidate SNP sources (--panel-mode):
  panel      the panel's SNP records (ref and alt length 1) with MAC >= --mac-floor, call-masked; with
             --snp-min-callrate also called in >= that fraction of founders (output suffix _snpcr<pct>)
  shortread  the GrENE-net phase-1 short-read SNPs (`results/sv_snp_ld/shortread_geno_ChrN.npz`, written by
             `extract_shortread_geno.py`; diploid 0/1/2 dosage, no missing calls), MAC >= --mac-floor; the same for
             every panel version. Matched to the panel founders by founder ID; anchors are restricted to the founders
             present in both (all 231).
Classes (`classify`): SNP = ref and alt length 1; SV = |alt_len - ref_len| > 50; indel = everything else, i.e. short
variants of 50 bp or less, including multi-base substitutions.
Panel version: KMATE_PANEL (lib.py). Inputs `lib.var_pa_prefix(chrom).{var_pa,var_called,meta}.npz`; outputs in
`results/sv_snp_ld_v2{lib.VSUF}/` (arch3: sv_snp_ld_v2, arch3v2: sv_snp_ld_v2_arch3v2), named
  tagging_{indel,sv}_{panel,shortread}[_snpcr90][_lr78]_ChrN.npz
with arrays chrom, pos, size, ac, an, maf, best_r2 (NaN = untestable), best_snp_pos, n_snp_window; anchors in panel record
order (to join on pos:ref>alt, take ref / alt from the panel meta; not stored: with every allele string loaded the Chr1 job ran out of 48 GB).
--founder-list restricts everything (anchors, SNPs, MAC, call rate) to the listed founders (suffix _lr78 for
`results/sv_snp_ld_v2/longread_founders_78.txt`, the 78 long-read founders; panel-independent).

The r2 (`masked_r2_block`): the panel is haploid (0/1) with a called mask, so the anchor variance is mean * (1 - mean)
over the jointly called founders; the candidate side uses the general sum of squares so the short-read 0/1/2 dosage
works too. Every carrier must be called (asserted in `_load_panel`), so the dose vectors are already zero where not
called. Computed in float32, so r2 can exceed 1 by ~1e-5 and near-ties pick the tagging SNP by rounding. Audited
2026-10-09 and 2026-10-21 (`_audit_tagging.py` and an independent brute-force np.corrcoef recompute: within 3e-6).

Usage (kmate env, compute node; all runs: `_submit_tagging.sh`):
  python build_tagging_masked.py --chrom Chr1 --anchor-class indel --panel-mode panel --mac-floor 2
"""
from __future__ import annotations
import argparse, os, sys, time
import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import lib

SR_GENO = f"{lib.GEA}/r3_persite_gwas/results/sv_snp_ld/shortread_geno_{{Cl}}.npz"   # panel-independent
OUTDIR = f"{lib.GEA}/r3_persite_gwas/results/sv_snp_ld_v2{lib.VSUF}"


def panel_npz(chrom, which):
    """The panel version's {var_pa, var_called, meta}.npz of one chromosome."""
    return f"{lib.var_pa_prefix(chrom)}.{which}.npz"


def _load_panel(chrom):
    """Dense founder x record dose (G) and called (C) matrices, float32 0/1, and the record metadata."""
    zp = np.load(panel_npz(chrom, "var_pa"), allow_pickle=False)
    zc = np.load(panel_npz(chrom, "var_called"), allow_pickle=False)
    G = sp.csr_matrix((zp["data"], zp["indices"], zp["indptr"]), shape=tuple(zp["shape"])).toarray().astype(np.float32)
    C = sp.csr_matrix((zc["data"], zc["indices"], zc["indptr"]), shape=tuple(zc["shape"])).toarray().astype(np.float32)
    assert G.shape == C.shape and not (G > C).any(), f"{chrom}: a carrier that is not called"
    m = np.load(panel_npz(chrom, "meta"), allow_pickle=True)
    pos = m["pos"].astype(np.int64)
    rl = m["ref_len"].astype(np.int64); al = m["alt_len"].astype(np.int64)
    founders = [str(x) for x in m["founders"]]
    assert G.shape == (len(founders), pos.size)
    return G, C, pos, rl, al, founders


def classify(rl, al):
    ldiff = np.abs(al - rl)
    snp = (rl == 1) & (al == 1)
    sv = ldiff > 50
    cls = np.where(snp, "SNP", np.where(sv, "SV", "indel"))
    size = np.where(snp, 0, ldiff)
    return cls, size


def subset_founders(G, C, founders, founder_list):
    """Keep only the founders named in `founder_list` (rows of G / C). Returns G, C, founders, output suffix."""
    if not founder_list:
        return G, C, founders, ""
    keep = set(l.strip() for l in open(founder_list) if l.strip())
    rows = np.array([i for i, f in enumerate(founders) if f in keep])
    assert len(rows) == len(keep), f"{len(keep) - len(rows)} listed founders not in the panel"
    stem = os.path.basename(founder_list)
    sfx = "_lr78" if stem == "longread_founders_78.txt" else "_" + os.path.splitext(stem)[0]
    return G[rows], C[rows], [founders[i] for i in rows], sfx


def masked_r2_block(a_dose, a_call, S, Sc, min_pair):
    """a_dose,a_call: (F,). S,Sc: (K,F). Returns r2 (K,) with -1 sentinel for
    insufficient joint overlap, and n (K,) the joint-called count."""
    n = Sc @ a_call
    sum_a = Sc @ a_dose
    sum_s = S @ a_call
    sum_ss = (S * S) @ a_call
    sum_as = S @ a_dose
    with np.errstate(divide="ignore", invalid="ignore"):
        mean_a = sum_a / n
        mean_s = sum_s / n
        var_a = mean_a * (1.0 - mean_a)          # anchor is always haploid 0/1
        var_s = sum_ss / n - mean_s ** 2          # general (handles 0/1/2 too)
        cov = sum_as / n - mean_a * mean_s
        denom = var_a * var_s
        r2 = np.where(denom > 1e-12, (cov ** 2) / denom, 0.0)
    r2 = np.where(n >= min_pair, r2, -1.0)
    return r2, n


def candidate_snps(mode, chrom, G, C, pos, cls, founders, mac_floor, snp_min_callrate):
    """Candidate SNPs sorted by position: snp_pos, S and Sc (SNP x founder dose / called), the panel rows of the founders
    they are defined on, and that founder count (the denominator of --min-pair-frac)."""
    NF = len(founders)
    if mode == "panel":
        ac, an = G.sum(0), C.sum(0)
        idx = np.where((cls == "SNP") & (np.minimum(ac, an - ac) >= mac_floor) & (an >= snp_min_callrate * NF))[0]
        snp_pos, S, Sc, rows = pos[idx], G[:, idx].T, C[:, idx].T, np.arange(NF)
    else:
        z = np.load(SR_GENO.format(Cl=chrom), allow_pickle=True)
        im = {str(f): i for i, f in enumerate(z["founders"])}
        shared = [f for f in founders if f in im]
        assert len(shared) == NF, f"only {len(shared)}/{NF} founders shared with the short-read SNPs"
        rows = np.array([founders.index(f) for f in shared])
        S = z["geno"][:, [im[f] for f in shared]].astype(np.float32)        # [nSNP x shared], 0/1/2, fully called
        ac = S.sum(1) / 2.0                                                 # allele count in haploid units
        kp = np.minimum(ac, len(shared) - ac) >= mac_floor
        snp_pos, S = z["snp_pos"].astype(np.int64)[kp], S[kp]
        Sc = np.ones_like(S)
    o = np.argsort(snp_pos)
    return snp_pos[o], S[o], Sc[o], rows, len(rows)


def best_tags(apos, Ad, Ac, snp_pos, S, Sc, min_pair, window):
    """For each anchor (columns of Ad / Ac, positions apos): best r2 over candidate SNPs within +-window (NaN if none
    testable), the position of that SNP, and the number of testable SNPs."""
    lo_a = np.searchsorted(snp_pos, apos - window, "left"); hi_a = np.searchsorted(snp_pos, apos + window, "right")
    best = np.full(apos.size, np.nan, np.float32); bpos = np.full(apos.size, -1, np.int64)
    nwin = np.zeros(apos.size, np.int32)
    for i in range(apos.size):
        lo, hi = lo_a[i], hi_a[i]
        if hi <= lo:
            continue
        r2, _ = masked_r2_block(Ad[:, i], Ac[:, i], S[lo:hi], Sc[lo:hi], min_pair)
        valid = r2 >= 0; nwin[i] = int(valid.sum())
        if valid.any():
            j = np.argmax(np.where(valid, r2, -1)); best[i] = r2[j]; bpos[i] = snp_pos[lo:hi][j]
    return best, bpos, nwin


def common_args(ap):
    ap.add_argument("--chrom", required=True, help="Chr1 .. Chr5")
    ap.add_argument("--window-bp", type=int, default=50_000)
    ap.add_argument("--mac-floor", type=int, default=2, help="anchors and candidate SNPs need MAC >= this")
    ap.add_argument("--min-pair-frac", type=float, default=0.5,
                    help="min fraction of founders jointly called at anchor and SNP for an r2 to count")
    ap.add_argument("--snp-min-callrate", type=float, default=0.0,
                    help="panel SNPs must be called in >= this fraction of founders (0 = none); suffix _snpcr<pct>")
    ap.add_argument("--founder-list", default=None, help="restrict everything to these founders (suffix _lr78 etc.)")
    ap.add_argument("--out-dir", default=OUTDIR, help="must belong to the panel version (lib.check_version_dir)")


def out_path(a, kind, mode, fsfx):
    lib.check_version_dir(a.out_dir, "--out-dir")
    os.makedirs(a.out_dir, exist_ok=True)
    sfx = f"_snpcr{round(100 * a.snp_min_callrate)}" if a.snp_min_callrate > 0 and mode == "panel" else ""
    return f"{a.out_dir}/tagging_{kind}_{mode}{sfx}{fsfx}_{a.chrom}.npz"


def main():
    ap = argparse.ArgumentParser()
    common_args(ap)
    ap.add_argument("--anchor-class", choices=["sv", "indel"], required=True)
    ap.add_argument("--panel-mode", choices=["panel", "shortread"], required=True)
    a = ap.parse_args(); t0 = time.time()

    G, C, pos, rl, al, founders = _load_panel(a.chrom)
    G, C, founders, fsfx = subset_founders(G, C, founders, a.founder_list)
    cls, size = classify(rl, al)
    ac = G.sum(0); an = C.sum(0); mac = np.minimum(ac, an - ac)
    maf = np.where(an > 0, mac / np.maximum(an, 1), 0.0)
    want = "SV" if a.anchor_class == "sv" else "indel"
    anchor_idx = np.where((cls == want) & (mac >= a.mac_floor))[0]
    print(f"[load] {a.chrom}: {pos.size:,} records, {len(founders)} founders; {anchor_idx.size:,} of "
          f"{(cls == want).sum():,} {a.anchor_class} records pass MAC>={a.mac_floor}", file=sys.stderr)

    snp_pos, S, Sc, rows, n_shared = candidate_snps(a.panel_mode, a.chrom, G, C, pos, cls, founders, a.mac_floor,
                                                    a.snp_min_callrate)
    print(f"[candidates] {a.panel_mode}: {snp_pos.size:,} SNPs", file=sys.stderr)
    apos = pos[anchor_idx]
    best, bpos, nwin = best_tags(apos, G[np.ix_(rows, anchor_idx)], C[np.ix_(rows, anchor_idx)], snp_pos, S, Sc,
                                 int(a.min_pair_frac * n_shared), a.window_bp)

    out = out_path(a, a.anchor_class, a.panel_mode, fsfx)
    np.savez(out, chrom=np.array([a.chrom] * anchor_idx.size), pos=apos, size=size[anchor_idx],
             ac=ac[anchor_idx], an=an[anchor_idx], maf=maf[anchor_idx], best_r2=best, best_snp_pos=bpos, n_snp_window=nwin)
    fin = np.isfinite(best)
    print(f"[done] {a.anchor_class}/{a.panel_mode} {a.chrom}: {anchor_idx.size:,} anchors, {fin.sum():,} testable; "
          f"r2>0.95 {100 * (best[fin] > 0.95).mean():.1f}%; {time.time() - t0:.0f}s -> {out}")


if __name__ == "__main__":
    main()
