#!/usr/bin/env python
"""K_pa before/after for one chromosome: arch3 (data/kmer_pa_231_arch3_filt2inv) vs arch3v2 (data/kmer_pa_231_arch3v2_filt2inv).

K-mers are matched by sequence (kmer_index). A k-mer differs if it is in one panel only, or if its founder set differs.
Every k-mer bubble (bubble_id -> bubble_start..bubble_end, the same index for both panels) holding a differing k-mer
must overlap a bubble arch3v2 changed on purpose:
  restored   a catalogue record whose REF the merged PanGenie VCF had trimmed (fix 1: short-read genotypes added)
  gap        a catalogue record where a long-read founder's allele contains N (gap mask: REF -> missing)
Any other differing bubble is reported as unexplained and fails the check, Chr1 included (its records sharing a
position are ordered differently from arch3 -- a bcftools version effect -- which an audit test showed changes no k-mer). Also per founder: k-mers carried before / after.
Direction rules for k-mers present in both panels whose founder set changed: inside restored-only bubbles founders may
only be added, and only short-read founders; inside gap-only bubbles founders may only be removed, and only founders
with an N allele in that bubble. Fix 1 must have changed at least one restored bubble (no vacuous pass).
Writes compare/kmer_chr{N}{_variant}.csv (summary) and compare/kmer_chr{N}{_variant}_founders.csv.
Env: kmate. Usage: compare_kmer_pa.py N [VARIANT]   (VARIANT e.g. adj10: data/kmer_pa_231_arch3v2_adj10_filt2inv)
"""
import re, sys, subprocess
import numpy as np, pandas as pd, scipy.sparse as sp

K = "/global/scratch/projects/fc_moilab/tbellg/kmate"
BCF = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/bcftools"
c = int(sys.argv[1]); C = f"chr{c}"; CHR = f"Chr{c}"
VAR = sys.argv[2] if len(sys.argv) > 2 else ""; SUF = f"_{VAR}" if VAR else ""
assert VAR == "" or re.fullmatch(r"adj[1-9][0-9]*", VAR), VAR
OLD = f"{K}/data/kmer_pa_231_arch3_filt2inv/kmer_pa_{CHR}"; NEW = f"{K}/data/kmer_pa_231_arch3v2{SUF}_filt2inv/kmer_pa_{CHR}"
A3 = f"{K}/panel/arch3/{C}"; OUT = f"{K}/panel/arch3v2/compare"


def q(args):
    return subprocess.run([BCF, "query"] + args, capture_output=True, text=True, check=True).stdout.splitlines()


# spans arch3v2 changed on purpose
cat = {}
for line in q(["-f", "%POS\t%REF\n", f"{A3}/{C}_135_annotated.sorted.vcf.gz"]):
    p, r = line.split("\t"); cat[int(p)] = r
restored = []
for line in q(["-f", "%POS\t%REF\n", f"{A3}/pg_153_{C}.vcf.gz"]):
    p, r = line.split("\t"); p = int(p)
    if cat[p] != r:
        restored.append((p, p + len(cat[p]) - 1))
gap = []; gap_founders = {}                                    # span start -> founders with an N allele there
with open(f"{A3}/cactus_78_{C}_annotated.vcf") as fh:
    for line in fh:
        if line.startswith("#CHROM"):
            samples = line.rstrip("\n").split("\t")[9:]
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        ref, alts = f[3], f[4].split(",")
        nal = ({0} if "N" in ref.upper() else set()) | {i + 1 for i, a in enumerate(alts) if "N" in a.upper()}
        car = [samples[j] for j, g in enumerate(f[9:]) if g not in (".", "") and int(g) in nal] if nal else []
        if car:
            gap.append((int(f[1]), int(f[1]) + len(ref) - 1)); gap_founders[int(f[1])] = set(car)
# Chr1: records sharing a position are ordered differently by the bcftools that built arch3v2; rebuilding K_pa from
# either order changed no k-mer in an audit test, so no allowance is made: any change outside the spans fails.


def overlaps(spans, s, e):
    spans = np.array(spans, dtype=np.int64).reshape(-1, 2)
    return bool(((spans[:, 0] <= e) & (spans[:, 1] >= s)).any()) if len(spans) else False


# k-mer presence, matched by sequence; founder sets compared by two random signatures per column
mo, mn = (np.load(f"{p}.meta.npz", allow_pickle=True) for p in (OLD, NEW))
assert np.array_equal(mo["founders"], mn["founders"])
for k in ("bubble_start", "bubble_end"):
    assert np.array_equal(mo[k], mn[k]), f"bubble index differs ({k})"
Mo, Mn = (sp.load_npz(f"{p}.kmer_pa.npz").tocsc() for p in (OLD, NEW))
assert Mo.shape[0] == Mn.shape[0] == 231
rng = np.random.default_rng(0); w = rng.random((231, 2))
sig_o = np.asarray((Mo > 0).T @ w); sig_n = np.asarray((Mn > 0).T @ w)
io, inn = pd.Index(mo["kmer_index"].astype(str)), pd.Index(mn["kmer_index"].astype(str))
assert io.is_unique and inn.is_unique
common = io.intersection(inn); a, b = io.get_indexer(common), inn.get_indexer(common)
diff_common = ~np.isclose(sig_o[a], sig_n[b]).all(axis=1)
only_old = ~io.isin(inn); only_new = ~inn.isin(io)
bub = np.concatenate([mo["bubble_id"][a[diff_common]], mo["bubble_id"][np.flatnonzero(only_old)], mn["bubble_id"][np.flatnonzero(only_new)]])
rows = []
for bid in np.unique(bub):
    s, e = int(mo["bubble_start"][bid]), int(mo["bubble_end"][bid])
    r_, g_ = overlaps(restored, s, e), overlaps(gap, s, e)
    why = "restored+gap" if r_ and g_ else "restored" if r_ else "gap" if g_ else "UNEXPLAINED"
    rows.append(dict(bubble_id=int(bid), start=s, end=e, why=why))
B = pd.DataFrame(rows, columns=["bubble_id", "start", "end", "why"])
# direction rules on k-mers in both panels whose founder set changed
LRs = set(open(f"{K}/analysis/grenenet_selection/r3_persite_gwas/results/sv_snp_ld_v2/longread_founders_78.txt").read().split())
fo_ = mo["founders"].astype(str); is_short = np.array([f not in LRs for f in fo_])
why_of = dict(zip(B.bubble_id, B.why)); viol = []
for ka, kb in zip(a[diff_common], b[diff_common]):
    old = set(Mo[:, ka].indices); new = set(Mn[:, kb].indices); bid = int(mo["bubble_id"][ka]); w = why_of[bid]
    s, e = int(mo["bubble_start"][bid]), int(mo["bubble_end"][bid])
    if w == "restored" and not (old <= new and all(is_short[i] for i in new - old)):
        viol.append((bid, w, "restored bubble: founders removed or long-read added"))
    elif w == "gap":
        gf = set().union(*(gap_founders[gs] for gs, ge in gap if gs <= e and ge >= s))   # N-allele founders of overlapping gap records
        if not (new <= old and {fo_[i] for i in old - new} <= gf):
            viol.append((bid, w, "gap bubble: founders added or a non-gap founder removed"))
summ = dict(chrom=c, kmers_arch3=len(io), kmers_arch3v2=len(inn), common=len(common), founder_set_changed=int(diff_common.sum()),
            only_arch3=int(only_old.sum()), only_arch3v2=int(only_new.sum()), bubbles_changed=len(B),
            restored_spans=len(restored), gap_spans=len(gap), **B.why.value_counts().add_prefix("bubbles_").to_dict())
fo = mo["founders"].astype(str)
pd.DataFrame(dict(founder=fo, kmers_arch3=np.asarray((Mo > 0).sum(1)).ravel(), kmers_arch3v2=np.asarray((Mn > 0).sum(1)).ravel())
             ).to_csv(f"{OUT}/kmer_{C}{SUF}_founders.csv", index=False)
summ.update(variant=VAR or "arch3v2", direction_violations=len(viol))
pd.DataFrame([summ]).to_csv(f"{OUT}/kmer_{C}{SUF}.csv", index=False)
print(pd.Series(summ).to_string())
assert summ["bubbles_changed"] > 0 and (B.why.str.startswith("restored")).any(), "no restored bubble changed: fix 1 missing?"
assert not viol, f"{len(viol)} direction violations, e.g. {viol[:5]}"
bad = B[B.why == "UNEXPLAINED"]
assert bad.empty, f"{len(bad)} changed k-mer bubbles overlap no restored or gap record:\n{bad.head(20).to_string()}"
