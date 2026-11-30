#!/usr/bin/env python
"""Before/after for one chromosome: arch3 (production) -> fix 1 only -> arch3v2 (fix 1 + N records dropped + gap mask).

Checks that every change is one of the intended ones, and fails otherwise:
  arch3 -> fix 1   records are only added (none lost); at common records every long-read genotype is unchanged and every
                   short-read genotype arch3 had is unchanged (fix 1 only adds short-read genotypes)
  fix 1 -> arch3v2 short-read genotypes unchanged at common records; long-read genotypes change only REF -> missing (gap
                   mask); records lost are those with N in REF/ALT, or those the gap mask left monomorphic
Each step must also have done something (no vacuous pass), and its counts must reconcile with the build logs
(transfer_id.log, gapmask.log). Then, per class, the numbers every analysis sees: records, records with no short-read
genotype, short-read call rate, records passing the project filter (lib.founder_record_keep: min_mac <= carriers <=
231 - min_mac and called >= x% of 231) for min_mac 2 and 12 (lib.COMMON_MAC) at x = 50 / 90 / 100.
Records sharing a position may be ordered differently between versions (bcftools); everything is joined on
pos:ref>alt, never on order.
Writes compare/chr{N}_classes.csv, compare/chr{N}_checks.csv. Env: kmate. Usage: compare_arch3v2.py N
"""
import os, re, sys, subprocess
import numpy as np, pandas as pd, scipy.sparse as sp

K = "/global/scratch/projects/fc_moilab/tbellg/kmate"
c = int(sys.argv[1]); C = f"chr{c}"
LR = set(open(f"{K}/analysis/grenenet_selection/r3_persite_gwas/results/sv_snp_ld_v2/longread_founders_78.txt").read().split())
V2 = f"{K}/panel/arch3v2/{C}"; OUT = f"{K}/panel/arch3v2/compare"
PY = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/python"
fix1_pre = f"{V2}/fix1only/var_pa_fix1only_{C}"
fix1_vcf = f"{V2}/merged_231_{C}_fix1only_final.vcf.gz"
if not os.path.exists(f"{fix1_pre}.meta.npz") or os.path.getmtime(f"{fix1_pre}.meta.npz") < os.path.getmtime(fix1_vcf):
    # var_pa of the fix-1-only VCF (attribution only; not a product); rebuilt whenever the VCF is newer
    os.makedirs(f"{V2}/fix1only", exist_ok=True)
    subprocess.run([PY, "-u", f"{K}/src/build_var_pa.py", "--vcf", fix1_vcf, "--out", fix1_pre], check=True)
PANELS = {"arch3": f"{K}/panel/arch3/{C}/var_pa_231_arch3_{C}", "fix 1 only": fix1_pre, "arch3v2": f"{V2}/var_pa_231_arch3v2_{C}"}


def sample(M, r, c):
    """M[r, c] elementwise for a CSR matrix, row by row through dense rows (scipy's elementwise sampling is far too slow
    on rows with ~1M stored entries)."""
    out = np.zeros(len(r), np.int8)
    for i in np.unique(r):
        s = r == i
        out[s] = np.asarray(M[i].toarray()).ravel()[c[s]]
    return out


def load(pre):
    m = np.load(f"{pre}.meta.npz", allow_pickle=True)
    keys = pd.Index([f"{p}:{r}>{a}" for p, r, a in zip(m["pos"].tolist(), m["ref"].tolist(), m["alt"].tolist())])
    assert keys.is_unique, pre
    return dict(m=m, keys=keys, P=sp.load_npz(f"{pre}.var_pa.npz").tocsr(), C=sp.load_npz(f"{pre}.var_called.npz").tocsr())


D = {k: load(v) for k, v in PANELS.items()}
fo = D["arch3"]["m"]["founders"].astype(str)
assert all(np.array_equal(fo, d["m"]["founders"].astype(str)) for d in D.values())
short = np.array([f not in LR for f in fo]); assert short.sum() == 153
checks = []


def compare(a, b, name):
    A, B = D[a], D[b]
    common = A["keys"].intersection(B["keys"]); ia, ib = A["keys"].get_indexer(common), B["keys"].get_indexer(common)
    lost = A["keys"].difference(B["keys"]); gained = B["keys"].difference(A["keys"])
    Pa, Ca, Pb, Cb = A["P"][:, ia], A["C"][:, ia], B["P"][:, ib], B["C"][:, ib]
    ga = (Ca > 0).astype(np.int8) + (Pa > 0).astype(np.int8)        # 0 missing, 1 REF, 2 ALT
    gb = (Cb > 0).astype(np.int8) + (Pb > 0).astype(np.int8)
    d = (ga != gb).tocoo()
    row = dict(step=name, records_before=len(A["keys"]), records_after=len(B["keys"]), common=len(common),
               lost=len(lost), gained=len(gained))
    lr_rows = ~short[d.row]
    ga, gb = ga.tocsr(), gb.tocsr()
    before = sample(ga, d.row, d.col); after = sample(gb, d.row, d.col)
    per_founder = pd.Series(fo[d.row[lr_rows & (before == 1) & (after == 0)]]).value_counts()
    row.update(lr_changed=int(lr_rows.sum()), lr_ref_to_missing=int((lr_rows & (before == 1) & (after == 0)).sum()),
               sr_changed=int((~lr_rows).sum()), sr_missing_to_called=int((~lr_rows & (before == 0) & (after > 0)).sum()))
    checks.append(row)
    return row, lost, gained, per_founder


r1, _, gained1, _ = compare("arch3", "fix 1 only", "arch3 -> fix 1")
assert r1["gained"] > 0 and r1["sr_missing_to_called"] > 0, "fix 1 did nothing"
tlog = open(f"{V2}/transfer_id.log").read()
assert "Structural mismatch:   0" in tlog and "No match in cactus:    0" in tlog, "transfer left records unmatched: " + tlog
# every gained record lies inside a bubble whose PanGenie REF had been trimmed (the bubbles fix 1 restores)
BCF = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/bcftools"
q = lambda f: subprocess.run([BCF, "query", "-f", "%POS\t%REF\n", f], capture_output=True, text=True, check=True).stdout.splitlines()
cat = dict(l.split("\t") for l in q(f"{K}/panel/arch3/{C}/{C}_135_annotated.sorted.vcf.gz"))
spans = np.array(sorted((int(p), int(p) + len(cat[p]) - 1) for p, r in (l.split("\t") for l in q(f"{K}/panel/arch3/{C}/pg_153_{C}.vcf.gz"))
                        if cat[p] != r)).reshape(-1, 2)
gp = np.array([int(k.split(":")[0]) for k in gained1])
i = np.searchsorted(spans[:, 0], gp, side="right") - 1
inside = (i >= 0) & (gp <= spans[np.maximum(i, 0), 1])
checks[-1].update(restored_bubbles=len(spans), gained_inside_restored=int(inside.sum()))
n_log = int(re.search(r"Suffix-trimmed REF restored: ([\d,]+)", tlog).group(1).replace(",", ""))
assert len(spans) == n_log, f"{len(spans)} restored bubbles vs {n_log} in transfer_id.log"
assert inside.all(), f"{(~inside).sum()} gained records outside every restored bubble, e.g. {gp[~inside][:5]}"
assert r1["lost"] == 0, f"fix 1 lost {r1['lost']} records"
assert r1["lr_changed"] == 0, f"fix 1 changed {r1['lr_changed']} long-read genotypes"
assert r1["sr_changed"] == r1["sr_missing_to_called"], "fix 1 changed a short-read genotype arch3 had"
r2, lost2, _, masked_per_founder = compare("fix 1 only", "arch3v2", "fix 1 -> arch3v2")
assert r2["lr_ref_to_missing"] > 0 and r2["lost"] > 0, "gap mask / N filter did nothing"
assert r2["gained"] == 0, f"gap mask / N filter added {r2['gained']} records"
assert r2["sr_changed"] == 0, f"gap mask / N filter changed {r2['sr_changed']} short-read genotypes"
assert r2["lr_changed"] == r2["lr_ref_to_missing"], "the gap mask changed a long-read genotype other than REF -> missing"
F = D["fix 1 only"]; li = F["keys"].get_indexer(lost2)
f_ref, f_alt = F["m"]["ref"], F["m"]["alt"]                    # load the object arrays once
hasN = np.array(["N" in str(f_ref[j]).upper() or "N" in str(f_alt[j]).upper() for j in li], bool)
checks[-1].update(lost_with_N=int(hasN.sum()), lost_monomorphic_after_mask=int((~hasN).sum()))
# a record lost without N can only have become AC = AN: the mask turns long-read REF calls missing and nothing else, so in
# the fix-1 panel all its REF calls must be long-read founders' (at least one), none a short-read founder's
Lq = li[~hasN]
ref_calls = ((F["C"][:, Lq] > 0).astype(np.int8) - (F["P"][:, Lq] > 0).astype(np.int8)).toarray() > 0     # called & not ALT
assert not ref_calls[short].any(), "a non-N record was lost although a short-read founder called REF there"
assert ref_calls[~short].any(axis=0).all(), "a non-N record was lost without any long-read REF call to mask"
GM = pd.read_csv(f"{V2}/gapmask_per_founder.tsv", sep="\t", dtype={"founder": str}).set_index("founder")
masked = GM.ref_genotypes_masked.sum()
# per founder: REF -> missing only for founders the gap mask touched, and never more than it logged for them
bad = [f for f, n in masked_per_founder.items() if n > GM.ref_genotypes_masked.get(f, 0) or GM.gap_bubbles.get(f, 0) == 0]
assert not bad, f"REF -> missing beyond the gap mask's log for founders {bad[:10]}"
checks[-1].update(gapmask_log_ref_masked=int(masked))
# masked cells = cells changed at kept records (lr_ref_to_missing) + masked cells inside records later dropped: <= log
assert r2["lr_ref_to_missing"] <= masked, f"more REF->missing ({r2['lr_ref_to_missing']}) than the gap mask logged ({masked})"

rows = []
for name, d in D.items():
    m, P, Cm = d["m"], d["P"], d["C"]
    n_call = np.asarray((Cm > 0).sum(0)).ravel(); n_alt = np.asarray(((P > 0).multiply(Cm > 0)).sum(0)).ravel()
    n_short = np.asarray((Cm[short] > 0).sum(0)).ravel()
    L = np.maximum(m["ref_len"], m["alt_len"])
    cls = np.where((m["ref_len"] == 1) & (m["alt_len"] == 1), "SNP", np.where(L >= 50, "SV", "short"))
    for k in ("SNP", "short", "SV"):
        s = cls == k
        rows.append(dict(chrom=c, panel=name, cls=k, records=int(s.sum()), no_short_call=int((s & (n_short == 0)).sum()),
                         short_call_rate=n_short[s].sum() / (153 * s.sum()), long_call_rate=(n_call - n_short)[s].sum() / (78 * s.sum()),
                         **{f"pass_mac{mm}_cr{x}": int((s & (n_alt >= mm) & (n_alt <= 231 - mm) & (n_call >= x / 100 * 231)).sum())
                            for mm in (2, 12) for x in (50, 90, 100)}))
os.makedirs(OUT, exist_ok=True)
pd.DataFrame(rows).to_csv(f"{OUT}/{C}_classes.csv", index=False)
pd.DataFrame([{**r, "chrom": c} for r in checks]).to_csv(f"{OUT}/{C}_checks.csv", index=False)
print(pd.DataFrame(checks).to_string(index=False)); print(pd.DataFrame(rows).to_string(index=False))
