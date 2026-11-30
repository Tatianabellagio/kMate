#!/usr/bin/env python
"""PanGenie vs the GrENE-Net SNP panel for BOTH founder groups, scored identically.

Groups:
  loo   the 75 assembly founders genotyped from short reads by `pangenie_loo_one.sh`.
        Despite the name, their own assembly IS in the pang_135 graph they were
        genotyped against (the index is built from all 135 assemblies).
  main  the 151 short-read founders genotyped in production (`pangenie_one.sh`) --
        their haplotypes are in no graph.
  trueloo  assembly founders re-genotyped against the graph WITHOUT their own assembly
        (`pangenie_trueloo_one.sh`) -- should look like main, not like loo.

Same PanGenie version, same graph, same GrENE-Net truth, same scorer
(`loo_qc_stages_grenenet.score`: biallelic SNP records only, explicit allele check,
three QC stages raw / het-masked / het + GQ>=20). If the loo group is much more
concordant than read-quality-matched main founders, the gap is what having your own
haplotype in the graph buys -- i.e. how optimistic the old "LOO" accuracy numbers are.

Every sample is scored twice: filter=none (all PanGenie SNP calls at GrENE-Net sites) and
filter=baseline (only sites whose production record the analyses keep: >= 2 carriers, call
rate >= 50%).

Out: grenenet_concordance_by_group.csv  (group, acc, stage, filter, n, GC, nRD, kept, ...)
env: kmate. ~15 min on 16 cores.
"""
from __future__ import annotations
import glob
import os
import sys
from multiprocessing import Pool
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import loo_qc_stages_grenenet as L   # noqa: E402

PG = "/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping/data"
ARCH3 = "/global/scratch/projects/fc_moilab/tbellg/kmate/panel/arch3"
DIRS = {"loo": f"{PG}/loo_genotyped", "main": f"{PG}/genotyped", "trueloo": f"{PG}/trueloo_genotyped"}
OUT = "grenenet_concordance_by_group.csv"
_G = {}


def baseline_snp_keys() -> dict:
    """production SNP records the analyses keep: >= 2 carriers, call rate >= 50% of founders."""
    import numpy as np, scipy.sparse as sp
    keep = {}
    for c in range(1, 6):
        base = f"{ARCH3}/chr{c}/var_pa_231_arch3_chr{c}"
        m = np.load(f"{base}.meta.npz", allow_pickle=True)
        vp = sp.load_npz(f"{base}.var_pa.npz").tocsc(); vc = sp.load_npz(f"{base}.var_called.npz").tocsc()
        ok = ((m["ref_len"] == 1) & (m["alt_len"] == 1)
              & (np.asarray((vp > 0).sum(0)).ravel() >= 2)
              & (np.asarray((vc > 0).sum(0)).ravel() >= 0.5 * vp.shape[0]))
        keep[f"Chr{c}"] = set(zip(m["pos"][ok].tolist(), m["ref"][ok].tolist(), m["alt"][ok].tolist()))
    return keep


def _one(job):
    group, acc = job
    L.VCF = DIRS[group]                      # score() reads f"{L.VCF}/{acc}_genotyping.vcf.gz"
    rows = L.score(acc, _G["col"][acc], _G["A1"], _G["A2"], _G["G"], _G["key"], keep=_G["keep"])
    return [dict(group=group, **r) for r in rows]


def main():
    print("loading the GrENE-Net panel ...", flush=True)
    fam, A1, A2, G, key = L.load_grenenet()
    _G.update(col={s: i for i, s in enumerate(fam)}, A1=A1, A2=A2, G=G, key=key, keep=baseline_snp_keys())
    groups = sys.argv[1:] or list(DIRS)          # e.g. `trueloo` to add just that group
    jobs = []
    for group, d in ((g, DIRS[g]) for g in groups):
        for f in sorted(glob.glob(f"{d}/*_genotyping.vcf.gz")):
            acc = os.path.basename(f).split("_genotyping")[0]
            if acc in _G["col"]:
                jobs.append((group, acc))
            else:
                print(f"  {group} {acc}: not in the GrENE-Net panel, skipped", flush=True)
    print(f"{len(jobs)} samples: " + ", ".join(f"{g} {sum(j[0] == g for j in jobs)}" for g in groups),
          flush=True)
    rows = []
    with Pool(int(os.environ.get("SLURM_CPUS_PER_TASK", 4))) as pool:   # fork: G is shared
        for i, r in enumerate(pool.imap_unordered(_one, jobs), 1):
            rows += r
            print(f"  [{i}/{len(jobs)}] {r[0]['group']} {r[0]['acc']}", flush=True)
    D = pd.DataFrame(rows)
    if os.path.exists(f"{HERE}/{OUT}"):          # replace only the groups scored in this run
        old = pd.read_csv(f"{HERE}/{OUT}", dtype={"acc": str})
        D = pd.concat([old[~old.group.isin(groups)], D], ignore_index=True)
    D.to_csv(f"{HERE}/{OUT}", index=False)
    print(D.groupby(["filter", "group", "stage"])[["GC", "nRD", "kept", "n"]].median().round(4).to_string())


if __name__ == "__main__":
    main()
