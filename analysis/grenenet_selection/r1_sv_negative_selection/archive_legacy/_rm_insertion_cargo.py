#!/usr/bin/env python
"""RepeatMasker the inserted sequences of the burden model's passing insertion events.

Why: the current cargo call (`_insertion_vs_tair10.py`) asks "is this sequence present elsewhere in
Col-0", via a single best dc-megablast HSP against TAIR10. The TE literature asks a different question --
"is this sequence a TE according to a library" -- and answers it with RepeatMasker. The two differ most
where it matters for us: an element that has transposed into a position with no TAIR10 copy nearby, or an
LTR element whose best single HSP is one of its three fragments.

This script produces the measurement that decides whether a better TE library is worth building: the
fraction of inserted sequence a Col-0-derived library FAILS to mask. If that fraction is small, the
existing TAIR10-based calls are adequate and a pan-TE library buys little; if it is large and concentrated
in the `novel` class, it quantifies exactly what is missing.

Subsets to the events the burden model actually fits (passes == True, kind == ins) so the numbers refer to
the model's input rather than the full catalogue.

Env: novelseq (RepeatMasker). Writes results/sv_adaptive/rm_cargo/.
"""
import os, sys, subprocess
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = f"{HERE}/results/sv_adaptive"
RM = "/global/home/users/tbellg/miniforge3/envs/novelseq/bin/RepeatMasker"
LIB = os.environ.get("TE_LIB", "/global/scratch/projects/fc_moilab/tbellg/kmate/tmp_annot/rmlib/tair10_te_fam.lib")
TAG = os.environ.get("RM_TAG", "tair10fam")
THREADS = int(os.environ.get("KMATE_THREADS", "16"))
D = f"{OUT}/rm_cargo/{TAG}"
os.makedirs(D, exist_ok=True)

cat = pd.read_csv(f"{OUT}/sv_event_catalog.csv")
want = cat[(cat.passes == True) & (cat.kind == "ins")]
keys = set(want.key)
print(f"passing insertion events: {len(want):,}", flush=True)

fa = f"{D}/query.fa"
if not os.path.exists(fa) or os.path.getsize(fa) == 0:
    n, keep = 0, False
    with open(fa, "w") as o:
        for ch in [f"Chr{i}" for i in range(1, 6)]:
            for line in open(f"{OUT}/seq/insertions_{ch}.fa"):
                if line[0] == ">":
                    keep = line[1:].strip() in keys
                    n += keep
                if keep:
                    o.write(line)
    print(f"wrote {n:,} sequences to {fa}", flush=True)

# -species is wrong here: we supply an explicit library. -nolow keeps low-complexity masking out of the
# coverage number, which would otherwise inflate "masked" with simple repeats that are not TEs.
done = f"{D}/query.fa.out"
if not os.path.exists(done):
    subprocess.run([RM, "-pa", str(max(1, THREADS // 4)), "-lib", LIB, "-nolow", "-norna",
                    "-gff", "-dir", D, fa], check=True)
print("RepeatMasker finished", flush=True)
