#!/usr/bin/env python
"""Leave-one-out PanGenie concordance BEFORE and AFTER the panel's QC.

`panel/pangenie_genotyping/scripts/loo_concordance.py` scores the RAW PanGenie output --
no GQ filter, no het masking. The production panel applies both before a genotype reaches
the analysis (`qc_pg_v4_filter.sh`, `build_v3qc_v3_phase_a.sh`):

  GQ >= 20         low-confidence genotypes -> missing
  het -> missing   A. thaliana ecotypes are inbred, so a heterozygous call is an error;
                   the haploidize step masks them

Both matter enormously for this comparison, and the second is not a subtlety: the truth is
a long-read ASSEMBLY, which is homozygous by construction, so **every het call PanGenie
makes is scored as discordant** in the raw numbers even though production never sees it.

This recomputes GC / nRD at three stages, per founder per size class:

  raw        as the original harness scored it
  het        + heterozygous calls masked to missing
  het+GQ20   + genotypes with GQ < 20 masked to missing   <- what production actually uses

`call_kept` is the share of records surviving each stage, which is the price paid for the
accuracy gain.

Truth doses come from the existing `<acc>_records.tsv.gz` (so truth handling is identical to
the original harness); GQ is streamed from the founder's genotyping VCF and joined by a
forward scan, valid because both files are in the same VCF order and the records file is a
subset of it. GQ is a per-record FORMAT field, so all alts of a record share it.

env: kmate. Compute node, ~25 min for 75 founders.
"""
from __future__ import annotations
import glob
import gzip
import os
import subprocess
import sys
import numpy as np
import pandas as pd

BCF = "/global/home/users/tbellg/miniforge3/envs/kmate/bin/bcftools"
PG = "/global/scratch/projects/fc_moilab/tbellg/kmate/panel/pangenie_genotyping"
REC = f"{PG}/data/loo_concordance"
VCF = f"{PG}/data/loo_genotyped"
HERE = os.path.dirname(os.path.abspath(__file__))
CLS = ["SNP", "small_indel", "small_sv", "medium_sv", "large_sv"]
GQ_MIN = 20


def gq_stream(acc: str):
    """(chrom, pos, GQ) per VCF record, in file order."""
    p = subprocess.Popen([BCF, "query", "-f", "%CHROM\t%POS[\t%GQ]\n", f"{VCF}/{acc}_genotyping.vcf.gz"],
                         stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    for line in p.stdout:
        c, pos, gq = line.rstrip("\n").split("\t")
        yield c, int(pos), (int(gq) if gq not in (".", "") else -1)
    p.stdout.close(); p.wait()


def score(acc: str) -> pd.DataFrame:
    g = gq_stream(acc)
    gc, gp, gq = next(g)
    rows = {}
    unmatched = 0
    with gzip.open(f"{REC}/{acc}_records.tsv.gz", "rt") as f:
        f.readline()
        for line in f:
            c, pos, rl, al, cls, td, pd_, m = line.rstrip("\n").split("\t")
            pos = int(pos); td = int(td); pd_ = int(pd_); m = int(m)
            # forward-scan the GQ stream to this record (records is a subset, same order)
            while (gc, gp) != (c, pos):
                try:
                    gc, gp, gq = next(g)
                except StopIteration:
                    gq = -1
                    break
            else:
                pass
            if (gc, gp) != (c, pos):
                unmatched += 1
                continue
            d = rows.setdefault(cls, dict(zip(
                ["n_raw", "nr_raw", "nrd_raw", "n_het", "nr_het", "nrd_het",
                 "n_gq", "nr_gq", "nrd_gq", "conc_raw", "conc_het", "conc_gq"], [0]*12)))
            nonref = (td > 0 or pd_ > 0)
            d["n_raw"] += 1; d["conc_raw"] += m
            if nonref:
                d["nr_raw"] += 1; d["nrd_raw"] += (1 - m)
            if pd_ != 1:                                   # het -> missing
                d["n_het"] += 1; d["conc_het"] += m
                if nonref:
                    d["nr_het"] += 1; d["nrd_het"] += (1 - m)
                if gq >= GQ_MIN:                           # + GQ >= 20
                    d["n_gq"] += 1; d["conc_gq"] += m
                    if nonref:
                        d["nr_gq"] += 1; d["nrd_gq"] += (1 - m)
    out = []
    for cls, d in rows.items():
        r = dict(acc=acc, size_class=cls, unmatched=unmatched, **d)
        for st in ("raw", "het", "gq"):
            r[f"GC_{st}"] = d[f"conc_{st}"] / max(d[f"n_{st}"], 1)
            r[f"nRD_{st}"] = d[f"nrd_{st}"] / max(d[f"nr_{st}"], 1)
            r[f"kept_{st}"] = d[f"n_{st}"] / max(d["n_raw"], 1)
        out.append(r)
    return pd.DataFrame(out)


def main():
    accs = sorted(os.path.basename(f).split("_records")[0]
                  for f in glob.glob(f"{REC}/*_records.tsv.gz")
                  if os.path.exists(f"{VCF}/{os.path.basename(f).split('_records')[0]}_genotyping.vcf.gz"))
    if len(sys.argv) > 1:
        accs = accs[:int(sys.argv[1])]
    print(f"{len(accs)} LOO founders with both a records file and a genotyping VCF", flush=True)
    frames = []
    for i, a in enumerate(accs, 1):
        frames.append(score(a))
        print(f"  [{i}/{len(accs)}] {a}", flush=True)
    D = pd.concat(frames, ignore_index=True)
    D.to_csv(f"{HERE}/loo_qc_stages.csv", index=False)
    cols = [f"{m}_{s}" for m in ("GC", "nRD", "kept") for s in ("raw", "het", "gq")]
    med = D.groupby("size_class")[cols].median().reindex(CLS)
    pd.set_option("display.width", 220)
    print("\nmedian over founders, by QC stage\n")
    print(med.round(4).to_string())
    print(f"\nwrote {HERE}/loo_qc_stages.csv")


if __name__ == "__main__":
    main()
