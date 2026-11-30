#!/usr/bin/env python
"""Build lib.GROUP_MEANS (common/results/group_means{lib.VSUF}.npz) for the panel version (KMATE_PANEL).

lib.build_group_means(): per record, the founding p0 (mean of the 8 SEEDMIX replicates) and the mean frequency of the
hot (site 4) and cold (site 54) pilot gardens per generation, from the kMate per-sample TSVs (lib.OUT, lib.SEEDMIX).
Read by the dossier plotters (dissection/plot_locus_combined.py: Δp colour; plot_variant_garden_grid.py: p0 of a
record). Their row order must be the af_store's: asserted here (non-SNP rows == index_nonsnp, SNP rows == index_snp).
Refuses to overwrite an existing cache (delete it first to rebuild).
env: kmate. Compute node (sbatch), reads ~200 genome-wide TSVs.
"""
import os, sys
import numpy as np

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")))
import lib                                                       # noqa: E402

if os.path.exists(lib.GROUP_MEANS):
    raise SystemExit(f"{lib.GROUP_MEANS} exists; delete it to rebuild")
print(f"panel {lib.PANEL}: kMate run {lib.OUT}, seedmix {lib.SEEDMIX} -> {lib.GROUP_MEANS}", flush=True)
D = lib.build_group_means(base=lib.OUT, cache=True)
snp = (D.ref_len.to_numpy() == 1) & (D.alt_len.to_numpy() == 1)
for kind, m in (("nonsnp", ~snp), ("snp", snp)):
    I = np.load(f"{lib.AF_STORE}/index_{kind}.npz", allow_pickle=True)
    ok = (int(m.sum()) == len(I["pos"]) and np.array_equal(D.pos.to_numpy()[m], I["pos"])
          and np.array_equal(D.chrom.astype(str).to_numpy()[m], I["chrom"].astype(str)))
    if kind == "nonsnp":
        ok = ok and np.array_equal(D.ref_len.to_numpy()[m], I["ref_len"]) and np.array_equal(D.alt_len.to_numpy()[m], I["alt_len"])
    print(f"  {kind}: {int(m.sum()):,} group-means rows vs {len(I['pos']):,} af_store rows -> {'ALIGNED' if ok else 'MISALIGNED'}")
    if not ok:
        os.remove(lib.GROUP_MEANS)
        raise SystemExit(f"group means / af_store {kind} rows misaligned; cache removed")
print(f"columns {list(D.columns)}; {len(D):,} records; wrote {lib.GROUP_MEANS}")
