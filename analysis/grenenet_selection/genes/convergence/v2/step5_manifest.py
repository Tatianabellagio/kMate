#!/usr/bin/env python
"""v2 step 5 -- write MANIFEST.txt for the NEW candidate list: exact inputs, filters, scripts, row counts, layer coverage. Numbers are read from the
files, never typed. env: kmate."""
import os, sys, time, glob
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); CONV = os.path.dirname(HERE)
sys.path.insert(0, os.path.abspath(os.path.join(CONV, "..", "..")))
import lib                                                       # noqa: E402
V2 = os.path.join(CONV, f"results{lib.VSUF}", "candidate_list_v2_events_cr50")   # the panel version's (KMATE_PANEL)
n_pools = np.load(f"{lib.POOL_MATRICES}/pool_gen9_nonsnp_af.npy", mmap_mode="r").shape[0]
n_founders = len(np.load(f"{lib.var_pa_prefix('Chr1')}.meta.npz", allow_pickle=True)["founders"])
rd = lambda n: pd.read_csv(f"{V2}/{n}", low_memory=False)
P, F, U, G = rd("gea_pool.csv"), rd("v2_functional_units.csv"), rd("v2_unit_evidence.csv"), rd("v2_candidate_list.csv")
X, E, T, C = rd("v2_layer_expression.csv"), rd("v2_layer_eqtl.csv"), rd("v2_layer_tfbs.csv"), rd("v2_layer_coding.csv")
mt = lambda n: time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(f"{V2}/{n}")))
N_EQTL_GENES = pd.read_csv(f"{CONV}/results/eqtl/cis_eqtl_all.csv", usecols=["gene"]).gene.nunique()   # 1001G SNP scan, panel-independent
L = []
a = L.append
a(f"NEW CANDIDATE GENE LIST — v2_events_cr50_GEA_only — panel {lib.PANEL} (KMATE_PANEL); gardens excluded: site(s) {sorted(lib.EXCLUDED_SITES)}")
a(f"Built {time.strftime('%Y-%m-%d')} by genes/convergence/v2/step1..step5. Every output here carries a v2_ prefix except gea_pool.csv and")
a("gea_pool_records.csv (the v2 pool, step 1).\n")
a("DISCOVERY (GEA only; the GWAS arm is NOT used and no gwas_* column exists anywhere in this folder)")
a(f"  scans      LFMM ridge K=16, generation 9, {n_pools} pools, 22 axes (bio1-19, pc1-3), RAW p (no GIF correction); lambda recorded, never applied")
a("  units      short-indel / MNP record; SV (>50 bp) = Truvari EVENT (collapse 0.95/0.95/500 bp inside a bubble and type; union of member alleles)")
a(f"  filters    MAF >= 0.05 (gen-9 pool-mean frequency) AND called in >= 50% of the {n_founders} founders (an event is called at ANY member)")
a(f"  input      r2_gea_nonsnp/phase1_replication/results/multiaxis/tile_cr50{lib.VSUF} (production hybrid: snp+smallindel record-level; sv+nonsnp event-level from genes/convergence/event_gea/cr50{lib.VSUF})")
a("  hit rule   Bonferroni 0.05 / n units per class x axis (never divided across axes), union over sv / smallindel / nonsnp scans; blocks = clq r2=0.9 tiling, no merge")
a(f"  pool       {len(P):,} significant units: " + ", ".join(f"{k} {v:,}" for k, v in P.vclass.value_counts().items()) + "\n")
a("GENE ASSIGNMENT / FUNCTION (promoter takes precedence over TE for this list; te_overlap is kept as a column)")
a(f"  functional handle per unit (SV events + small indels; MNPs excluded): {len(F):,} units -> {F.target_gene.nunique():,} genes; tiers F1 CDS-disruptive, F2 CDS in-frame, F3 UTR, F4 promoter <=1 kb, F5 downstream <=1 kb, F6 intron, F7 within 5 kb")
a("  tier refinement: a coding tier is kept only if the transcript-level effect confirms a protein-changing CDS consequence\n")
a("EVIDENCE LAYERS (each keyed on `unit`; none joins on chrom,pos,ref_len,alt_len)")
a(f"  atac              open chromatin overlap, all {len(P):,} pool units (hits are NOT enriched vs everything tested: see layer_atac.py output)")
a("  snp_visibility    Bonferroni-SNP shadowing (2 kb) + best r2 to panel SNPs AND to independent GrENE-Net short-read SNPs (SNP-blind = short-read r2 < 0.2); panel r2 is inflated by shared haplotype calls")
a(f"  coding            transcript-level effect, NMD call, protein fraction lost, Pfam domain, grade; CDS-affecting units {int(C.site_feature.astype(str).str.startswith('CDS').sum())}")
a(f"  expression        carrier vs non-carrier, 1001 Transcriptomes, lineage-controlled (300 random genes): tested {int((X.status=='tested').sum()):,} of {len(X):,}; gene not in 1001T {int((X.status=='gene not in 1001T').sum())}")
a(f"  tf_motif          FIMO turnover REF vs ALT, scope F3/F4 + ATAC-overlapping: {len(T):,} units scanned")
a(f"  eqtl              INFORMATIONAL ONLY (the cis-eQTL scan covers {N_EQTL_GENES} genes, chosen from earlier candidate lists): readout for {int((E.eqtl_status=='exact_tag_snp').sum())} of {len(E):,} units; not used in the ranking\n")
a("LINES OF EVIDENCE beyond the functional handle (unit level): U_gea, U_expr, U_regulatory (ATAC or clean TF-motif change), U_snp_blind, plus U_protein (part of function)")
a("RANKING (2026-10-04): every GEA-hit gene kept -> 1 SV section (any SV event > 50 bp) before small-indel section -> 2 themes: temperature/circadian/flowering > oxidative stress > water/light > none -> 3 functional handle tier -> 4 protein grade -> 5 extra lines -> 6 gated GEA line -> 7 GEA clusters, p")
a(f"THEMES: flowering, circadian, oxidative_stress, temperature, water, light (protein name + GO BP + UniProt keywords; annotation is partial, so an unannotated gene cannot be flagged)\n")
a("CAVEATS THAT TRAVEL WITH EVERY ROW: raw uncalibrated LFMM p (candidate net, not a calibrated hit list); hits are climate-structured; the GWAS arm is excluded, not re-run.\n")
a(f"OUTPUTS: v2_candidate_list.csv ({len(G):,} genes), v2_unit_evidence.csv ({len(U):,} units), v2_functional_units.csv, v2_variants_classified.csv, v2_candidate_genes.csv, v2_gea_gated_genes.csv, gea_pool*.csv, v2_layer_*.csv")
a("last written: " + "; ".join(f"{n} {mt(n)}" for n in ("gea_pool.csv", "v2_layer_expression.csv", "v2_layer_tfbs.csv", "v2_unit_evidence.csv", "v2_candidate_list.csv")))
open(f"{V2}/MANIFEST.txt", "w").write("\n".join(L) + "\n")
print("\n".join(L))
