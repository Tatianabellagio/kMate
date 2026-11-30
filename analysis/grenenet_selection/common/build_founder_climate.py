#!/usr/bin/env python
"""The project's founder home-climate table: the 231 panel founders x bio1-19 -> results/founder_climate.csv.

Founders = the samples of the arch3 panel VCF (ecotype ids). Values = their home bioclim variables from the 1001G / RegMap /
GrENE-net ecotype table (1001g_regmap_grenet_ecotype_info_corrected_bioclim_2024May16.csv), the table the locus figures
already read. Every plot that colours founders by home climate takes its colour range from this table (lib.founder_range)
and its colour map from plot_theme.climate_cmap, so one variable has one map across the project; the range is the founders'
(their home climates span more than the 31 gardens). Run: PY build_founder_climate.py  (seconds).
"""
import os, sys
import pandas as pd, pysam
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import lib

ECO = "/global/scratch/users/tbellg/gea_grene-net/key_files/1001g_regmap_grenet_ecotype_info_corrected_bioclim_2024May16.csv"
vf = pysam.VariantFile(f"{lib.PROJ}/panel/arch3/chr1/merged_231_chr1_final.vcf.gz")
ids = [int(s) for s in vf.header.samples]
E = pd.read_csv(ECO).drop_duplicates("ecotypeid").set_index("ecotypeid")
F = E.reindex(ids)[[f"bio{i}" for i in range(1, 20)]]
F.index.name = "ecotypeid"
F.to_csv(f"{HERE}/results/founder_climate.csv")
print(f"wrote {HERE}/results/founder_climate.csv: {len(F)} founders, {int(F.bio1.isna().sum())} without climate")
