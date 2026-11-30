# burden: SV burden and founder fitness (Fig. 2 and its supplements)

Every burden number and figure in the paper comes from this folder. `bash run.sh` submits the whole analysis to the
cluster as one chain of Slurm jobs; `figures.ipynb`, run top to bottom afterwards (kernel `basic`), draws every figure into
`notebooks/paper_figures/` and prints every caption number under its cell.

**Panel arch3v2 (since 2026-10-22).** Every script and `figures.ipynb` take their paths from `lib` (`KMATE_PANEL`, default
arch3v2): outputs in `results_arch3v2/` (`lib.BURDEN_RESULTS`), logs in `logs_arch3v2/`, inputs from
`r1_sv_negative_selection/results/sv_adaptive_arch3v2/` (`lib.SV_ADAPTIVE`) and `lib.FITNESS_DIR`. 19,575 passing SV
events, 231 founders x 30 gardens (site 33 excluded). `results/` holds the superseded arch3 run.

| step | script | does | writes `results_arch3v2/` |
|---|---|---|---|
| 0 | `founder_snps.py` | each founder's coding SNP burden (minor alleles carried) and the SNP kinship matrix, from the panel (`lib.PANEL`) | `founder_snps.csv`, `kinship.csv` |
| 1 | `build_tables.py` | the founder table, the fitness table (231 founders x 30 gardens; site 33 excluded, see `lib.EXCLUDED_SITES`) and one burden table per model: counts of SV events at which a founder carries the minor allele, per location (model 1), location x TE content (model 2), location x TE / gene / other content (model 3), plus the frequency / size splits and, on demand, the equal-size draws | `founders.csv`, `fitness.csv`, `model1.csv` ... |
| 2 | `fit.R`, one call per line of `fits.txt` | the mixed model (lme4qtl): log fitness ~ every burden + its interaction with garden temperature + coding SNPs + genotyping route + origin temperature x garden temperature, kinship and garden random effects with a garden slope per burden | `fits/<fit>/` (coefficients with the effect in % fitness per carried event, variance components, per-garden slopes, convergence) |
| 2b | `fit.R table=model2 per_garden=sv_TEcds` (a line of `fits.txt`) | each garden fitted on its own for the TE-content coding burden: the same model 2 burdens and covariates, kinship random effect, no temperature terms; the points of the paper's Fig. 3A | `fits/model2/per_garden.csv` |
| 3 | `build_tables.py thin` + `fit.R` | 24 refits with every class cut to the size of the smallest (the smallest location, UTR; the smallest location x content class, TE · CDS) | `fits/model{1,2}_thin*` |
| 4 | `fit.R perm=` | 1,000 refits per model with the gardens' temperatures shuffled (null of the temperature interactions) | `perm/<model>/` |
| 5 | `tests.py` | permutation p-values: interactions from step 4, main effects by Freedman-Lane permutation (20,000) of the founder-mean reduction of the model; leave-one-founder-out for model 1 | `fits/<model>/tests.csv`, `loo.csv` |
| 6 | `allele_change.py`, `allele_matching.py` | Fig. 2E: change in frequency of SV minor alleles in the evolving populations relative to matched SNPs, and the same under a finer ancestry matching (supplement) | `allele_change*.csv`, `allele_matching*.csv` |

Inputs (not made here; `lib.SV_ADAPTIVE`, i.e. `r1_sv_negative_selection/results/sv_adaptive_arch3v2/`): the SV event catalogue (`sv_event_catalog.csv`:
one row per Truvari event, its location and the passing rule), the event classes (`sv_event_classes.csv`: TE content), the
founder x event minor-allele carrier matrix (`sv_event_carriers.npz`), the founder table
(`sv_origin_partition_founders.csv`: origin climate, genotyping route), founder fitness per garden
(`lib.FITNESS_DIR`, `r3_persite_gwas/results/ecotype_fitness_arch3v2/founder_site_dh.npz`) and, for Fig. 2E, kMate pool frequencies per plot and
generation (`garden_af*_event.npz`, `sv_allele_change.csv`). Figure 2A/B and the gene supplements also read the gene-level
tables of `r1_sv_negative_selection` (`classic_sfs.npz`, `cds_sv_*`, `cds_gene_evolution*`).

Every script checks its own output (each event in exactly one class, the SNP inputs against the reported ones; such
asserts are marked in the code). Before the 2026-10-17 fix of SV location (the flanking bases of anchor-padded records,
`r1_sv_negative_selection/_submit_flank_rebuild.sh`), this folder reproduced the old pipeline (`archive_burden/`) exactly; Fig. 2E's
scripts print how far each value moved from the panel as reported before that fix. Environments: `basic` (Python),
`kmate` (`founder_snps.py`: the panel files need numpy 2), `r_env` (R, lme4qtl).

`README_exploratory_2026-10-16.md`: exploratory model variants (heat-responsive genes, TE age, private SVs), not reported.
