# Exploratory burden arms of 2026-10-16 (NOT reviewed, NOT reported models)

> Status: first-pass numbers written down on request for later review. Nothing here is in the paper and nothing here
> is confirmed. Read the caveats before quoting any of it.

## What was run

Submitted by `r1_sv_negative_selection/_submit_explore_heat_age_private.sh` (now in `archive_burden/`, as are the other scripts named here) (job ids
`r1_sv_negative_selection/logs/explore_jobids.txt`), one arm per `_explore_fit.sh <arm>`. Every arm uses the reported
model-2 settings (count burdens, minor alleles, garden random slopes, origin temperature x garden temperature) and
changes one thing:

| Arm | What changes | Burden table |
|---|---|---|
| `h` heat split | each coding class split by whether the event hits a heat-responsive gene (H) or not (O) | `founder_burden_event_cargo12h_loc6_minor.csv` |
| `a` TE age split | TE sequence in CDS split young (< 2% divergent from the consensus, Y) / older (A) | `founder_burden_event_cargo11a_loc6_minor.csv` |
| `p2` private SVs | model 2 with private SVs included (minor allele in one founder; call rate >= 90%) | `founder_burden_event_cargo12t_mac1_minor.csv` |
| `p2_lr` | `p2` on the 78 long-read founders only | same |
| `p1`, `p1_lr` | model 1 (six locations) with private SVs, all / long-read founders | `founder_burden_event_all6_loc6_mac1_minor.csv` |

Heat-responsive genes come from `r1_sv_negative_selection/_gene_stress_response.py` (AtGenExpress, Kilian et al. 2007:
>= 1.5-fold in the same direction at three consecutive time points, shoots or roots; heat pools the heat and recovery
series). 9.1% of the 22,591 genes with a unique ATH1 probe are heat-responsive.

Interaction p-values are from 1,000 garden-temperature permutations per arm (`h`, `a`, `p2`, `p2_lr`; none for `p1`).
Main-effect permutation p-values (Freedman-Lane, 20,000) exist for `h` and `a` only.

Outputs: `r1_sv_negative_selection/results/sv_adaptive/final_models_cargo/` (`p1`: `final_models_pooled_all/`).
The table below is printed by `archive_burden/r1_sv_negative_selection/_explore_summary.py`.

## Results (% fitness per carried event; 231 founders unless noted)

| Arm | Class | Mean events / founder | Main effect | z | Interaction with garden temperature, z | Interaction permutation p |
|---|---|---|---|---|---|---|
| reported model 2 | TE sequence in CDS | 13.9 | -2.6% | -2.5 | -3.3 | 0.003 |
| `h` | TE in CDS of heat genes | 1.2 | -7.4% | -2.2 (perm p 0.033) | -0.8 | 0.33 |
| `h` | TE in CDS of other genes | 12.7 | -2.0% | -1.8 (perm p 0.077) | -3.2 | 0.003 |
| `h` | non-TE SV in CDS of heat genes | 7.2 | +1.4% | +0.9 | +0.7 | 0.44 |
| `h` | non-TE SV in CDS of other genes | 62.0 | -0.7% | -1.3 | -0.8 | 0.42 |
| `a` | young TE in CDS | 5.5 | -3.3% | -1.9 (perm p 0.056) | -1.0 | 0.30 |
| `a` | older TE in CDS | 8.4 | -2.3% | -1.6 (perm p 0.11) | -3.5 | 0.003 |
| `p2` | TE in CDS, private included | 15.1 | -2.3% | -2.3 | -3.5 | 0.002 |
| `p2_lr` (78 founders) | TE in CDS, private included | 21.2 | -2.4% | -1.7 | -3.0 | 0.003 |
| reported model 2, long-read (78) | TE in CDS | 17.9 | -3.4% | -2.3 | -3.1 | (not permuted) |
| `p1` | CDS, private included | 87.1 | -0.84% (reported model 1: -0.91%) | -1.9 | | |
| `p1_lr` (78 founders) | CDS, private included | 108.7 | -1.3% | -2.0 | | |

The other classes barely move in any arm. The promoter non-TE interaction (z ~ +3.1, perm p ~ 0.01) is there in every
arm, as in the reported model.

## First reading (to check)

- **Heat genes do not carry the temperature interaction.** It sits entirely in TE insertions in other genes. The
  large per-event cost for heat genes (-7.4%) rests on ~1.2 events per founder (SD 1.15); per SD the two halves are
  about equal (-0.086 vs -0.104), and the 95% intervals overlap widely (about -14% to -1% vs -4% to +0.2%). No formal
  contrast between the two halves was fitted.
- **The interaction is carried by older TE insertions, not young ones.** Main effects are similar.
- **Private SVs change nothing** for either model, including the long-read-only fits.
- **Insertion preference for heat genes is weak and only roughly measured.** About 12% of called TE-in-CDS events hit a
  heat gene vs about 10% of non-TE CDS SVs and 9.1% of genes. These are per-founder medians of called events, not
  unique events, with no gene-length control. Not a result.

## Caveats

- 1,000 permutations: the smallest possible p is 0.001, so 0.002-0.003 is near that limit.
- The splits make small classes (heat TE-in-CDS: median 1 carried event per founder), so per-event effects there are
  noisy and dominated by a few founders. No leave-one-out was run for these arms.
- Several arms were looked at; none is corrected for that.
- These arms were run with the old pipeline (`_sv_burden_pooled_models.R`), not the simplified `burden/fit.R`, and on the
  SV locations before the 2026-10-17 flank fix (25 of the 18,397 passing events located differently); not rerun.
