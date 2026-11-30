# archive_sv_selection: superseded code next to the Fig. 2A / 2B producers (retired 2026-10-20)

The producers of Fig. 2A / 2B and the coding-gene supplements are listed in `r1_sv_negative_selection/README.md`,
section H, and run in one job by `r1_sv_negative_selection/_submit_fig2_tables.sh`. What was moved here:

| file | why | replaced by |
|---|---|---|
| `_submit_cds_genes_refresh.sh` | driver of the coding-gene steps only | `_submit_fig2_tables.sh` (the same steps plus `classic_sfs` and `sv_main_fig1`) |
| `_cds_sv_trajectory.py` | exploratory per-garden frequency trajectories of coding SV records; nothing reads `cds_traj_*` | `burden/allele_change.py` (Fig. 2E) |
| `_sv_burden_snp_syn.py` | broken: calls `read_fasta` / `degeneracy` / `CODE` of `_sv_classic_sfs.py`, which moved to `_coding_sites.py` | `burden/founder_snps.py` |
| `_sv_burden_full_model.py` | the only reader of `_sv_burden_snp_syn.py`'s output (`founder_burden_snpsyn.csv`) | `burden/build_tables.py`, `burden/fit.R` |

The tree mirrors the original: a file's old path is its path here without the `archive_sv_selection/` prefix.
`MANIFEST.csv` lists every file moved (original path, git-tracked or not, what replaced it). Moved with plain `mv`
(not `git mv`), so in git the tracked ones show as deleted at the old path and untracked here until committed.
Nothing live imports or calls these files (checked 2026-10-19 in code and notebook source cells). Their outputs stay
where they were written (`r1_sv_negative_selection/results/sv_adaptive/`). They run from here only with their paths fixed.
