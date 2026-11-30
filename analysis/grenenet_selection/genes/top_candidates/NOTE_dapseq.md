# TODO: add DAP-seq binding to every top candidate

`genes/convergence/dapseq_binding.py` (2026-10-12) asks which transcription factors are **measured** to bind the
sequence a candidate variant changes. It uses DAP-seq (O'Malley et al. 2016, Plant Cistrome Database): in-vitro binding
peaks for 387 TFs on Col-0 DNA. This is stronger than the motif track in `atac.png`, which only predicts a TF family.

So far it has been run only for **047_AT1G52180**. It still needs to be run for the other top candidates, and added
as a step of `convergence/candidate_dossier.py` (the `gene` subcommand: per-gene, it writes only into the gene's own
folder, apart from one summary row) so new dossiers get it automatically.

## Run it

```bash
sbatch logs/jobs/dapseq.sbatch SYM [SYM ...]      # from the repo root; a few seconds per gene
```

## What each folder gets

- `dapseq.csv`: every TF with a peak over the variant's REF footprint, with its family, abiotic-stress GO terms
  (water deprivation, ABA, cold, heat, salt, osmotic, hypoxia), expression in 1001T rosettes, and DNA source.
- `dapseq.png` / `.pdf`, three panels:
  - **A:** genes, TAIR10 TEs, the footprint, and each bound TF's peaks (stress-annotated TFs in red).
  - **B:** this variant's count of bound TFs against matched tested variants (same class and region tier, reference
    footprint length within ×1.5 — the sequence DAP-seq can see; matching on net size made replacements look
    exceptional).
  - **C:** the same for stress-annotated TFs.
- One row per candidate in `convergence/results/dapseq_candidates.csv`, with background percentiles. Use this as the
  ranking column for the binding line of evidence.

## Read it with these limits

- **In vitro.** A peak means the TF *can* bind the naked reference sequence, not that it does in a given tissue or
  condition.
- **Insertions.** Only the insertion point exists in Col-0, so binding that an inserted sequence might *add* is
  invisible.
- **Read the percentile, not the raw count.** Promoters are dense with peaks: comparable deletions bind a median of
  ~12 TFs, and ~73% bind at least one stress-annotated TF.
- **Coverage.** The public archive has 387 of the database's 534 TFs.
