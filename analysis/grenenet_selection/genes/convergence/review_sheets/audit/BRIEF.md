# Gene audit brief (2026-10-31)

Goal: the user will read a short plain-language note in each gene's folder while going through the genes by hand. Work through your batch file `batch_N.csv` **one row at a time, in order, skipping none**. Each row is one gene folder (`folder`).

Hard rules
- Only create `<folder>/gene_notes.txt`. Do not edit, move, rename or delete anything else: not other files, not the csv, not any table. The user's own notes such as `7.txt` stay untouched.
- Do not change a gene's folder or ranking. Run `hostname` first; do no heavy compute (web lookups and small reads only).
- Report only what you actually saw. Never invent a function, paper, PMID or URL. If you could not find something, say so. Spell the experiment GrENE-net.
- Everything here is provisional, to be judged by the user.

For each row
1. **Search the web** with WebSearch mode `standard`, at least once for this gene specifically: `Arabidopsis <symbol> <AGI> stress function`. Load WebSearch with ToolSearch `select:WebSearch,WebFetch`. Search again, or fetch a TAIR/UniProt/PubMed page, if the first result is thin. Check each hit is about THIS locus: symbols are ambiguous, so match the AGI or a clearly Arabidopsis paper on this gene. Other species' orthologs may be mentioned only if labelled as such.
2. **Audit the row's numbers** against what they imply. Read the folder's `audit.txt` first section if it exists, and look at the row's fields. `genes/convergence/results_arch3v2/...` tables supplied them. Flag, plainly, any of these
   - `garden_r` near zero (|r| < 0.2): the model finds it but a garden plot will not show a gradient
   - |garden_r| drops a lot in `garden_r_weakest_loo`, meaning one garden drives it
   - `clean_axis` False, or `n_axes` of 1: a narrow signal on a less clean axis
   - carriers few (< 10), or `called` low relative to 231
   - `tier_f` F5_downstream or F7_proximal: the variant is not in the gene, so the gene link is weaker. F6_intron and F3_UTR are in the gene; F1 is coding; F4 is the promoter
   - unit_size of 1-5 bp: a small indel, not an SV. `section` tells SV from small indel
   - `best_neighbour` with a p-value much stronger than `expr_p`: another nearby gene shows a clearer expression effect in carriers, so the assignment may be wrong
   - expression evidence that does not fit the literature direction, or a gene barely expressed in rosettes, where 1001G rosette data cannot test the idea. Do not call a difference real unless `expr_p` < 0.05
   - `has_sheet` False, or no evidence panel
   All genes share this caveat, once per note in one line: kMate frequency comes from founder proportions, so a gradient reflects carrier founders as much as this locus.
3. **Write `<folder>/gene_notes.txt`**, plain text, at most about 25 lines, in exactly these sections:

```
<SYMBOL> (<AGI>) - <protein name>
Status: provisional notes from a literature search and the production tables, 2026-10-31. Rank not assigned here.

WHAT IT DOES
2-4 plain sentences.

STRESS RELATED?
One of: YES, direct genetic evidence | YES, expression or association only | INDIRECT, via a pathway | NO EVIDENCE FOUND | UNCHARACTERIZED
Then which stress (heat, cold, drought, salt, light, herbivory, pathogen, nutrient, flooding, or none) and how solid. Say mutant phenotype vs. expression only.

CLIMATE ADAPTATION LINK
1-3 sentences. Mark as hypothesis anything inferred. Include flowering, phenology, stomata, water use, seed dormancy where relevant.

WHAT WE SEE IN GrENE-net
Variant type, size and position class; axis; p; carriers/called; garden gradient; expression; ATAC and SNP-blindness where relevant.

AUDIT FLAGS
Bulleted flags from step 2, or "none beyond the shared caveat". Include the shared caveat.

SOURCES
PMIDs or URLs you actually saw, one per line. Write "none found" if so.
```

The row `013_CRK_cluster` is a folder for a cluster, not one gene: write a short note describing the cluster, pointing to the member folders CRK10, CRK14, CRK15 etc. and the family's stress evidence.

4. **After each gene**, append one row to `audit/results_batch_N.tsv` (create it with the header on first use), tab-separated, without tabs inside fields:
`name  gene  symbol  stress_verdict  stresses  function_score  evidence_note  one_line_function  sources_n`
- `function_score` 0-5 for relevance to climate adaptation from function alone. 5 = established role in temperature, drought, water use, flowering or phenology with mutant evidence. 4 = strong and direct, in a stress pathway or with mutant phenotype in stress. 3 = plausibly relevant: stress expression or pathway membership. 2 = weak or indirect. 1 = known function but unrelated. 0 = uncharacterized or nothing found.
- `evidence_note` one short phrase on the audit flags.

When finished, re-read your batch file and the tsv and confirm every row was done. Final message: rows done of total, any failures or genes where the search found nothing, and notable genes in at most 5 lines. Do not paste the notes or tsv into your message. Write no memory and no other docs.
