<!-- ╔══════════════════════════════════════════════════════════════════════╗ -->
<!-- ║                                                                        ║ -->
<!-- ║   ⛔  NEVER RUN COMPUTE ON A SAVIO LOGIN NODE  (ln001 / ln002 / ...)    ║ -->
<!-- ║                                                                        ║ -->
<!-- ╚══════════════════════════════════════════════════════════════════════╝ -->

# ⛔ FIRST: check what node you are on

**Before running ANY command, run `hostname`.**

- Login nodes are named `ln00X` (e.g. `ln002`). **Do NOT run compute there** —
  python, mamba/conda, samtools/bcftools, jellyfish, snakemake, R, pipelines,
  notebook execution, or any real work. It chokes the shared login node, it is
  against cluster policy, and it makes sessions "chug" silently.
- Compute nodes look like `n0221.savio3`, `n0000.savio2`, etc. Those are fine.

**If you find yourself on a login node, STOP.** Get onto a compute node first:

```bash
salloc --partition=savio3 --nodes=1 --time=2:00:00 --pty bash    # interactive
# or submit batch work with sbatch / srun
```

Only light, instant operations (`git`, `ls`, `cat`, editing files, `squeue`,
`sbatch`, `salloc`, `srun`) are acceptable on a login node — and only to get
onto a compute node.

> A user-level PreToolUse hook (`~/.claude/hooks/block_login_node.sh`) hard-blocks
> compute commands when the hostname is a login node. If you hit that block, it is
> working as intended — hop to a compute node, don't try to route around it.

---

## ⛔ Do NOT persist findings unless the user asks

**Never write an analysis result to memory, and never create a summary /
verdict / findings doc, on your own initiative. Ask first, every time.**

This applies to:
- anything under `~/.claude/projects/.../memory/` (including edits to `MEMORY.md`)
- new `*_VERDICT.md`, `*_SUMMARY.md`, `*_FINDINGS.md`, `HANDOFF.md`-style docs
- appending conclusions to an existing README or results doc

**Why:** analyses in this project are frequently wrong on the first pass — that
is the normal rhythm here, not a failure mode. A wrong result written to memory
comes back in later sessions inside `<system-reminder>` blocks, where it reads
as established fact and silently steers the next analysis. The user catches
these on review; memory bypasses that review. The cost is asymmetric — a
finding not yet saved costs one message to re-state, a wrong finding in memory
can misdirect weeks of work.

**Instead:** report the finding in the conversation, with the numbers and the
caveats. Let the user judge it. If they confirm it, then offer to write it up
and ask where. "This looks solid to me" is not confirmation — the user saying
so is.

Routine work products are NOT covered by this and need no permission: code,
plots, CSV/npz outputs, notebooks, and edits the user asked for.

---

## ⛔ Site 33 (Lausanne) is excluded from EVERY analysis

Decided 2026-10-21, following GrENE-net phase 1 (which removed it from its last-generation GEA, genomic offset and
leave-one-out analyses). It has no usable generation-1 data, and its generation-2 plots had zero year-1 survivors,
so "generation 2" there is not two generations of selection in a plot.

- The exclusion lives in one place: `analysis/grenenet_selection/lib.py` `EXCLUDED_SITES`, applied in `pool_table()`,
  `load_climate()` and `garden_climate()` (and in `assemble_lastgen.py`). The cohort is **30 gardens**.
- Any code that reads sample/site tables **without lib** (`samples_data_fix57.csv`, `final_gen.csv`, `survival.csv`,
  `merged_sample_table.csv`, phase-1 AF/delta-p matrices with `33_*` columns, kMate per-sample files) must drop
  `lib.EXCLUDED_SITES` itself. Never hard-code 31 gardens.
- Outputs built before 2026-10-21 (all arch3-era results) still contain site 33. Caches derived from the pools must
  be rebuilt, not reused: `founder_site_dh.npz` (ecotype_fitness), `garden_*_event.npz` (`_sv_garden_af.py`),
  `common/results/garden_climate.csv` (pc1-3 were fit over 31 gardens: rerun `common/build_garden_climate.py`), and
  the GEA `class_matrices*/gen9*` and `hap_gen9_af.npy` (352 pools incl. six `33_2_*`). The burden-chain readers
  assert that no excluded site reaches them.

---

## Project notes

- **Spelling: the experiment is `GrENE-net`** (lowercase "net"), never `GrENE-Net`
  or `Grenenet`, in all paper text, captions, figure labels and suggested wording.
  Code paths/identifiers (e.g. `grenenet_selection`) stay as they are.

- **Install tools via mamba/conda, never pip** — envs are conda-managed.
- **No co-author trailers in commits** (no `Co-Authored-By` / "Generated with
  Claude") — project policy.
- Production panel is **arch3v2** (since 2026-10-22; `panel/arch3v2/README.md`). `lib.py` defaults to
  `KMATE_PANEL=arch3v2`; outputs live in `*_arch3v2` folders. arch3 (`KMATE_PANEL=arch3`) only reproduces old
  outputs. A script not in `lib.PANEL_AWARE` refuses to run under arch3v2: port it (paths from lib only), audit
  it, then add it there.
- **Auditing, debugging or simplifying any analysis: read
  `analysis/grenenet_selection/AUDITING.md` first** (scope from the paper figures
  backwards, the bug checklist, master tables / no duplicate code, archive what was
  superseded, reproduce exactly before fixing).
- **Plotting convention: no chart titles, no subplot titles** (no
  `ax.set_title()` / `fig.suptitle()`) in any matplotlib/seaborn figure —
  notebook markdown headers + axis labels carry context instead. For small
  multiples where each panel needs identity, use an in-panel corner annotation
  (`ax.annotate`/`ax.text` in axes-fraction coords), not a title.
- **Paper figures only: follow
  `analysis/grenenet_selection/notebooks/paper_figures/CONVENTIONS.md`**
  (sizes, fonts via `notebooks/paper_style.py`, panels, wording) for any figure
  exported to that folder (mirror of the paper's Drive folder). It does NOT
  apply to exploratory/notebook plots elsewhere — those keep the normal theme.
- **Gene annotation: use `phase1_replication/annotate_genes_tair_uniprot.py`**
  (TAIR GO + UniProt), *not* the older mygene.info-only
  `annotate_gene_function.py`. NCBI has no free-text summaries for Arabidopsis
  loci, so mygene alone left the `summary` column empty (0/73 genes on the
  non-SNP WZA hit list) and the functional categories were name-driven. The
  TAIR/UniProt version gives protein name + keywords 73/73, curated FUNCTION
  text 39/73, and lifts tagged categories 25→31/73. Gene *coordinates* stay
  local TAIR10 GFF (`lib.load_genes()`) — do not switch to Ensembl for those:
  Ensembl Plants serves the same TAIR10/Araport11 models and adds nothing.
  Both APIs are public/no-auth but need outbound HTTPS (works from savio4
  compute nodes) and an explicit `User-Agent` — `current.geneontology.org`
  returns 403 to urllib's default. TAIR's own `arabidopsis.org/download_files`
  URLs are 403/login-walled; the GO Consortium GAF mirror is the usable route.
