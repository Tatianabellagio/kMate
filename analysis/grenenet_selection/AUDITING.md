# Auditing: debug, audit, simplify

How to audit any part of this tree before it goes to reviewers. Three goals, in this order of priority:

1. **Debug and audit**: every number in the paper comes from code that runs end to end and is correct.
2. **Simplify (one source of truth)**: one master table per fact, one function per computation; nothing is computed
   twice in slightly different ways.
3. **Simplify (readable)**: the least code that does the job. Everything a reviewer does not need is archived.

The first full audit (burden section, 2026-10-17) is the worked example: `burden/` (the result), `archive_burden/`
(what it replaced, with `README.md` and `MANIFEST.csv`), `burden/README.md` (the reviewer-facing entry point).

---

## 1. Scope it from the paper backwards

- Start from the outputs, not the scripts: `notebooks/paper_figures/README.md` lists every paper figure and the notebook
  or script that makes it. For each figure, trace output -> producing script -> its inputs -> their producers, until you
  reach raw data or a master table. Write that map down (in your report, and in the section README afterwards).
- Find every writer of each file: grep the file name in `*.py *.sh *.R` of the section. **More than one writer of a
  file, or more than one script computing the same quantity, is a finding by itself.**
- Classify notebooks by what their **source cells** read, never by grepping the `.ipynb` JSON (base64 images contain
  arbitrary strings).

## 2. Audit checklist (each item was a real bug or near-miss here)

**Correctness**
- Docstring against code, line by line: filters, thresholds, founder sets, file names, counts quoted in text.
- Joins: never on `chrom:pos` (8.19% of arch3v2 panel positions carry more than one record; 8.14% on arch3); join on the event / record key.
- Founder sets: long-read = 78 founders (`longread_founders_78.txt`; 5772 and 9947 are short-read), short-read 153.
- Allele orientation: minor vs non-reference vs presence; the same flip applied to every array that is compared.
- Coordinates: VCF records are anchor-padded (REF and ALT share a first or last base). An SV's flanking bases are the
  reference bases next to the variable segment after trimming that shared base (`_sv_sfs_context.flanks`); not
  `pos - 1`. Read flanks / location from the catalogue, never re-derive them.
- Units when comparing two fits: a coefficient "per SD" is only comparable between fits that standardise over the same
  founders. Compare in natural units (% per carried event).
- Model term names: lme4 names an interaction by the order its variables first appear in the formula
  (`garden_temp:origin_temp` vs `origin_temp:garden_temp`). Code that looks terms up by name must match, or assert.
- Convergence: read every fit log. lme4's gradient warnings are usually cleared by restarting from the fitted theta,
  then by a second optimiser (`burden/fit.R`); record the outcome per fit, do not leave warnings unexplained.
- Matched nulls / permutations: whatever is dropped from one side (unmatched bins, NaN pools) is dropped from the other;
  p = (1 + #extreme) / (1 + n); report n actually used.
- Overlaps: when features overlap (genes, CDS), the same item must not count for one unit in the denominator and
  another in the numerator (sites vs SNPs of overlapping genes).
- Hard-coded sizes or counts (e.g. "334 events per class") go stale when data change: compute them from the data.

**Reproducibility**
- Every paper output is made by a script that runs from a clean start, in one documented order (a `run.sh` or a
  `_submit_*.sh` with `must` steps). No step done by hand.
- Outputs newer than their scripts and inputs (`ls -l --time-style=full-iso`). A stale output is a finding.
- Assertions that can pass vacuously: `np.allclose` on an empty merge is True; assert lengths too. Assert before
  writing outputs, not after.
- Paths: no reliance on the current directory (a notebook moved one folder down broke `import paper_style`).
- Seeds fixed and stated; environments stated per script (`basic`, `kmate`, `r_env`).
- Git: every script that makes a paper output is tracked; large results are ignored (`git check-ignore -v <path>`).

## 3. Simplify

**One source of truth**
- One master table defines each fact (location, content class, passing filter, founder set) and every analysis reads
  it; nothing re-derives it ("master tables, not re-derived"). If two scripts compute the same thing, keep one, make
  the other read its output or import its function.
- One function per computation. Shared code is imported, not copied ("copied unchanged" in a docstring is a finding),
  and not `exec`'d from code strings.
- One driver and one list of runs: e.g. `burden/fits.txt` (one line per fit the paper uses) + `run.sh`.

**Readable**
- The least code: drop dead branches, unused env-var switches, unused columns, abandoned variants.
- When several approaches were tried and one was kept, the others go to the archive, not to a flag.
- Each script opens with a docstring a reviewer can follow: what it computes, inputs, outputs, environment, usage.
- One README per analysis folder, written for a reviewer: the steps in order, what each writes, where inputs come from.

**How to refactor safely**
1. Before changing anything, back up the current outputs (`/global/scratch/users/tbellg/claude_scratch/...`).
2. The simplified code must first **reproduce the old outputs exactly** (assert it: tables term by term, fits to
   optimiser precision, figures' numbers). Only then retire the old code.
3. Bug fixes come **after** that, one at a time, each with a before/after table of every number it moves.

**Archiving**
- Superseded code goes to `analysis/grenenet_selection/archive_<topic>/`, mirroring the original tree, with a
  `README.md` (what replaced what) and `MANIFEST.csv` (original path, archived path, git-tracked, replaced by).
- Move with plain `mv`, not `git mv`: other sessions commit to this branch and staged renames get swept into their
  commits. Do not commit unless the user asks.
- Before moving, check nothing live imports or calls the file (grep code, notebook source cells), and that `.gitignore`
  rules (literal paths) still match after the move.
- One-off check scripts are archived with the rest, not left beside the live code.

## 4. Working rules

- Compute on compute nodes only; builds and fits as `sbatch` jobs with dependencies.
- **Never edit a script that a running job is reading.** `Rscript` reads its file as it runs, and an edit mid-run
  corrupts the job. Wait for (or cancel) the jobs first.
- Compute-node jobs cannot see this session's `/tmp`: put job scripts and outputs on `/global/scratch`.
- Parallel audit subagents stall on slow filesystem calls: tell them to avoid recursive `find` / `grep -r`, to load
  large `.npz` files lazily, and to set short command timeouts.
- Anything that changes a number in the paper is the user's decision: report it with the size of the change and a
  recommendation, then wait. Fixing a bug in place that moves no paper number needs no permission.
- Do not write findings to memory or to summary docs unless the user asks (`CLAUDE.md`).

## 5. Report

For the user, short: what was fixed (with before/after numbers), what was simplified (files archived, duplicates
removed), what changed in the paper's numbers, and the decisions that are theirs. Severity per finding: bug / possible
bug / duplicate / stale / readability, with file:line and the evidence.
