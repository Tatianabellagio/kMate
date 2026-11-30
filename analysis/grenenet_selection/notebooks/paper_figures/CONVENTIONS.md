# Paper figure conventions

Every file in this folder goes straight into the paper (most as supplementary
figures), so all of them follow the same rules. Read this before making or
changing any exported figure.

**Scope: only figures exported to this folder.** Exploratory and analysis plots
in the notebooks keep the normal project theme and are not bound by these rules.

## 1. One figure per topic, as panels

- Plots that address the same question go into **one multi-panel figure**, not
  separate files. Example: the two Truvari collapse plots (events vs threshold,
  allele vs event SFS) are one figure, panels A and B.
- Panel letters: uppercase **A, B, C...**, Helvetica **bold 8 pt**, drawn by `PS.panel()` just outside
  the top-left corner of each axes (never on top of data), or by `PS.letter()` at a set position in an
  assembled figure.
- A main figure is drawn as **one assembled figure at print size** (axes placed in inches, saved with
  `PS.save(..., tight=False)` so the size is exact), not as parts merged in Illustrator.

## 2. Size (`paper_measures.pdf`, in this folder)

- **Full page width (2 columns): 174 mm**, `PS.FULL_W`.
- **Half page width (1 column): 86 mm**, `PS.HALF_W`.
- Height is set per figure; at most about 3/2 × 174 mm = 261 mm (`PS.MAX_H`), which is almost a full page.
- Draw at the final size, so font sizes are the real printed sizes. Never
  scale a figure up or down after drawing it.

## 3. One look: `notebooks/paper_style.py`

All exported figures are drawn inside `with PS.style():`. It sets:

- font: **Helvetica** in the PDF (the PDF core font, referenced by name, not embedded, so Illustrator uses the
  installed Helvetica); Nimbus Sans (metric-identical clone) in the PNG. Core fonts carry WinAnsi characters only:
  no true minus (tick labels use an en dash) and no ≥ / ≤ (write "or more" / "or less"); `PS.save()` warns;
  **every text 7 pt** (axis labels, ticks, legends, in-panel text; smaller only exceptionally), 8 pt bold
  panel letters, line spacing 8.4 pt (1.2 × 7 pt, the matplotlib default)
- mathematical symbols (*p*, *r*) in Helvetica Oblique: write them as `$p$`, `$r$` (mathtext is set to
  the italic of the same font)
- the project theme (`genes/convergence/plot_theme.py`): white panel, light
  grey grid, no frame, grey ticks, no bold, the green family for series, grey
  for context, red `TH.ACCENT` reserved for the chosen/default value
- **two line widths only, the same in every figure**: 1 pt (`PS.LW`) for lines to highlight (data), 0.5 pt
  (`PS.THIN`, also `PS.REF_LW`) for lines to de-emphasise (reference lines, error bars, ticks, axes, grid);
  marker size 3.5
- PDF with editable text (fonttype 42) + PNG at 300 dpi, written by `PS.save()`

Change sizes or fonts in `paper_style.py` only, never per figure, so all
figures stay consistent.

## 4. No explanations inside the figure

- No chart or subplot titles (project rule).
- No explanatory notes or summary numbers inside panels (e.g. "singletons: 53%
  of alleles", "(no collapse)", "strict to loose", "default"). That goes in the
  caption.
- Text inside a panel only names something drawn there: a legend, or a short
  label on a reference line.
- Exception: a per-panel metric in a grid of small multiples (e.g. "RMSE 0.0041"
  in each truth-vs-estimate panel) goes in the panel, in an empty corner, because
  a caption listing one number per panel would be unreadable. The rule above is
  for explanations and clarifications, not for this.
- Legends must not cover data.

## 5. Biology wording, not pipeline wording

- Axis labels start with a capital letter, the following words are not capitalised; units in parentheses after
  the description: "Mean gene expression (log2)", "Garden mean annual temperature (°C)".

Labels use the terms a reader knows, not our internal or tool names:

| internal | in figures |
|---|---|
| panel records (decomposed biallelic alleles) | SV alleles |
| bubbles | pangenome bubbles |
| events / Truvari events | SV events |
| units | variants |
| carriers | carrier founders |
| arch3 / panel SNPs | new panel SNPs |
| GrENE-net short-read SNPs | short-read SNPs |
| indels ≤ 50 bp (incl. same-length substitutions) | short variants (≤ 50 bp) |
| MNP | multi-base substitutions |
| cactus / PanGenie cohorts | long-read assembly / short-read genotyping |

Tool parameter names (e.g. `pctseq`) may appear in brackets after a plain-words
label: "sequence similarity threshold (pctseq)". Add new terms to this table as
they come up.

## 6. Where the code lives

- The figure is made in its source notebook, in a **"Paper figure" cell at the
  top**, right after the data-loading cell. The notebook's other plots stay
  below it, unchanged: they are part of the analysis but are not exported.
- Files go to `paper_figures/<folder>/<figure name>.{pdf,png}` via
  `PS.save(fig, '<folder>', '<figure name>')`. The folder is the notebook name by
  default, or a topic name when the notebook's name would mislead (e.g.
  `sfs_per_region`, made in `sv_main_fig1.ipynb`).
- Every exported figure gets a row in `README.md` (source notebook, panels,
  inputs).
- Push to the Drive one folder at a time with `rclone copy` (see README).
