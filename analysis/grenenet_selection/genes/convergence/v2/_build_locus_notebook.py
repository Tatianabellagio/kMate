#!/usr/bin/env python
"""Build + execute notebooks/candidates_v2_<NAME>.ipynb -- locus figures for genes of the NEW candidate list.

Load-only: reads results{lib.VSUF}/candidate_list_v2_events_cr50/locus/<GENE>/ (KMATE_PANEL; notebook candidates_v2{lib.VSUF}_<NAME>) (written by v2/locus_data.py) and v2_candidate_list.csv.
Per gene: (1) locus view per significant climate axis -- LFMM association of non-SNP units (green) and SNPs (grey) along the chromosome,
Bonferroni lines, the candidate unit(s) marked, gene models and the ATAC / TE tracks; (2) per-pool frequency change (delta p, gen 9 - founders)
against the climate axis, with the OLS line; (3) carrier vs non-carrier expression of the target gene. No chart titles (project convention).
usage: python _build_locus_notebook.py NAME GENE [GENE ...]      env: basic
Optional env: V2_NB_OUT = notebook path, V2_PLOTS = figure folder, V2_SLUG_RANK = 1 to prefix
figure names with the list rank, V2_NB_DPI = inline figure dpi, V2_ALLOW_ERRORS = 1 to keep going past a failing gene.
"""
import os, sys
import pandas as pd
import nbformat as nbf
from nbformat.v4 import new_notebook, new_markdown_cell, new_code_cell
from nbconvert.preprocessors import ExecutePreprocessor

HERE = os.path.dirname(os.path.abspath(__file__)); CONV = os.path.dirname(HERE)
GS = os.path.abspath(os.path.join(CONV, "..", ".."))
sys.path.insert(0, GS)
import lib                                                       # noqa: E402
V2 = lib.V2_LIST                    # the panel version's v2 list (KMATE_PANEL)
NAME, GENES = sys.argv[1], sys.argv[2:]
OUT = os.environ.get("V2_NB_OUT") or f"{GS}/notebooks/candidates_v2{lib.VSUF}_{NAME}.ipynb"
PLOTS = os.environ.get("V2_PLOTS") or f"{GS}/notebooks/plots{lib.VSUF}"
SLUG_RANK = os.environ.get("V2_SLUG_RANK") == "1"
NB_DPI = int(os.environ.get("V2_NB_DPI", "120"))
ALLOW_ERRORS = os.environ.get("V2_ALLOW_ERRORS") == "1"

L = pd.read_csv(f"{V2}/v2_candidate_list.csv").set_index("gene")

setup = r"""
import os, sys
os.environ["KMATE_PANEL"] = "__PANEL__"
sys.path.insert(0, "__HERE__")
import locus_plots as LP
from locus_plots import load, locus_fig, freq_fig, expr_fig
LP.configure(plots="__PLOTS__", show=True, dpi=__NB_DPI__)
"""
setup = setup.replace("__PANEL__", lib.PANEL).replace("__HERE__", HERE).replace("__PLOTS__", PLOTS).replace("__NB_DPI__", str(NB_DPI))

TITLE = ", ".join(GENES) if len(GENES) <= 4 else f"{NAME} ({len(GENES)} genes)"
cells = [new_markdown_cell(f"""# Locus figures — {TITLE}

Genes of the **new candidate list** (`candidate_list_v2_events_cr50`: GEA only, SVs as Truvari events, MAF ≥ 0.05, call rate ≥ 50%, raw LFMM p; no GWAS).
Each gene: **(1)** the locus on every significant climate axis (non-SNP units green, SNPs grey, dashed lines = per-class Bonferroni, the candidate unit in red; gene models, ATAC peaks, reference TEs);
**(2)** the per-pool allele-frequency change against the garden's climate; **(3)** carrier versus non-carrier expression of the gene (1001 Transcriptomes).
Panel **{lib.PANEL}**; {"31 gardens (the arch3 GEA included site 33)" if lib.PANEL == "arch3" else f"gardens excluded: site(s) {sorted(lib.EXCLUDED_SITES)}"}. Data: `{os.path.relpath(V2, CONV)}/locus/<gene>/` (written by `v2/locus_data.py`). Raw uncalibrated p: a candidate net, not a calibrated hit list."""),
         new_code_cell(setup.strip())]
for g in GENES:
    r = L.loc[g]; sym = r.symbol if isinstance(r.symbol, str) else g
    slug = f"{int(r['rank']):03d}_{sym}" if SLUG_RANK else sym
    sec = {"1_SV": "SV section", "2_small_indel": "small-indel section"}.get(r.get("section"), "")
    pn = r.protein_name if isinstance(r.protein_name, str) else "no protein name"
    cells.append(new_markdown_cell(
        f"## {int(r['rank'])}. {sym} ({g}) — {r.themes if isinstance(r.themes, str) else 'no theme'}\n\n*{pn}*\n\n"
        f"Rank {int(r['rank'])} of {len(L):,} ({sec}). Best functional handle: **{r.best_ftier}** ({r.best_vclass}, {int(r.best_size)} bp); "
        f"extra lines of evidence in its best unit: **{int(r.best_n_extra_lines)}** (gated GEA line: {bool(r.L_gea)}); GEA recurrence: {int(r.gea_n_clusters)} climate cluster(s), cleanest axis λ = {r.gea_min_lam:.2f}."))
    cells.append(new_code_cell(f'g = "{g}"; slug = "{slug}"; R = load(g)\nR["units"][["unit","chrom","pos","ref_len","alt_len","vclass","ftier","MAF","gea_best_axis","gea_nlp","gea_n_clusters","in_atac","tfbs_lost","tfbs_gained","best_r2_shortread","fold","p_emp","U_gea","U_expr","U_regulatory","U_snp_blind"]].round(3)'))
    cells.append(new_markdown_cell(f"### {sym}: locus on the significant climate axes"))
    cells.append(new_code_cell('for axis in R["zoom"]:\n    locus_fig(g, axis, R, slug)'))
    cells.append(new_markdown_cell(f"### {sym}: allele-frequency change against climate"))
    cells.append(new_code_cell("freq_fig(g, R, slug)"))
    cells.append(new_markdown_cell(f"### {sym}: carrier vs non-carrier expression"))
    cells.append(new_code_cell("expr_fig(g, R, slug)"))

nb = new_notebook(cells=cells)
ExecutePreprocessor(timeout=900, kernel_name="python3", allow_errors=ALLOW_ERRORS).preprocess(nb, {"metadata": {"path": os.path.dirname(OUT)}})
nbf.write(nb, OUT)
print("[saved]", OUT)
