#!/usr/bin/env python
"""Build the figure tree of the NEW candidate list: genes/candidates{lib.VSUF}/, one folder per gene, in list order.
Panel version: KMATE_PANEL (lib.py); arch3v2 (default) reads results_arch3v2/ and writes genes/candidates/ (one tree for every panel), its
dossier genes live in genes/top_candidates/ and genes/ranked/ (dossier_paths).

  genes/candidates/<rank>_<symbol>/locus_<axis>.png   one per significant climate axis
                                   freq_climate.png    allele-frequency change against climate
                                   expression.png      carrier vs non-carrier expression
  genes/candidates/INDEX.csv       one row per gene, in list order: rank, section, theme, handle, evidence, folder, files
  genes/candidates/README.md       what the list is, the order, how to read the figures

The rank prefix makes the folders sort in list order (SV section first, then small-indel section). The tree is the v2 list
only; genes/figures/ is the OLD (pre-floor) list and is not touched. Plotting code: v2/locus_plots.py. Needs
results/candidate_list_v2_events_cr50/locus/<gene>/ for every gene (python locus_data.py --all, env kmate). Re-runnable:
folders of genes no longer on the list (or whose rank changed) are removed.
usage: python build_catalog.py [--jobs N]      env: basic
"""
import os, sys, shutil, argparse, re
from multiprocessing import Pool
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); CONV = os.path.dirname(HERE)
GENES = os.path.dirname(CONV)
sys.path.insert(0, CONV)
import dossier_paths as DP                   # where each gene's folder lives (dossier genes keep theirs)
lib = DP.lib
V2 = lib.V2_LIST                             # the panel version's v2 list (KMATE_PANEL)
FIG = DP.CATALOG                             # genes/candidates{lib.VSUF}: an arch3v2 build never touches genes/candidates/


THEME = {1: "temperature / circadian / flowering", 2: "oxidative stress", 3: "water / light", 4: "none"}


def folder(r):
    sym = r.symbol if isinstance(r.symbol, str) else r.gene
    return f"{int(r['rank']):03d}_{re.sub(r'[^A-Za-z0-9._-]', '-', sym)}"


def render(job):
    g, out = job                                                    # out: the gene's folder (dossier_paths)
    slug = os.path.basename(out)
    sys.path.insert(0, HERE)
    import matplotlib; matplotlib.use("Agg")
    import locus_plots as LP
    LP.configure(plots=os.path.dirname(out), pattern="{plots}/{slug}/{kind}.png", show=False)
    assert LP.V2 == V2, (LP.V2, V2)
    try:
        R = LP.load(g)
        for axis in R["zoom"]:
            LP.locus_fig(g, axis, R, slug)
        LP.freq_fig(g, R, slug); LP.expr_fig(g, R, slug)
        return g, slug, ""
    except Exception as e:                                          # keep going; reported at the end and in INDEX.csv
        return g, slug, f"{type(e).__name__}: {e}"


README = """# Candidate figures, NEW list (v2), panel __PANEL__ -- one folder per gene

The new candidate gene list (`convergence/results__VSUF__/candidate_list_v2_events_cr50/`, panel __PANEL__; __GARDENS__): GEA only (no GWAS), LFMM K=16 gen 9,
**raw p**; SVs as Truvari events; MAF >= 0.05; founder call rate >= 50%. A gene is on the list if at least one significant
unit (Bonferroni per class x axis) sits inside it, in its promoter (<= 1 kb), just past its 3' end (<= 1 kb) or within 5 kb.
Being a GEA hit is enough: other evidence is shown, never used to drop a gene. The OLD (pre-floor) figures are in `../archive/figures_pre_cr50_2026-10-11/`.

Built by `convergence/v2/build_catalog.py` (plotting code `convergence/v2/locus_plots.py`); re-run it after the list changes.

## Order (decided 2026-10-04) -- the folder prefix is the rank
1. SV section (genes with an SV hit, > 50 bp) before the small-indel section
2. theme: temperature (thermal stress) / circadian / flowering > oxidative stress > water / light > none
3. functional handle: F1 CDS-disruptive, F2 CDS in-frame, F3 UTR, F4 promoter, F5 downstream, F6 intron, F7 within 5 kb
4. protein grade, 5. extra lines of evidence, 6. gated GEA line, 7. climate clusters, 8. GEA p

## Figures in each folder
- `locus_<axis>.png` -- -log10 p around the gene on that climate axis: non-SNP units green, SNPs grey, dashed lines =
  per-class Bonferroni, the gene's significant unit(s) in red; gene models (target gene red), ATAC peaks, reference TEs.
- `freq_climate.png` -- per-pool allele-frequency change (gen 9 - founders) of each unit against the garden's climate
  (grey = pools, green = site means, red = least-squares line), one panel per unit x significant axis.
- `expression.png` -- the gene's expression in carriers vs non-carriers of each unit (1001 Transcriptomes), with the two
  medians, Mann-Whitney p and the lineage-controlled empirical p.

## Dossier genes -> their dossier folder
Genes with a full dossier keep their own folder wherever it is (`genes/top_candidates__VSUF__/...`, `genes/ranked__VSUF__/...`, any depth;
`../convergence/dossier_paths.py`), and the catalog figures are drawn there (INDEX `path` = the gene's folder, `location`
= the directory holding it); there a folder also holds the 8 dossier figures (locus, locus_zoom, locus_nocall, grid, ribbon, expr, atac, atac_slide; .png+.pdf),
audit.txt / rivals.csv / neighbours.csv and candidate.json when `candidate_dossier.py` has been run for it (INDEX has_dossier / has_audit).
Backups of replaced files: `_old/`.

## INDEX.csv
rank, section, theme, themes, symbol, gene, folder, handle (best unit's tier), class, size, extra_lines (of 4: gated GEA
recurrence, expression, regulatory = ATAC or clean TF-motif change, SNP-blind), gated, clusters, nlp, protein, n_figures, error.

Caveats on every gene: raw uncalibrated p (a candidate net), hits are climate-structured, the 50% call-rate floor removes
loci genotyped only in the 78 assembly founders (FLC is one), themes come from text matching on partial annotation.
"""


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--jobs", type=int, default=3); a = ap.parse_args()
    L = pd.read_csv(f"{V2}/v2_candidate_list.csv").sort_values("rank").reset_index(drop=True)
    missing = [g for g in L.gene if not os.path.exists(f"{V2}/locus/{g}/units.csv")]
    if missing:
        raise SystemExit(f"{len(missing)} genes have no locus data yet (run locus_data.py --all): {missing[:5]} ...")
    L["folder"] = [folder(r) for _, r in L.iterrows()]
    D = DP.dossier_folders()                                        # genes with a dossier keep their folder, wherever it is
    L["out"] = [DP.folder_of(s if isinstance(s, str) and s in D else g, f, D) for s, g, f in zip(L.symbol, L.gene, L.folder)]
    os.makedirs(FIG, exist_ok=True)
    catalog = {os.path.basename(o) for o in L.out if os.path.dirname(o) == FIG}
    for d in os.listdir(FIG):                                       # stale: an earlier order, or a gene that now has a dossier
        if os.path.isdir(f"{FIG}/{d}") and d not in catalog and not d.startswith("_"):
            shutil.rmtree(f"{FIG}/{d}")
    with Pool(a.jobs) as p:
        res = p.map(render, list(zip(L.gene, L.out)), chunksize=4)
    err = {g: e for g, _, e in res if e}
    I = pd.DataFrame(dict(rank=L["rank"], section=L.section.str[2:], theme=L.theme_priority.map(THEME), themes=L.themes,
                          symbol=L.symbol.fillna(L.gene), gene=L.gene, folder=L.folder, handle=L.best_ftier, **{"class": L.best_vclass},
                          size=L.best_size, extra_lines=L.best_n_extra_lines, gated=L.L_gea, clusters=L.gea_n_clusters,
                          nlp=L.gea_nlp.round(2), protein=L.protein_name.fillna("").str.split(" \\(").str[0]))
    I["n_figures"] = [len([f for f in os.listdir(o) if f.endswith(".png")]) if os.path.isdir(o) else 0 for o in L.out]
    I["error"] = I.gene.map(err).fillna("")
    I["has_dossier"] = [os.path.exists(f"{o}/locus_zoom.png") for o in L.out]                 # candidate_dossier.py output
    I["location"] = [os.path.relpath(os.path.dirname(o), GENES) for o in L.out]               # the directory holding it
    I["path"] = [os.path.relpath(o, GENES) for o in L.out]                                    # the gene's folder itself
    I["has_audit"] = [DP.sync_audit_flag(o) if o in D.values() else DP.has_audit(o) for o in L.out]   # + dossier json flag
    I.to_csv(f"{FIG}/INDEX.csv", index=False)
    open(f"{FIG}/README.md", "w").write(README.replace("__PANEL__", lib.PANEL).replace("__VSUF__", lib.VSUF).replace(
        "__GARDENS__", "31 gardens, site 33 included (arch3-era GEA)" if lib.PANEL == "arch3" else "30 gardens, site 33 excluded"))
    print(f"{len(I):,} genes -> {FIG} | {int(I.n_figures.sum()):,} figures | genes with errors: {len(err)}"
          + ("".join(f"\n  {g}: {e}" for g, e in list(err.items())[:10]) if err else ""))


if __name__ == "__main__":
    main()
