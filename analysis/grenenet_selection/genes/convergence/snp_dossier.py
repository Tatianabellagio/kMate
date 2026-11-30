#!/usr/bin/env python
"""Evidence dossier for a SNP-led candidate (a top SNP peak of the GEA), in genes/unranked{lib.VSUF}/snp_<SYM>/ (KMATE_PANEL).

candidate_dossier.py resolves every lead in the NON-SNP allele store, so it cannot build a SNP lead; this builds the
same kind of folder from the same plotting tools, each told it is looking at a SNP:

  candidate.json        lead SNP (chrom, pos; ref/alt length 1), its row in af_store/index_snp (`store_row`, via the
                        class matrix: tile_cr50 SNP row i <-> snp_gen9.records.csv row i <-> `col`), the axes it clears
                        the SNP Bonferroni on (`axes`), the focal gene, and the best-LD SV from top_snp_by_axis.csv
  locus / locus_nocall / locus_zoom   plot_locus_combined.py, SNP lead, gene names, every significant SV highlighted
  grid / ribbon         plot_variant_garden_grid.py / _ribbon.py in SNP mode, founding-minor allele
  manhattan_axes        plot_axes_manhattan.py: SNPs above (lead circled), SVs mirrored below, one row per axis
  neighbour_expression  neighbour_expression_figure.py: SNP carriers vs non-carriers, every gene within 50 kb
  dapseq                dapseq_binding.py query (run separately: it appends to a shared summary table)
  snp_lead.txt          what the lead is and why it is here

The SNP's allele: tile_cr50 carries no ALT sequence; at a multiallelic position (2.14% of SNP positions) the row with
the smallest p on the lead axis is taken and `multiallelic` is flagged. Raw LFMM p throughout (lambda stated, never
applied).
Usage: python snp_dossier.py SYM            (SYM a key of LEADS)    env: kmate, compute node.
       python snp_dossier.py --check-leads   (LEADS vs the panel version's SNP scan -> results{lib.VSUF}/snp_dossier_leads_check.csv)
Under arch3v2 a full dossier also needs top_snp_sv_neighbours.py, plot_axes_manhattan.py, neighbour_expression_figure.py
ported (not yet): the run stops at the missing top_snp_by_axis table.
"""
import os, sys, json, subprocess
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
GEA = os.path.abspath(os.path.join(HERE, "..", ".."))
GENES = os.path.dirname(HERE); DISS = f"{GENES}/dissection"
sys.path.insert(0, HERE); sys.path.insert(0, GEA)
import lib                                                       # noqa: E402

PY = sys.executable
TILE = lib.GEA_TILE                                              # tile_cr50{lib.VSUF} (KMATE_PANEL)
RECS = f"{lib.GEA_CLASS_MATRICES}/snp_gen9.records.csv"
AXES = [f"bio{i}" for i in range(1, 20)] + ["pc1", "pc2", "pc3"]
NBR = f"{HERE}/neighbour_expression_figure.py"                   # NOT panel-aware yet (refuses under arch3v2)
OUTROOT = f"{GENES}/unranked{lib.VSUF}"
TOP_SNP = f"{lib.CONV_RESULTS}/top_snp_by_axis.csv"             # top_snp_sv_neighbours.py; NOT built for arch3v2 yet
# SYM: (focal gene AGI, chrom, approximate peak position) -- the peak is the strongest top_snp_by_axis.csv row within 100 kb.
# Hand-coded from the arch3 SNP scan. `python snp_dossier.py --check-leads` re-derives, from the panel version's tile, the
# strongest SNP within 100 kb of each approximate position and whether it still clears the SNP Bonferroni (flag, not fix).
LEADS = {
    "GORK": ("AT5G37500", "Chr5", 14_894_854), "NIP1-1": ("AT4G19030", "Chr4", 10_421_500),
    "CESA8": ("AT4G18780", "Chr4", 10_331_000), "GSH1": ("AT4G23100", "Chr4", 12_103_000),
    "TIFY5A": ("AT1G30135", "Chr1", 10_598_000), "MED10A": ("AT5G41910", "Chr5", 16_779_000),
    "MEA": ("AT1G02580", "Chr1", 550_000), "GA20OX1": ("AT4G25420", "Chr4", 12_994_000),
    "BLH8": ("AT2G27990", "Chr2", 11_921_000), "MADA2": ("AT5G01970", "Chr5", 373_000),
}


def resolve(sym):
    gene, ch, approx = LEADS[sym]
    if not os.path.exists(TOP_SNP):
        raise SystemExit(f"{TOP_SNP} missing: run top_snp_sv_neighbours.py for panel {lib.PANEL} first (not ported yet)")
    T = pd.read_csv(TOP_SNP)
    t = T[(T.chrom == ch) & ((T.pos - approx).abs() < 100_000)].copy()
    t["_d"] = (t.pos - approx).abs()
    t = t.sort_values(["_d", "snp_nlp"], ascending=[True, False])     # the peak NEAREST the gene's peak, not the strongest
    assert len(t), f"{sym}: no top_snp_by_axis.csv row near {ch}:{approx}"
    top = t.iloc[0]; pos = int(top.pos); lead_axis = top.axis
    R = pd.read_csv(RECS, usecols=["chrom", "pos", "col"])
    idx = np.flatnonzero((R.chrom.to_numpy() == ch) & (R.pos.to_numpy() == pos))
    assert len(idx), f"{sym}: {ch}:{pos} not in the SNP scan"
    P = {}
    for ax in AXES:
        d = pd.read_csv(f"{TILE}/lfmm_snp_gen9_{ax}.csv", usecols=["pos", "pval"])
        assert len(d) == len(R)
        P[ax] = (d.pval.to_numpy()[idx], 0.05 / len(d))
    k = int(np.argmin(P[lead_axis][0]))                         # multiallelic: the row strongest on the lead axis
    row = int(idx[k])
    nlp = {ax: float(-np.log10(P[ax][0][k])) for ax in AXES}
    sig = [ax for ax in AXES if P[ax][0][k] < P[ax][1]]
    G = lib.load_genes().drop_duplicates("gene").set_index("gene").loc[gene]
    c = dict(sym=sym, gene=gene, chrom=ch, pos=pos, ref_len=1, alt_len=1, size=0, vclass="snp",
             store_row=int(R.col.iloc[row]), scan_row=row, multiallelic=bool(len(idx) > 1), axis=lead_axis,
             axes=sorted(sig, key=lambda a: -nlp[a]) or [lead_axis], nlp_by_axis={a: round(v, 2) for a, v in nlp.items()},
             snp_bonferroni=bool(sig), gstart=int(G.start), gend=int(G.end), strand=G.strand,
             snp_in_gene=str(top.in_gene) if isinstance(top.in_gene, str) else "",
             snp_nearest_gene=str(top.nearest_gene), label=f"SNP {ch}:{pos:,}", label_short="SNP", scan="gea",
             found_by="GEA SNP scan (top_snp_by_axis.csv)", lead_source="snp_dossier.py",
             best_ld_sv={k_.replace("best_ld_sv_", ""): (None if pd.isna(v) else (v.item() if hasattr(v, "item") else v))
                         for k_, v in top.items() if k_.startswith("best_ld_sv_")})
    return c


def run(cmd):
    p = subprocess.run(cmd, capture_output=True, text=True)
    for line in (p.stdout + p.stderr).splitlines():
        if any(k in line for k in ("wrote", "figure", "Error", "Traceback", "GEA lead", "LD-confirm", "highlight")):
            print("   ", line.strip())
    if p.returncode:
        print(f"    !! exit {p.returncode}: {' '.join(cmd[:3])}"); print((p.stderr or "")[-1500:])
    return p.returncode


def link(src, dst):
    if os.path.exists(dst): os.remove(dst)
    os.link(src, dst)


def main(sym):
    c = resolve(sym)
    folder = f"{OUTROOT}/snp_{sym}"; os.makedirs(folder, exist_ok=True)
    json.dump(c, open(f"{folder}/candidate.json", "w"), indent=1)
    print(f"=== {sym} ({c['gene']}) {c['chrom']}:{c['pos']:,}  axes {c['axes']}  lead {c['axis']} "
          f"(-log10 p {c['nlp_by_axis'][c['axis']]})  store_row {c['store_row']}  multiallelic {c['multiallelic']}")
    base = dict(gene=c["gene"], sym=sym, chrom=c["chrom"], gstart=c["gstart"], gend=c["gend"], vpos=c["pos"],
                ref_len=1, alt_len=1, axis=c["axis"], highlight_sig_sv=True)
    for kind, extra in [("locus", dict(pad=8000, show_nocall=False)), ("locus_nocall", dict(pad=8000)),
                        ("locus_zoom", dict(pad=2500, compact=True, inset=False))]:
        suf = f"_snpdossier_{kind}"
        if run([PY, f"{DISS}/plot_locus_combined.py", json.dumps({**base, **extra, "suffix": suf})]) == 0:
            for e in ("png", "pdf"):
                link(f"{lib.DISSECTION_LOCI}/{sym}_combined{suf}.{e}", f"{folder}/{kind}.{e}")
    g = dict(chrom=c["chrom"], pos=c["pos"], ref_len=1, alt_len=1, snp=True, store_row=c["store_row"], minor=True,
             climate=c["axis"], sym=sym, label=f"SNP {c['chrom']}:{c['pos']:,}")
    run([PY, f"{DISS}/plot_variant_garden_grid.py", json.dumps({**g, "out": f"{folder}/grid"})])
    run([PY, f"{DISS}/plot_variant_garden_ribbon.py", json.dumps({**g, "bins": 5, "label": "SNP", "out": f"{folder}/ribbon"})])
    run([PY, f"{HERE}/plot_axes_manhattan.py", sym])
    run([PY, NBR, folder])
    sv = c["best_ld_sv"]
    with open(f"{folder}/snp_lead.txt", "w") as f:
        f.write(f"SNP-led candidate {sym} ({c['gene']}), built by genes/convergence/snp_dossier.py\n\n"
                f"lead SNP          {c['chrom']}:{c['pos']:,} (af_store/index_snp row {c['store_row']}"
                f"{'; multiallelic position, strongest row taken' if c['multiallelic'] else ''})\n"
                f"in gene           {c['snp_in_gene'] or '-'}\nnearest gene      {c['snp_nearest_gene']}\n"
                f"lead axis         {c['axis']} (-log10 p {c['nlp_by_axis'][c['axis']]})\n"
                f"SNP Bonferroni on {', '.join(c['axes']) if c['snp_bonferroni'] else 'none (below SNP Bonferroni)'}\n"
                f"best-LD SV +-20kb {sv.get('kind')} {sv.get('size')} bp at {sv.get('pos')}, r2 {sv.get('r2')}, "
                f"call rate {sv.get('call_rate')}, GEA {'tested (-log10 p ' + str(sv.get('gea_nlp')) + ')' if sv.get('tested') else 'UNTESTED: ' + str(sv.get('why_untested'))}\n"
                f"\nRaw LFMM p (lambda stated, never applied). Figures: locus*, grid, ribbon (founding-minor allele), "
                f"manhattan_axes, neighbour_expression, dapseq.\n")


def check_leads():
    """Each LEADS entry against the panel version's SNP scan: the strongest SNP within 100 kb of the approximate peak on
    any axis, its -log10 p, and the axes on which some SNP in that window clears the SNP Bonferroni (0.05 / rows)."""
    rows = {s: dict(sym=s, gene=g, chrom=c, approx=a) for s, (g, c, a) in LEADS.items()}
    for ax in AXES:
        d = pd.read_csv(f"{TILE}/lfmm_snp_gen9_{ax}.csv", usecols=["chrom", "pos", "pval"])
        thr = 0.05 / len(d)
        for s, (g, c, a) in LEADS.items():
            w = d[(d.chrom == c) & ((d.pos - a).abs() < 100_000)]
            if not len(w):
                continue
            i = w.pval.idxmin(); r = rows[s]; nlp = float(-np.log10(w.pval[i]))
            if nlp > r.get("best_nlp", -1):
                r.update(best_nlp=round(nlp, 2), best_axis=ax, best_pos=int(w.pos[i]), dist_kb=round((w.pos[i] - a) / 1e3, 1))
            if w.pval[i] < thr:
                r.setdefault("bonf_axes", []).append(ax)
    T = pd.DataFrame(rows.values())
    if "bonf_axes" not in T:
        T["bonf_axes"] = None
    T["bonf_axes"] = T.bonf_axes.apply(lambda x: ",".join(x) if isinstance(x, list) else "")
    T["still_bonferroni"] = T.bonf_axes != ""
    os.makedirs(lib.CONV_RESULTS, exist_ok=True)
    T.to_csv(f"{lib.CONV_RESULTS}/snp_dossier_leads_check.csv", index=False)
    print(f"panel {lib.PANEL}: LEADS vs {TILE}\n" + T.to_string(index=False))


if __name__ == "__main__":
    if sys.argv[1] == "--check-leads":
        check_leads()
    else:
        main(sys.argv[1])
