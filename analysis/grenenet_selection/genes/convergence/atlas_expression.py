#!/usr/bin/env python
"""Where, and under which stress, is a candidate gene expressed in Col-0? -- AtGenExpress (Affymetrix ATH1).

The carrier test (expr.png) uses 1001T rosettes under standard growth, so a gene that is silent there gives no
answer. This shows where the gene IS expressed and what switches it on:

  development  Schmid et al. 2005 (GEO GSE5629-5634): mean log2 signal per tissue / stage, Col-0 background only
  stress       Kilian et al. 2007 (GSE5621-5628: cold, osmotic, salt, drought, genotoxic, UV-B, wounding, heat),
               shoots and roots over a time course: log2 fold change against the time-matched control (GSE5620;
               nearest control time where the exact one is missing)

Values are the series-matrix signals (MAS5, scaled to target 100); a signal under ~100 is near ATH1 background, so
that line is drawn on the tissue panel. Probes come from GPL198's Platform_ORF; a probe annotated to several genes
("///") is used but flagged, because it cross-hybridises within a family (the CRK cluster). Genes with no ATH1 probe
are reported and skipped.

Usage: PY atlas_expression.py SYM|FOLDER [...]   -> <candidate folder>/atlas.{png,pdf,csv}; a summary per gene.
Data: data/atgenexpress/GSE56{20..34}_series_matrix.txt.gz, GPL198.annot.gz (GEO, downloaded 2026-10-12).
env: kmate. Compute node, ~2 min.
"""
import os, re, sys, gzip, json
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plot_theme as TH                                          # noqa: E402
from dapseq_binding import find_folder                           # noqa: E402

TH.apply()
PROJ = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
AGX = f"{PROJ}/data/atgenexpress"
STRESS = range(5620, 5629)          # 5620 = control
DEVEL = range(5629, 5635)
BACKGROUND = 100.0
TITLE_RE = re.compile(r"AtGen_6-\d+_(?P<trt>.+)-(?P<organ>Shoots|Roots)-(?P<time>[\d.]+)h_Rep(?P<rep>\d+)")


def read_series(n):
    """(sample annotation DataFrame, probe x sample signal DataFrame) of one GEO series matrix."""
    meta, rows, inside = {}, [], False
    with gzip.open(f"{AGX}/GSE{n}_series_matrix.txt.gz", "rt", encoding="latin-1") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"): inside = True; continue
            if line.startswith("!series_matrix_table_end"): break
            if inside: rows.append(line.rstrip("\n").split("\t")); continue
            if line.startswith("!Sample_"):
                k, *v = line.rstrip("\n").split("\t")
                v = [x.strip('"') for x in v]
                if k == "!Sample_characteristics_ch1":
                    for i, x in enumerate(v):
                        if x.startswith("Tissue:"): meta.setdefault("tissue", [""] * len(v))[i] = x[7:].strip()
                else:
                    meta.setdefault(k[8:], v)
    hdr = [x.strip('"') for x in rows[0]]
    X = pd.DataFrame([r[1:] for r in rows[1:]], index=[r[0].strip('"') for r in rows[1:]], columns=hdr[1:])
    X = X.apply(pd.to_numeric, errors="coerce")
    M = pd.DataFrame(meta)
    M.index = M["geo_accession"]
    return M, X


def probes():
    """gene (upper AGI) -> [(probe, n_genes_on_probe)]"""
    out = {}
    with gzip.open(f"{AGX}/GPL198.annot.gz", "rt", encoding="latin-1") as f:
        hdr = None
        for line in f:
            c = line.rstrip("\n").split("\t")
            if hdr is None:
                if c[0] == "ID": hdr = c; j = hdr.index("Platform_ORF")
                continue
            if len(c) <= j or not c[j]: continue
            genes = [g.strip().upper() for g in c[j].split("///") if re.fullmatch(r"AT[1-5CM]G\d{5}", g.strip().upper())]
            for g in genes: out.setdefault(g, []).append((c[0], len(genes)))
    return out


def load():
    dev_m, dev_x = [], []
    for n in DEVEL:
        M, X = read_series(n); dev_m.append(M); dev_x.append(X)
    st_m, st_x = [], []
    for n in STRESS:
        M, X = read_series(n); M["series"] = n; st_m.append(M); st_x.append(X)
    Dm, Dx = pd.concat(dev_m), pd.concat(dev_x, axis=1)
    Sm, Sx = pd.concat(st_m), pd.concat(st_x, axis=1)
    src = Dm["source_name_ch1"].fillna("")
    Dm = Dm[src.str.startswith(("Col", "gl1"))]          # Col-0 background only (gl1T is Col-0 gl1)
    p = Sm["title"].str.extract(TITLE_RE)
    Sm = pd.concat([Sm, p], axis=1).dropna(subset=["trt"])
    Sm["time"] = Sm["time"].astype(float)
    Sm["trt"] = Sm["trt"].str.replace(r"\(.*?\)", "", regex=True).str.replace("stress", "").str.strip()
    return Dm, Dx, Sm, Sx


def profile(probe, Dm, Dx, Sm, Sx):
    lg = lambda v: np.log2(np.clip(v, 1, None))
    d = pd.DataFrame({"tissue": Dm["tissue"].replace("", np.nan).fillna(Dm["title"]),
                      "v": lg(Dx.loc[probe, Dm.index].to_numpy(float))})
    tis = d.groupby("tissue", sort=False).v.mean()
    s = Sm.assign(v=lg(Sx.loc[probe, Sm.index].to_numpy(float)))
    g = s.groupby(["trt", "organ", "time"]).v.mean()
    ctl = g.loc["Control"]
    fc = []
    for (t, o, h), v in g.items():
        if t == "Control": continue
        ct = ctl.loc[o]
        ref = ct.loc[h] if h in ct.index else ct.iloc[int(np.argmin(np.abs(ct.index.to_numpy() - h)))]
        fc.append(dict(trt=t, organ=o, time=h, log2fc=v - ref, log2_signal=v))
    return tis, pd.DataFrame(fc)


def figure(sym, gene, probe, cross, tis, FC, out):
    stresses = sorted(FC.trt.unique())
    rows = [(t, o) for t in stresses for o in ("Shoots", "Roots")]
    times = sorted(FC.time.unique())
    H = np.full((len(rows), len(times)), np.nan)
    for _, r in FC.iterrows():
        H[rows.index((r.trt, r.organ)), times.index(r.time)] = r.log2fc
    fig = plt.figure(figsize=(12.5, max(6.0, 0.13 * len(tis) + 1.2)))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.25], height_ratios=[1, 0.25], wspace=0.55, hspace=0.25)
    a = fig.add_subplot(gs[:, 0])
    y = np.arange(len(tis))[::-1]
    a.barh(y, tis.to_numpy(), color=TH.ACCENT, alpha=0.75, height=0.75)
    a.axvline(np.log2(BACKGROUND), color=TH.MUTED, lw=1, ls="--")
    a.set_yticks(y); a.set_yticklabels(tis.index, fontsize=6)
    a.set_xlabel("log2 signal (ATH1, Col-0)")
    a.set_ylim(-0.8, len(tis) - 0.2)
    TH.grid_only(a, "x")
    TH.panel(a, "A", "development (Schmid 2005)", y=1.02)
    a.text(np.log2(BACKGROUND), len(tis) - 0.3, " near background", fontsize=6.5, color=TH.MUTED, va="bottom")
    b = fig.add_subplot(gs[0, 1])
    lim = max(1.0, np.nanmax(np.abs(H)) if np.isfinite(H).any() else 1.0)
    lim = min(lim, 4.0)
    im = b.imshow(H, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    b.set_yticks(range(len(rows))); b.set_yticklabels([f"{t} · {o.lower()}" for t, o in rows], fontsize=7.5)
    b.set_xticks(range(len(times))); b.set_xticklabels([f"{t:g} h" for t in times], fontsize=7.5)
    b.set_xlabel("time after onset of treatment")
    for i in range(len(rows)):
        for j in range(len(times)):
            if np.isfinite(H[i, j]) and abs(H[i, j]) >= 1:
                b.text(j, i, f"{H[i, j]:+.1f}", ha="center", va="center", fontsize=6,
                       color="white" if abs(H[i, j]) > 0.6 * lim else TH.LABEL)
    TH.panel(b, "B", "stress vs time-matched control (Kilian 2007)", y=1.06)
    cb = fig.colorbar(im, ax=b, fraction=0.035, pad=0.02)
    cb.set_label("log2 fold change", fontsize=8)
    c = fig.add_subplot(gs[1, 1]); c.axis("off")
    c.text(0, 0.8, f"{sym} ({gene}); ATH1 probe {probe}" + (f" -- also hybridises {cross - 1} other gene(s)" if cross > 1 else ""),
           fontsize=8, color=TH.LABEL, transform=c.transAxes)
    for ext in ("png", "pdf"):
        fig.savefig(f"{out}.{ext}", dpi=170, bbox_inches="tight")
    plt.close(fig)


def main(args):
    Dm, Dx, Sm, Sx = load()
    PR = probes()
    print(f"development: {len(Dm)} Col-0 arrays, {Dm['tissue'].nunique()} tissues; stress: {len(Sm)} arrays, "
          f"treatments {sorted(Sm.trt.unique())}\n")
    for arg in args:
        if os.path.isdir(arg):
            folder = os.path.abspath(arg); sym = os.path.basename(folder.rstrip("/")).split("_")[-1]
        else:
            folder, sym = find_folder(arg), arg
        gene = json.load(open(f"{folder}/candidate.json"))["gene"].upper()
        ps = [p for p in PR.get(gene, []) if p[0] in Dx.index and p[0] in Sx.index]
        if not ps:
            print(f"{sym} ({gene}): no ATH1 probe -- skipped"); continue
        probe, cross = sorted(ps, key=lambda p: p[1])[0]
        tis, FC = profile(probe, Dm, Dx, Sm, Sx)
        figure(sym, gene, probe, cross, tis, FC, f"{folder}/atlas")
        T = tis.rename("log2_signal").reset_index().assign(kind="tissue")
        F = FC.assign(kind="stress")
        pd.concat([T, F], ignore_index=True).assign(sym=sym, gene=gene, probe=probe, probe_n_genes=cross) \
            .to_csv(f"{folder}/atlas.csv", index=False)
        top = tis.sort_values(ascending=False)
        ros = tis[tis.index.str.contains("rosette|leaf|leaves", case=False)]
        up = FC.loc[FC.log2fc.idxmax()]; dn = FC.loc[FC.log2fc.idxmin()]
        print(f"{sym} ({gene}) probe {probe}{' [cross-hybridising: %d genes]' % cross if cross > 1 else ''}")
        print(f"  tissues above background: {(tis > np.log2(BACKGROUND)).sum()}/{len(tis)}; highest "
              + "; ".join(f"{k} {v:.1f}" for k, v in top.head(3).items())
              + f" | leaves/rosette max {ros.max():.1f}")
        print(f"  strongest induction: {up.trt} {up.organ.lower()} {up.time:g} h log2FC {up.log2fc:+.2f} | "
              f"strongest repression: {dn.trt} {dn.organ.lower()} {dn.time:g} h {dn.log2fc:+.2f}")
        for t in ("Cold", "Drought", "Osmotic", "Salt", "Heat"):
            s = FC[(FC.trt == t)]
            if len(s):
                print(f"    {t:8s} shoots max {s[s.organ == 'Shoots'].log2fc.max():+.2f} / roots max "
                      f"{s[s.organ == 'Roots'].log2fc.max():+.2f}")
        print(f"  wrote {folder}/atlas.{{png,pdf,csv}}")


if __name__ == "__main__":
    main(sys.argv[1:])
