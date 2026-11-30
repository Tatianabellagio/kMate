#!/usr/bin/env python
"""Build and execute the panel-composition notebook and its two paper figures (env `basic`, compute node, ~10 GB).

Descriptive distributions of the 231-founder panel (variant classes, SV size spectrum, allele-frequency spectrum,
missingness, per-founder carrier counts, genomic density). SNPs and short variants (<= 50 bp) are one unit per panel
record; SVs (> 50 bp) are Truvari events (project rule: SVs are analysed as events).

Inputs (panel version from lib, KMATE_PANEL = arch3 | arch3v2):
  lib.var_pa_prefix(chrom).{var_pa,var_called,meta}.npz      founder x record carrier / called matrices
  lib.SV_ADAPTIVE/arch3_event_map.npz                        SV record -> event (Truvari 0.95 / 0.95 / 500 bp)
  lib.SV_ADAPTIVE/sv_event_catalog.csv                       per event: position, kind, size (its first record),
                                                             carriers and called founders (asserted equal to the
                                                             union over members computed here)
  r3_persite_gwas/results/sv_snp_ld_v2/longread_founders_78.txt   the long-read cohort (also read by
                                                             _sv_origin_partition.py); shared by both panel versions
Outputs:
  notebooks/panel_description/panel_stats_{PANEL}.ipynb, working plots in notebooks/plots{VSUF}/
  paper figures panel_composition.{pdf,png} and panel_missing_genotypes.{pdf,png}: to paper_figures/panel_stats_arch3/
  for the panel the paper shows (PAPER_PANEL), otherwise to notebooks/plots{VSUF}/paper_figures/panel_stats_arch3/, so a
  run on another panel never overwrites the paper's files (the same rule as _build_insertion_cargo_rm_nb.py).

  KMATE_PANEL=arch3v2 /global/home/users/tbellg/miniforge3/envs/basic/bin/python qc/_build_panel_stats_nb.py
  (or sbatch qc/_build_panel_stats_nb.sbatch, which passes KMATE_PANEL through)
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import nbformat as nbf
from nbconvert.preprocessors import ExecutePreprocessor
import lib

PAPER_PANEL = "arch3v2"          # the panel version the paper's figures show
lib.check_version_dir(lib.SV_ADAPTIVE, "SV layer dir")
NBDIR = f"{lib.GEA}/notebooks/panel_description"
OUT = f"{NBDIR}/panel_stats_{lib.PANEL}.ipynb"
PATHS = dict(G=lib.GEA, SA=lib.SV_ADAPTIVE, PLOTDIR=f"{lib.GEA}/notebooks/plots{lib.VSUF}",
             LONGREAD=f"{lib.GEA}/r3_persite_gwas/results/sv_snp_ld_v2/longread_founders_78.txt",
             FIG_DIR="panel_stats_arch3" if lib.PANEL == PAPER_PANEL else f"../plots{lib.VSUF}/paper_figures/panel_stats_arch3",
             VAR_PA={f"Chr{c}": lib.var_pa_prefix(f"Chr{c}") for c in range(1, 6)})

md_intro = f"""# Panel composition — {lib.PANEL} (231 founders)

Descriptive distributions of the panel: variant classes
(SNP / indel / SV), SV size spectrum, allele-frequency spectrum, missingness,
per-founder carrier counts (cactus long-read vs PanGenie short-read cohorts),
and genomic density. All numbers computed directly from
`panel/{lib.PANEL}/chr{{1..5}}/var_pa_231_{lib.PANEL}_chr{{1..5}}.{{var_pa,var_called,meta}}.npz`, with SVs
collapsed into Truvari events (`{os.path.relpath(lib.SV_ADAPTIVE, lib.GEA)}/arch3_event_map.npz`, 0.95 / 0.95 / 500 bp; see
`truvari_event_collapse_sensitivity{lib.VSUF}.ipynb`); an event's position, kind and size are those of the event
catalogue (`sv_event_catalog.csv`: its first record). SNPs and short variants stay one unit per record.

`analysis/panel_qc/panel_stats/PANEL_STATS.md` (`scripts/panel_stats_for_paper.py`, June 2026, arch3)
counts SV *alleles*, not events, and hard-codes the cohort split: its SV numbers
(count, INS/DEL, size spectrum, singletons, missingness) do not apply to the event units used here.

**Cohorts.** 78 founders are genotyped from their cactus long-read assemblies and 153 by PanGenie
from short reads (`panel/arch3/README.md`, A2/A3; arch3v2 keeps arch3's two sides). Two founders with a cactus assembly (5772, 9947)
are on the PanGenie side of the panel, so `cactus_80_ecotypes.txt` is NOT the long-read cohort;
the cohort is `longread_founders_78.txt` (the samples of the cactus-side VCF).

**Supersedes** `preprocess_qc/notebooks/production_vcf_stats.ipynb`, which
answered this on the previous `founders_231_chr.vcf.gz` panel and is now
archived (`archive/preprocess_qc/`).

SV cutoff: length change `|alt_len - ref_len| > 50bp` (matches PANEL_STATS and
`build_sv_snp_ld.py`).
"""

code_load = r"""
import os, sys
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import scipy.sparse as sp

# panel-version paths, written in by the builder from lib (KMATE_PANEL)
__PATHS__
CHROMS = [1, 2, 3, 4, 5]
NF = 231
os.makedirs(PLOTDIR, exist_ok=True)
sys.path.insert(0, f"{G}/genes/convergence"); sys.path.insert(0, f"{G}/notebooks")     # plot_theme, paper_style

CLASS_ORDER = ["SNP", "indel", "SV"]
KIND_ORDER = ["INS", "DEL", "MNP"]
# One coherent palette for the whole notebook: every semantic entity (class,
# cohort, indel/SV direction) gets its own fixed, non-overlapping color, used
# identically in every chart it appears in.
_pal = sns.color_palette("deep", 10)
CLASS_COLOR = {"SNP": _pal[0], "indel": _pal[2], "SV": _pal[3]}         # blue, green, red
# Cohort naming: "long-read" (cactus assemblies) vs "short-read" (PanGenie-genotyped)
# -- names the sequencing/assembly method, which is what actually drives the
# differences seen below, rather than the tool names.
COL_LONGREAD, COL_SHORTREAD = _pal[1], _pal[4]                          # orange, purple
KIND_COLOR = {"INS": _pal[9], "DEL": _pal[5], "MNP": _pal[6]}           # cyan, brown, pink

# long-read cohort = the 78 founders genotyped on the cactus side of the panel (longread_founders_78.txt, the samples
# of the cactus-side VCF). NOT cactus_80_ecotypes.txt: 5772 and 9947 have assemblies but are PanGenie-genotyped.
longread_set = set(l.strip() for l in open(LONGREAD) if l.strip())
assert len(longread_set) == 78

# ---- UNIT DEFINITION (project rule: SVs are analysed as EVENTS, not alleles) ----
# SNPs and short indels (<= 50 bp): one unit per panel record. SVs (> 50 bp): one unit per Truvari EVENT
# (`arch3_event_map.npz`, collapse defaults 0.95 / 0.95 / 500 bp, within a pangenome bubble and type). A founder
# CARRIES an event if it carries any member allele and is CALLED if called at any member (union rule of
# r1_sv_negative_selection/_build_event_units.py and _sv_event_catalog.py). Event position / size / direction are read
# from the event catalogue (its first record, key `{chrom}|{record}`), not re-derived here.
EM = np.load(f"{SA}/arch3_event_map.npz")
CAT = pd.read_csv(f"{SA}/sv_event_catalog.csv", usecols=["key", "pos", "kind", "size_bp", "n_carriers", "n_called"]).set_index("key")

def restrict(z, cols, N):
    # CSR (founders x records) npz -> founders x len(cols) CSR keeping only `cols` (all values 1)
    remap = np.full(N, -1, np.int64); remap[cols] = np.arange(cols.size)
    ip, ix = z["indptr"], z["indices"]
    rows = np.repeat(np.arange(NF), np.diff(ip))
    keep = remap[ix] >= 0
    return sp.csr_matrix((np.ones(int(keep.sum()), np.int32), (rows[keep], remap[ix[keep]])), shape=(NF, cols.size))

rec_chrom, rec_pos, rec_cls, rec_kind, rec_svsize, rec_ac, rec_an = [], [], [], [], [], [], []
rec_miss_lr, rec_miss_sr = [], []           # per-UNIT missing count, long-read / short-read side
n_alt_tot = np.zeros(NF, dtype=np.int64)         # per-founder ALT-carrier UNIT count (all classes)
n_called_tot = np.zeros(NF, dtype=np.int64)      # per-founder called UNIT count
n_snp_alt_tot = np.zeros(NF, dtype=np.int64)     # per-founder SNP-only ALT-carrier count
n_indel_alt_tot = np.zeros(NF, dtype=np.int64)   # per-founder indel-only ALT-carrier count
n_sv_alt_tot = np.zeros(NF, dtype=np.int64)      # per-founder SV-EVENT carrier count
n_alt_mac2 = np.zeros(NF, dtype=np.int64)        # same 4, restricted to MAC>=2 units
n_snp_alt_mac2 = np.zeros(NF, dtype=np.int64)
n_indel_alt_mac2 = np.zeros(NF, dtype=np.int64)
n_sv_alt_mac2 = np.zeros(NF, dtype=np.int64)
founders = None
is_longread = None      # bool array, founder order, set once founders is known
N_LR = N_SR = None
N_total = 0             # number of UNITS (SNP + indel records + SV events)
N_sv_records = 0        # for reference: SV records collapsed into the events

for c in CHROMS:
    cl, Cl = f"chr{c}", f"Chr{c}"
    m = np.load(f"{VAR_PA[Cl]}.meta.npz", allow_pickle=True)
    pos = m["pos"]; rl = m["ref_len"].astype(np.int64); al = m["alt_len"].astype(np.int64)
    if founders is None:
        founders = [str(x) for x in m["founders"]]
        is_longread = np.array([f in longread_set for f in founders])
        N_LR, N_SR = int(is_longread.sum()), int((~is_longread).sum())
        assert N_LR == 78 and N_SR == 153, (N_LR, N_SR)
    N = len(pos)
    ldiff = np.abs(al - rl)
    snp = (rl == 1) & (al == 1)
    sv  = ldiff > 50
    indel = (~snp) & (~sv)
    cls = np.where(snp, "SNP", np.where(sv, "SV", "indel"))
    ins  = al > rl
    dele = rl > al
    mnp  = (rl == al) & (rl > 1)
    kind = np.where(snp, "SNP", np.where(ins, "INS", np.where(dele, "DEL", "MNP")))
    keepr = ~sv                                  # SNP / indel records stay one unit per record

    zp = np.load(f"{VAR_PA[Cl]}.var_pa.npz", allow_pickle=False)
    zc = np.load(f"{VAR_PA[Cl]}.var_called.npz", allow_pickle=False)
    ac = np.bincount(zp["indices"], minlength=N).astype(np.int32)
    an = np.bincount(zc["indices"], minlength=N).astype(np.int32)
    mac_keep = np.minimum(ac, an - ac) >= 2   # per-record MAC>=2 mask (SNP / indel records)

    # ---- SV events: union over member alleles
    cols = EM[f"{Cl}_rec"]; evid = EM[f"{Cl}_bubble"]
    assert np.array_equal(np.sort(cols), np.where(sv)[0]), "event-map records must be the >50bp records"
    n_ev = int(evid.max()) + 1
    Mm = sp.csr_matrix((np.ones(evid.size, np.int32), (np.arange(evid.size), evid)), shape=(evid.size, n_ev))
    EvP = ((restrict(zp, cols, N) @ Mm) > 0).tocsr()          # founders x events: carries any member
    EvC = ((restrict(zc, cols, N) @ Mm) > 0).tocsr()          # founders x events: called at any member
    ev_ac = np.asarray(EvP.sum(0)).ravel(); ev_an = np.asarray(EvC.sum(0)).ravel()
    ev_mac2 = np.minimum(ev_ac, ev_an - ev_ac) >= 2
    first = np.full(n_ev, cols.size); np.minimum.at(first, evid, np.arange(cols.size))   # the catalogue's key record
    cat = CAT.reindex([f"{Cl}|{r}" for r in cols[first]])
    assert cat.n_carriers.notna().all() and np.array_equal(cat.n_carriers, ev_ac) and np.array_equal(cat.n_called, ev_an), \
        f"{Cl}: events differ from sv_event_catalog.csv"
    ev_pos = cat.pos.to_numpy(np.int64); ev_size = cat.size_bp.to_numpy(np.int64); ev_kind = cat.kind.str.upper().to_numpy()
    ev_row_alt = np.asarray(EvP.sum(1)).ravel(); ev_row_called = np.asarray(EvC.sum(1)).ravel()
    ev_row_alt_mac2 = np.asarray(EvP[:, np.where(ev_mac2)[0]].sum(1)).ravel()

    # ---- per-founder tallies (non-SV records + events)
    ip_p = zp["indptr"]; row_nnz_p = ip_p[1:] - ip_p[:-1]
    ip_c = zc["indptr"]; row_nnz_c = ip_c[1:] - ip_c[:-1]
    row = np.repeat(np.arange(NF), row_nnz_p)
    idx = zp["indices"]
    snp_col, indel_col, nonsv_col = snp[idx], indel[idx], keepr[idx]
    mac2_col = mac_keep[idx]
    n_alt_tot        += np.bincount(row[nonsv_col], minlength=NF) + ev_row_alt
    n_snp_alt_tot    += np.bincount(row[snp_col], minlength=NF)
    n_indel_alt_tot  += np.bincount(row[indel_col], minlength=NF)
    n_sv_alt_tot     += ev_row_alt
    n_alt_mac2       += np.bincount(row[mac2_col & nonsv_col], minlength=NF) + ev_row_alt_mac2
    n_snp_alt_mac2   += np.bincount(row[snp_col & mac2_col], minlength=NF)
    n_indel_alt_mac2 += np.bincount(row[indel_col & mac2_col], minlength=NF)
    n_sv_alt_mac2    += ev_row_alt_mac2

    row_c = np.repeat(np.arange(NF), row_nnz_c)
    idx_c = zc["indices"]
    n_called_tot += np.bincount(row_c[keepr[idx_c]], minlength=NF) + ev_row_called
    # per-unit called count, split by cohort -- which side (long-read vs short-read) drives missingness
    lr_row_c = is_longread[row_c]
    n_called_lr = np.bincount(idx_c[lr_row_c], minlength=N)[keepr]
    n_called_sr = np.bincount(idx_c[~lr_row_c], minlength=N)[keepr]
    ev_called_lr = np.asarray(EvC[np.where(is_longread)[0], :].sum(0)).ravel()
    ev_called_sr = np.asarray(EvC[np.where(~is_longread)[0], :].sum(0)).ravel()
    rec_miss_lr.append(np.concatenate([N_LR - n_called_lr, N_LR - ev_called_lr]))
    rec_miss_sr.append(np.concatenate([N_SR - n_called_sr, N_SR - ev_called_sr]))

    nU = int(keepr.sum()) + n_ev
    rec_chrom.append(np.full(nU, Cl))
    rec_pos.append(np.concatenate([pos[keepr], ev_pos]))
    rec_cls.append(np.concatenate([cls[keepr], np.full(n_ev, "SV")]))
    rec_kind.append(np.concatenate([kind[keepr], ev_kind]))
    rec_svsize.append(np.concatenate([np.zeros(int(keepr.sum()), np.int64), ev_size]))
    rec_ac.append(np.concatenate([ac[keepr], ev_ac])); rec_an.append(np.concatenate([an[keepr], ev_an]))
    N_total += nU; N_sv_records += cols.size
    print(f"  {Cl}: {int(keepr.sum()):,} SNP/indel records + {n_ev:,} SV events (from {cols.size:,} SV records)")

rec = pd.DataFrame({
    "chrom": np.concatenate(rec_chrom), "pos": np.concatenate(rec_pos),
    "cls": np.concatenate(rec_cls), "kind": np.concatenate(rec_kind),
    "sv_size": np.concatenate(rec_svsize),
    "ac": np.concatenate(rec_ac), "an": np.concatenate(rec_an),
    "n_miss_lr": np.concatenate(rec_miss_lr), "n_miss_sr": np.concatenate(rec_miss_sr),
})
rec["maf"] = np.where(rec.an > 0, np.minimum(rec.ac, rec.an - rec.ac) / rec.an.replace(0, 1), np.nan)

cohort = np.array(["long-read" if lr else "short-read" for lr in is_longread])
founder = pd.DataFrame({
    "founder": founders, "cohort": cohort,
    "n_alt": n_alt_tot, "n_called": n_called_tot, "n_missing": N_total - n_called_tot,
    "n_snp_alt": n_snp_alt_tot, "n_indel_alt": n_indel_alt_tot, "n_sv_alt": n_sv_alt_tot,
    "n_alt_mac2": n_alt_mac2, "n_snp_alt_mac2": n_snp_alt_mac2,
    "n_indel_alt_mac2": n_indel_alt_mac2, "n_sv_alt_mac2": n_sv_alt_mac2,
})

print(f"\n{N_total:,} units genome-wide ({N_sv_records:,} SV records collapsed into events), {len(founder):,} founders "
      f"({N_LR} long-read + {N_SR} short-read)")
print(rec.cls.value_counts().rename("n"))
"""

code_paper = r"""
# Paper figures (style and rules: paper_style.py, paper_figures/CONVENTIONS.md), written to FIG_DIR: paper_figures/panel_stats_arch3/
# for the panel the paper shows, notebooks/plots/panel_stats_arch3/ otherwise.
import paper_style as PS
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

# palette of the SV burden / cargo notebooks: insertions forest green, deletions orange, SNPs grey
PC = {"INS": "#4E6B3A", "DEL": "#F07A2E", "MNP": "0.6", "SNP": "0.2", "indel": "0.62", "SV": "#3F9B49"}
PCOH = {"long-read": "#2F6B8F", "short-read": "#B07A2A"}
CLS_LAB = {"SNP": "SNPs", "indel": "short variants\n(50 bp or less)", "SV": "SV events\n(> 50 bp)"}
mac_all = np.minimum(rec.ac, rec.an - rec.ac)

def ygrid(ax):
    # horizontal grid only, at the thin line width (TH.grid_only draws 0.7 pt)
    ax.grid(False); ax.grid(True, axis="y", linewidth=PS.THIN); ax.set_axisbelow(True)

def thin_minor(*axes):
    # minor ticks of log axes at the thin width too (matplotlib default 0.6 pt)
    for ax in axes: ax.tick_params(which="minor", width=PS.THIN)
"""

code_paper_fig1 = r"""
# Figure: panel composition. A: units per class, singletons (light) on top of MAC 2 or more (dark).
# B: insertion / deletion / substitution split. C: SV event size, insertions vs deletions.
with PS.style():
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(PS.FULL_W, 2.4), gridspec_kw=dict(width_ratios=[1, 1.15, 1.4], wspace=0.45))
    x = np.arange(len(CLASS_ORDER))
    n_all = np.array([(rec.cls == k).sum() for k in CLASS_ORDER])
    n_m2 = np.array([((rec.cls == k) & (mac_all >= 2)).sum() for k in CLASS_ORDER])
    a.bar(x, n_all, 0.65, color="0.78", linewidth=0)
    a.bar(x, n_m2, 0.65, color="0.3", linewidth=0)
    a.set_yscale("log"); a.set_ylim(10 ** np.floor(np.log10(n_m2.min())), 10 ** (np.ceil(np.log10(n_all.max())) + 1)); ygrid(a)
    a.set_xticks(x); a.set_xticklabels(["SNPs", "short\nvariants", "SV\nevents"]); a.set_ylabel("Variants")
    a.legend(handles=[Patch(color="0.78", label="MAC 1 or less"), Patch(color="0.3", label="MAC 2 or more")],
             loc="upper right")   # MAC 0: SV events whose every called founder carries a member allele

    groups = [("indel", ["INS", "DEL", "MNP"]), ("SV", ["INS", "DEL"])]
    n_kind = {(cl, k): int(((rec.cls == cl) & (rec.kind == k)).sum()) for cl, kinds in groups for k in kinds}
    w = 0.26; xt = []
    for gi, (cl, kinds) in enumerate(groups):
        offs = (np.arange(len(kinds)) - (len(kinds) - 1) / 2) * w
        for k, o in zip(kinds, offs):
            b.bar(gi + o, n_kind[(cl, k)], w * 0.92, color=PC[k], linewidth=0)
        xt.append(gi)
    b.set_yscale("log"); ygrid(b)
    b.set_xticks(xt); b.set_xticklabels([CLS_LAB["indel"], CLS_LAB["SV"]]); b.set_ylabel("Variants")
    b.legend(handles=[Patch(color=PC["INS"], label="insertions"), Patch(color=PC["DEL"], label="deletions"),
                      Patch(color=PC["MNP"], label="multi-base substitutions")], loc="upper right", bbox_to_anchor=(1.05, 1.0))
    b.set_ylim(top=b.get_ylim()[1] * 4)   # headroom so the legend clears the bars

    sv = rec[rec.cls == "SV"]
    bins = np.logspace(np.log10(50), np.log10(sv.sv_size.max()), 45)
    for k, lab in (("INS", "insertions"), ("DEL", "deletions")):
        v = sv.loc[sv.kind == k, "sv_size"]
        c.hist(v, bins=bins, histtype="stepfilled", color=PC[k], alpha=0.35, linewidth=0)
        c.hist(v, bins=bins, histtype="step", color=PC[k], linewidth=PS.LW, label=lab)
    c.set_xscale("log"); c.set_xlabel("SV length (bp)"); c.set_ylabel("SV events")
    c.legend(loc="upper right")
    for ax, l in zip((a, b, c), "ABC"): PS.panel(ax, l)
    thin_minor(a, b, c)
    PS.save(fig, FIG_DIR, "panel_composition"); plt.show()
# the numbers drawn
print("A: variants per class (all / MAC 2 or more / MAC 0):", {k: (int(n), int(m), int(((rec.cls == k) & (mac_all == 0)).sum()))
                                                               for k, n, m in zip(CLASS_ORDER, n_all, n_m2)})
print("B: short variants and SV events by kind:", n_kind)
print("C: SV event length (bp), median / largest:",
      {k: (int(sv.loc[sv.kind == k, "sv_size"].median()), int(sv.loc[sv.kind == k, "sv_size"].max())) for k in ("INS", "DEL")},
      "| all", int(sv.sv_size.median()))
"""

code_paper_fig2 = r"""
# Figure: missing genotypes. A: per-variant call rate by class; grey lines = the 90% and 50% call-rate floors.
# B: per-founder missing genotypes, long-read vs short-read cohort.
with PS.style():
    fig, (a, b) = plt.subplots(1, 2, figsize=(PS.FULL_W, 2.5), gridspec_kw=dict(wspace=0.3))
    edges = np.arange(0, NF + 7, 7) / NF * 100
    LSTY = {"SNP": dict(color=PC["SNP"], ls="-", lw=PS.LW), "indel": dict(color=PC["indel"], ls=(0, (3, 1.5)), lw=PS.LW),
            "SV": dict(color=PC["SV"], ls="-", lw=PS.LW)}
    LEG = {"SNP": "SNPs", "indel": "short variants", "SV": "SV events"}   # size classes are defined in panel_composition
    hmin = 1.0
    for k in CLASS_ORDER:
        v = 100 * rec.loc[rec.cls == k, "an"] / NF
        h, _, _ = a.hist(v, bins=edges, weights=np.full(len(v), 1 / len(v)), histtype="step", label=LEG[k], **LSTY[k])
        hmin = min(hmin, h[h > 0].min())
    for t in (50, 90):
        a.axvline(t, color="0.55", lw=PS.REF_LW, ls=(0, (4, 2)))
        a.annotate(f"{t}% call rate", (t, 0.98), xycoords=("data", "axes fraction"), xytext=(2 if t == 50 else -2, 0),
                   textcoords="offset points", rotation=90, ha="left" if t == 50 else "right", va="top",
                   fontsize=PS.LEGEND, color="0.45")
    a.set_yscale("log"); a.set_xlim(0, 100); a.set_xticks([0, 25, 50, 75, 90, 100])
    dec = 10.0 ** np.arange(np.floor(np.log10(hmin)), 1)          # fractions: ticks up to 1 only
    a.set_yticks(dec); a.set_yticks([m * d for d in dec[:-1] for m in range(2, 10)], minor=True)
    a.set_ylim(dec[0], 100)                                         # headroom: the call-rate labels clear the data
    a.set_xlabel("Founders called per variant (%)"); a.set_ylabel("Fraction of variants")
    a.legend(loc="upper left", handlelength=1.6, handles=[Line2D([], [], label=LEG[k], **LSTY[k]) for k in CLASS_ORDER])
    miss = 100 * founder.n_missing / N_total
    fb = np.arange(0, np.ceil(miss.max()) + 1, 1.0)
    for coh, lab in (("long-read", "long-read assembly"), ("short-read", "short-read genotyping")):
        m = founder.cohort == coh
        b.hist(miss[m], bins=fb, color=PCOH[coh], alpha=0.85, edgecolor="white", linewidth=PS.THIN,
               label=f"{lab} (n = {int(m.sum())})")
    ygrid(b)
    b.set_ylim(0, b.get_ylim()[1] * 1.2)   # headroom so the legend clears the bars
    b.set_xlabel("Missing genotypes per founder (%)"); b.set_ylabel("Founders"); b.legend(loc="upper right")
    PS.panel(a, "A"); PS.panel(b, "B"); thin_minor(a)
    PS.save(fig, FIG_DIR, "panel_missing_genotypes"); plt.show()
# the numbers drawn
cr = 100 * rec.an / NF
print("A: share of variants called in 90% or more / 50% or more of founders, and median founders called:")
for k in CLASS_ORDER:
    v = cr[rec.cls == k]
    print(f"  {k}: {100*(v >= 90).mean():.1f}% / {100*(v >= 50).mean():.1f}% ; median {int(rec.an[rec.cls == k].median())} of {NF}")
print(f"B: missing genotypes per founder (%), all units = {N_total:,}:")
for coh in ("long-read", "short-read"):
    v = miss[founder.cohort == coh]
    print(f"  {coh} (n = {v.size}): median {v.median():.2f}, range {v.min():.2f}-{v.max():.2f}")
"""

code_composition = r"""
# 1. Variant class composition (SNP / indel / SV), genome-wide + per chromosome
counts = rec.cls.value_counts().reindex(CLASS_ORDER)
print("genome-wide:", dict(counts))
print(f"SV: {N_sv_records:,} records -> {int(counts['SV']):,} events")

fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))

ax = axes[0]
comp_df = counts.rename_axis("cls").reset_index(name="n")
sns.barplot(data=comp_df, x="cls", y="n", hue="cls", order=CLASS_ORDER,
            palette=CLASS_COLOR, legend=False, ax=ax)
ax.set_yscale("log"); ax.set_ylabel("# units (log)"); ax.set_xlabel("")
ax.set_ylim(top=counts.values.max() * 6)   # headroom so the top label clears the frame
mac2_counts = {c: int((np.minimum(rec.loc[rec.cls == c, "ac"], rec.loc[rec.cls == c, "an"] - rec.loc[rec.cls == c, "ac"]) >= 2).sum())
               for c in CLASS_ORDER}
for i, cl_ in enumerate(CLASS_ORDER):
    n = counts[cl_]
    ax.annotate(f"{n:,}\n({100*n/N_total:.1f}%)\nMAC≥2: {mac2_counts[cl_]:,}",
                (i, n), ha="center", va="bottom", fontsize=8.5)

ax = axes[1]
pc = rec.groupby(["chrom", "cls"]).size().rename("n").reset_index()
pc["chrom"] = pd.Categorical(pc["chrom"], [f"Chr{c}" for c in CHROMS], ordered=True)
sns.barplot(data=pc, x="chrom", y="n", hue="cls", hue_order=CLASS_ORDER, palette=CLASS_COLOR, ax=ax)
ax.set_ylabel("# units"); ax.set_xlabel("")
ax.legend(frameon=False, title=None, loc="upper right")

plt.tight_layout()
fig.savefig(f"{PLOTDIR}/01_variant_class_composition.png", dpi=150, bbox_inches="tight")
plt.show()
"""

code_insdel = r"""
# 2. Insertion vs deletion, indels and SVs (SNPs have no direction, excluded).
# Same style as §1: genome-wide summary + per-chromosome breakdown.
kind_counts = rec[rec.cls.isin(["indel", "SV"])].groupby(["cls", "kind"]).size()
kind_counts = kind_counts.reindex(
    pd.MultiIndex.from_product([["indel", "SV"], KIND_ORDER], names=["cls", "kind"]), fill_value=0)
print(kind_counts.rename("n"))
print("(indel INS/DEL/MNP are records; SV INS/DEL are events)")

fig, axes = plt.subplots(1, 3, figsize=(18, 4.8))

ax = axes[0]
kd_df = kind_counts.rename("n").reset_index()
sns.barplot(data=kd_df, x="cls", y="n", hue="kind", order=["indel", "SV"],
            hue_order=KIND_ORDER, palette=KIND_COLOR, ax=ax)
ax.set_yscale("log"); ax.set_xlabel(""); ax.set_ylabel("# units (log)")
ax.legend(frameon=False, title=None)
for container, k in zip(ax.containers, KIND_ORDER):
    for bar, cl_ in zip(container, ["indel", "SV"]):
        n = int(kind_counts[(cl_, k)])
        ax.annotate(f"{n:,}", (bar.get_x() + bar.get_width()/2, bar.get_height()),
                    ha="center", va="bottom", fontsize=8)

for ax, cl_ in zip(axes[1:], ["indel", "SV"]):
    pc = rec[rec.cls == cl_].groupby(["chrom", "kind"]).size().rename("n").reset_index()
    pc["chrom"] = pd.Categorical(pc["chrom"], [f"Chr{c}" for c in CHROMS], ordered=True)
    sns.barplot(data=pc, x="chrom", y="n", hue="kind", hue_order=KIND_ORDER, palette=KIND_COLOR, ax=ax)
    ax.set_ylabel("# units"); ax.set_xlabel("")
    ax.annotate(cl_, xy=(0.03, 0.95), xycoords="axes fraction", ha="left", va="top", fontweight="bold")
    ax.legend(frameon=False, title=None, fontsize=8)
plt.tight_layout()
fig.savefig(f"{PLOTDIR}/02_insertion_deletion.png", dpi=150, bbox_inches="tight")
plt.show()
"""

code_svsize = r"""
# 3. SV size spectrum (length change, bp) -- continuous distribution only;
# the binned bar version was redundant with this.
sv = rec[rec.cls == "SV"]
bin_edges = [50, 100, 1000, 10000, sv.sv_size.max() + 1]
bin_labels = ["50-100bp", "100bp-1kb", "1kb-10kb", ">10kb"]
sv_binned = pd.cut(sv.sv_size, bins=bin_edges, labels=bin_labels, right=True, include_lowest=True)
sv_counts = sv_binned.value_counts().reindex(bin_labels)
print(sv_counts.rename("n"))
print(f"largest SV: {int(sv.sv_size.max()):,} bp")

fig, ax = plt.subplots(figsize=(8, 4.8))
log_bins = np.logspace(np.log10(sv.sv_size.min()), np.log10(sv.sv_size.max()), 50)
sns.histplot(sv.sv_size, bins=log_bins, color=CLASS_COLOR["SV"], ax=ax)
ax.set_xscale("log")
ticks = [t for t in [50, 100, 200, 500, 1000, 2000, 5000, 10000, 30000, 100000, 300000]
         if sv.sv_size.min() <= t <= sv.sv_size.max() * 1.1]
ax.set_xticks(ticks); ax.set_xticklabels([f"{t:,}" for t in ticks], rotation=45, ha="right")
ax.xaxis.set_minor_formatter(plt.NullFormatter())
ax.set_xlabel("SV event length change (bp)"); ax.set_ylabel("# SV events")
plt.tight_layout()
fig.savefig(f"{PLOTDIR}/03_sv_size_spectrum.png", dpi=150, bbox_inches="tight")
plt.show()
"""

code_af = r"""
# 4. Allele-frequency / MAC spectrum, by class
# Small multiples stacked vertically (one row per class, shared x-axis) --
# overlaid on one axes was too hard to read given how differently-shaped
# the classes are.
fig, axes = plt.subplots(3, 1, figsize=(8, 9), sharex=True)
bins = np.linspace(0, 0.5, 51)
for ax, c in zip(axes, CLASS_ORDER):
    sns.histplot(rec.loc[rec.cls == c, "maf"].dropna(), bins=bins, color=CLASS_COLOR[c],
                 stat="density", ax=ax)
    ax.set_ylabel("density")
    ax.annotate(c, xy=(0.97, 0.92), xycoords="axes fraction", ha="right", va="top", fontweight="bold")
    ax.grid(axis="x", visible=False)
axes[-1].set_xlabel("MAF (among called founders)")
plt.tight_layout()
fig.savefig(f"{PLOTDIR}/04a_maf_spectrum.png", dpi=150, bbox_inches="tight")
plt.show()

# MAC survival: panel records are segregating by construction (0<AC<AN), so MAC>=1 is 100% for SNPs and short
# variants; a few SV events have MAC 0 (every called founder carries some member allele). Start at MAC>=2 instead. Singleton (MAC=1) share is the informative "floor" number.
print("singletons (MAC=1) -- dropped by even the lightest MAC>=2 filter:")
for c in CLASS_ORDER:
    sub = rec[rec.cls == c]
    mac = np.minimum(sub.ac, sub.an - sub.ac)
    n_single = int((mac == 1).sum())
    print(f"  {c}: {n_single:,} / {len(sub):,} ({100*n_single/len(sub):.1f}%)")

thresholds_mac = [2, 5, 10, 20]
rows = []
for c in CLASS_ORDER:
    sub = rec[rec.cls == c]
    mac = np.minimum(sub.ac, sub.an - sub.ac)
    for t in thresholds_mac:
        rows.append({"class": c, "MAC>=": t, "pct": 100*(mac >= t).mean()})
mac_df = pd.DataFrame(rows)
print(mac_df.pivot(index="class", columns="MAC>=", values="pct").reindex(CLASS_ORDER).round(1))

# Grouped by MAC threshold (the 3 main x-categories), SNP/indel/SV side by side within each.
fig, ax = plt.subplots(figsize=(9, 4.8))
mac_df["MAC_label"] = mac_df["MAC>="].map(lambda t: f"MAC≥{t}")
mac_order = [f"MAC≥{t}" for t in thresholds_mac]
sns.barplot(data=mac_df, x="MAC_label", y="pct", hue="class", order=mac_order,
            hue_order=CLASS_ORDER, palette=CLASS_COLOR, ax=ax)
ax.set_xlabel(""); ax.set_ylabel("% units kept"); ax.set_ylim(0, 108)
ax.legend(frameon=False, title=None, loc="upper right", ncol=3, fontsize=9)
plt.tight_layout()
fig.savefig(f"{PLOTDIR}/04b_mac_survival.png", dpi=150, bbox_inches="tight")
plt.show()
"""

code_missing = r"""
# 5. Missingness -- unit-level (by class; SV unit = event) and founder-level (by cohort)
rec["n_miss_founders"] = NF - rec.an   # raw count (of 231) rather than % -- more concrete; SV = event
rec["miss_frac"] = rec.n_miss_founders / NF
print("Overall genotype missing rate:",
      f"{100*(1 - rec.an.sum()/(NF*N_total)):.2f}%")
print(rec.groupby("cls").n_miss_founders.agg(["mean", "median"]).reindex(CLASS_ORDER).round(1))

# Check the ~150-missing spike: is it records where the long-read (cactus) side
# is called but the short-read (PanGenie, n=153) side is essentially all missing?
spike = rec[(rec.n_miss_founders >= 140) & (rec.n_miss_founders <= 160)]
other = rec[(rec.n_miss_founders < 140) | (rec.n_miss_founders > 160)]
print(f"\nspike (140-160 missing, n={len(spike):,} units): median short-read-missing "
      f"{int(spike.n_miss_sr.median())}/{N_SR}, median long-read-missing {int(spike.n_miss_lr.median())}/{N_LR}")
print(f"rest of units (n={len(other):,}): median short-read-missing "
      f"{int(other.n_miss_sr.median())}/{N_SR}, median long-read-missing {int(other.n_miss_lr.median())}/{N_LR}")

fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))
ax = axes[0]
for c in CLASS_ORDER:
    ax.hist(rec.loc[rec.cls == c, "n_miss_founders"], bins=30, color=CLASS_COLOR[c],
             alpha=0.55, label=c)
ax.set_yscale("log"); ax.set_xlabel(f"# founders missing per unit (of {NF})"); ax.set_ylabel("# units (log)")
ax.legend(frameon=False)
ax.grid(axis="x", visible=False)

ax = axes[1]
founder["missing_pct"] = 100 * founder.n_missing / N_total
for coh, col in [("long-read", COL_LONGREAD), ("short-read", COL_SHORTREAD)]:
    sub = founder[founder.cohort == coh]
    ax.hist(sub.missing_pct, bins=25, alpha=0.7, color=col,
            label=f"{coh} (n={len(sub)}; median {sub.missing_pct.median():.2f}%)")
ax.set_xlabel("missing genotype % per founder"); ax.set_ylabel("# founders")
ax.legend(frameon=False, fontsize=9)
ax.grid(axis="x", visible=False)
plt.tight_layout()
fig.savefig(f"{PLOTDIR}/05_missingness.png", dpi=150, bbox_inches="tight")
plt.show()
"""

code_founder = r"""
# 6. Per-founder carrier counts, long-read vs short-read cohort, one column per
# class (all classes, SNP, indel, SV). Top row: all records. Bottom row: MAC>=2
# only (singletons dropped) -- checks whether the long-read/short-read split is
# a singleton artifact or holds up.
def _kfmt(x, pos):
    return f"{x/1000:.0f}k" if abs(x) >= 1000 else f"{x:.0f}"

fig, axes = plt.subplots(2, 4, figsize=(20, 8.6))
panels = [("n_alt", "n_alt_mac2", "# ALT-carrier units per founder (all classes)"),
          ("n_snp_alt", "n_snp_alt_mac2", "# SNP-carrier records per founder"),
          ("n_indel_alt", "n_indel_alt_mac2", "# indel-carrier records per founder (≤50bp)"),
          ("n_sv_alt", "n_sv_alt_mac2", "# SV-event carriers per founder (>50bp)")]
for col_i, (col_all, col_mac2, xlabel) in enumerate(panels):
    for row_i, (col, tag) in enumerate([(col_all, "all units"), (col_mac2, "MAC≥2 only")]):
        ax = axes[row_i, col_i]
        for coh, color in [("long-read", COL_LONGREAD), ("short-read", COL_SHORTREAD)]:
            sub = founder[founder.cohort == coh]
            ax.hist(sub[col], bins=25, alpha=0.7, color=color, label=f"{coh} (n={len(sub)})")
        ax.set_xlabel(xlabel); ax.set_ylabel("# founders")
        ax.xaxis.set_major_formatter(plt.FuncFormatter(_kfmt))
        ax.annotate(tag, xy=(0.03, 0.95), xycoords="axes fraction", ha="left", va="top", fontweight="bold")
        ax.legend(frameon=False, fontsize=8)
        ax.grid(axis="x", visible=False)
plt.tight_layout()
fig.savefig(f"{PLOTDIR}/06_founder_carrier_counts.png", dpi=150, bbox_inches="tight")
plt.show()

for coh in ["long-read", "short-read"]:
    sub = founder[founder.cohort == coh]
    print(f"{coh} (n={len(sub)}): "
          f"SNP {int(sub.n_snp_alt.median()):,} (MAC≥2: {int(sub.n_snp_alt_mac2.median()):,})  "
          f"| indel {int(sub.n_indel_alt.median()):,} (MAC≥2: {int(sub.n_indel_alt_mac2.median()):,})  "
          f"| SV {int(sub.n_sv_alt.median()):,} (MAC≥2: {int(sub.n_sv_alt_mac2.median()):,})  "
          f"| all {int(sub.n_alt.median()):,} (MAC≥2: {int(sub.n_alt_mac2.median()):,})")
"""

code_density = r"""
# 7. Genomic density -- variant density along each chromosome, by class.
# Overlaid (not stacked) with alpha: SVs are far rarer than SNP/indel, so stacking
# them on top buried their shape -- draw SNP/indel first, SV last (in front).
# Centromere midpoints (TAIR10), same values used elsewhere in this repo
# (analysis/grenenet_selection/extras/_sv_hap_context.py CEN).
CENTROMERE_MB = {"Chr1": 15.086, "Chr2": 3.607, "Chr3": 13.588, "Chr4": 3.956, "Chr5": 11.726}

BIN_BP = 200_000
fig, axes = plt.subplots(len(CHROMS), 1, figsize=(11, 2.0*len(CHROMS)), sharex=False)
for ax, c in zip(axes, CHROMS):
    Cl = f"Chr{c}"
    sub = rec[rec.chrom == Cl]
    max_pos = sub.pos.max()
    bins = np.arange(0, max_pos + BIN_BP, BIN_BP)
    for cls in CLASS_ORDER:   # SNP, indel, SV -- SV plotted last so it renders on top
        h, _ = np.histogram(sub.loc[sub.cls == cls, "pos"], bins=bins)
        ax.bar(bins[:-1] / 1e6, h, width=BIN_BP/1e6, color=CLASS_COLOR[cls], alpha=0.6,
               label=cls if c == CHROMS[0] else None, align="edge", linewidth=0)
    ax.axvline(CENTROMERE_MB[Cl], color="black", lw=1.2, ls=(0, (4, 2)),
               label="centromere" if c == CHROMS[0] else None)
    ax.set_ylabel(Cl, rotation=0, ha="right", va="center", fontsize=10)
    ax.grid(axis="x", visible=False)
axes[-1].set_xlabel("position (Mb)")
axes[0].legend(frameon=False, loc="upper right", ncol=4, fontsize=9)
plt.tight_layout()
fig.savefig(f"{PLOTDIR}/07_genomic_density.png", dpi=150, bbox_inches="tight")
plt.show()
"""

md_close = r"""## Takeaways

Computed from the data above (events for SVs); see the table below.
"""


code_takeaways = r"""
# Key numbers, computed (no hard-coded text, so they cannot go stale)
cnt = rec.cls.value_counts().reindex(CLASS_ORDER)
sv_ev = rec[rec.cls == "SV"]
print("units:", {c: int(cnt[c]) for c in CLASS_ORDER}, "| total", f"{N_total:,}", f"| SV records collapsed: {N_sv_records:,}")
print(f"SV events: {100*(sv_ev.kind=='INS').mean():.1f}% insertions; largest {int(sv_ev.sv_size.max()):,} bp; median {int(sv_ev.sv_size.median()):,} bp")
mac = np.minimum(rec.ac, rec.an - rec.ac)
print("singletons (MAC=1):", {c: f"{100*(mac[rec.cls==c]==1).mean():.1f}%" for c in CLASS_ORDER})
print("median MAF:", {c: round(float(np.nanmedian(rec.loc[rec.cls==c,'maf'])), 4) for c in CLASS_ORDER})
spike = rec[(rec.n_miss_founders >= 140) & (rec.n_miss_founders <= 160)]
print(f"missing-founder spike (140-160): {len(spike):,} units; SV share {100*(spike.cls=='SV').mean():.1f}%")
for coh in ["long-read", "short-read"]:
    sub = founder[founder.cohort == coh]
    print(f"{coh}: median % missing {100*np.median(sub.n_missing / N_total):.2f}; SV-event carriers per founder median "
          f"{int(sub.n_sv_alt.median()):,} (MAC>=2: {int(sub.n_sv_alt_mac2.median()):,})")
"""

cells = [
    nbf.v4.new_markdown_cell(md_intro),
    nbf.v4.new_code_cell(code_load.strip().replace("__PATHS__", "\n".join(f"{k} = {v!r}" for k, v in PATHS.items()))),
    nbf.v4.new_markdown_cell("## Paper figures\n\nThe figures planned for the paper, in the paper style (`paper_style.py`, "
                             "`paper_figures/CONVENTIONS.md`), exported to `paper_figures/panel_stats_arch3/` for the panel the paper shows "
                             "(`notebooks/plots/panel_stats_arch3/` otherwise). Everything after this section is the working analysis.\n\n"
                             "**Panel composition.** A: variants per class, all (light) and MAC 2 or more (dark); log scale. "
                             "B: insertions, deletions and multi-base substitutions among short variants and SV events. "
                             "C: SV event length, insertions vs deletions."),
    nbf.v4.new_code_cell(code_paper.strip()),
    nbf.v4.new_code_cell(code_paper_fig1.strip()),
    nbf.v4.new_markdown_cell("**Missing genotypes.** A: share of founders called per variant, by class; grey lines at 50% and 90% "
                             "(the call-rate floors used downstream). B: missing genotypes per founder, by cohort."),
    nbf.v4.new_code_cell(code_paper_fig2.strip()),
    nbf.v4.new_code_cell('# working-analysis style from here on (after the paper figures, so it cannot leak into them):\n'
                         '# seaborn theme; no chart titles, markdown headers + axis labels carry context\n'
                         'sns.set_theme(style="whitegrid")\nplt.rcParams.update({"figure.dpi": 110})'),
    nbf.v4.new_markdown_cell("## 1. Variant class composition"),
    nbf.v4.new_code_cell(code_composition.strip()),
    nbf.v4.new_markdown_cell("## 2. Insertion vs deletion (indels + SVs)"),
    nbf.v4.new_code_cell(code_insdel.strip()),
    nbf.v4.new_markdown_cell("## 3. SV size spectrum"),
    nbf.v4.new_code_cell(code_svsize.strip()),
    nbf.v4.new_markdown_cell("## 4. Allele-frequency / MAC spectrum"),
    nbf.v4.new_code_cell(code_af.strip()),
    nbf.v4.new_markdown_cell("## 5. Missingness"),
    nbf.v4.new_code_cell(code_missing.strip()),
    nbf.v4.new_markdown_cell("## 6. Per-founder carrier counts (long-read vs short-read)"),
    nbf.v4.new_code_cell(code_founder.strip()),
    nbf.v4.new_markdown_cell("## 7. Genomic density along chromosomes"),
    nbf.v4.new_code_cell(code_density.strip()),
    nbf.v4.new_markdown_cell(md_close),
    nbf.v4.new_code_cell(code_takeaways.strip()),
]
nb = nbf.v4.new_notebook(cells=cells, metadata={"kernelspec":
        {"name": "python3", "display_name": "Python 3"}})

if __name__ == "__main__":
    os.makedirs(NBDIR, exist_ok=True)
    ep = ExecutePreprocessor(timeout=1800, kernel_name="python3", startup_timeout=180)
    ep.preprocess(nb, {"metadata": {"path": NBDIR}})
    with open(OUT, "w") as f:
        nbf.write(nb, f)
    print("wrote + executed", OUT)
