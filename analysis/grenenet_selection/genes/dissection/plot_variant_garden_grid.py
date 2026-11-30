#!/usr/bin/env python
"""Per-garden allele-frequency trajectory of ONE variant, as small multiples.

One small panel per garden, ordered cold -> warm by site bio1 in reading order, each
showing the variant's frequency across the 3 experimental generations from the shared
founding p0 (gen 0 = SEEDMIX mean, identical in every garden).

Generalises `plot_sv_garden_dynamics.py`, which is hardwired to the CARK-block SV and
collapses everything into two cold/warm panels. Two panels hide which gardens carry
the signal; that is exactly the question for a per-garden GWAS hit, so here each
garden keeps its own axes.

What each panel shows:
  * faint dots      one per plot replicate (the actual sequenced pools)
  * bold line       the flower-weighted-free site mean per generation
  * dashed grey     the founding p0, so rise/fall is read against the start
  * coloured        by that garden's mean annual temperature (bio1), blue -> red
  * red panel frame the garden is Bonferroni-significant for this variant in the
                    per-garden GEMMA scan named by `sigscan` (default: the widest). The scan
                    stores positions, not alleles, so a non-SNP record gets frames only when
                    it is the one non-SNP record at its position

Per project convention there are NO titles: garden identity is an in-panel corner
annotation.

Usage (JSON config as argv[1]):
  PY plot_variant_garden_grid.py '{"chrom":"Chr5","pos":1146373,"ref_len":95,
     "alt_len":1,"sym":"CML50","label":"94 bp intronic deletion"}'

Optional keys: `ncol` (default 6), `sigscan` ("sv"|"nonsnp"|"snp"|"auto"|"none", default
auto), `out` (basename override).

SNPs (added 2026-10-12): `"snp": true` with `"store_row"` = the row of af_store/index_snp plots a SNP from
gen{g}_snp_af.npy; with `"minor": true` the minor allele is judged by its founding (seed-mix) frequency.

SV EVENTS and the MINOR allele (added 2026-10-11). `"unit": <id>` plots a GEA unit (a Truvari
event, `nonsnp_event_units.npz`) instead of one record: the event's frequency is the SUM of its
member records' frequencies (its alleles are alternative sequences at one site), in every pool
and for p0 -- as the GEA's event matrix does. `"minor": true` plots the founder-minor allele
(the allele at frequency <= 0.5 among the called founders, the burden models' rule): 1 - f
where that allele is Col-0's. A unit plot does not draw per-garden GWAS frames unless
`sigscan` is given (the per-garden scan is per record, not per event).

env: kmate.  Run on a compute node.
"""
from __future__ import annotations
import os
import sys
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                    # noqa: E402
sys.path.insert(0, os.path.join(HERE, "..", "convergence"))
import plot_theme as TH                                   # noqa: E402

TH.apply()

# Panel version (KMATE_PANEL): gen matrices, af_store, group means and event units are lib's for that version; renders go
# to lib.DISSECTION_PLOTS (results{VSUF}/plots). EXCLUDED_SITES (site 33) are dropped from the pools (per_plot_af).
GM = lib.GEN_MATRICES                                         # gen_matrices{lib.VSUF}
GWASD = f"{lib.GEA}/r3_persite_gwas/results/gemma_gwas"      # arch3 only (no arch3v2 per-garden GWAS): frames off under arch3v2
OUT = lib.DISSECTION_PLOTS
GENS = (1, 2, 3)
# per-class genome-wide Bonferroni from each GEMMA scan's own marker count
BONF_GWAS = {"snp": 7.545, "nonsnp": 7.021, "sv": 5.408}


def store_row(cfg) -> int:
    """Row index of the variant in the compact non-SNP AF store.

    ⚠ `(chrom, pos, ref_len, alt_len)` is NOT unique -- two ALT sequences of the same
    length at one position collide, affecting 14.1% of non-SNP records. Taking `[0]` here
    while a caller keys the same variant with a dict (which keeps the LAST collider) makes
    the figure and the caller's table describe different variants. Measured on SEC10a:
    p0 0.000716 here vs 0.1138 in the caller.

    So an explicit `store_row` in the config wins, and a silent guess is never made: an
    ambiguous key without `store_row` is a hard error, not a coin flip.
    """
    if "store_row" in cfg:
        return int(cfg["store_row"])
    idx = np.load(f"{lib.AF_STORE}/index_nonsnp.npz", allow_pickle=True)
    m = ((idx["chrom"] == cfg["chrom"]) & (idx["pos"] == cfg["pos"])
         & (idx["ref_len"] == cfg["ref_len"]) & (idx["alt_len"] == cfg["alt_len"]))
    r = np.where(m)[0]
    if not len(r):
        raise SystemExit(f"{cfg['chrom']}:{cfg['pos']} "
                         f"({cfg['ref_len']}/{cfg['alt_len']}) not in the nonsnp store")
    if len(r) > 1:
        raise SystemExit(
            f"{cfg['chrom']}:{cfg['pos']} ({cfg['ref_len']}/{cfg['alt_len']}) matches "
            f"{len(r)} af_store records {list(r)} -- ambiguous key. Pass an explicit "
            f'"store_row" in the config to say which one.')
    return int(r[0])


def founding_p0(cfg, row: int | None = None, check: bool = True) -> float:
    """Founding frequency for the SAME record the AF column came from.

    ⚠ Must be resolved positionally when `store_row` is given. This function used to key on
    (chrom,pos,ref_len,alt_len) and take `[0]`, which is a different record from the one
    `store_row()` returns whenever the key is ambiguous (14.1% of non-SNP records). The
    result was a figure plotting the RIGHT allele-frequency column against the WRONG
    founding line -- two different variants in one panel. Measured on SEC10a: p0 0.000716
    drawn under the AF trajectory of the record whose p0 is 0.1138.

    Verified once: the non-SNP subset of group_means.npz is row-for-row identical to
    index_nonsnp.npz on all four fields, so af_store row i is group_means row
    where(non_snp)[0][i].
    """
    z = np.load(lib.GROUP_MEANS, allow_pickle=False)                 # the panel version's
    if row is not None:
        ns = np.where((z["ref_len"] != 1) | (z["alt_len"] != 1))[0]
        j = ns[row]
        idx = _store_index()
        assert (str(z["chrom"][j]) == str(idx["chrom"][row]) and int(z["pos"][j]) == int(idx["pos"][row])
                and int(z["ref_len"][j]) == int(idx["ref_len"][row])
                and int(z["alt_len"][j]) == int(idx["alt_len"][row])), \
            "group_means/af_store row alignment broken -- re-verify before use"
        if check:
            assert (str(z["chrom"][j]) == cfg["chrom"] and int(z["pos"][j]) == int(cfg["pos"])
                    and int(z["ref_len"][j]) == int(cfg["ref_len"])
                    and int(z["alt_len"][j]) == int(cfg["alt_len"])), "store_row is not the configured allele"
        return float(z["p0"][j])
    m = np.where((z["chrom"] == cfg["chrom"]) & (z["pos"] == cfg["pos"])
                 & (z["ref_len"] == cfg["ref_len"])
                 & (z["alt_len"] == cfg["alt_len"]))[0]
    if len(m) > 1:
        raise SystemExit(f"{cfg['chrom']}:{cfg['pos']} matches {len(m)} group_means records "
                         f"-- ambiguous key; pass an explicit \"store_row\".")
    return float(z["p0"][m[0]]) if len(m) else np.nan


UNITS_NPZ = f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz"           # the panel version's event units
_IDX = {}


def _store_index():
    if not _IDX:
        _IDX.update(dict(np.load(f"{lib.AF_STORE}/index_nonsnp.npz", allow_pickle=True)))
    return _IDX


def unit_rows(cfg) -> list[int]:
    """af_store rows of a GEA unit's member records (integer ids; never coordinates)."""
    E = np.load(UNITS_NPZ)
    u = int(cfg["unit"])
    rows = [int(r) for r in E["indices"][E["indptr"][u]:E["indptr"][u + 1]]]
    idx = _store_index()
    assert all(str(idx["chrom"][r]) == cfg["chrom"] for r in rows), "unit is not on the configured chromosome"
    return rows


def minor_is_col0(cfg) -> bool:
    """True when the founder-minor allele is Col-0's (only if `minor` is requested)."""
    if not cfg.get("minor"):
        return False
    if cfg.get("snp"):                       # SNP: minor by the founding (seed-mix) frequency, p0 > 0.5 -> ALT is major
        return bool(snp_p0(cfg) > 0.5)
    E = np.load(UNITS_NPZ)
    if "unit" in cfg:
        u = int(cfg["unit"])
    else:
        r = store_row(cfg)
        ip = E["indptr"]; u = int(np.searchsorted(ip, np.flatnonzero(E["indices"] == r)[0], side="right") - 1)
    return bool(E["n"][u] > E["ncal"][u] / 2)


def plotted_p0(cfg) -> float:
    """Founding frequency of exactly what is plotted: the record, or the event (sum over members), flipped to
    the minor allele when asked."""
    if cfg.get("snp"):
        p0 = snp_p0(cfg)
    elif "unit" in cfg:
        p0 = float(sum(founding_p0(cfg, r, check=False) for r in unit_rows(cfg)))
    else:
        p0 = founding_p0(cfg, cfg.get("store_row"))
    return 1.0 - p0 if minor_is_col0(cfg) else p0


def snp_p0(cfg) -> float:
    """SNP mode (`"snp": true` + `"store_row"` = row of af_store/index_snp): its founding (seed-mix) frequency."""
    return float(np.load(f"{lib.AF_STORE}/p0_snp.npy", mmap_mode="r")[int(cfg["store_row"])])


def freq_label(cfg, short: bool = False) -> str:
    """y-axis wording for what is plotted (`short` for the one-row ribbon, whose axis is too short for the full one)."""
    if short:
        return ("minor" if cfg.get("minor") else "alt") + " allele freq." + (" (event)" if "unit" in cfg else "")
    which = (("minor (REF) allele" if minor_is_col0(cfg) else "minor (ALT) allele") if cfg.get("minor") and cfg.get("snp")
             else ("minor (Col-0) allele" if minor_is_col0(cfg) else "minor (non-Col-0) allele") if cfg.get("minor")
             else "alt allele")
    return f"{which} frequency" + (" (event)" if "unit" in cfg else "")


def per_plot_af(cfg) -> pd.DataFrame:
    """One row per POOL (site x plot x generation), flower-weighted over timepoints.

    `gen_matrices` is the RAW per-SAMPLE layer: one row per sequencing timepoint, so a
    plot sampled four times contributes four rows. Plotting those directly drew 70 dots
    for garden 13 gen2, which has 11 plots, and made the bold line a sample-mean that
    over-weights the most-sampled plots. The analysis unit everywhere else in this tree
    is the pool, with timepoints merged flower-weighted:

        p_pool = sum_t (flowers_t * p_t) / sum_t flowers_t

    which is what `build_selection_trait.py` and `build_pool_matrix.py` both do. Weight
    fallback (non-finite or <=0 -> 1.0) matches build_selection_trait.py exactly.
    """
    ri = [int(cfg["store_row"])] if cfg.get("snp") else (unit_rows(cfg) if "unit" in cfg else [store_row(cfg)])
    flip = minor_is_col0(cfg)
    frames = []
    for g in GENS:
        M = np.load(f"{GM}/gen{g}_{'snp' if cfg.get('snp') else 'nonsnp'}_af.npy", mmap_mode="r")
        rm = pd.read_csv(f"{GM}/gen{g}.rowmeta.csv")
        rm["af"] = np.asarray(M[:, ri], dtype=np.float64).sum(1)    # a member NaN -> NaN (not a partial sum)
        if flip:
            rm["af"] = 1.0 - rm["af"]
        rm = rm.dropna(subset=["af"]).copy()
        w = rm["flowerscollected"].to_numpy(float)
        rm["w"] = np.where(np.isfinite(w) & (w > 0), w, 1.0)
        rm["wa"] = rm["w"] * rm["af"]
        pool = (rm.groupby(["site", "plot"], as_index=False)
                  .agg(wa=("wa", "sum"), w=("w", "sum"),
                       coverage=("coverage", "mean"), n_timepoints=("af", "size")))
        pool["af"] = pool["wa"] / pool["w"]
        pool["generation"] = g
        frames.append(pool.drop(columns=["wa", "w"]))
        print(f"  gen{g}: {len(rm)} samples -> {len(pool)} pools", flush=True)
    D = pd.concat(frames, ignore_index=True)
    D["site"] = D["site"].astype(int)
    return D[~D.site.isin(lib.EXCLUDED_SITES)].reset_index(drop=True)      # ⛔ EXCLUDED_SITES (site 33)


def sig_gardens(cfg) -> tuple[set, str, int]:
    """Significant gardens, the scan used, and how many gardens that scan ran in.

    The scan covers 30 gardens; the AF store has 31 (one garden has AF but no GWAS),
    so the denominator here must come from the scan, not from the plotted panels.
    """
    want = cfg.get("sigscan", "auto")
    if lib.PANEL != "arch3":
        return set(), "none (no per-garden GWAS for this panel version)", 0
    best, bestn, bestcls, ntot = set(), -1, "", 0
    is_snp = int(cfg["ref_len"]) == 1 and int(cfg["alt_len"]) == 1
    # a SNP and an indel can share a position: never label an indel with SNP-scan hits
    auto = ("snp",) if is_snp else ("nonsnp", "sv")
    for cls in (auto if want == "auto" else (want,)):
        f = f"{GWASD}/persite_gwas_{cls}.npz"
        if not os.path.exists(f):
            continue
        z = np.load(f, allow_pickle=True)
        i = np.where((z["chrom"] == cfg["chrom"].lower()) & (z["pos"] == cfg["pos"]))[0]
        if not len(i):
            continue
        if cls != "snp":
            # the npz carries chrom/pos only, no allele. Its row is the plotted record only when
            # that record is the one non-SNP record at the position; at a multiallelic position
            # (several records, memory panel-multiallelic-pos-key-trap) no frame is drawn.
            idx = _store_index()
            n_at = int(((idx["chrom"].astype(str) == cfg["chrom"]) & (idx["pos"] == int(cfg["pos"]))).sum())
            if n_at != 1:
                print(f"  per-garden GWAS ({cls}): {n_at} non-SNP records at {cfg['chrom']}:{cfg['pos']}, "
                      f"the scan cannot say which allele; no frames from it")
                continue
        nlp = -np.log10(np.clip(z["P"][int(i[0])], 1e-300, None))
        s = {int(g) for g, v in zip(z["sites"], nlp) if v >= BONF_GWAS[cls]}
        if len(s) > bestn:
            best, bestn, bestcls, ntot = s, len(s), cls, len(z["sites"])
    return best, bestcls, ntot


# Per-garden corner annotation and colourbar label for whichever climate axis orders the
# grid. Units: bio1-11 temperature-derived (degC; bio4 is sd*100, bio3 a ratio*100),
# bio12-19 precipitation (mm; bio15 is a CV in %), pc1-3 unitless z-scores.
AXIS_LABEL = {
    "bio1": "garden mean annual temperature, bio1 (°C)",
    "bio3": "garden isothermality, bio3 (bio2/bio7 x100)",
    "bio4": "garden temperature seasonality, bio4 (sd x100)",
    "bio6": "garden min temperature of coldest month, bio6 (°C)",
    "bio8": "garden mean temperature of wettest quarter, bio8 (°C)",
    "bio10": "garden mean temperature of warmest quarter, bio10 (°C)",
    "bio11": "garden mean temperature of coldest quarter, bio11 (°C)",
    "bio12": "garden annual precipitation, bio12 (mm)",
    "bio15": "garden precipitation seasonality, bio15 (CV %)",
    "bio17": "garden precipitation of driest quarter, bio17 (mm)",
    "pc1": "garden climate PC1 (z)", "pc2": "garden climate PC2 (z)",
    "pc3": "garden climate PC3 (z)",
}


def _fmt_axis(cax: str, v: float) -> str:
    if cax.startswith("pc"):
        return f"{cax} {v:+.2f}"
    n = int(cax[3:])
    if n in (3, 4, 15):
        return f"{v:.0f}"
    return f"{v:.0f} mm" if n >= 12 else f"{v:.1f} °C"


def main():
    cfg = json.loads(sys.argv[1])
    sym = cfg.get("sym", f"{cfg['chrom']}_{cfg['pos']}")
    ncol = int(cfg.get("ncol", 6))
    D = per_plot_af(cfg)
    p0 = plotted_p0(cfg)
    # Order/colour gardens by the axis this candidate's signal is actually on. Default
    # bio1, but 53 of the 89 screen candidates associate with bio12 (precipitation): for
    # those, sorting the grid by temperature scatters the gradient across the page and the
    # figure cannot be used to judge the climate criterion it was made to judge.
    cax = cfg.get("climate", "bio1")
    clim = lib.garden_climate()[cax]       # the project's one garden-climate table (30 gardens, site 33 excluded)
    D["bio1"] = D.site.map(clim)          # `bio1` kept as the internal column name
    D = D.dropna(subset=["bio1"])
    if cfg.get("sigscan") == "none" or ("unit" in cfg and "sigscan" not in cfg):
        sig, sigcls, n_scan = set(), "none", 0
    else:
        sig, sigcls, n_scan = sig_gardens(cfg)

    site_b1 = D.groupby("site")["bio1"].first().sort_values()
    gardens = list(site_b1.index)
    nrow = int(np.ceil(len(gardens) / ncol))
    norm, cmap = TH.climate_norm(cax), TH.climate_cmap(cax)   # one scale per axis across the project
    print(f"{sym} {cfg['chrom']}:{cfg['pos']}  p0={p0:.4f}  "
          f"{len(gardens)} gardens, {cax} {site_b1.min():.1f}..{site_b1.max():.1f}  "
          f"| significant in {len(sig)}/{n_scan} ({sigcls} scan)")

    # PLAIN LINEAR frequency, full range, NOTHING CLIPPED (user decision 2026-09-15).
    # Every pool is drawn at its real value on a shared linear axis. Trade-off, stated
    # rather than worked around: pool AF spans 0.0008-0.56, so the bulk of the data sits
    # low in the panel. Do NOT re-introduce clipping to compensate -- hiding pools that
    # still contribute to the plotted mean is what made garden 45 gen2 (pools 0.5605,
    # 0.4386, 0.0194, 0.0117, 0.0060) show a mean dot at 0.207 with no dot near it.
    site_mean_max = float(D.groupby(["site", "generation"]).af.mean().max())
    yhi = float(max(D.af.max(), p0)) * 1.06
    ylo = -yhi * 0.04
    print(f"  y-range {ylo:.3f}-{yhi:.3f} (LINEAR, full data, nothing clipped); "
          f"{len(D)} pools, AF {D.af.min():.4f}-{D.af.max():.4f}, "
          f"largest site mean {site_mean_max:.3f}")
    fig, axes = plt.subplots(nrow, ncol, figsize=(2.05 * ncol, 1.72 * nrow),
                             sharex=True, sharey=True)
    axes = np.atleast_1d(axes).ravel()

    for ax, site in zip(axes, gardens):
        s = D[D.site == site]
        b1 = float(s.bio1.iloc[0])
        col = cmap(norm(b1))
        ax.axhline(p0, ls="--", lw=0.7, color="#999", zorder=1)
        # every sequenced pool, so the site mean is read against its own scatter
        jx = s.generation + np.random.default_rng(site).uniform(-.09, .09, len(s))
        ax.scatter(jx, s.af, s=7, color=col, alpha=0.38, edgecolors="none", zorder=2)
        m = s.groupby("generation")["af"].mean()
        m = pd.concat([pd.Series({0: p0}), m]).sort_index()
        ax.plot(m.index, m.values, "-o", color=col, lw=1.8, ms=4.2,
                mec="white", mew=0.7, zorder=4)
        # panel identity as a corner annotation (project convention: no subplot titles)
        ax.annotate(f"garden {site}", xy=(0.055, 0.93), xycoords="axes fraction",
                    fontsize=7.5, va="top", ha="left", color=TH.LABEL)
        ax.annotate(_fmt_axis(cax, b1),
                    xy=(0.055, 0.78), xycoords="axes fraction",
                    fontsize=7, va="top", ha="left", color=col)
        # the theme removes every spine; a significant garden turns them back on in the
        # accent colour, which is the only frame in the figure and so reads immediately
        if site in sig:
            ax.annotate("★", xy=(0.955, 0.93), xycoords="axes fraction", fontsize=10,
                        va="top", ha="right", color=TH.ACCENT)
            for sp in ax.spines.values():
                sp.set_visible(True); sp.set_color(TH.ACCENT); sp.set_linewidth(1.1)
        ax.set_xticks([0, 1, 2, 3])
        ax.set_ylim(ylo, yhi)
        ax.tick_params(labelsize=7)

    for ax in axes[len(gardens):]:
        ax.axis("off")

    lab = cfg.get("label", f"{cfg['chrom']}:{cfg['pos']}")
    lab2 = "deletion" if cfg["ref_len"] > cfg["alt_len"] else "insertion"
    # gardens in the GWAS scan (30) vs in the AF store (31) differ
    # denominator = gardens the GWAS scan ran in (30), not panels drawn (31)
    # The climate axis is named ONLY on the colourbar, which is a rotated label at the far
    # right -- and it is the one thing needed to read the per-panel corner number at all
    # (that number is the garden's value on this axis, printed bare). So name it on the x
    # label too, where the panel ordering is already being explained.
    cax_short = AXIS_LABEL.get(cax, str(cax)).replace("garden ", "")
    fig.supxlabel(f"generation  (0 = founding SEEDMIX)      ·      gardens ordered by "
                  f"{cax_short} — the value under each garden id", fontsize=10.5, y=0.005)
    fig.supylabel(f"{freq_label(cfg)} — {sym} {lab}", fontsize=11, x=0.055)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    cb = fig.colorbar(sm, ax=axes.tolist(), fraction=0.014, pad=0.012)
    cb.set_label(AXIS_LABEL.get(cax, f"garden {cax}"), fontsize=9)
    cb.ax.tick_params(labelsize=7.5)
    # No header text. The house rule is no titles, and these two blocks were the figure's
    # de-facto title and caption -- the variant, p0, the star/frame key and the significant
    # garden count. Everything they said is now printed to the terminal when the figure is
    # written, so the numbers survive without being drawn on the page.
    print(f"  {sym} {cfg['chrom']}:{cfg['pos']:,} ref {cfg['ref_len']}/alt {cfg['alt_len']} "
          f"({abs(cfg['alt_len']-cfg['ref_len'])} bp {lab2});  p0 = {p0:.3f};  "
          f"significant in {len(sig)}/{n_scan} gardens of the {sigcls} scan;  "
          f"{len(gardens)} gardens drawn")

    os.makedirs(OUT, exist_ok=True)
    out = cfg.get("out", f"{OUT}/{sym}_garden_trajectories")
    lib.save_unlinked(fig, out + ".png", dpi=200, bbox_inches="tight")
    lib.save_unlinked(fig, out + ".pdf", bbox_inches="tight")
    print(f"wrote {out}.png/.pdf")


if __name__ == "__main__":
    main()
