#!/usr/bin/env python
"""Would a SNP-only GEA really miss the regions only indels / SVs flag, or is it a matter of thresholds and windows?

The headline (gea_results_numbers: blocks_not_snp, 42.5% of 2,138 any-class blocks) counts a block as missed by SNPs when
no SNP in that same tiling block clears the SNP Bonferroni (0.05 / 1.92M records) in any axis; the indel / SV side only
has to clear its own, far looser bar (0.05 / its records), and only that tiling block counts (all blocks: median ~600 bp;
the not-SNP blocks themselves: median 2.3 kb). Here the SNP bar is relaxed step by step and the window widened, and the
recovery is set against chance. Note the same-axis rule here is stricter than the headline's (a SNP hit in ANY axis
makes a block shared there).

Not-SNP blocks: the short-indel or SV significant blocks of class_signal_blocks.csv (GEA scan) whose status is not
'shared_with_snp' (the 909 of the headline, asserted), with the axes they are significant in (class_signal_cells.csv).
For each, the best SNP -log10 p in the SAME axis (best over the block's significant axes) within: the block itself,
the block span +-10 kb, +-50 kb (block span = min / max position of any record of the block in the GEA tables).
Recovered at threshold t = that best SNP -log10 p >= t. Chance: the same quantity for random blocks that are not
significant for the recovering class (the targets are conditioned on that), each given the whole axis set of a randomly
drawn target, reweighted to the targets' distribution of recovering-class record counts in the window (the block itself
for 'same block'), so the chance of passing t given as many tests. Price: at each threshold, how many blocks genome-wide
the recovering class alone would call (block lead >= t in any of the axes used).
Mirror: SNP-only blocks (significant for SNPs, not for short indels or SVs), recovered by short indels or SVs, each
against its own Bonferroni bar (the margin is the larger of the two), as both bars are relaxed. x axis = orders of
magnitude below each side's own Bonferroni bar.
Raw LFMM p (project decision, no inflation correction). Outputs (lib.CONV_RESULTS/sv_vs_snp_positive/threshold/):
threshold_overlap.csv, threshold_overlap.png (transparent, slide use) + .svg.
Panel: KMATE_PANEL (lib). env: kmate. Batch: _submit_snp_threshold_overlap.sh.
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                       # noqa: E402

OUT = f"{lib.CONV_RESULTS}/sv_vs_snp_positive/threshold"
GC, TILE = lib.CONV_RESULTS, lib.GEA_TILE
WINDOWS = {"same block": 0, "±10 kb": 10_000, "±50 kb": 50_000}
STEPS = np.round(np.arange(0, 6.01, 0.25), 2)                   # orders of magnitude below the bar
N_NULL, SEED = 20_000, 20261113
COUNT_BINS = [-1, 0, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, np.inf]


def block_spans():
    """Block -> (chrom, lo, hi) over every record of the three GEA classes (pc1 tables; blocks are axis-independent)."""
    parts = []
    for c in ("snp", "smallindel", "sv"):
        d = pd.read_csv(f"{TILE}/lfmm_{c}_gen9_pc1.csv", usecols=["chrom", "pos", "ref_len", "block"])
        d["end"] = d.pos + d.ref_len - 1
        parts.append(d.groupby("block").agg(chrom=("chrom", "first"), lo=("pos", "min"), hi=("end", "max")))
    s = pd.concat(parts).groupby(level=0).agg(chrom=("chrom", "first"), lo=("lo", "min"), hi=("hi", "max"))
    return s


class Scan:
    """-log10 p of one class table in one axis, per chromosome sorted by position."""

    def __init__(self, cls, axis):
        d = pd.read_csv(f"{TILE}/lfmm_{cls}_gen9_{axis}.csv", usecols=["chrom", "pos", "pval", "block"])
        self.n = len(d); self.bar = -np.log10(0.05 / len(d))
        d["nlp"] = -np.log10(d.pval.clip(lower=1e-300))
        self.by = {C: (g.pos.to_numpy(), g.nlp.to_numpy()) for C, g in d.sort_values(["chrom", "pos"]).groupby("chrom")}
        self.blk = d.groupby("block").nlp.max(); self.blkn = d.groupby("block").size()

    def best(self, chrom, lo, hi):
        p, v = self.by[chrom]
        i0, i1 = np.searchsorted(p, [lo, hi + 1])
        return (float(v[i0:i1].max()) if i1 > i0 else -np.inf), int(i1 - i0)


SIDES = {"snp": ("snp",), "nonsnp": ("smallindel", "sv")}          # recovering classes, each on its own bar


def recover(targets, scans, spans, side):
    """Per target block x window: best -log10 p of the recovering class(es) (over the block's axes) minus its own bar,
    and the number of their records in the window (the block itself for 'same block')."""
    rows = []
    for b, axes in targets.items():
        C, lo, hi = spans.loc[b, ["chrom", "lo", "hi"]]
        for wl, W in WINDOWS.items():
            best, n = -np.inf, 0
            for cls in SIDES[side]:
                for a in axes:
                    s = scans[(cls, a)]
                    if W == 0:
                        v = s.blk.get(b, -np.inf); k = int(s.blkn.get(b, 0))
                    else:
                        v, k = s.best(C, lo - W, hi + W)
                    best = max(best, v - s.bar)
                    if a == axes[0]:
                        n += k
            rows.append(dict(block=b, window=wl, margin=best, n_window=n))
    return pd.DataFrame(rows)


def main():
    os.makedirs(OUT, exist_ok=True)
    rng = np.random.default_rng(SEED)
    B = pd.read_csv(f"{GC}/class_signal_blocks.csv"); B = B[B.scan == "GEA"]
    Cc = pd.read_csv(f"{GC}/class_signal_cells.csv"); Cc = Cc[Cc.scan == "GEA"]
    N = pd.read_csv(f"{GC}/gea_results_numbers.csv").set_index("key")
    ns = B[B.variant_class.isin(["smallindel", "sv"])]
    notsnp = set(ns[ns.status != "shared_with_snp"].block)
    assert len(notsnp) == N.numerator["blocks_not_snp"], (len(notsnp), N.numerator["blocks_not_snp"])
    snp_blocks = set(B[B.variant_class == "snp"].block); nonsnp_any = set(ns.block)
    snponly = snp_blocks - nonsnp_any
    cells_ns = Cc[Cc.variant_class.isin(["smallindel", "sv"]) & Cc.block.isin(notsnp)]
    cells_s = Cc[(Cc.variant_class == "snp") & Cc.block.isin(snponly)]
    T_ns = cells_ns.groupby("block").unit.apply(lambda s: sorted(set(s))).to_dict()
    T_s = cells_s.groupby("block").unit.apply(lambda s: sorted(set(s))).to_dict()
    assert set(T_ns) == notsnp and set(T_s) == snponly
    print(f"not-SNP blocks {len(notsnp)}, SNP-only blocks {len(snponly)}", flush=True)
    spans = block_spans()
    axes = sorted(set(cells_ns.unit) | set(cells_s.unit))
    scans = {}
    for a in axes:
        for cls in ("snp", "smallindel", "sv"):
            scans[(cls, a)] = Scan(cls, a)
        print(f"  {a} loaded", flush=True)
    R_ns = recover(T_ns, scans, spans, "snp").assign(panel="not-SNP blocks, recovered by SNPs")
    R_s = recover(T_s, scans, spans, "nonsnp").assign(panel="SNP-only blocks, recovered by indels / SVs")
    # chance: random blocks not significant for the recovering side, each with the axis set of a random target
    pool_all = spans.index.to_numpy()
    nulls = []
    for side, T, excl, lab in (("snp", T_ns, snp_blocks, "not-SNP blocks, recovered by SNPs"),
                               ("nonsnp", T_s, nonsnp_any, "SNP-only blocks, recovered by indels / SVs")):
        pool = pool_all[~np.isin(pool_all, list(excl))]
        sets = list(T.values())
        rb = rng.choice(pool, min(N_NULL, len(pool)), replace=False)
        T_null = {b: sets[i] for b, i in zip(rb, rng.integers(0, len(sets), len(rb)))}
        nulls.append(recover(T_null, scans, spans, side).assign(panel=lab))
    # price: blocks genome-wide the recovering side alone would call at each threshold (any axis used)
    price = {}
    for side, lab in (("snp", "not-SNP blocks, recovered by SNPs"), ("nonsnp", "SNP-only blocks, recovered by indels / SVs")):
        marg = pd.concat([scans[(c, a)].blk - scans[(c, a)].bar for c in SIDES[side] for a in axes], axis=1).max(1)
        price[lab] = {st: int((marg >= -st).sum()) for st in STEPS}
    rows = []
    for R, Rn in ((R_ns, nulls[0]), (R_s, nulls[1])):
        lab = R.panel.iloc[0]
        for wl in WINDOWS:
            r = R[R.window == wl]; n = Rn[Rn.window == wl]
            if True:                                                # reweight chance to the targets' record counts
                bt = pd.cut(r.n_window, COUNT_BINS, labels=False); bn = pd.cut(n.n_window, COUNT_BINS, labels=False)
                ft = np.bincount(bt, minlength=len(COUNT_BINS)) / len(bt)
                fn = np.bincount(bn, minlength=len(COUNT_BINS)) / len(bn)
                w = np.where(fn[bn] > 0, ft[bn] / np.maximum(fn[bn], 1e-12), 0.0)
            for st in STEPS:
                hit = (r.margin >= -st).to_numpy(); nh = (n.margin >= -st).to_numpy()
                k = int(hit.sum()); m = len(hit)
                rows.append(dict(panel=lab, window=wl, orders_below_bar=st, n_blocks=m, n_recovered=k,
                                 recovered=k / m, recovered_lo=_wilson(k, m)[0], recovered_hi=_wilson(k, m)[1],
                                 chance=float((w * nh).sum() / w.sum()),
                                 genome_blocks_called=price[lab][st]))
    T = pd.DataFrame(rows)
    T.to_csv(f"{OUT}/threshold_overlap.csv", index=False)
    pd.concat([R_ns, R_s]).to_csv(f"{OUT}/threshold_overlap_blocks.csv", index=False)
    plot(T, scans[("snp", axes[0])].bar, None)
    pd.set_option("display.width", 200)
    show = T[T.orders_below_bar.isin([0, 1, 2, 3, 4])]
    print(show.pivot_table(index=["panel", "window"], columns="orders_below_bar", values=["recovered", "chance"]).round(3))
    print(show[show.window == "same block"].pivot_table(index="panel", columns="orders_below_bar", values="genome_blocks_called"))


def _wilson(k, n, z=1.96):
    if n == 0:
        return np.nan, np.nan
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def plot(T, bar_snp, bar_ns):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    col = {"same block": "#1B5E20", "±10 kb": "#4C9A54", "±50 kb": "#9CCB9F"}
    panels = T.panel.unique()
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    for ax, lab, bar, side in zip(axs, panels, (bar_snp, bar_ns), ("SNP", "indel / SV")):
        t = T[T.panel == lab]
        for wl in WINDOWS:
            u = t[t.window == wl]
            ax.fill_between(u.orders_below_bar, u.recovered_lo * 100, u.recovered_hi * 100, color=col[wl], alpha=0.2, lw=0)
            ax.plot(u.orders_below_bar, u.recovered * 100, "-", lw=2, color=col[wl], label=f"{wl}")
            ax.plot(u.orders_below_bar, u.chance * 100, "--", lw=1.2, color=col[wl])
        ax.set_xlim(0, STEPS.max()); ax.set_ylim(0, 100)
        xt = np.arange(0, STEPS.max() + 0.01, 1)
        ax.set_xticks(xt); ax.set_xticklabels([f"{bar - x:.1f}" for x in xt] if side == "SNP" else [f"{int(x)}" for x in xt])
        ax.set_xlabel(f"{side} threshold, −log10 p (left = Bonferroni)" if side == "SNP" else
                      "indel / SV threshold, orders of magnitude below each class's Bonferroni")
        ax.annotate(lab, (0.02, 0.97), xycoords="axes fraction", va="top", fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
    axs[0].set_ylabel("blocks recovered, %")
    h, l = axs[0].get_legend_handles_labels()
    h.append(plt.Line2D([], [], color="0.4", ls="--")); l.append("dashed: chance (random blocks, matched)")
    axs[1].legend(h, l, frameon=False, fontsize=9, loc="lower right")
    fig.tight_layout()
    fig.savefig(f"{OUT}/threshold_overlap.png", dpi=200, transparent=True); fig.savefig(f"{OUT}/threshold_overlap.svg", transparent=True)


if __name__ == "__main__":
    main()
