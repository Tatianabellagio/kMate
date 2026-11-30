#!/usr/bin/env python
"""FLK-ONLY: does the FLK promoter insertion line up with FLC expression? (FLK represses FLC: autonomous pathway)

1001T rosette RNA-seq (the matrix behind the evidence sheet's expression panel), same carrier split as the sheet.
  A  FLK expression, carriers vs non-carriers
  B  FLC (AT5G10140) expression, carriers vs non-carriers
  C  FLK against FLC per accession, carriers and the eastern non-carriers named
Eastern non-carriers (founders east of 40 E) are marked separately: the 8 carriers with RNA are all eastern
(Russia, Kyrgyzstan, Turkey), so the carrier contrast is also an east-west contrast; only 2 eastern non-carriers
have RNA. Tests: Mann-Whitney, and the lineage-control p of the sheet (carrier_expression_test.control_matrix).

Usage: PY flc_expression_FLK.py        writes top_top_candidates/225_FLK/flc_expression.{png,pdf}
env: kmate. Compute node.
"""
import os, sys, json
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
FOLDER = os.path.dirname(os.path.abspath(__file__))        # FLK's dossier folder: this script lives here, with the sheet script it reads
_g = FOLDER
while os.path.basename(_g) != "genes": _g = os.path.dirname(_g)   # survives the folder being moved
HERE = os.path.join(_g, "convergence")
GS = os.path.abspath(os.path.join(HERE, "..", ".."))
for p in (FOLDER, HERE, GS, f"{GS}/notebooks", f"{GS}/genes/dissection"):
    if p not in sys.path: sys.path.insert(0, p)
import evidence_FLK as F                                          # noqa: E402  (FLK's own sheet script, same folder)
import carrier_expression_test as CT                             # noqa: E402
import flowering_time_test as FT                                 # noqa: E402
import plot_theme as TH                                          # noqa: E402

GENES = {"FLK": "AT3G04610", "FLC": "AT5G10140"}
EAST = 40.0                                                      # longitude splitting the eastern lineage
C_EAST = TH.TAG


def lineage_p(v, cc, rr, p):
    CTL = CT.control_matrix()
    pc = np.array([CT.mw(CTL[g].reindex(cc).values, CTL[g].reindex(rr).values) for g in CTL.columns])
    pc = pc[np.isfinite(pc)]
    return (np.sum(pc <= p) + 1) / (len(pc) + 1)


def main():
    TH.apply()
    c = json.load(open(f"{FOLDER}/candidate.json"))
    car, ref = F.carriers(c)
    R = F.cpm_rows(list(GENES.values()))
    meta = pd.read_csv(FT.FT["FT10"]).set_index("accession_id")[["accession_name", "accession_longitude"]]
    D = pd.DataFrame({s: CT.detected(R[g]) for s, g in GENES.items()}).join(meta)
    D["grp"] = np.where(D.index.isin(car), "car", np.where(D.index.isin(ref), "non", ""))
    D = D[D.grp != ""]
    D["east"] = D.accession_longitude > EAST
    for s in GENES: D[f"l{s}"] = np.log2(D[s] + 1)
    sel = {"non": (D.grp == "non") & ~D.east, "east": (D.grp == "non") & D.east, "car": D.grp == "car"}
    sty = {"non": dict(color=TH.FAINT, marker="o", s=14, label="non-carriers"),
           "east": dict(color=C_EAST, marker="D", s=26, label=f"non-carriers east of {EAST:.0f}°E"),
           "car": dict(color=TH.ACCENT, marker="o", s=26, label="carriers")}

    fig, ax = plt.subplots(1, 3, figsize=(12.5, 4.2), gridspec_kw=dict(width_ratios=[1, 1, 1.25], wspace=0.42))
    rng = np.random.default_rng(0)
    for i, s in enumerate(GENES):
        a = ax[i]; d = D.dropna(subset=[s])
        cc = list(d.index[d.grp == "car"]); rr = list(d.index[d.grp == "non"])
        for x, grp in ((0, "non"), (1, "car")):
            y = d.loc[d.grp == grp, f"l{s}"]
            a.boxplot([y], positions=[x], widths=0.45, showfliers=False, medianprops=dict(color=TH.LABEL, lw=1.4),
                      boxprops=dict(color=TH.MUTED), whiskerprops=dict(color=TH.MUTED), capprops=dict(color=TH.MUTED))
        for k in ("non", "east", "car"):
            y = d.loc[sel[k].reindex(d.index, fill_value=False), f"l{s}"]
            x = (1 if k == "car" else 0) + rng.uniform(-0.14, 0.14, len(y))
            a.scatter(x, y, color=sty[k]["color"], marker=sty[k]["marker"], s=sty[k]["s"], alpha=0.85,
                      edgecolor="white", lw=0.5, zorder=3 + (k != "non"))
        p = CT.mw(d.loc[cc, s].values, d.loc[rr, s].values)
        fold = d.loc[cc, s].median() / d.loc[rr, s].median()
        a.set_xticks([0, 1]); a.set_xticklabels([f"non-carriers\n(n={len(rr)})", f"carriers\n(n={len(cc)})"])
        a.set_xlim(-0.6, 1.6); a.set_ylabel(f"{s} expression, log2(CPM + 1)")
        TH.grid_only(a, "y")
        a.set_ylim(a.get_ylim()[0], a.get_ylim()[1] + 0.12 * np.ptp(a.get_ylim()))   # headroom: the note never sits on data
        TH.note(a, f"carriers {fold:.2f}× non-carriers (medians)\nMann-Whitney p = {p:.2g}\nlineage p = {lineage_p(d[s], cc, rr, p):.2g}",
                x=0.98, y=0.99, ha="right", color=TH.LABEL)
        TH.panel(a, "AB"[i], y=1.10)

    a = ax[2]; d = D.dropna(subset=["FLK", "FLC"])
    for k in ("non", "east", "car"):
        m = sel[k].reindex(d.index, fill_value=False)
        a.scatter(d.loc[m, "lFLK"], d.loc[m, "lFLC"], color=sty[k]["color"], marker=sty[k]["marker"], s=sty[k]["s"],
                  alpha=0.85, edgecolor="white", lw=0.5, zorder=3 + (k != "non"), label=f"{sty[k]['label']} ({int(m.sum())})")
    OFF = {"Xan-1": (-5, 3, "right"), "Basta-1": (-5, 0, "right"), "Noveg-2": (0, 9, "center"),
           "Lesno-2": (5, -4, "left")}                           # hand-placed where the default offset collides
    for acc, r in d[d.grp.eq("car") | (d.grp.eq("non") & d.east)].iterrows():
        dx, dy, ha = OFF.get(r.accession_name, (5, 2, "left"))
        a.annotate(r.accession_name, (r.lFLK, r.lFLC), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center",
                   fontsize=7.5, color=TH.LABEL)
    rho, prho = stats.spearmanr(d.FLK, d.FLC)
    a.set_xlabel("FLK expression, log2(CPM + 1)"); a.set_ylabel("FLC expression, log2(CPM + 1)")
    TH.grid_only(a, "both")
    a.legend(loc="lower left", frameon=False, handletextpad=0.2, borderaxespad=0.2)
    TH.note(a, f"all accessions: Spearman ρ = {rho:+.2f} (p = {prho:.2g}, n = {len(d)})".replace("-", "–"),
            x=0.98, y=1.04, ha="right", color=TH.LABEL)
    TH.panel(a, "C", y=1.10)
    for ext in ("png", "pdf"):
        fig.savefig(f"{FOLDER}/flc_expression.{ext}", dpi=170, bbox_inches="tight")
    plt.close(fig)
    print(f"wrote {FOLDER}/flc_expression.{{png,pdf}}")


if __name__ == "__main__":
    main()
