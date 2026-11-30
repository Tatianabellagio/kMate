"""AOP1 (22 kb event) frequency change vs climate PC3, per garden, with named sites and each garden tagged by region.
Prints the per-garden rise/fall so we can see exactly where the hydroxyalkyl allele went up or down and relate it to
Katz's chemotype cline (hydroxyalkyl common in continental Europe, absent from the Mediterranean). Marker shape = region
(US introduced range / Mediterranean / continental-N Europe / other); fill = climate colour. No chart title, transparent.
    KMATE_PANEL=arch3v2 python defense_slides/make_aop_sites_scatter.py   (compute node, env kmate)
Writes examples/AOP1/AOP1_sites_scatter.{png,svg}."""
import importlib.util, json, os, sys
import numpy as np, pandas as pd
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import slide_style as S  # noqa: E402

GENE = f"{S.G}/genes/top_candidates/top_top_candidates/177_AOP1"
spec = importlib.util.spec_from_file_location("evidence_AOP1", f"{GENE}/evidence_AOP1.py")
M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
c = json.load(open(f"{GENE}/candidate.json"))
D, p0, cl = M.garden(c, "pc3")
gm = D.groupby("site").agg(af=("af", "mean"), clim=("clim", "first"), n=("af", "size"))
gm["fc"] = (gm.af - p0) * 100

NAMES = {1: "Tübingen", 2: "Montpellier", 4: "Cadiz", 5: "Madrid", 10: "Texas", 11: "Missouri", 12: "New York",
         13: "Texas", 23: "Minnesota", 24: "Austria", 25: "Munich", 26: "Negev", 27: "Estonia", 28: "N. Carolina",
         32: "Mallorca", 37: "Bergen", 42: "Warsaw", 43: "Lesbos", 45: "Madrid", 46: "Würzburg", 48: "Vermont",
         49: "Konstanz", 52: "Halle"}
US = {10, 11, 12, 13, 23, 28, 48}
MEDIT = {2, 4, 5, 32, 43, 45}                        # Iberia + Mediterranean Basin (Katz: alkenyl, OH absent)
def region(s):
    s = int(s)
    return "US (introduced)" if s in US else ("Mediterranean" if s in MEDIT else ("Israel" if s == 26 else "Continental / N Europe"))
gm["name"] = [NAMES.get(int(s), f"site{int(s)}") for s in gm.index]
gm["region"] = [region(s) for s in gm.index]

r = float(np.corrcoef(gm.clim, gm.fc)[0, 1]); b, a0 = np.polyfit(gm.clim, gm.fc, 1)
print(f"p0={p0:.4f}  gardens={len(gm)}  r(PC3,fc)={r:+.2f}")
print(gm.sort_values("fc", ascending=False)[["name", "region", "clim", "fc", "n"]].round(2).to_string())
print("\nROSE (fc > +5%):")
print(gm[gm.fc > 5].sort_values("fc", ascending=False)[["name", "region", "fc"]].round(1).to_string())
print("\nFELL (fc < -5%):")
print(gm[gm.fc < -5].sort_values("fc")[["name", "region", "fc"]].round(1).to_string())

# ---- plot
norm, cmap = M.TH.climate_norm("pc3"), M.TH.climate_cmap("pc3")
MK = {"US (introduced)": "s", "Mediterranean": "D", "Continental / N Europe": "o", "Israel": "X"}
fig, ax = plt.subplots(figsize=(7.4, 5.2))
ax.set_facecolor("white"); ax.grid(True, color="0.93", lw=0.6, zorder=0)
xs = np.array([gm.clim.min(), gm.clim.max()]); ax.plot(xs, a0 + b * xs, color="0.25", lw=2.0, zorder=2)
ax.axhline(0, color="0.6", ls=(0, (3, 2)), lw=0.9, zorder=1)
for reg, mk in MK.items():
    d = gm[gm.region == reg]
    ax.scatter(d.clim, d.fc, s=90, marker=mk, c=cmap(norm(d.clim)), edgecolors="0.3", lw=0.6, zorder=3, label=reg)
LABEL = {"Texas", "N. Carolina", "Cadiz", "Mallorca", "Lesbos", "Madrid", "Tübingen", "Munich", "Estonia", "Negev", "Missouri", "Vermont"}
for s, row in gm.iterrows():
    if row["name"] in LABEL:
        ax.annotate(row["name"], (row.clim, row.fc), textcoords="offset points", xytext=(6, 4), fontsize=8, color="0.25")
ax.set_xlabel("Climate PC3  (hot summers →)", fontsize=12); ax.set_ylabel("Frequency change (p − p0), %", fontsize=12)
ax.tick_params(labelsize=10); ax.text(0.03, 0.97, f"r = {r:+.2f}", transform=ax.transAxes, va="top", fontsize=12, color="0.2")
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
ax.legend(frameon=False, fontsize=8.5, loc="lower right", handletextpad=0.3)
out = os.path.join(HERE, "examples", "AOP1"); os.makedirs(out, exist_ok=True)
for ext in ("png", "svg"):
    fig.savefig(os.path.join(out, f"AOP1_sites_scatter.{ext}"), dpi=200, transparent=True, bbox_inches="tight", pad_inches=0.1)
print("\nwrote examples/AOP1/AOP1_sites_scatter.{png,svg}")
