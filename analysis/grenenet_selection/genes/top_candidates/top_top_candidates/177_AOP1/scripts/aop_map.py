#!/usr/bin/env python
"""Where the founders of each GS-AOP configuration come from, to compare with Katz et al. 2021 (Ler-like inversion
haplotype in Central and North Europe, AOP3-only haplotype along the Caspian, alkenyl continent-wide and fixed in Iberia /
the Mediterranean). Founder coordinates: the corrected 1001G / RegMap / GrENE-Net key file (aop_region.founder_climate).
Configurations as aop_configurations.py. Country outlines: Natural Earth 1:50m (ext/naturalearth, read as data).
A  founders coloured by configuration (no-call founders hollow);  B  founders measured by Katz et al. 2021 coloured by
chemotype, marker by configuration. Writes 177_AOP1/aop_map.{png,pdf} and scripts/out/aop_map_regions.csv. Env kmate."""
import os, sys, json
import numpy as np, pandas as pd, pysam, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = f"{HERE}/out"; FOLD = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import aop_region as CR                                     # noqa: E402  (founder_climate: lat / lon, chemotype)
CCOL = {"22 kb event": "#1F5FA8", "+23.6 kb allele": "#17A2B8", "Caspian rearrangement": "#E69F00", "Col-0 gene order": "0.55"}
MK = {"22 kb event": "D", "+23.6 kb allele": "s", "Caspian rearrangement": "^", "Col-0 gene order": "o"}
CHEMO = {"alkenyl": "#C0392B", "hydroxyalkyl": "#2E7D32", "methylsulfinyl": "#7D3C98"}
G = pd.read_csv(f"{OUT}/aop_founder_genotypes.csv")
vf = pysam.VariantFile(f"{CR.lib.PROJ}/panel/arch3/chr4/merged_231_chr4_final.vcf.gz")
casp = set()
for r in vf.fetch("Chr4", 1341933, 1341934):
    if r.pos == 1341934:
        for ai, a in enumerate(r.alts, 1):
            if len(r.ref) == 11867 and len(a) == 28530:
                casp |= {int(s) for s in vf.header.samples if (r.samples[s].get("GT") or (None,))[0] == ai}
def conf(row):
    if row.status == "carrier": return "22 kb event"
    if row.status == "other_allele": return "+23.6 kb allele"
    if row.founder in casp: return "Caspian rearrangement"
    return "Col-0 gene order" if row.status == "ref" else "no call"
G["conf"] = G.apply(conf, axis=1)
C = CR.founder_climate(G.founder.to_numpy()); G["lat"] = C.lat.to_numpy(); G["lon"] = C.lon.to_numpy(); G["chemo"] = C.chemotype.to_numpy()
def region(lat, lon):
    if lon > 30: return "East (Caucasus, Caspian, Central Asia)"
    if lat < 44.5 and lon < 3.5: return "Iberia"
    if lat < 44.5: return "Mediterranean"
    if lat >= 54: return "North (Scandinavia, Baltic, UK north)"
    return "Central Europe"
G["region"] = [region(a, b) if np.isfinite(a) else "no coordinates" for a, b in zip(G.lat, G.lon)]
T = pd.crosstab(G.region, G.conf); T.to_csv(f"{OUT}/aop_map_regions.csv")
pd.set_option("display.width", 200); print(T.to_string())
print(G[G.conf.isin(["22 kb event", "+23.6 kb allele", "Caspian rearrangement"])].groupby("conf")[["lat", "lon"]].describe().round(1).to_string())

geo = json.load(open(f"{HERE}/ext/naturalearth/ne_50m_admin_0_countries.geojson"))
def draw_land(a):
    for f in geo["features"]:
        g = f["geometry"]; polys = g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
        for poly in polys:
            a.add_patch(Polygon(np.array(poly[0]), closed=True, facecolor="#F2F2F2", edgecolor="0.7", lw=0.3, zorder=0))
EXT = (-12, 58, 33, 66)                                    # lon, lat window (Europe to the Caspian)
out_ = G[(G.lon < EXT[0]) | (G.lon > EXT[1]) | (G.lat < EXT[2]) | (G.lat > EXT[3])]
fig, ax = plt.subplots(1, 2, figsize=(11, 4.9), gridspec_kw=dict(wspace=0.05))
for a in ax:
    draw_land(a); a.set_xlim(EXT[0], EXT[1]); a.set_ylim(EXT[2], EXT[3]); a.set_aspect(1 / np.cos(np.deg2rad(48)))
    a.set_xticks([]); a.set_yticks([])
    for s_ in a.spines.values(): s_.set_color("0.75")
# A configurations
a = ax[0]
d = G[G.conf == "no call"]; a.scatter(d.lon, d.lat, s=12, facecolor="white", edgecolor="0.6", lw=0.6, zorder=2, label=f"no call ({len(d)})")
for k in ["Col-0 gene order", "22 kb event", "+23.6 kb allele", "Caspian rearrangement"]:
    d = G[G.conf == k]
    a.scatter(d.lon, d.lat, s=14 if k == "Col-0 gene order" else 34, marker=MK[k], color=CCOL[k], edgecolor="white", lw=0.4,
              zorder=3 if k == "Col-0 gene order" else 5, label=f"{k} ({len(d)})")
a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=3, fontsize=6.5, frameon=False, handletextpad=0.3)
a.annotate("A", xy=(0.01, 0.99), xycoords="axes fraction", va="top", fontsize=10)
# B chemotypes
a = ax[1]
for k in ["Col-0 gene order", "22 kb event", "+23.6 kb allele", "Caspian rearrangement"]:
    d = G[(G.conf == k) & G.chemo.isin(list(CHEMO))]
    a.scatter(d.lon, d.lat, s=14 if k == "Col-0 gene order" else 34, marker=MK[k], c=[CHEMO[c] for c in d.chemo], edgecolor="white",
              lw=0.4, zorder=3 if k == "Col-0 gene order" else 5)
from matplotlib.lines import Line2D
hs = [Line2D([], [], marker="o", ls="", color=c, ms=5, label=k) for k, c in CHEMO.items()]
hs += [Line2D([], [], marker=MK[k], ls="", mfc="white", mec="0.3", ms=5, label=k) for k in MK]
a.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=4, fontsize=6.5, frameon=False, handletextpad=0.3)
a.annotate("B", xy=(0.01, 0.99), xycoords="axes fraction", va="top", fontsize=10)
if len(out_):
    oc = out_.conf.value_counts()
    fig.text(0.13, 0.01, f"{len(out_)} founders outside the map, none of them carriers ("
             + ", ".join(f"{n} {k}" for k, n in oc.items()) + "), mostly Central Asia", fontsize=6, color="0.4")
for ext in ("png", "pdf"): fig.savefig(f"{FOLD}/aop_map.{ext}", dpi=300, bbox_inches="tight")
print("wrote", f"{FOLD}/aop_map.png", "| outside window:", len(out_))
