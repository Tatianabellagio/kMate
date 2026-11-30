"""Founder genotypes at the GS-AOP 22 kb event (Chr4:1,353,800) and which founders have a long-read assembly.
Panel: KMATE_PANEL (lib.panel_vcf); the event's alleles are the member records of its unit (out{VSUF}/aop_unit_map.csv,
run aop_unit_map.py first). Writes 177_AOP1/scripts/out{lib.VSUF}/aop_founder_genotypes.csv. Env kmate."""
import os, sys, glob, pysam, pandas as pd
sys.path.insert(0, "/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/grenenet_selection")
import lib                                                  # noqa: E402
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = f"{HERE}/out{lib.VSUF}"; os.makedirs(OUT, exist_ok=True)
VCF = lib.panel_vcf("Chr4")                                 # the panel version's VCF
# which ALT alleles at the site ARE the 22 kb event / the +23.6 kb allele: the member records of their units on this panel
# (aop_unit_map.py: arch3 unit ids mapped by allele sequence), compared by (pos, REF, ALT) sequence -- not by a length window
sys.path.insert(0, f"{lib.GEA}/genes/convergence/v2")
import units as UN                                          # noqa: E402
_M = pd.read_csv(f"{OUT}/aop_unit_map.csv").set_index("configuration").unit.astype(int)
def _alleles(u):
    rows = UN.member_rows(int(u)); ch, ks = UN.panel_cols(rows); m = UN._store_index()[4]["Chr4"]
    return {(int(m["pos"][k]), str(m["ref"][k]), str(m["alt"][k])) for k in ks}
EVENT, OTHER = _alleles(_M["22 kb event"]), _alleles(_M["+23.6 kb allele"])
ASM_DIR = "/global/scratch/users/tbellg/pang/pang_1001gplus/20260209_Exposito-Alonso/chr_only"
MAP = pd.read_csv("/global/scratch/projects/fc_moilab/tbellg/kmate/data/sv_panel_to_accession_id.tsv", sep="\t", dtype=str)
vf = pysam.VariantFile(VCF); S = list(vf.header.samples)
rows = {s: {"founder": s} for s in S}
recs = []
for r in vf.fetch("Chr4", 1353799, 1353801):
    if r.pos != 1353800: continue
    for ai, a in enumerate(r.alts or (), 1):
        key = (r.pos, r.ref, a)
        tag = f"r{len(recs)}_{len(a) - len(r.ref):+d}"; recs.append((tag, len(a) - len(r.ref), key in EVENT, key in OTHER))
        for s in S:
            gt = r.samples[s].get("GT") or (None,)
            rows[s][tag] = None if gt[0] is None else int(gt[0] == ai)
D = pd.DataFrame(rows.values())
tags = [t for t, *_ in recs]
event = [t for t, _, ev, _ in recs if ev]
assert len(event) == len(EVENT), f"{len(event)} ALT records match the 22 kb event's {len(EVENT)} member alleles"
assert sum(o for *_, o in recs) == len(OTHER), "the +23.6 kb allele's member alleles are not all at the site"
D["n_called"] = D[tags].notna().sum(axis=1)
D["event_carrier"] = (D[event].fillna(0) > 0).any(axis=1)
D["other_allele"] = (D[[t for t in tags if t not in event]].fillna(0) > 0).any(axis=1)
D["status"] = D.apply(lambda r: "carrier" if r.event_carrier else ("other_allele" if r.other_allele else ("ref" if r.n_called > 0 else "no_call")), axis=1)
have = {os.path.basename(f).split(".")[0] for f in glob.glob(f"{ASM_DIR}/*.chr.fa")}
ids = dict(zip(MAP.Accession_ID, MAP.Assembly_ID)); names = dict(zip(MAP.Accession_ID, MAP.Accession_name))
D["asm"] = D.founder.map(lambda s: ids.get(s, s if s in have else None))
D["asm"] = D.asm.where(D.asm.isin(have))
D["name"] = D.founder.map(names)
print("records:", recs); print(D.status.value_counts().to_string())
print("with assembly:\n", D[D.asm.notna()].status.value_counts().to_string())
print(D[D.status.isin(["carrier", "other_allele"])][["founder", "name", "asm", "status"] + tags].to_string())
D.to_csv(f"{OUT}/aop_founder_genotypes.csv", index=False)
