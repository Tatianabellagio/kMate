#!/usr/bin/env python
"""Are promoter hits more likely than tested promoter variants to touch open chromatin or change TF binding?
One variant class per run: `sv` (Truvari events) or `smallindel` (records, <= 50 bp).

Universe: every unit of that class the GEA tested (results{VSUF}/gea_hit_landscape.csv.gz, tile_cr50{VSUF}: MAF >= 0.05, founder
call rate >= 0.50), with the GEA's own hit call (raw LFMM, Bonferroni on any of 22 axes) and its region (promoter =
<= 1 kb upstream of a TSS, outside any gene body; the landscape notebook's classifier). MNPs are set aside.

Two regulatory read-outs per unit, on its EXACT representative allele -- `rep` in nonsnp_event_units.npz -> panel record
(v2/units.panel_cols) -> that record's REF/ALT sequence in the panel meta (panel record k is the k-th (record, ALT) pair
of the VCF; verified). Until 2026-10-11 the allele was looked up by (pos, ref_len, alt_len) and the FIRST VCF match
taken, which for 0.8% of SV events named an allele of a different event -- and for small indels, where two same-length
alleles at one position are separate units, would have been the multiallelic trap outright.
  ATAC   the multi-tissue peak union (atac_overlap.load_peaks / peak_overlap): does the REF footprint touch a peak, and
         in how many of flower / leaf / root / shoot. Every unit.
  TFBS   REF-vs-ALT motif turnover (tfbs_turnover.run_one: +-400 bp, FIMO p < 1e-4, q < 0.005, low-complexity
         dropped), repeat-tract matches removed (tfbs_turnover.clean_counts). Lost / gained are REF -> ALT (Col-0 ->
         non-Col-0); `*_minor` re-expresses them for the founder-minor allele (swapped where Col-0's allele is minor).
         Scope: sv -- every event; smallindel -- every promoter unit, every hit, and a seeded random N_SAMPLE of the
         other non-hits (sampling on hit status leaves an odds ratio unbiased; the non-hit shares are of the sample).

Test (step `test`): hit vs tested non-hit, Mantel-Haenszel odds ratio over size x MAF x type strata with a 95% LD-block
bootstrap CI (gea_region_by_axis.or_with_ci, as the notebook), within promoter units, non-promoter units and all units,
for: touches an ATAC peak; peak in >= 2 tissues; any clean motif turnover; any motif lost; any motif gained.
Raw p; no correction.

Steps:  build CLS                 universe + ATAC                -> results{VSUF}/gea_<cls>_regulatory_universe.csv
        tfbs  CLS WORKER NWORKERS motif turnover, this share     -> results{VSUF}/tfbs/gea_<cls>_units/_summary_<w>.csv
        test  CLS                 merge + tests                  -> results{VSUF}/gea_<cls>_regulatory_{units,tests}.csv
Panel version: KMATE_PANEL (lib.py). Every path is the panel version's: results{lib.VSUF}/ (in and out), the event units
lib.SV_ADAPTIVE/nonsnp_event_units.npz, the alleles from lib.var_pa_prefix(chrom).meta.npz (arch3v2 since 2026-10-22).
Genome, motifs, FIMO and the ATAC peaks are panel-independent. Driver: _submit_gea_promoter_regulatory.sh.
env: kmate (+ meme for FIMO). Compute node; `tfbs` as an array job.
"""
import os, sys, glob
import numpy as np, pandas as pd, pysam

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, f"{HERE}/v2"); sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..")))
import lib                                                       # noqa: E402
import atac_overlap as AO                                        # noqa: E402
import gea_region_by_axis as GR                                  # noqa: E402

RES = f"{HERE}/results{lib.VSUF}"                                 # the panel version's (KMATE_PANEL)
lib.check_version_dir(RES, "results")
UNITS_NPZ = f"{lib.SV_ADAPTIVE}/nonsnp_event_units.npz"           # the panel version's event units
# size strata: gea_region_by_axis.SIZE_BINS puts every SV in two bins (50-499, >= 500), too coarse when motif turnover
# scales with the length of sequence that changes; small indels get their own finer bins
SIZE_BINS = {"sv": [50, 100, 250, 500, 1000, 3000, np.inf], "smallindel": [1, 2, 4, 10, 25, 51]}
N_SAMPLE = 25_000
LABEL = {"sv": "SVs", "smallindel": "small indels"}


def paths(cls):
    return (f"{RES}/gea_{cls}_regulatory_universe.csv", f"{RES}/tfbs/gea_{cls}_units",
            f"{RES}/gea_{cls}_regulatory_units.csv", f"{RES}/gea_{cls}_regulatory_tests.csv")


def build(cls):
    UNIV = paths(cls)[0]
    U = pd.read_csv(f"{RES}/gea_hit_landscape.csv.gz")
    U = U[(U.cls == cls) & U.kind.isin(["deletion", "insertion"])].copy()
    assert U.unit.is_unique
    U["promoter"] = U.tier_1kb.eq("3_promoter")
    assert U.tier_1kb.notna().all(), "units without a region call"
    P = AO.peak_overlap(AO.load_peaks(), U.chrom.to_numpy(), U.pos.to_numpy(), U.ref_len.to_numpy())
    U["atac_tissues"] = P["atac_n_tissues"].to_numpy()
    E = np.load(UNITS_NPZ)
    u = U.unit.to_numpy()
    U["col0_minor"] = E["n"][u] > E["ncal"][u] / 2
    U["rep_row"] = E["rep"][u]
    if cls == "sv":
        U["tfbs_scope"] = 1
    else:
        rng = np.random.default_rng(0)
        other = U.index[~U.promoter & ~U.hit].to_numpy()
        U["tfbs_scope"] = (U.promoter | U.hit).astype(int)
        U.loc[rng.choice(other, min(N_SAMPLE, len(other)), replace=False), "tfbs_scope"] = 1
    cols = ["unit", "rep_row", "chrom", "pos", "ref_len", "alt_len", "kind", "size", "MAF", "block", "hit", "hit_axes",
            "min_p", "tier_1kb", "promoter", "atac_tissues", "col0_minor", "tfbs_scope"]
    U[cols].to_csv(UNIV, index=False)
    print(f"{len(U):,} {LABEL[cls]}; promoter {int(U.promoter.sum()):,} ({int((U.promoter & U.hit).sum())} hits); "
          f"ATAC-touching {int((U.atac_tissues > 0).sum()):,}; TFBS scope {int(U.tfbs_scope.sum()):,}")


def exact_alleles(U):
    """(ref, alt) sequence of each unit's representative record, from the panel meta (never a coordinate lookup)."""
    import units as UN
    ch, col = UN.panel_cols(U.rep_row.to_numpy())
    ref = np.empty(len(U), object); alt = np.empty(len(U), object)
    for C in np.unique(ch):
        m = ch == C
        meta = np.load(f"{lib.var_pa_prefix(C)}.meta.npz", allow_pickle=True)   # the panel version's records
        k = col[m]
        assert (meta["pos"][k] == U.pos.to_numpy()[m]).all(), f"{C}: panel record pos differs from the GEA row"
        ref[m] = [str(s).upper() for s in meta["ref"][k]]; alt[m] = [str(s).upper() for s in meta["alt"][k]]
    ok = (np.char.str_len(ref.astype(str)) == U.ref_len.to_numpy()) & (np.char.str_len(alt.astype(str)) == U.alt_len.to_numpy())
    assert ok.all(), f"{int((~ok).sum())} representative alleles whose sequence lengths differ from the GEA row"
    return ref, alt


def tfbs(cls, worker, nworkers):
    import tfbs_turnover as TF
    UNIV, TFDIR = paths(cls)[:2]
    TF.OUT = TFDIR; os.makedirs(TFDIR, exist_ok=True)
    U = pd.read_csv(UNIV)
    U = U[U.tfbs_scope == 1].reset_index(drop=True).iloc[worker::nworkers].reset_index(drop=True)
    ref, alt = exact_alleles(U)
    cur = {}
    TF.fetch_allele = lambda chrom, pos, rl, al: (cur["ref"], cur["alt"])   # the unit's own allele, set per unit below
    fa = pysam.FastaFile(TF.REF_FA)
    rows = []
    for i, d in enumerate(U.itertuples()):
        tag = f"unit{d.unit}"
        for suf in ("_hits.csv", "_turnover.csv"):                         # no stale file from an earlier run is ever read
            if os.path.exists(f"{TFDIR}/{tag}{suf}"):
                os.remove(f"{TFDIR}/{tag}{suf}")
        cur.update(ref=ref[i], alt=alt[i])
        rec = pd.Series(dict(symbol=tag, target_gene=tag, chrom=d.chrom, pos=int(d.pos), ref_len=int(d.ref_len),
                             alt_len=int(d.alt_len), set=f"gea_{cls}", ftier=""))
        try:
            res = TF.run_one(rec, 400, 1e-4, TF.FIMO, fa)
        except BaseException as e:                                 # noqa: BLE001  (FIMO failures raise SystemExit)
            print(f"  {tag}: {e}"); res = None
        if not res:
            rows.append(dict(unit=d.unit, tfbs_ok=False)); continue
        nl, ng, fam = TF.clean_counts(tag)
        rows.append(dict(unit=d.unit, tfbs_ok=True, tfbs_n_ref=res["n_ref_hits"], tfbs_lost=nl, tfbs_gained=ng,
                         tfbs_lost_families=fam, tfbs_repeat_hits=res["n_repeat_tract_hits"]))
    pd.DataFrame(rows).to_csv(f"{TFDIR}/_summary_{worker}.csv", index=False)
    print(f"worker {worker}: {len(rows)} units, {sum(r['tfbs_ok'] for r in rows)} scanned")


def test(cls):
    UNIV, TFDIR, OUT_U, OUT_T = paths(cls)
    U = pd.read_csv(UNIV)
    S = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{TFDIR}/_summary_*.csv"))], ignore_index=True)
    U = U.merge(S, on="unit", how="left", validate="1:1")
    assert (U.tfbs_scope == 1).sum() == U.tfbs_ok.notna().sum(), "a scoped unit has no motif-scan summary row"
    sw = U.col0_minor.astype(bool)
    U["tfbs_lost_minor"] = np.where(sw, U.tfbs_gained, U.tfbs_lost)     # the minor allele's view of the change
    U["tfbs_gained_minor"] = np.where(sw, U.tfbs_lost, U.tfbs_gained)
    U["atac_any"] = U.atac_tissues > 0
    U["atac_2plus"] = U.atac_tissues >= 2
    ok = U.tfbs_ok.fillna(False).astype(bool)
    for c, v in [("tfbs_any", (U.tfbs_lost + U.tfbs_gained) > 0), ("tfbs_lost_any", U.tfbs_lost_minor > 0),
                 ("tfbs_gained_any", U.tfbs_gained_minor > 0)]:
        U[c] = v.where(ok)                                             # NaN where not scanned, never False
    U["stratum"] = (pd.cut(U["size"], SIZE_BINS[cls], labels=False, right=False).astype(str) + "|"
                    + pd.cut(U.MAF, GR.MAF_BINS, labels=False, include_lowest=True).astype(str) + "|" + U.kind)
    assert not U.stratum.str.contains("nan").any(), "a unit falls outside the size / MAF bins"
    rng = np.random.default_rng(1); rows = []
    L = LABEL[cls]

    def one(D, feat, label):
        D = D[D[feat].notna()].assign(_x=lambda x: x[feat].astype(bool))
        o, lo, hi, p = GR.or_with_ci(D, "_x", "hit", rng)               # odds of the feature, hit vs not
        h, n = D[D.hit], D[~D.hit]
        rows.append(dict(set=label, feature=feat, hits=len(h), hits_with=int(h._x.sum()), share_hits=h._x.mean(),
                         tested=len(n), tested_with=int(n._x.sum()), share_tested=n._x.mean(), OR=o, lo=lo, hi=hi, p=p))

    for f in ["atac_any", "atac_2plus", "tfbs_any", "tfbs_lost_any", "tfbs_gained_any"]:
        one(U, f, f"all {L}"); one(U[~U.promoter], f, f"non-promoter {L}"); one(U[U.promoter], f, f"promoter {L}")
    R = pd.DataFrame(rows)
    R.to_csv(OUT_T, index=False)
    U.to_csv(OUT_U, index=False)
    pd.set_option("display.width", 220)
    print(R.assign(**{c: R[c].round(3) for c in ["share_hits", "share_tested", "OR", "lo", "hi", "p"]}).to_string(index=False))
    print(f"\nscanned {int(ok.sum()):,} of {len(U):,} units. Context, tested {L} (no hit split), promoter vs not "
          f"(motif columns: scanned units only{'; non-promoter = the random sample + hits' if cls != 'sv' else ''}):")
    print(U.groupby("promoter")[["atac_any", "atac_2plus", "tfbs_any", "tfbs_lost_any", "tfbs_gained_any"]]
          .mean().round(3).to_string())


if __name__ == "__main__":
    step, cls = sys.argv[1], sys.argv[2]
    assert cls in SIZE_BINS, cls
    if step == "build": build(cls)
    elif step == "test": test(cls)
    else: tfbs(cls, int(sys.argv[3]), int(sys.argv[4]))
