#!/usr/bin/env python
"""Inputs of the SV burden models: one founder table, one fitness table, and one burden table per model.

A founder's burden for a class of SV events is the number of those events at which it carries the minor allele.
Events: called in at least 90% of founders, minor allele carried by at least two (the catalog's `passes`), insertions and
deletions pooled. Each event has one location (catalog `context`: CDS > UTR > intron > reference TE > promoter >
intergenic) and one content: for model 2 at least half TE or not; for model 3 TE sequence (at least 10% TE, no gene) /
carries a gene / other (less than 10% TE, no gene). An SV that carries a gene and is at least half TE is TE in model 2
and gene in model 3.

Writes results/:
  founders.csv   founder, long_read (own assembly, 78), origin_bio1, snp_cds (coding SNP minor alleles carried)
  fitness.csv    founder, garden, garden_bio1, y = log((h_end + eps) / (h_seed + eps)), 231 founders x 30 gardens (site 33 excluded, lib.EXCLUDED_SITES)
  model1.csv     one burden per location                        (sv_CDS, sv_UTR, sv_intron, sv_TE, sv_promoter, sv_intergenic)
  model2.csv     each location split into TE / non-TE content   (sv_TEcds ... sv_nTEintergenic)
  model3.csv     each location split into TE / gene / other     (sv_aTEcds ... sv_othintergenic)
  model1_freq.csv, model1_size.csv   model 1 with coding SVs split rare / common (minor-allele count 2-12 / 13+)
                                     or short / long (< 500 / >= 500 bp)
Equal-size tables are made on demand: `python build_tables.py thin <model1|model2> <seed>`, every class cut to the size of
the smallest (`<model>_thin_s<seed>.csv`).

Every table is checked: each event in exactly one class, and the burdens add up to the events' minor-allele carriers.
Env: basic. Usage: python build_tables.py   |   python build_tables.py thin model1 7
"""
import os, sys
import numpy as np, pandas as pd
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
import lib                                                                             # KMATE_PANEL picks the panel version
OUT = lib.BURDEN_RESULTS
SA = lib.SV_ADAPTIVE                                                                   # the event tables (inputs)
FITNESS = f"{lib.FITNESS_DIR}/founder_site_dh.npz"
EPS = 1e-5
LOCATIONS = {"CDS": "cds", "UTR": "utr", "intron": "intron", "TE": "rte", "promoter": "promoter", "intergenic": "intergenic"}
MODEL3_GROUP = {"TE": "aTE", "partialTE": "aTE", "gene": "gn", "geneTE": "gn", "other": "oth"}


def founders():
    F = pd.read_csv(f"{SA}/sv_origin_partition_founders.csv", dtype={"founder": str})
    snp = pd.read_csv(f"{OUT}/founder_snps.csv", dtype={"founder": str})                    # founder_snps.py
    F = F.merge(snp, on="founder", how="left", validate="1:1")
    assert F.snp_cds.notna().all() and F.is_cactus.sum() == 78
    return pd.DataFrame({"founder": F.founder, "long_read": F.is_cactus.astype(int), "origin_bio1": F.bio1,
                         "snp_cds": F.snp_cds.astype(int)})


def fitness(F):
    Z = np.load(FITNESS, allow_pickle=True)
    assert (Z["founders"].astype(str) == F.founder.to_numpy()).all()
    assert not set(Z["sites"].astype(int).tolist()) & lib.EXCLUDED_SITES, f"{FITNESS} holds an excluded site (lib.EXCLUDED_SITES): rerun ecotype_fitness.py"
    y = np.log((Z["H0"][None, :] + Z["DH_rel"] + EPS) / (Z["H0"][None, :] + EPS))        # gardens x founders
    return pd.DataFrame({"founder": np.tile(F.founder.to_numpy(), len(Z["sites"])),
                         "garden": np.repeat(Z["sites"].astype(int), len(F)),
                         "garden_bio1": np.repeat(Z["bio1"].astype(float), len(F)), "y": y.ravel()})


def events():
    """The passing events in the order of the carrier matrix, and the matrix itself (founders x events, minor allele)."""
    Z = np.load(f"{SA}/sv_event_carriers.npz", allow_pickle=True)
    carriers = sp.csr_matrix((Z["minor_data"].astype(float), Z["minor_indices"], Z["minor_indptr"]), shape=tuple(Z["shape"])).T.tocsr()
    E = pd.read_csv(f"{SA}/sv_event_classes.csv").set_index("key").loc[Z["key"]].reset_index()
    loc = pd.read_csv(f"{SA}/sv_event_catalog.csv", usecols=["key", "context"]).set_index("key").context.reindex(E.key)
    E["location"] = loc.map(LOCATIONS).to_numpy()
    E["mac"] = np.asarray(carriers.sum(0)).ravel()
    assert E.location.notna().all() and E.passes.astype(bool).all() and (E.mac >= 2).all()
    return E, carriers, Z["founder"].astype(str)


def classes(E, model):
    """{term: boolean mask over events}, in a fixed order (the order also fixes the equal-size draws)."""
    te, at = E.te.astype(bool), lambda l: E.location == l
    loc = list(LOCATIONS.values())
    if model == "model1":
        return {f"sv_{name}": at(l) for name, l in LOCATIONS.items()}
    if model == "model2":
        return {f"sv_{c}{l}": at(l) & (te == (c == "TE")) for c in ("TE", "nTE") for l in loc}
    if model == "model3":
        g = E.content.map(MODEL3_GROUP)
        return {f"sv_{c}{l}": at(l) & (g == c) for c in ("aTE", "gn", "oth") for l in loc}
    split = {"model1_freq": ("rare", "common", E.mac <= 12), "model1_size": ("lt500", "ge500", E.size_bp < 500)}[model]
    T = classes(E, "model1"); cds = T.pop("sv_CDS")
    return {f"sv_CDS_{split[0]}": cds & split[2], f"sv_CDS_{split[1]}": cds & ~split[2], **T}


def burdens(carriers, founder_ids, T):
    return pd.DataFrame({t: carriers @ m.to_numpy(float) for t, m in T.items()}, index=pd.Index(founder_ids, name="founder")).astype(int)


def thin(T, n, seed):
    """Each class reduced to n events drawn without replacement (the draws of `archive_burden/r1_sv_negative_selection/_sv_burden_cargo_thin.py`, same seeds)."""
    rng = np.random.default_rng(seed)
    out = {}
    for t, m in T.items():
        idx = np.flatnonzero(m.to_numpy())
        keep = np.zeros(len(m), bool); keep[rng.choice(idx, size=min(n, len(idx)), replace=False)] = True
        out[t] = m & keep
    return out


def check(model, T, B, E):
    """Every event in exactly one class, and each burden equal to the carriers summed over its events."""
    n = sum(m.astype(int) for m in T.values())
    assert (n == 1).all(), f"{model}: an event in {int((n != 1).sum())} cases not in exactly one class"
    assert B.to_numpy().sum() == E.mac.sum(), f"{model}: burdens do not add up to the events' minor-allele carriers"
    return f"{model}: {B.shape[1]} terms, every event in one class"


def main():
    os.makedirs(OUT, exist_ok=True)
    E, carriers, ids = events()
    if sys.argv[1:2] == ["thin"]:
        model, seed = sys.argv[2], int(sys.argv[3]); T = classes(E, model); n = min(int(m.sum()) for m in T.values())
        B = burdens(carriers, ids, thin(T, n, seed))
        B.to_csv(f"{OUT}/{model}_thin_s{seed}.csv"); print(f"wrote {model}_thin_s{seed}.csv ({n:,} events per class)"); return
    F = founders(); assert (F.founder.to_numpy() == ids).all()
    F.to_csv(f"{OUT}/founders.csv", index=False)
    Y = fitness(F)
    if lib.PANEL == "arch3":                              # legacy reproduction check: arch3-only reference file
        old = pd.read_csv(f"{SA}/onestage_all/long.csv", usecols=["founder", "garden", "y"], dtype={"founder": str})
        old = old[~old.garden.astype(int).isin(lib.EXCLUDED_SITES)]          # the reported fits had 31 gardens; site 33 excluded since 2026-10-21
        assert np.allclose(old.y.to_numpy(), Y.y.to_numpy(), rtol=0, atol=1e-12) and (old.founder.to_numpy() == Y.founder.to_numpy()).all()
    else:
        print(f"panel {lib.PANEL}: legacy comparison with onestage_all/long.csv (arch3) skipped")
    Y.to_csv(f"{OUT}/fitness.csv", index=False)
    print(f"founders.csv {len(F)} founders ({F.long_read.sum()} long-read); fitness.csv {len(Y):,} rows"
          + (", equal to onestage_all/long.csv" if lib.PANEL == "arch3" else ""))
    for model in ("model1", "model2", "model3", "model1_freq", "model1_size"):
        T = classes(E, model); B = burdens(carriers, ids, T)
        print(check(model, T, B, E), f"({len(E):,} events)")
        B.to_csv(f"{OUT}/{model}.csv")


if __name__ == "__main__":
    main()
