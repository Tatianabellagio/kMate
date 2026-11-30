#!/usr/bin/env python
"""Score PanGenie SV calls at the EVENT level the downstream analyses use (truvari collapse).

Atomic arch3 records identify an SV by its exact graph path, so PanGenie calling a sister
copy of the founder's insertion (same element, a few internal differences) counts as a miss
plus a false call. audit_sv_identity.py shows that is most of the large-SV "error". The
downstream SV analyses already merge such alleles into EVENTS
(r1_sv_negative_selection/_build_event_map.py, arch3_event_map.npz of the panel version:
truvari-collapse defaults, same type, size & sequence similarity >= 0.95, <= 500 bp apart;
map name "collapse095"). This scores against those same events:

  truth event   an event containing an SV the founder's assembly carries
  called event  an event containing an SV PanGenie calls in the founder (production QC)
  precision = |called & truth| / |called|        recall = |called & truth| / |truth|

SVs outside the panel (no event) are their own singleton event (event = -1).
`called` = production QC (GQ>=20); `called_any`/`gq_any` = called at any GQ, so the full GQ
curve can be traced. Per founder, one row per (event, map) with position + features, so precision can also be
broken down by region / bubble complexity / GQ. Truth events also get a fate, judged over ALL
alleles of the event (a sister allele in the graph means the event is in the graph):
recovered / called_ref / no_call / skipped / absent -- same categories as score_loo_arch3.

Panel version (env KMATE_PANEL, see score_loo_arch3.py): the panel records and the event map are
r1_sv_negative_selection/results/sv_adaptive{,_arch3v2}/ (made there, read here).
Out: events{,_arch3v2}/<tag>_<ecotype>.csv.gz
usage: score_events.py <ecotype> <vcf> <tag>
env: kmate. ~6 min per founder.
"""
from __future__ import annotations
import os
import pickle
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from score_loo_arch3 import (ARCH3, CACHE, CLS, PROJ, VSUF, crc, pg_doses, prod_qc, skipped_mask,   # noqa: E402
                             stream, var_pa_prefix)

EVDIR = f"{PROJ}/analysis/grenenet_selection/r1_sv_negative_selection/results/sv_adaptive{VSUF}"   # lib.SV_ADAPTIVE
MAPS = {"collapse095": "arch3_event_map.npz"}        # the event map every downstream SV analysis uses
OUT = f"{HERE}/events{VSUF}"


def event_lookup(c: int, cls: np.ndarray):
    """catalog atomic index (SV class) -> {map: event code}; -1 = not an SV record of the panel."""
    meta = np.load(f"{var_pa_prefix(c)}.meta.npz", allow_pickle=True)
    col = {(int(p), crc(r), crc(a)): i for i, (p, r, a) in enumerate(zip(meta["pos"], meta["ref"], meta["alt"]))}
    assert len(col) == len(meta["pos"]), "panel record keys (pos, REF, ALT) are not unique"
    ev = {}
    for name, f in MAPS.items():
        M = np.load(f"{EVDIR}/{f}")
        ev[name] = dict(zip(M[f"Chr{c}_rec"].tolist(), M[f"Chr{c}_bubble"].tolist()))
    sv = set(np.where(cls >= 2)[0].tolist())
    out = {name: {} for name in MAPS}
    pos = {}
    for i, (p, r, a) in enumerate(stream(["-f", "%POS\t%REF\t%ALT\n",
                                          f"{ARCH3}/chr{c}/chr{c}_135_annotated_biallelic.sorted.vcf.gz"])):
        if i in sv:
            j = col.get((int(p), crc(r), crc(a)), -1)
            pos[i] = int(p)
            for name in MAPS:
                out[name][i] = ev[name].get(j, -1) if j >= 0 else -1
    return out, pos


def main(eco: str, vcf: str, tag: str):
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for c in range(1, 6):
        with open(f"{CACHE}/chr{c}.pkl", "rb") as fh:
            K = pickle.load(fh)
        t = K["truth"][:, K["samples"].index(eco)]
        raw, gq, _ = pg_doses(c, vcf, K["amap"], len(K["cls"]))
        d0 = np.where(raw == 1, -1, raw)                         # het masked, any GQ
        d = prod_qc(raw, gq)                                     # production QC
        nall = np.zeros(len(K["cls"]), dtype=np.int32)              # alleles in the bubble
        for rec in K["amap"].values():
            for v in rec.values():
                nall[v] = len(rec)
        ev, pos = event_lookup(c, K["cls"])
        sv = np.where(K["cls"] >= 2)[0]
        skip_full = skipped_mask(c)
        for name in MAPS:
            members = {}                                 # event -> all its atomic variants
            for i in sv:
                e = ev[name][i]
                members.setdefault(e if e >= 0 else f"solo{i}", []).append(i)
            E = {}
            for i in sv:
                if t[i] < 0 or (t[i] != 1 and d0[i] != 2):
                    continue                            # assembly uncalled here, or nothing to score
                e = ev[name][i]
                key = (name, e) if e >= 0 else (name, f"solo{i}")
                r = E.setdefault(key, dict(map=name, chrom=c, event=e, pos=pos[i], cls=0, truth=False, called=False,
                                           gq=-1, n_alleles=0, in_panel=e >= 0, called_any=False, gq_any=-1))
                r["cls"] = max(r["cls"], int(K["cls"][i])); r["pos"] = min(r["pos"], pos[i])
                r["n_alleles"] = max(r["n_alleles"], int(nall[i]))
                if t[i] == 1:
                    r["truth"] = True
                if d[i] == 2:
                    r["called"] = True; r["gq"] = max(r["gq"], int(gq[i]))
                if d0[i] == 2:                          # called at ANY GQ (for the full GQ curve)
                    r["called_any"] = True; r["gq_any"] = max(r["gq_any"], int(gq[i]))
            for (nm, e), r in E.items():
                # fate of a truth event over ALL its alleles: a sister allele in the graph counts
                m = np.array(members[e], dtype=np.int64)
                r["fate"] = ("recovered" if r["called"] else
                             "called_ref" if (d[m] == 0).any() else
                             "no_call" if (d[m] == -1).any() else
                             "skipped" if (skip_full[m] & (raw[m] == -9)).any() else "absent") if r["truth"] else ""
            rows += list(E.values())
        print(f"  {tag} {eco} Chr{c}", flush=True)
    D = pd.DataFrame(rows)
    D["size_class"] = np.array(CLS)[D.cls.values]; D = D.drop(columns="cls")
    D.insert(0, "ecotype", eco)
    D.to_csv(f"{OUT}/{tag}_{eco}.csv.gz", index=False)
    for name, g in D.groupby("map"):
        s = g.groupby("size_class")
        print(name, pd.DataFrame(dict(precision=s.apply(lambda x: (x.called & x.truth).sum() / max(x.called.sum(), 1)),
                                      recall=s.apply(lambda x: (x.called & x.truth).sum() / max(x.truth.sum(), 1)),
                                      called=s.called.sum(), truth=s.truth.sum())).round(3).to_string(), sep="\n")


if __name__ == "__main__":
    main(*sys.argv[1:4])
