#!/usr/bin/env python
"""Is there more SV variation among cold-origin founders (founders split by their HOME climate, not the gardens) in the CRK cluster? Founders split into thirds by home bio11
(coldest-quarter temperature, founder_climate), compared at two levels, from the tube map's own founder states
(crk_cluster_tubemap.prepare):
  events   events=True: one state per SV event (Truvari), carriers of any member allele record
  alleles  events=False: one state per allele record (same-length alleles that differ in sequence are separate states)
Per level: distinct states per site occupied by each third, distinct multi-site haplotypes, share of founders carrying any
non-reference state; each third rarefied to the smallest third (500 draws). Founders with a no-call at a site are left out
of that site; haplotype counts use founders called at every site.
Usage: PY scripts/crk_cluster_diversity.py   (env kmate, compute node, ~1 min). Prints only.
"""
import os, sys
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path: sys.path.insert(0, HERE)
import crk_cluster_tubemap as TM                                 # noqa: E402

rng = np.random.default_rng(1)


def summary(P, label):
    st, br = P["state"], P["branches"]
    nocall = np.array([[br[j][s][1] == "nocall" for j, s in enumerate(row)] for row in st])
    C = P["C"].reset_index(drop=True)
    third = pd.qcut(C.bio11, 3, labels=["cold", "mid", "warm"]).to_numpy()
    print(f"\n== {label}: {st.shape[1]} sites, {len(st)} founders")
    rows = []
    for t in ("cold", "mid", "warm"):
        m = third == t
        per_site, nonref = [], []
        for j in range(st.shape[1]):
            ok = m & ~nocall[:, j]; v = st[ok, j]
            per_site.append((v, ok.sum()))
        full = m & ~nocall.any(1)
        rows.append((t, m, per_site, full))
    n_site = [min(ps[j][1] for _, _, ps, _ in rows) for j in range(st.shape[1])]
    n_full = min(f.sum() for *_, f in rows)
    for t, m, ps, full in rows:
        k = [np.mean([len(set(rng.choice(v, n_site[j], replace=False))) for _ in range(200)]) for j, (v, _) in enumerate(ps)]
        H = [tuple(r) for r in st[full]]
        kh = np.mean([len(set(tuple(H[i]) for i in rng.choice(len(H), n_full, replace=False))) for _ in range(500)])
        alt = np.mean([any(br[j][s][1] in ("alt", "rare") for j, s in enumerate(r)) for r in st[full]])
        print(f"{t:5s} bio11 {P['C'].bio11[m].min():6.1f}..{P['C'].bio11[m].max():5.1f}  founders {m.sum()}  "
              f"states per site (rarefied, mean over sites) {np.mean(k):.2f}  per site {' '.join(f'{x:.1f}' for x in k)}  "
              f"| fully called {full.sum()}: haplotypes (rarefied to {n_full}) {kh:.1f}, carry any SV {alt:.2f}")


summary(TM.prepare(events=True), "events")
summary(TM.prepare(events=False), "allele records (tube-map boxes: records under MIN_BRANCH carriers pooled)")


def alleles_unpooled():
    """every allele record its own state, nothing pooled: per site, each founder's state = the set of records it carries
    (REF if called and carrying none; left out if not called at any record of the site)."""
    I = TM.sites(); fid, car, cal, R = TM.CR.record_matrix(I.unit.tolist())
    C = TM.CR.founder_climate(fid).reset_index(drop=True)
    third = pd.qcut(C.bio11, 3, labels=["cold", "mid", "warm"]).to_numpy()
    sites = sorted(I.site.unique()); out = []
    for s in sites:
        cols = list(R.index[R.unit.isin(I[I.site == s].unit)])
        anyc, anycal = car[:, cols].any(1), cal[:, cols].any(1)
        st = np.array([",".join(map(str, np.flatnonzero(car[i, cols]))) if anyc[i] else "REF" for i in range(len(fid))])   # one string per founder
        ok = anycal | anyc
        n = min((ok & (third == t)).sum() for t in ("cold", "mid", "warm"))
        if n < 10 or len(cols) < 2: continue
        row = dict(site=s, pos=int(I[I.site == s].pos.min()), records=len(cols), n_rarefied=n)
        for t in ("cold", "mid", "warm"):
            v = list(st[ok & (third == t)])
            row[t] = np.mean([len(set(rng.choice(v, n, replace=False))) for _ in range(300)])
            row[f"{t}_nonref"] = np.mean([x != "REF" for x in v])
        out.append(row)
    T = pd.DataFrame(out)
    pd.set_option("display.width", 250)
    print("\n== allele records, unpooled: distinct alleles per site among each third's called founders (rarefied to n_rarefied)")
    print(T.round(2).to_string(index=False))
    print("mean over sites:", T[["cold", "mid", "warm"]].mean().round(2).to_dict(), "| sites where cold > warm:", int((T.cold > T.warm).sum()),
          "of", len(T), "| cold < warm:", int((T.cold < T.warm).sum()))


alleles_unpooled()


BLOCKS = {"CRK9-CRK10 block": (12136000, 12141000), "CRK14-CRK15 block": (12152000, 12161000)}


def blocks():
    """per block, exact counts by founder home-climate third: founders called at every site of the block, of them carrying
    any SV allele record in the block, the distinct allele records carried (unrarefied), and the distinct block
    haplotypes (combination of allele states across the block's sites)."""
    I = TM.sites(); fid, car, cal, R = TM.CR.record_matrix(I.unit.tolist())
    C = TM.CR.founder_climate(fid).reset_index(drop=True)
    third = pd.qcut(C.bio11, 3, labels=["cold", "mid", "warm"]).to_numpy()
    for t in ("cold", "mid", "warm"):
        print(f"{t}: founders {int((third == t).sum())}, home bio11 {C.bio11[third == t].min():.1f} to {C.bio11[third == t].max():.1f} C")
    for name, (a, b) in BLOCKS.items():
        ss = sorted(I[I.pos.between(a, b)].site.unique())
        print(f"\n== {name}: sites {[int(I[I.site == x].pos.min()) for x in ss]}")
        st, okall = [], np.ones(len(fid), bool)
        for x in ss:
            cols = list(R.index[R.unit.isin(I[I.site == x].unit)])
            anyc, anycal = car[:, cols].any(1), cal[:, cols].any(1)
            st.append(np.array([",".join(map(str, np.flatnonzero(car[i, cols]))) if anyc[i] else "REF" for i in range(len(fid))]))
            okall &= (anyc | anycal)
            print(f"   site {int(I[I.site == x].pos.min()):,}: {len(cols)} allele records")
        st = np.array(st).T
        carriers_by = {}
        for t in ("cold", "mid", "warm", "all"):
            m = okall & ((third == t) if t != "all" else True)
            sv = (st[m] != "REF").any(1)
            alle = {(j, v) for row in st[m] for j, v in enumerate(row) if v != "REF"}
            hap = {tuple(r) for r in st[m]}
            car_rows = st[m][sv]                               # carriers only: how varied is the SV haplotype itself
            carriers_by[t] = car_rows
            print(f"   {t:4s}: called at every site {int(m.sum())}, carry an SV allele {int(sv.sum())} ({100 * sv.mean():.0f}%), "
                  f"Col-0 state at every site {int((~sv).sum())} ({100 * (~sv).mean():.0f}%); distinct SV allele records carried {len(alle)}; "
                  f"distinct block haplotypes {len(hap)}")
            vc = pd.Series([tuple(r) for r in st[m]]).value_counts()     # the most shared version of the block (allele records)
            top = vc.index[0]
            print(f"         most common version: {int(vc.iloc[0])} of {int(m.sum())} founders ({100 * vc.iloc[0] / m.sum():.0f}%), "
                  f"{'the Col-0 state' if all(v == 'REF' for v in top) else 'an SV haplotype'}; versions carried by one founder only {int((vc == 1).sum())}")
        for j, x in enumerate(ss):                             # per site, absolute: what the tube map shows
            line = []
            for t in ("cold", "warm"):
                v = carriers_by[t][:, j]; v = v[v != "REF"]
                line.append(f"{t} {len(v)} carriers in {len(set(v))} allele records")
            print(f"   site {int(I[I.site == x].pos.min()):,}: " + "; ".join(line))
        n = min(len(carriers_by[t]) for t in ("cold", "mid", "warm"))   # carriers rarefied to the smallest group
        for t in ("cold", "mid", "warm"):
            rows = carriers_by[t]; hs = [tuple(r) for r in rows]
            hap = np.mean([len({hs[i] for i in rng.choice(len(hs), n, replace=False)}) for _ in range(1000)])
            rec = np.mean([len({(j, v) for i in rng.choice(len(rows), n, replace=False) for j, v in enumerate(rows[i]) if v != "REF"})
                           for _ in range(1000)])
            ps = pd.Series(hs).value_counts(normalize=True); simpson = 1 - (ps ** 2).sum()
            print(f"   carriers only, {t:4s}: {len(rows)} carriers, {len(set(hs))} distinct SV haplotypes (Simpson {simpson:.2f}); "
                  f"rarefied to {n} carriers: {hap:.1f} haplotypes, {rec:.1f} distinct allele records")



def allele_diversity():
    """ALLELE level only (user rule: SV diversity counted on allele records, never events). Per site and founder third:
    founders called, carriers, distinct allele records carried (absolute), distinct alleles incl. the Col-0 state rarefied to
    the smallest third, and gene diversity H = 1 - sum(p_allele^2) over all called founders (Col-0 state = one allele)."""
    I = TM.sites(); fid, car, cal, R = TM.CR.record_matrix(I.unit.tolist())
    C = TM.CR.founder_climate(fid).reset_index(drop=True)
    third = pd.qcut(C.bio11, 3, labels=["cold", "mid", "warm"]).to_numpy()
    out = []
    for x in sorted(I.site.unique()):
        cols = list(R.index[R.unit.isin(I[I.site == x].unit)])
        if len(cols) < 2: continue
        anyc, anycal = car[:, cols].any(1), cal[:, cols].any(1)
        st = np.array([",".join(map(str, np.flatnonzero(car[i, cols]))) if anyc[i] else "REF" for i in range(len(fid))])
        ok = anyc | anycal
        n = min((ok & (third == t)).sum() for t in ("cold", "mid", "warm"))
        row = dict(pos=int(I[I.site == x].pos.min()), records=len(cols))
        for t in ("cold", "mid", "warm"):
            v = st[ok & (third == t)]; p_ = pd.Series(v).value_counts(normalize=True)
            row[f"{t}_called"] = len(v); row[f"{t}_carriers"] = int((v != "REF").sum())
            row[f"{t}_alleles"] = len(set(v) - {"REF"})
            row[f"{t}_rar{n}"] = round(np.mean([len(set(rng.choice(v, n, replace=False))) for _ in range(500)]), 1)
            row[f"{t}_H"] = round(1 - (p_ ** 2).sum(), 2)
            row[f"{t}_ne"] = round(1 / (p_ ** 2).sum(), 2)           # effective number of alleles: equally common alleles giving this H
            row[f"{t}_top"] = round(p_.iloc[0], 2)
        out.append(row)
    T = pd.DataFrame(out); pd.set_option("display.width", 300); pd.set_option("display.max_columns", 30)
    print("\n== ALLELE-level diversity per site (Col-0 state counted as one allele)")
    print(T.to_string(index=False))
    print("\n   effective number of alleles (1 / sum p^2) and share in the commonest allele:")
    print(T[["pos", "records"] + [f"{t}_{k}" for t in ("cold", "mid", "warm") for k in ("called", "ne", "top")]].to_string(index=False))


allele_diversity()

blocks()
