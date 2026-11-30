#!/usr/bin/env python
"""Resubmission of 2026-10-16 (RESUBMIT_TODO.md): check that the rebuilt founder-level tables changed ONLY the assembly
route of the two founders whose assemblies were excluded from the panel (5772 Set-1, 9947 Ped-0: long-read -> short-read).

Compares every table rebuilt by `_submit_resubmit.sh` step 1 with its pre-resubmission copy in
results/sv_adaptive/_before_resubmit_2026-10-16/ and exits non-zero (stopping the chain) if anything else moved:
  sv_origin_partition_founders.csv          is_cactus: 80 -> 78, exactly 5772 and 9947
  founder_burden_event{,_minor}.csv         every column equal except is_cactus (same two founders)
  founder_kinship.npy, onestage_all/kinship.csv   identical
  onestage_all/long.csv                     founder, garden, bio1, y equal; cactus changed for the two founders only
                                            (its unread snp_* / ins_* / del_* rate columns are refreshed and reported)
  every class table moved aside             every column equal except is_cactus
With --late <table ...>: the call-rate / strata tables rebuilt by `_resubmit_finalize.sh`, against late_tables/.
Env: kmate. Usage: python _resubmit_check.py [--late <table ...>]
"""
import os, sys, glob
import numpy as np, pandas as pd

SA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "sv_adaptive")
BK = f"{SA}/_before_resubmit_2026-10-16"
MOVED = {"5772", "9947"}
bad = []


def compare(old, new, flag, name, key="founder"):
    """old / new DataFrames: every column equal except `flag`, which may differ only for the MOVED founders."""
    if list(old.columns) != list(new.columns): bad.append(f"{name}: columns differ"); return
    if not (old[key].astype(str).to_numpy() == new[key].astype(str).to_numpy()).all(): bad.append(f"{name}: row order differs"); return
    diff = []
    for c in old.columns:
        if c in (flag, key): continue
        a, b = old[c], new[c]
        same = np.allclose(a, b, rtol=0, atol=1e-12, equal_nan=True) if a.dtype.kind in "fi" and b.dtype.kind in "fi" \
            else (a.astype(str) == b.astype(str)).all()
        if not same: diff.append(c)
    if diff: bad.append(f"{name}: {len(diff)} columns besides {flag} differ, e.g. {diff[:5]}")
    fa = old[flag].astype(str).str.lower().isin(["1", "true"]); fb = new[flag].astype(str).str.lower().isin(["1", "true"])
    moved = set(old[key].astype(str)[fa.to_numpy() != fb.to_numpy()])
    if moved != MOVED: bad.append(f"{name}: {flag} changed for {sorted(moved)}, expected {sorted(MOVED)}")
    elif fb[old[key].astype(str).isin(MOVED)].any(): bad.append(f"{name}: 5772 / 9947 still flagged long-read")
    n_founders = new.drop_duplicates(key)
    nlr = int(n_founders[flag].astype(str).str.lower().isin(["1", "true"]).sum())
    if nlr != 78: bad.append(f"{name}: {nlr} long-read founders, expected 78")
    print(f"  {name}: {'ok' if not any(b.startswith(name + ':') for b in bad) else 'DIFFERS'} ({nlr} long-read)")


rd = lambda p: pd.read_csv(p, dtype={"founder": str})
if "--late" in sys.argv:   # final step: the call-rate and strata tables, rebuilt after every fit had read them
    MAIN = rd(f"{SA}/founder_burden_event_minor.csv")
    for n in sys.argv[sys.argv.index("--late") + 1:]:
        old, new = rd(f"{BK}/late_tables/{n}"), rd(f"{SA}/{n}")
        # founder call rates are copied from the main table; the 10-09 freq table predates that copy (differences <= 1.4e-4)
        for c in ("callrate_sv", "callrate_snp"):
            if c in new and not np.allclose(old[c], new[c]):
                if not np.allclose(new[c], MAIN[c]): bad.append(f"{n}: {c} differs from the main burden table")
                else: print(f"  {n}: {c} now equals the main burden table (max change {np.abs(old[c] - new[c]).max():.2g})")
                old[c] = new[c]
        compare(old, new, "is_cactus", n)
    if bad: print("\nLATE TABLE CHECK FAILED:\n  " + "\n  ".join(bad)); sys.exit(1)
    print("\nLATE TABLE CHECK OK: only the assembly route of 5772 and 9947 changed"); sys.exit(0)
print("founder tables:")
compare(rd(f"{BK}/sv_origin_partition_founders.csv"), rd(f"{SA}/sv_origin_partition_founders.csv"), "is_cactus", "sv_origin_partition_founders.csv")
for t in ("founder_burden_event.csv", "founder_burden_event_minor.csv"):
    compare(rd(f"{BK}/{t}"), rd(f"{SA}/{t}"), "is_cactus", t)
# long.csv: the fits read founder, garden, bio1, y and cactus from it. Its snp_* / ins_* / del_* rate columns are not read by
# any minor-allele fit (snp_CDS is replaced from the burden table, burdens come from the burden tables) and were stale in the
# 2026-09-23 export (built before the 2026-10-09 event set), so they are refreshed by the re-export and only reported.
LA, LB = rd(f"{BK}/onestage_all_long.csv"), rd(f"{SA}/onestage_all/long.csv")
READ = ["founder", "garden", "bio1", "y", "cactus"]
compare(LA[READ], LB[READ], "cactus", "onestage_all/long.csv (columns the fits read)")
for c in [c for c in LA.columns if c not in READ]:
    print(f"    refreshed, not read by the fits: {c} r = {np.corrcoef(LA[c], LB[c])[0, 1]:.4f}")
if not np.array_equal(np.load(f"{BK}/founder_kinship.npy"), np.load(f"{SA}/founder_kinship.npy")): bad.append("founder_kinship.npy differs")
ka = pd.read_csv(f"{BK}/onestage_all_kinship.csv", index_col=0); kb = pd.read_csv(f"{SA}/onestage_all/kinship.csv", index_col=0)
if not (ka.index.equals(kb.index) and np.allclose(ka.to_numpy(), kb.to_numpy(), rtol=0, atol=1e-12)): bad.append("onestage_all/kinship.csv differs")
print("  kinship: " + ("ok" if not any("kinship" in b for b in bad) else "DIFFERS"))
print("class tables:")
olds = sorted(glob.glob(f"{BK}/class_tables/founder_burden_event_*_minor.csv"))
if not olds: bad.append("no class tables in the backup")
for f in olds:
    n = os.path.basename(f)
    if not os.path.exists(f"{SA}/{n}"): bad.append(f"{n}: not rebuilt"); continue
    compare(rd(f), rd(f"{SA}/{n}"), "is_cactus", n)
if bad:
    print("\nRESUBMIT CHECK FAILED:\n  " + "\n  ".join(bad)); sys.exit(1)
print("\nRESUBMIT CHECK OK: only the assembly route of 5772 and 9947 changed")
