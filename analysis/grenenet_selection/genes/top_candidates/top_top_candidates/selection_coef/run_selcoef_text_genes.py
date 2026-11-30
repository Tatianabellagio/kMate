#!/usr/bin/env python
"""Final-generation s per garden for every gene the GEA Results text names (PKP3, CIPK3, AFP2, ABI5, PUB8, CPK32, WDR5A,
VIP6, GS-AOP), with run_selcoef.py's own recipe (site_estimates -> selcoef.final_s; minor allele scored, so s > 0 means
the minor allele rose). The unit config comes from each gene's dossier json, genes/convergence/results{VSUF}/candidates/
<SYM>.json (candidate_dossier.py resolve), which carries the same fields run_selcoef.unit_cfg reads from the top_top
folders' candidate.json; only AOP1, CIPK3 and AFP2 have such a folder, hence this separate driver.

Output: results{VSUF}/selcoef_text_genes.csv, one row per gene x garden (plus the garden's axis value and bio1), and
results{VSUF}/selcoef_text_genes_final_pools.csv, one row per gene x final pool (the data each garden's fit uses; the
text's "reached X% within three generations" is the plain mean over a garden's plots at its latest generation), and
results{VSUF}/text_genes_founder_sharing.csv: for each pair of text genes, the founders carrying both minor alleles and
the founder r2 between them (candidate_patterns.minor_coded / pair_r2 on units.carrier_matrix), so two genes rising in
the same gardens can be told apart from one set of founders rising there.
env: kmate; compute node, a few minutes.
"""
from __future__ import annotations
import os, sys, json
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_selcoef as R                                                     # noqa: E402  (imports lib, panel guard)

TEXT_GENES = ["PKP3", "CIPK3", "AFP2", "ABI5", "PUB8", "CPK32", "WDR5A", "VIP6", "AOP1"]
CJ = os.path.join(R.GS, "genes", "convergence", f"results{R.lib.VSUF}", "candidates")
sys.path.insert(0, os.path.join(R.GS, "genes", "convergence"))
sys.path.insert(0, os.path.join(R.GS, "genes", "convergence", "v2"))


def main():
    clim = R.CLIM                                                           # garden_climate(): indexed by site
    rows, pools, units = [], [], {}
    for sym in TEXT_GENES:
        c = json.load(open(f"{CJ}/{sym}.json"))
        assert c.get("panel") == R.lib.PANEL, f"{sym}: dossier json is not the {R.lib.PANEL} one"
        cfg = {k: c[k] for k in ("chrom", "pos", "ref_len", "alt_len", "store_row", "unit", "sym", "label_short", "axis")}
        cfg["minor"] = True
        units[sym] = int(c["unit"])
        F, p0 = R.final_pools(cfg)
        col0 = bool(R.G.minor_is_col0(cfg))
        pools.append(F.assign(sym=sym, p0=p0))
        for site in sorted(F.site.unique()):
            e = R.site_estimates(F, p0, int(site))
            e.update(sym=sym, axis=cfg["axis"], minor_is_col0=col0, clim=float(clim.loc[site, cfg["axis"]]),
                     bio1=float(clim.loc[site, "bio1"]))
            rows.append(e)
        print(f"{sym}: p0 {p0:.4f} (minor allele {'Col-0' if col0 else 'non-Col-0'}), {F.site.nunique()} gardens", flush=True)
    os.makedirs(R.RES, exist_ok=True)
    out = f"{R.RES}/selcoef_text_genes.csv"
    pd.DataFrame(rows).to_csv(out, index=False)
    print("wrote", out)
    pd.concat(pools, ignore_index=True).to_csv(f"{R.RES}/selcoef_text_genes_final_pools.csv", index=False)
    founder_sharing(units)


def founder_sharing(units: dict):
    import units as UN                                                      # noqa: E402  (convergence/v2)
    from candidate_patterns import minor_coded, pair_r2                     # noqa: E402
    syms = list(units)
    founders, car, cal = UN.carrier_matrix([units[s] for s in syms])
    X = minor_coded(car, cal)                                               # founders x units, 1 = minor allele
    r2, n = pair_r2(X)
    out = []
    for i, a in enumerate(syms):
        for j in range(i + 1, len(syms)):
            b = syms[j]
            both = ~np.isnan(X[:, i]) & ~np.isnan(X[:, j])
            out.append(dict(a=a, b=b, n_minor_a=int(np.nansum(X[:, i])), n_minor_b=int(np.nansum(X[:, j])),
                            n_joint_called=int(both.sum()), n_minor_both=int(((X[:, i] == 1) & (X[:, j] == 1)).sum()),
                            r2=float(r2[i, j])))
    out = pd.DataFrame(out)
    out.to_csv(f"{R.RES}/text_genes_founder_sharing.csv", index=False)
    print(out.sort_values("r2", ascending=False).head(12).to_string(index=False))


if __name__ == "__main__":
    main()
