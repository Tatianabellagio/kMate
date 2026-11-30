"""Defense example choice, confound check: do the SV candidates' carriers come from home climates that already predict the garden
gradient (the founders' home adaptation, not the SV), and how many carriers are founders that carry an excess of all GEA hits
(candidate_patterns_founders.csv, hits_z > 10)? Same home-climate statistic as genes/convergence/candidate_patterns.py (carrier vs
non-carrier mean on one axis over its SD across founders), extended to leads whose GEA axis is a PC by using their best bio axis.
Read only; prints a table.
    KMATE_PANEL=arch3v2 python defense_slides/audit_example_candidates.py     (compute node, env kmate)
"""
import os
import sys

import numpy as np
import pandas as pd

G = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, G); sys.path.insert(0, f"{G}/genes/convergence/v2")
import lib  # noqa: E402
import units as UN  # noqa: E402

CONV = f"{G}/genes/convergence"
# symbol -> bio axis for the home test (the GEA axis when it is a bio axis, else the audit's best bio axis)
AXIS = {"PKP3": "bio17", "CIPK3": "bio3", "AOP1": "bio10", "HIP1": "bio15", "AGL100": "bio15", "AT2G17160": "bio15",
        "AT1G52180": "bio17", "PLDZETA1": "bio1", "PGIP1": "bio17", "DTX5": "bio1", "AT1G32430": "bio17"}


def main():
    R = pd.read_csv(f"{CONV}/review_sheets/audit/gene_ranking.csv", low_memory=False)
    fcl = lib.founder_climate()
    F = pd.read_csv(f"{lib.CONV_RESULTS}/candidate_patterns_founders.csv")
    top = set(F.founder[F.hits_z > 10].astype(int))
    out = []
    for s, ax in AXIS.items():
        g = R[(R.symbol == s) & (R.section == "1_SV")].iloc[0]; u = int(g.unit)
        fo, cr, cl = UN.carrier_matrix([u])
        ids = np.array([int(x) for x in fo]); car = cr[:, 0]; cal = cl[:, 0] | cr[:, 0]
        c = fcl[ax].reindex(ids).to_numpy(float); a, b = c[car & cal], c[~car & cal]
        out.append(dict(symbol=s, unit=u, gea_axis=g.u_axis, garden_r=round(g.u_r, 2), home_axis=ax,
                        home_diff_sd=round((np.nanmean(a) - np.nanmean(b)) / np.nanstd(c), 2), carriers=int(car.sum()),
                        top_hit_founders=f"{len(set(ids[car]) & top)}/{len(top)}"))
    print(pd.DataFrame(out).to_string(index=False))


if __name__ == "__main__":
    main()
