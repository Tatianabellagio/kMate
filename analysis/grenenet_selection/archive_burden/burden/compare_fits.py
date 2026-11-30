#!/usr/bin/env python
"""One-off check: do the fits of this folder reproduce the reported fits of the 2026-10-16 resubmission?
For each fit, every coefficient (estimate, SE) and the % per carried event, against the old script's output files.
Env: basic. Usage: python compare_fits.py [fit ...]
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__)); R = f"{HERE}/results"
SA = f"{os.path.dirname(HERE)}/r1_sv_negative_selection/results/sv_adaptive"
X = "_x_obio1cobio1cbio1c_re0obio1cgarden_"
OLD = {  # new fit -> (folder, old suffix after X, old scale-file pool tag)
    "model1": ("final_models_pooled_all", "all6_refid_count_intall_minor", "all6_count_minor"),
    "model2": ("final_models_cargo", "cargo12t_refid_count_intall_minor", "cargo12t_count_minor"),
    "model3": ("final_models_cargo", "gte18_refid_count_intall_minor", "gte18_count_minor"),
    "model1_longread": ("final_models_pooled_all", "all6_cactus_refid_count_intall_minor", "all6_cactus_count_minor"),
    "model1_trim_CDS_hi10": ("final_models_pooled_all", "all6_refid_trimCDShi10_count_intall_minor", "all6_trimCDShi10_count_minor"),
    "model1_freq": ("final_models_pooled_all", "all6_refid_freqCDSrarecommon_count_intall_minor", "all6_freqCDSrarecommon_count_minor"),
    "model1_thin1243_s1": ("final_models_pooled_all", "all6_refid_count_intall_thin1243s1_minor", "all6_count_thin1243s1_minor"),
}
RENAME = {"snp_cds": "snp_CDS", "long_read": "cactus", "origin_temp": "obio1c", "origin_temp:garden_temp": "obio1c:bio1c",
          "garden_temp:origin_temp": "obio1c:bio1c"}


def old_name(t):
    if t in RENAME: return RENAME[t]
    return t.replace(":garden_temp", ":bio1c")


def compare(fit):
    d, suf, sc = OLD[fit]
    N = pd.read_csv(f"{R}/fits/{fit}/coef.csv").set_index("term")
    O = pd.read_csv(f"{SA}/{d}/coef_M2p_reml{X}{suf}.csv").set_index("term")
    O.index = [i if i in O.index and not i.startswith("bio1c:") else i for i in O.index]
    O.index = [f"{i.split(':')[1]}:bio1c" if i.startswith("bio1c:") else i for i in O.index]   # lme4 may order either way
    S = pd.read_csv(f"{SA}/{d}/pooled_rate_scale_x_obio1cobio1cbio1c_{sc}.csv").set_index("context")
    rows = []
    for t in N.index:
        o = old_name(t)
        if o not in O.index: rows.append(dict(term=t, note="not in old fit")); continue
        base = t.split(":")[0]
        old_pct = O.estimate[o] * 100 / (S.sd_rate[base[3:]] * S.med_called[base[3:]]) if base.startswith("sv_") else np.nan
        rows.append(dict(term=t, d_est=N.estimate[t] - O.estimate[o], rel_se=N.se[t] / O.se[o] - 1,
                         pct_new=N.pct[t] if base.startswith("sv_") else np.nan, pct_old=old_pct))
    C = pd.DataFrame(rows)
    sv = C.term.str.startswith("sv_")
    print(f"== {fit}: max |d estimate| SV terms {C.d_est[sv].abs().max():.2e}, all terms {C.d_est.abs().max():.2e}; "
          f"max |rel SE diff| {C.rel_se.abs().max():.2e}; max |d %/event| {(C.pct_new - C.pct_old).abs().max():.2e}")
    return C


if __name__ == "__main__":
    for f in (sys.argv[1:] or [f for f in OLD if os.path.exists(f"{R}/fits/{f}/coef.csv")]):
        C = compare(f)
        if "-v" in os.environ.get("VERBOSE", ""): print(C.to_string(index=False))
