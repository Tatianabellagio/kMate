"""Score one Chr5 true-LOO run with analysis/panel_qc/pangenie_accuracy/score_loo_arch3.py (unchanged; output redirected
here), plus the same metrics restricted to the atomic variants of bubbles PanGenie skipped in the production graph."""
import sys, pickle, numpy as np, pandas as pd
sys.path.insert(0, "/global/scratch/projects/fc_moilab/tbellg/kmate/analysis/panel_qc/pangenie_accuracy")
import score_loo_arch3 as S
eco, vcf, tag = sys.argv[1:4]
S.SCORES = "/global/scratch/users/tbellg/claude_scratch/loo_nmask_chr5/scores"
S.score(eco, vcf, tag)
c = 5
K = pickle.load(open(f"{S.CACHE}/chr{c}.pkl", "rb"))
t = K["truth"][:, K["samples"].index(eco)]
raw, gq, _ = S.pg_doses(c, vcf, K["amap"], len(K["cls"]))
skip_full = S.skipped_mask(c, K["amap"], len(K["cls"]))
het = np.where(raw == 1, -1, raw); prod = np.where((gq < S.GQ_MIN) & (het >= 0), -1, het)
FM = S.filter_masks(c)
rows = []
for fname in S.FILTERS:
    for k, name in enumerate(S.CLS):
        m = (K["cls"] == k) & (t >= 0) & FM[fname] & skip_full
        tc = m & (t == 1); carrier = prod == 2; called = prod >= 0
        nonref = m & called & ((t == 1) | (prod > 0))
        rows.append(dict(ecotype=eco, tag=tag, region="production-skipped bubbles", size_class=name, filter=fname,
                         truth_carriers=int(tc.sum()), recovered=int((tc & carrier).sum()), called_ref=int((tc & (prod == 0)).sum()),
                         no_call=int((tc & (prod == -1)).sum()), not_genotyped=int((tc & (raw == -9)).sum()),
                         fp=int((m & (t == 0) & carrier).sum()), truth_ref_called=int((m & (t == 0) & called).sum()),
                         nonref=int(nonref.sum()), nonref_disc=int((nonref & (prod != 2 * t)).sum())))
pd.DataFrame(rows).to_csv(f"{S.SCORES}/skippedbubbles_{tag}_{eco}.csv", index=False)
