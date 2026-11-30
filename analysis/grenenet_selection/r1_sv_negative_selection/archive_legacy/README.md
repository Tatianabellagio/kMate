# Legacy scripts, not part of any current pipeline

Moved here on 2026-10-07 when the project switched to one TE classification (`_te_mask_prep.py` →
`_submit_te_mask.sh` → `_te_classify.py`, RepBase library; see `TE_CLASSIFICATION_PIPELINE.md`).
They were untracked in git, so they were moved rather than deleted. Nothing reads their outputs.

- `_rm_insertion_cargo.py`, `_rm_cargo_classify.py`, `_submit_rm_cargo.sh`, `_submit_rm_cargo_libs.sh`,
  `_submit_rm_allins.sh`: the first RepeatMasker cargo runs (`rm_cargo_<tag>.csv`, `-nolow`, insertions only),
  precursor of `_te_classify.py`.
