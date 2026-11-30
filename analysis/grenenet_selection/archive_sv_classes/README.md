# archive_sv_classes: retired code of the SV classification layer

What the audit of the SV classification layer (2026-10-19) retired. The live layer is described in
`r1_sv_negative_selection/TE_CLASSIFICATION_PIPELINE.md` (location, TE content, gene content, classes; run order).
Paths mirror the original tree; `MANIFEST.csv` lists each file, whether git tracked it, and what replaced it.

- `_submit_catalog_layers.sh`: a one-step driver of `_sv_event_catalog.py` from 2026-10-02, called by nothing. The
  catalogue is rebuilt by `_submit_te_rule_rebuild.sh` (with everything that reads the TE-derived gene list) and
  `_submit_flank_rebuild.sh` (with everything that reads the location).
- `RM_*.FriOct2*`: RepeatMasker temporary directories (BLAST databases of `combined_tair10_repbase.rm.lib`) left in the
  source folder by the TAIR10 + RepBase masking run that the RepBase-only run replaced on 2026-10-07.

Moved with plain `mv`; nothing live imports or calls them (checked: code and notebook builders of the analysis tree).
