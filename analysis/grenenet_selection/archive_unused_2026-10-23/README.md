# archive_unused_2026-10-23

Scripts moved here on 2026-10-23, after the switch to the arch3v2 panel, because nothing live uses them. The tree
mirrors `analysis/grenenet_selection/` (an archived file keeps its relative path). `MANIFEST.csv` lists every file
(original path, archived path, whether git tracked it, classification and the reference that classified it).

How they were picked: a read-only sort of every script not in `lib.PANEL_AWARE` (2026-10-22) classed each one as
paper, pipeline, referenced only in a README, or dead, from real imports, calls by file name, shell lines and notebook
code cells (never notebook outputs). Only the last two classes are here. A second pass dropped any file whose name
still appears in live code (12 kept in place), and the advisor's `r2_gea_nonsnp/cam5_replication/` was left alone.
None of these scripts was ported to arch3v2: they still read arch3 paths, and under the default panel lib refuses them.

To bring one back: move it to its original path, port it (paths from lib), audit it, add it to `lib.PANEL_AWARE`.
