#!/usr/bin/env python
"""candidate_dossier.py for a list gene that lib.load_genes does not hold, because TAIR10_GFF3_genes.gff leaves out tRNA genes (AT3G18952 today).
The gene row comes from TAIR10_GFF3_genes_transposons.gff, for this process only. The eQTL failure is logged, as in shared_tolerant.py.
Usage: dossier_noncoding.py AGI gene --run DIR | dossier_noncoding.py AGI shared --run DIR --figdir F. env: kmate."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import pandas as pd                                                # noqa: E402
import candidate_dossier as CD                                     # noqa: E402
lib = CD.lib

agi, sys.argv = sys.argv[1], ["candidate_dossier.py", *sys.argv[2:]]
assert sys.argv[1] == "gene" or "--figdir" in sys.argv, "shared needs --figdir: its default promotes the folder to top_candidates"
if sys.argv[1] == "gene":
    sys.argv.insert(2, agi)
A = pd.read_csv(lib.TAIR10_GENES_TE, sep="\t", header=None, comment="#", names=["chrom", "src", "feat", "start", "end", "score", "strand", "frame", "attr"])
A = A[(A.feat == "gene") & A.attr.str.startswith(f"ID={agi};")]
assert len(A) == 1, agi
row = pd.DataFrame([dict(chrom=A.chrom.iloc[0], start=A.start.iloc[0], end=A.end.iloc[0], strand=A.strand.iloc[0], gene=agi, name=agi)])
_load = lib.load_genes
lib.load_genes = lambda: pd.concat([_load(), row], ignore_index=True)
_eqtl = CD.eqtl


def tolerant(c):
    try:
        return _eqtl(c)
    except Exception as e:
        print(f"  eQTL {c['sym']} FAILED, continuing: {type(e).__name__}: {e}", flush=True)
        return f"FAILED: {type(e).__name__}"


CD.eqtl = tolerant
CD.main()
