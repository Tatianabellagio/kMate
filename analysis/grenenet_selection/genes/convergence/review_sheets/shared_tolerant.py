#!/usr/bin/env python
"""candidate_dossier.py `shared` for the review list, with one gene's eQTL failure logged instead of stopping every gene after it.
run_eqtl_cis.run_gene raises on a gene with an empty GEMMA table. The eQTL is informational and the evidence sheet does not draw it.
Usage: shared_tolerant.py <run folder> <figdir>. env: kmate."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import candidate_dossier as CD                                    # noqa: E402

run, figdir = sys.argv[1:3]
_eqtl = CD.eqtl


def tolerant(c):
    try:
        return _eqtl(c)
    except Exception as e:
        print(f"  eQTL {c['sym']} FAILED, continuing: {type(e).__name__}: {e}", flush=True)
        return f"FAILED: {type(e).__name__}"


CD.eqtl = tolerant
sys.argv = ["candidate_dossier.py", "shared", "--run", run, "--figdir", figdir]
CD.main()
