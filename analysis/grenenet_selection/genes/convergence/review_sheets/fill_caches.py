#!/usr/bin/env python
"""Fill the evidence sheets' shared caches (axis p per unit, TE hits) once for every gene of the two sheet arrays, before they run in parallel.
Each task would otherwise scan all the LFMM tables and rewrite the same csv, and a task reading mid-write fails or loses rows. env: kmate."""
import importlib.util, os
HERE = os.path.dirname(os.path.abspath(__file__)); G = os.path.dirname(os.path.dirname(HERE))
review = open(f"{HERE}/review_folders.txt").read().split()
placed = open(f"{HERE}/placed_folders.txt").read().split()
folders = [f"{G}/candidates/{d}" for d in review] + [f"{G}/{p}" for p in placed]
missing = [f for f in folders if not os.path.exists(f"{f}/candidate.json")]
print(len(folders), "folders; no candidate.json:", missing, flush=True)
spec = importlib.util.spec_from_file_location("evidence_base", f"{G}/top_candidates/top_top_candidates/068_HIP1/evidence_HIP1.py")
ev = importlib.util.module_from_spec(spec); spec.loader.exec_module(ev)
ev.main(["--cache-only", *[f for f in folders if f not in missing]])
