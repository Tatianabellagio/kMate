#!/usr/bin/env python
"""Redo flowering.csv for short-indel dossiers on the unit's own carriers. carrier_expression_test.carriers() takes every allele of the same length
at the position, so at a multiallelic site it counts carriers of other alleles (WDR5A 42 against the unit's 16). env: kmate.
Usage: fix_indel_carriers.py FOLDER [FOLDER ...]"""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); CONV = os.path.dirname(HERE)
sys.path.insert(0, CONV); sys.path.insert(0, f"{CONV}/v2")
import flowering_time_test as FT                                 # noqa: E402
import units as UN                                               # noqa: E402

for folder in sys.argv[1:]:
    c = json.load(open(f"{folder}/candidate.json"))
    fo, car, cal = UN.carrier_matrix([int(c["unit"])]); ids = np.array(fo).astype(int)
    a, r = set(ids[car[:, 0]].tolist()), set(ids[cal[:, 0] & ~car[:, 0]].tolist())
    print(c["sym"], "unit", c["unit"], "carriers", len(a), "non-carriers", len(r), flush=True)
    FT.CT.carriers_for = lambda *x, a=a, r=r: (a, r)
    FT.main([folder])
