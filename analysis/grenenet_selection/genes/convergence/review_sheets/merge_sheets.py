#!/usr/bin/env python
"""Merge the evidence sheets in list order into genes/unranked/ALL_evidence_review.pdf and report what is missing. Moves nothing."""
import os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); G = os.path.dirname(os.path.dirname(HERE)); U = f"{G}/unranked"
folders = open(f"{HERE}/review_folders.txt").read().split()
have = [f"{U}/{d}/evidence.pdf" for d in folders if os.path.exists(f"{U}/{d}/evidence.pdf")]
print(f"sheets {len(have)} of {len(folders)}; missing:", [d for d in folders if not os.path.exists(f"{U}/{d}/evidence.pdf")])
try:
    import pypdf
    w = pypdf.PdfWriter()
    for f in have:
        w.append(f, outline_item=os.path.basename(os.path.dirname(f)))
    w.write(f"{U}/ALL_evidence_review.pdf")
except ImportError:
    subprocess.run(["pdfunite", *have, f"{U}/ALL_evidence_review.pdf"], check=True)
print("wrote", f"{U}/ALL_evidence_review.pdf")
