#!/usr/bin/env python
"""Where each candidate gene's figure folder lives: the one lookup used by `candidate_dossier.py` and `v2/build_catalog.py`.

A gene with a dossier lives wherever its `candidate.json` is, under genes/top_candidates{lib.VSUF}/ or genes/ranked{lib.VSUF}/, at any depth
(hand-arranged folders such as top_top_candidates/013_CRK_cluster/CRK15/ or 026_AT3G51560_fullgenedeletion_resistance/
included); folders whose name starts with "_" are backups or scratch and are skipped, except _unlisted_<SYM>/ (a dossier
gene that is not on the v2 list). Every other gene of the v2 list
lives in genes/candidates/<rank>_<SYM>/ (the catalog); one tree for every panel. Keyed by the dossier's own symbol and by its AGI.

A dossier's candidate.json `audit` says whether the folder holds the gene's audit (`has_audit`, the one rule); it is
written by `sync_audit_flag`, never by hand, because audits are also re-run out of band (e.g. _reaudit_2026-10-12.sh).
"""
import os, re, sys, glob, json

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")))
import lib                                                       # noqa: E402

GENES = lib.GENES_DIR
# one tree for every panel: genes/{top_candidates,ranked,candidates} (lib.DOSSIER_*).
ROOTS = tuple(os.path.basename(d) for d in (lib.DOSSIER_TOP, lib.DOSSIER_RANKED))
CATALOG = lib.DOSSIER_CATALOG


def dossier_folders():
    """{symbol or AGI: absolute folder} of every live dossier. A gene with more than one folder maps to, in this order:
    the one whose candidate.json was made on this panel version (`panel` = lib.PANEL), then the one holding the gene's
    evidence_<SYM>.py, then the first in sorted order."""
    out, score = {}, {}
    for root in ROOTS:
        for f in sorted(glob.glob(f"{GENES}/{root}/**/candidate.json", recursive=True)):
            d = os.path.dirname(f)
            if any(p.startswith("_") and not p.startswith("_unlisted_") for p in os.path.relpath(d, GENES).split(os.sep)):
                continue
            c = json.load(open(f))
            sc = (c.get("panel", "arch3") == lib.PANEL, bool(glob.glob(f"{d}/evidence_*.py")))
            for k in (c.get("sym"), c.get("gene")):
                if k and (k not in out or sc > score[k]):        # strictly better only: ties keep the first in sorted order
                    out[k], score[k] = d, sc
    return out


def folder_of(sym, catalog_folder, dossiers=None):
    """absolute folder of a gene: its dossier folder if it has one, else genes/candidates/<catalog_folder>"""
    d = (dossiers if dossiers is not None else dossier_folders()).get(sym)
    return d if d else f"{CATALOG}/{catalog_folder}"


def has_audit(folder):
    """True when <folder>/audit.txt is non-empty and its `AUDIT <SYM> (<AGI>)` line (audit_candidate.py) names the gene
    of <folder>/candidate.json"""
    a, j = f"{folder}/audit.txt", f"{folder}/candidate.json"
    if not (os.path.exists(a) and os.path.getsize(a) and os.path.exists(j)):
        return False
    m = re.search(r"^AUDIT \S+ \((\S+)\)", open(a, errors="replace").read(), re.M)
    return bool(m) and m.group(1) == json.load(open(j)).get("gene")


def sync_audit_flag(folder):
    """set candidate.json `audit` to has_audit(folder); rewritten in place (it is usually a hard link to
    results{lib.VSUF}/candidates/<SYM>.json, which then follows); returns the flag"""
    j = f"{folder}/candidate.json"
    c, a = json.load(open(j)), has_audit(folder)
    if c.get("audit") is not a:
        c["audit"] = a
        json.dump(c, open(j, "w"), indent=1)
    return a
