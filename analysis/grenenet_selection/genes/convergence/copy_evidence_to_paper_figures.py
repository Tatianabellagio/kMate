#!/usr/bin/env python
"""Refresh notebooks/paper_figures/candidate_genes/ from the dossier tree (KMATE_PANEL, default arch3v2).

Source: lib.DOSSIER_TOP/top_top_candidates/<folder>/evidence.{pdf,png} (made by the folder's own evidence_<SYM>.py) and a
cluster folder's cluster_evidence_<k>.{pdf,png}; destination name <folder>_<file> (016_CIPK3_evidence.pdf). secondary/,
nested gene folders and "_" folders are not copied (as before). A sheet is copied only when it was made on this panel
version: its folder's candidate.json says `panel` = lib.PANEL and the sheet is newer than it. A cluster folder has no
candidate.json of its own: its sheets are copied when every member dossier is on this panel and the sheet is newer
than all of them (they are made by the cluster's own scripts/).

What happens to the sheets already there:
  --dropped keep      (default) leave every existing file; sheets are added / replaced by name only
  --dropped archive   move the files that this copy does not replace into --backup
Nothing is written without --apply (the default prints the plan). Never deletes: a file about to be replaced is first
copied to --backup (default claude_scratch/paper_candidate_genes_backup_<panel>/, outside the Drive mirror).
Copies keep mtimes (shutil.copy2). Does not push to the Drive.
usage: python copy_evidence_to_paper_figures.py [--dropped keep|archive] [--backup DIR] [--apply]   env: kmate
"""
import os, sys, json, glob, shutil, argparse

GEA = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sys.path.insert(0, GEA)
import lib                                                       # noqa: E402

DST = f"{GEA}/notebooks/paper_figures/candidate_genes"
SRC = f"{lib.DOSSIER_TOP}/top_top_candidates"


def plan():
    """{destination name: source file} of the sheets made on this panel version, and {name: reason} of those skipped"""
    out, skip = {}, {}
    for top in sorted(glob.glob(f"{SRC}/*/")):
        name = os.path.basename(top.rstrip("/"))
        if name.startswith("_") or name in ("secondary", "selection_coef", "solver"):
            continue
        j = f"{top}candidate.json"
        for f in sorted(glob.glob(f"{top}evidence.*") + glob.glob(f"{top}cluster_evidence_*.*")):
            if not f.endswith((".pdf", ".png")):
                continue
            k = f"{name}_{os.path.basename(f)}"
            if not os.path.exists(j):                         # a cluster folder: judged by its member dossiers
                mj = glob.glob(f"{top}*/candidate.json")
                ok = mj and all(json.load(open(m)).get("panel") == lib.PANEL and os.path.getmtime(f) > os.path.getmtime(m) for m in mj)
                if ok:
                    out[k] = f
                else:
                    skip[k] = f"cluster sheet not newer than its members' {lib.PANEL} candidate.json (or none), not copied"
            elif json.load(open(j)).get("panel") != lib.PANEL or os.path.getmtime(f) < os.path.getmtime(j):
                skip[k] = f"sheet not regenerated on {lib.PANEL} (older than the folder's {lib.PANEL} candidate.json)"
            else:
                out[k] = f
    return out, skip


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--dropped", choices=["keep", "archive"], default="keep")
    ap.add_argument("--apply", action="store_true")
    ap.add_argument("--backup", default=f"/global/scratch/users/tbellg/claude_scratch/paper_candidate_genes_backup_{lib.PANEL}",
                    help="where the files about to be replaced / archived are kept (outside the Drive mirror)")
    a = ap.parse_args()
    P, S = plan()
    for k, why in S.items(): print(f"  skip {k}: {why}")
    if not (os.path.isdir(SRC) and P):
        raise SystemExit(f"no evidence sheets under {SRC}: nothing to copy (and nothing archived)")
    have = {os.path.basename(f) for f in glob.glob(f"{DST}/*") if os.path.isfile(f)}
    new, repl = sorted(set(P) - have), sorted(set(P) & have)
    stale = sorted(have - set(P))
    print(f"panel {lib.PANEL}: {len(P)} sheet files in {SRC}\n  new {len(new)}, replacing {len(repl)}, "
          f"existing not replaced {len(stale)} ({'moved to ' + a.backup if a.dropped == 'archive' else 'kept'})")
    for k in new: print(f"  + {k}")
    for k in repl: print(f"  ~ {k}")
    for k in stale: print(f"  {'>' if a.dropped == 'archive' else '='} {k}")
    if not a.apply:
        print("dry run: pass --apply to copy"); return
    ar = a.backup
    if (a.dropped == "archive" and stale) or repl:
        os.makedirs(ar, exist_ok=True)
    for k in repl:                                   # a file about to be replaced is kept first (never overwritten there)
        if not os.path.exists(f"{ar}/{k}"):
            shutil.copy2(f"{DST}/{k}", f"{ar}/{k}")
    if a.dropped == "archive":
        for k in stale:
            shutil.move(f"{DST}/{k}", f"{ar}/{k}")
    for k, f in P.items():
        shutil.copy2(f, f"{DST}/{k}")
    print(f"copied {len(P)} files into {DST}")


if __name__ == "__main__":
    main()
