#!/usr/bin/env python
"""Final step of the 2026-10-16 resubmission (`_resubmit_finalize.sh`): after every fit has run, move everything in the
burden results that the resubmission did NOT rewrite to results/sv_adaptive/_retired_2026-10-16/, so a notebook that still
reads a pre-fix or retired fit fails loudly instead of silently mixing it in.

  live fit folders  final_models_pooled_all, final_models_cargo, final_models_cargo_teshuf (with their perm/): every file
                    last written before the resubmission's table step (CUT) moves, keeping its relative path
  legacy folders    final_models, final_models_pooled, final_models_pooled_all_noTE, final_models_sv4_all,
                    final_models_sv4_noTE, final_models_sv6_all, onestage: moved whole (no live fit writes them)
  burden tables     founder_burden*.csv / founder_kinship_event*.npy in results/sv_adaptive other than the live inputs
                    of the resubmitted fits (LIVE below)
Writes _retired_2026-10-16/MANIFEST.csv (source, destination, last modified) and README.txt; every move is undone by
`python _resubmit_retire.py --restore`. Env: basic. Usage: python _resubmit_retire.py [--dry-run | --restore]
"""
import os, sys, glob, shutil, time
import pandas as pd

SA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results", "sv_adaptive")
RT = f"{SA}/_retired_2026-10-16"
CUT = time.mktime(time.strptime("2026-10-16 13:30", "%Y-%m-%d %H:%M"))      # local time; the table step began 13:31
LIVE_DIRS = ["final_models_pooled_all", "final_models_cargo", "final_models_cargo_teshuf"]
LEGACY_DIRS = ["final_models", "final_models_pooled", "final_models_pooled_all_noTE", "final_models_sv4_all",
               "final_models_sv4_noTE", "final_models_sv6_all", "onestage"]
LIVE = {"founder_burden_event.csv", "founder_burden_event_minor.csv", "founder_burden_event_cargo12t_minor.csv",
        "founder_burden_event_gte18_minor.csv", "founder_burden_event_cr70_minor.csv", "founder_burden_event_cr50_minor.csv",
        "founder_burden_event_freq_minor.csv", "founder_burden_event_size_minor.csv",
        "founder_burden_event_size_minor_2bin.csv", "founder_burden_event_callrate_minor.csv",
        "founder_burden_event_tierdens_minor.csv", "founder_burden_event_tiersize_minor.csv"}
LIVE |= {os.path.basename(f) for f in glob.glob(f"{SA}/founder_burden_event_*_loc6_minor.csv")}


def restore():
    M = pd.read_csv(f"{RT}/MANIFEST.csv")
    for s, d in zip(M.source, M.destination):
        os.makedirs(os.path.dirname(f"{SA}/{s}"), exist_ok=True); shutil.move(f"{RT}/{d}", f"{SA}/{s}")
    print(f"restored {len(M)} entries")


def main(dry):
    rows = []
    for d in LIVE_DIRS:
        for root, _, files in os.walk(f"{SA}/{d}"):
            for f in files:
                p = os.path.join(root, f)
                if os.path.getmtime(p) < CUT: rows.append(os.path.relpath(p, SA))
    rows += [d for d in LEGACY_DIRS if os.path.isdir(f"{SA}/{d}")]
    rows += sorted(os.path.basename(f) for f in glob.glob(f"{SA}/founder_burden*.csv") + glob.glob(f"{SA}/founder_kinship_event*.npy")
                   if os.path.basename(f) not in LIVE)
    for n in LIVE:   # the live inputs must all be fresh: rebuilt by the table step or the late rebuild
        if os.path.getmtime(f"{SA}/{n}") < CUT:
            if not dry: raise SystemExit(f"live input {n} was not rebuilt -- not retiring anything")
            print(f"  (not yet rebuilt: {n})")
    M = pd.DataFrame({"source": rows, "destination": rows,
                      "last_modified": [time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(f"{SA}/{r}"))) for r in rows]})
    by = M.source.str.split("/").str[0].value_counts()
    print(f"{'would move' if dry else 'moving'} {len(M)} entries:\n" + by.to_string())
    if dry: return
    os.makedirs(RT, exist_ok=True)
    for r in rows:
        os.makedirs(os.path.dirname(f"{RT}/{r}") or RT, exist_ok=True); shutil.move(f"{SA}/{r}", f"{RT}/{r}")
    M.to_csv(f"{RT}/MANIFEST.csv", index=False)
    open(f"{RT}/README.txt", "w").write(
        "Retired by the burden-model resubmission of 2026-10-16 (r1_sv_negative_selection/_submit_resubmit.sh,\n"
        "RESUBMIT_TODO.md): every burden fit output not rewritten by the resubmission (pre-fix fits, rate fits, non-minor\n"
        "fits, retired parameterisations, the _snpcount check fits), the legacy final_models* / onestage folders, and the\n"
        "burden tables that no resubmitted fit reads. Paths are relative to results/sv_adaptive/; MANIFEST.csv lists each.\n"
        "Undo: python _resubmit_retire.py --restore\n")
    print(f"moved; manifest {RT}/MANIFEST.csv")


if __name__ == "__main__":
    restore() if "--restore" in sys.argv else main("--dry-run" in sys.argv)
