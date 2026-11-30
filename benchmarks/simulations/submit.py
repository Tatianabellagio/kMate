#!/usr/bin/env python
"""Submit every pool and fit that is not done yet, then the scoring.

Usage: python submit.py [FIGURE ...] [--dry-run]     (figures as named in runs.py; default all)

One Slurm job per missing pool (simulate.py), one per finished pool that lacks a truth table of its founder set
(simulate.py --truth), one per missing fit (fit.py, after its pool), and score.py after all of them. A pool or fit is
done when its directory has a DONE file (and a pool every truth table). A pool or fit whose job is already in the queue
(same job name, e.g. from an earlier call for another figure that shares it) is not submitted again: its queued job is
used as the dependency instead, so two jobs never write one directory. Env: kmate.
"""
import os, sys, subprocess
import config as C
from runs import all_fits
from simulate import missing_truth


def pool_done(pool_id):
    return os.path.exists(f"{C.POOLS}/{pool_id}/DONE")


def fit_done(fit_id):
    return os.path.exists(f"{C.FITS}/{fit_id}/DONE")


def queued():
    """{job name: job id} of this user's pending and running jobs."""
    out = subprocess.run(["squeue", "--me", "-h", "-t", "PD,R,CF", "-o", "%j %i"], check=True, capture_output=True, text=True).stdout
    return dict(l.split() for l in out.splitlines())


def sbatch(name, resources, command, after=(), dry=False, kind="afterok", where=C.SBATCH):
    dep = [f"--dependency={kind}:{':'.join(after)}"] if after else []
    cmd = ["sbatch", "--parsable", "--requeue", f"--job-name={name}", f"--output={C.LOGS}/{name}_%j.out",
           *where, *resources, *dep, f"--chdir={C.HERE}", f"--wrap={command}"]
    if dry:
        print(" ".join(cmd[:-1]), repr(command))
        return "DRY"
    return subprocess.run(cmd, check=True, capture_output=True, text=True).stdout.strip().split(";")[0]


def main(args):
    dry = "--dry-run" in args
    figures = [a for a in args if not a.startswith("--")] or None
    os.makedirs(C.LOGS, exist_ok=True)
    fits = all_fits(figures)
    pool_job, fit_jobs, inq = {}, [], queued()
    for fit in fits.values():
        pid = fit.pool.id
        if pid not in pool_job:
            if f"sim_{pid}" in inq or f"truth_{pid}" in inq:
                pool_job[pid] = inq.get(f"sim_{pid}", inq.get(f"truth_{pid}"))
            elif not pool_done(pid):
                pool_job[pid] = sbatch(f"sim_{pid}", C.SIM_RES, f"{C.PYTHON} -u simulate.py {pid}", dry=dry)
            elif missing_truth(fit.pool):
                pool_job[pid] = sbatch(f"truth_{pid}", C.SIM_RES, f"{C.PYTHON} -u simulate.py {pid} --truth", dry=dry)
            else:
                pool_job[pid] = None
        if f"fit_{fit.id}" in inq:
            fit_jobs.append(inq[f"fit_{fit.id}"])
        elif not fit_done(fit.id):
            after = [pool_job[pid]] if pool_job[pid] else []
            where, res = (C.TIMED_SBATCH, C.TIMED_RES) if fit.timed else (C.SBATCH, C.FIT_RES)
            fit_jobs.append(sbatch(f"fit_{fit.id}", res, f"{C.PYTHON} -u fit.py {fit.id}", after, dry, where=where))
    n_sim = sum(j is not None for j in pool_job.values())
    print(f"{n_sim} of {len(pool_job)} pools (simulated or given truth) and {len(fit_jobs)} of {len(fits)} fits submitted")
    if fit_jobs:
        print("score ->", sbatch("score", C.SCORE_RES, f"{C.PYTHON} -u score.py", fit_jobs, dry, kind="afterany"))


if __name__ == "__main__":
    main(sys.argv[1:])
