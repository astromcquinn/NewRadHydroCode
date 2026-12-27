#!/usr/bin/env python3
"""Bit-identical restart of apps/radhydro.

usage: restart_check.py [--restart-exe RADHYDRO_B] [--launch LAUNCHER FLAGS NPFLAG NP [--restart-np NPB]]
                        RADHYDRO PROBLEM WORKDIR STEP [--set key=value ...]

(--launch: both runs under the MPI launcher; FLAGS a ;-separated list, as
CMake passes it. --restart-np: the restart on NPB ranks instead of NP, a
checkpoint read on another rank count. --restart-exe: the restart with
another binary, a checkpoint read by another build, e.g. one with
-DRADRAY_RAY_LINK64=ON reading the file of a default build.)

Run A writes a checkpoint after every step (restart_every = 1,
restart_keep_latest = 0) and all fields every step. Run B restarts from A's
checkpoint of step STEP into a fresh directory. Exit 0 on success.

B must write what A wrote after that checkpoint, all of it and nothing else:
  - the directories step_NNNN of every step after STEP, up to A's last one,
    each with the files A's has;
  - the movie frames of those steps: the lines of movie/frames.txt (their
    istep column) and every file of those frames;
  - every other file A wrote after the checkpoint (DM/, Gas/, RT/, Ray/,
    Pk/, the end-of-run summaries): the files of A newer than the
    checkpoint file. A coarse file clock can only leave a file out of this
    list, never add one;
  - Log/hydro.log: the tail of A's, and not empty (one line per step where
    A's has one per step);
  - timing.txt: a line for each of those steps (the times differ).
Every file B writes must be byte-identical to A's file of the same name
(timing.txt and the logs apart). The checkpoints are not required of B:
restart/ holds A's every step, B's on the problem's own schedule, and B's
are compared where A has one of the same name.
"""
import glob
import os
import re
import shutil
import subprocess
import sys


def run(cmd, log):
    with open(log, "w") as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        print(open(log).read()[-3000:])
        sys.exit(f"failed: {' '.join(cmd)}")


def main():
    args = sys.argv[1:]
    launch = launch_b = []
    exe_b = None
    if args and args[0] == "--restart-exe":
        exe_b = args[1]
        args = args[2:]
    if args and args[0] == "--launch":
        launcher, flags, npflag, np = args[1:5]
        launch = [launcher] + [f for f in flags.split(";") if f] + [npflag, np]
        launch_b = launch
        args = args[5:]
        if args and args[0] == "--restart-np":
            launch_b = launch[:-1] + [args[1]]
            args = args[2:]
    exe, prob, work, step = args[0], args[1], args[2], int(args[3])
    sets = args[4:]
    a, b = os.path.join(work, "A"), os.path.join(work, "B")
    for d in (a, b):
        if os.path.isdir(d):
            shutil.rmtree(d)
        os.makedirs(d)
    common = sets + ["--set", "fields_every=1"]
    run(launch + [exe, prob, a, "--quiet", "--set", "restart_every=1", "--set", "restart_keep_latest=0"]
        + common, a + ".log")
    ck = os.path.join(a, "restart", f"checkpoint_{step:04d}.bin")
    run(launch_b + [exe_b or exe, prob, b, "--quiet", "--restart", ck] + common, b + ".log")

    bad, n = [], 0
    for f in sorted(glob.glob(os.path.join(b, "**", "*"), recursive=True)):
        rel = os.path.relpath(f, b)
        if (os.path.isdir(f) or rel in ("timing.txt", "movie/frames.txt")
                or rel.startswith("Log/")):
            continue
        g = os.path.join(a, rel)
        n += 1
        if not os.path.exists(g):
            bad.append(f"{rel}: not in the uninterrupted run")
        elif open(f, "rb").read() != open(g, "rb").read():
            bad.append(f"{rel}: differs")

    # Completeness: what A wrote after the checkpoint
    def step_dirs(d):
        return {int(m.group(1)): m.group(0) for m in
                (re.fullmatch(r"step_(\d+)", x) for x in os.listdir(d)) if m}

    def missing(rel, why):
        if not os.path.exists(os.path.join(b, rel)):
            bad.append(f"{rel}: missing in the restarted run ({why})")

    sa, sb = step_dirs(a), step_dirs(b)
    want = {k: v for k, v in sa.items() if k > step}
    for k in sorted(set(want) - set(sb)):
        bad.append(f"{want[k]}: missing in the restarted run (the uninterrupted run goes on to step {max(sa)})")
    for k in sorted(set(sb) - set(want)):
        bad.append(f"{sb[k]}: a step the uninterrupted run did not write after step {step}")
    for k in sorted(set(want) & set(sb)):
        for fn in sorted(os.listdir(os.path.join(a, want[k]))):
            missing(os.path.join(want[k], fn), "a file of the step")
    # every other file of A newer than the checkpoint (the logs, timing.txt
    # and the frame list are appended to: below)
    t_ck = os.stat(ck).st_mtime_ns
    for f in sorted(glob.glob(os.path.join(a, "**", "*"), recursive=True)):
        rel = os.path.relpath(f, a)
        if (os.path.isdir(f) or rel in ("timing.txt", "movie/frames.txt")
                or rel.split(os.sep)[0] in ("Log", "restart") or os.stat(f).st_mtime_ns <= t_ck):
            continue
        missing(rel, "written after the checkpoint")

    def lines(fn):
        return [x for x in open(fn).read().splitlines() if not x.startswith("#")] if os.path.exists(fn) else None

    # the frames of the steps after STEP (frames.txt: frame, istep, ...)
    fa, fb = lines(os.path.join(a, "movie/frames.txt")), lines(os.path.join(b, "movie/frames.txt"))
    if fa is not None:
        n += 1
        try:
            exp = [x for x in fa if int(x.split()[1]) > step]
        except (IndexError, ValueError):
            exp = None   # another layout: the tail of A's
        if fb is None:
            bad.append("movie/frames.txt: missing in the restarted run")
        elif exp is None:
            if not fb or fa[-len(fb):] != fb:
                bad.append("movie/frames.txt: not the tail of the uninterrupted run's")
        elif fb != exp:
            bad.append(f"movie/frames.txt: {len(fb)} frames, not the {len(exp)} the uninterrupted run wrote after step {step}")
        for x in exp or []:
            for f in sorted(glob.glob(os.path.join(a, "movie", f"frame_{int(x.split()[0]):05d}_*"))):
                missing(os.path.relpath(f, a), "a file of a frame after the checkpoint")
    # hydro.log: the tail of A's; one line per step where A's has that
    ha, hb = lines(os.path.join(a, "Log/hydro.log")), lines(os.path.join(b, "Log/hydro.log"))
    if ha:
        n += 1
        per_step = sa and len(ha) == len(sa)   # (step_0000 and the initial record included)
        if hb is None:
            bad.append("Log/hydro.log: missing in the restarted run")
        elif not hb:
            bad.append("Log/hydro.log: empty in the restarted run")
        elif ha[-len(hb):] != hb:
            bad.append("Log/hydro.log: differs from the tail of the uninterrupted run")
        elif per_step and len(hb) != len(want):
            bad.append(f"Log/hydro.log: {len(hb)} records for {len(want)} steps")
    # timing.txt: a line per step (its first column), to the last step
    ta, tb = lines(os.path.join(a, "timing.txt")), lines(os.path.join(b, "timing.txt"))
    if ta is not None:
        n += 1
        got = None if tb is None else [int(x.split()[0]) for x in tb]
        if got != sorted(want):
            bad.append(f"timing.txt: steps {got}, expected {sorted(want)}")

    nsteps = len(sb)
    ranks = f" ({launch[-1]} ranks, the restart on {launch_b[-1]})" if launch_b != launch else ""
    print(f"restart from step {step}{ranks}: {nsteps} steps, {n} files compared")
    for x in bad[:20]:
        print("  DIFF", x)
    if nsteps == 0:
        bad.append("the restarted run wrote no steps")
        print("  DIFF", bad[-1])
    print("IDENTICAL" if not bad else f"DIFFERENT ({len(bad)} items)")
    sys.exit(0 if not bad else 1)

if __name__ == "__main__":
    main()
