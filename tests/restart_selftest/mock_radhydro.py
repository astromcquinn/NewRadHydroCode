#!/usr/bin/env python3
"""A stand-in for apps/radhydro in the self-test of tests/restart_check.py.

usage: mock_radhydro.py PROBLEM OUTDIR [--quiet] [--set key=value ...] [--restart CHECKPOINT]

It "runs" steps 1..nsteps (default 4) and writes, for every step, what
restart_check.py looks at: step_NNNN/{stats.txt,fHI.bin,temp.bin}, a line of
Log/hydro.log, a movie frame (two files and a line of movie/frames.txt), a
line of timing.txt, at every second step the snapshot DM/xv_dm.z=<z>, and
with restart_every = 1 the file restart/checkpoint_NNNN.bin, which holds
only the step number. A file's contents depend on the step alone, so a
complete restarted run is byte-identical to the uninterrupted one.

--set mock_fault=<name> makes the RESTARTED run (the one given --restart)
wrong while it still exits 0:
  stop_early        the last step is not run (the run "completes" a step short)
  skip_first        the first step after the checkpoint is not run
  drop_file         the last step's temp.bin is not written
  drop_frame        the last frame is not written
  drop_frame_file   the last frame's temp file is not written (its line is)
  drop_snapshot     the last snapshot is not written
  no_log            Log/hydro.log stays empty
  short_log         Log/hydro.log lacks its first line
  wrong_bytes       the last step's fHI.bin differs
"""
import os
import struct
import sys
import time


def main():
    a = sys.argv[1:]
    out = a[1]
    sets, restart = {}, None
    i = 2
    while i < len(a):
        if a[i] == "--set":
            k, v = a[i + 1].split("=", 1)
            sets[k] = v
            i += 2
        elif a[i] == "--restart":
            restart = a[i + 1]
            i += 2
        else:
            i += 1
    nsteps = int(sets.get("mock_nsteps", 4))
    fault = sets.get("mock_fault", "") if restart else ""
    first = 1
    if restart:
        first = struct.unpack("<i", open(restart, "rb").read())[0] + 1
    steps = list(range(first, nsteps + 1))
    if fault == "stop_early":
        steps = steps[:-1]
    if fault == "skip_first":
        steps = steps[1:]
    for d in ("Log", "movie", "DM", "restart"):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    log = open(os.path.join(out, "Log", "hydro.log"), "w")
    frames = open(os.path.join(out, "movie", "frames.txt"), "w")
    frames.write("# frame istep istep_rt redshift\n")
    timing = open(os.path.join(out, "timing.txt"), "w")
    timing.write("# istep redshift t_total [s, this step]\n")
    if not restart:   # the initial state: step_0000 and its record
        os.makedirs(os.path.join(out, "step_0000"))
        open(os.path.join(out, "step_0000", "stats.txt"), "w").write("istep = 0\n")
        log.write(" initial\n")
    for n in steps:
        last = n == nsteps
        time.sleep(0.03)   # the files of a step are newer than the checkpoint before it
        z = 30.0 - n
        d = os.path.join(out, f"step_{n:04d}")
        os.makedirs(d)
        open(os.path.join(d, "stats.txt"), "w").write(f"istep = {n}\nredshift = {z}\n")
        blob = struct.pack("<8f", *[n + 0.125 * j for j in range(8)])
        open(os.path.join(d, "fHI.bin"), "wb").write(blob[::-1] if (fault == "wrong_bytes" and last) else blob)
        if not (fault == "drop_file" and last):
            open(os.path.join(d, "temp.bin"), "wb").write(blob)
        if not (fault == "no_log" or (fault == "short_log" and n == steps[0])):
            log.write(f"  {z:.5E}  1.00000E+00\n")
        if not (fault == "drop_frame" and last):
            frames.write(f"{n - 1:6d} {n:6d} {7 * n:6d} {z:.8f}\n")
            open(os.path.join(out, "movie", f"frame_{n - 1:05d}_fHI.bin"), "wb").write(blob)
            if not (fault == "drop_frame_file" and last):
                open(os.path.join(out, "movie", f"frame_{n - 1:05d}_temp.bin"), "wb").write(blob)
        if n % 2 == 0 and not (fault == "drop_snapshot" and last):
            open(os.path.join(out, "DM", f"xv_dm.z={z:.4f}"), "wb").write(blob)
        timing.write(f"{n:5d} {z:10.6f} {time.perf_counter():.4f}\n")
        if sets.get("restart_every") == "1":
            open(os.path.join(out, "restart", f"checkpoint_{n:04d}.bin"), "wb").write(struct.pack("<i", n))


if __name__ == "__main__":
    main()
