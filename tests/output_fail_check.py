#!/usr/bin/env python3
"""Lost outputs at the level of the drivers (docs/production_run.md section 12).

usage: output_fail_check.py --rt RT_DRIVER [--radhydro RADHYDRO] --src SOURCE_DIR --work WORKDIR

An output file is made to fail by putting a link to /dev/full in its place
before the run: the open succeeds and every write fails with ENOSPC (a full
disk). A binary field fails at the write, a small text file (stats.txt) only
when its buffer is flushed at the close, a log (timing.txt) at each flush.
A file that cannot be opened is made by putting a regular file where its
directory should be. Checked for each driver:

1. A run without failures exits with 0 and writes no OUTPUT_FAILURES.txt.
2. A run that loses outputs still finishes and writes every other file
   byte-identically, names each lost file on stderr, lists exactly the lost
   paths in <outdir>/OUTPUT_FAILURES.txt and exits with code 3.
3. With --strict-output the run stops at the first failed write with exit
   code 1; the file is listed, the later steps are not written.
4. A new run in the same directory starts the list afresh.
"""
import argparse
import filecmp
import os
import shutil
import subprocess
import sys

EXIT_LOST = 3
fails = []


def run(cmd):
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    return r.returncode, r.stdout, r.stderr


def check(cond, msg):
    if not cond:
        fails.append(msg)
        print("  FAIL: " + msg)


def listed(odir):
    p = os.path.join(odir, "OUTPUT_FAILURES.txt")
    if not os.path.exists(p):
        return None
    return [l.strip() for l in open(p) if l.strip() and not l.startswith("#")]


def fresh(d):
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    return d


def full_link(path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    os.symlink("/dev/full", path)


def same_files(name, ref, new, skip):
    """every regular file of ref (but the skipped) is in new with the same bytes"""
    n = 0
    for root, _, files in os.walk(ref):
        for f in files:
            rel = os.path.relpath(os.path.join(root, f), ref)
            if rel in skip or os.path.basename(rel) in skip:
                continue
            a, b = os.path.join(ref, rel), os.path.join(new, rel)
            if os.path.islink(b) or not os.path.isfile(b):
                check(False, f"{name}: {rel} is missing")
            elif not filecmp.cmp(a, b, shallow=False):
                check(False, f"{name}: {rel} differs from the run without failures")
            n += 1
    return n


def case_lost(name, cmd, odir, ref, lost, skip, err_needles=()):
    rc, out, err = run(cmd)
    print(f"  {name}: exit {rc}")
    check(rc == EXIT_LOST, f"{name}: exit code {rc}, expected {EXIT_LOST}; stderr: {err.strip()[-400:]}")
    want = [os.path.join(odir, l) for l in lost]
    got = listed(odir)
    # each lost path once (the order is that of the first failures)
    check(got is not None and sorted(got) == sorted(want), f"{name}: OUTPUT_FAILURES.txt lists {got}, expected {want}")
    for p in want:
        check(f"writing {p} failed" in err, f"{name}: stderr does not report {p}")
    check("OUTPUT LOST" in err and f"exit code {EXIT_LOST}" in err, f"{name}: no summary line on stderr")
    for n in err_needles:
        check(n in err, f"{name}: stderr lacks '{n}'")
    nf = same_files(name, ref, odir, set(skip) | set(lost))
    check(nf > 0, f"{name}: nothing compared")
    return err


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rt", required=True)
    ap.add_argument("--radhydro")
    ap.add_argument("--src", required=True)
    ap.add_argument("--work", required=True)
    a = ap.parse_args()
    src, work = os.path.abspath(a.src), os.path.abspath(a.work)
    if not os.path.exists("/dev/full"):
        print("no /dev/full: skipped")
        return 77
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)

    # ---- rt_driver: step_NNNN/{<field>.bin, stats.txt, rt_stats.txt}, ray.log ----
    print("rt_driver")
    prob = os.path.join(src, "tests", "problems", "uniform_1src")
    base = [a.rt, prob]
    tail = ["--nsteps", "2"]
    skip = {"params_effective.txt"}  # its header names the output directory
    ref = fresh(os.path.join(work, "rt_ref"))
    rc, out, err = run(base + [ref] + tail)
    check(rc == 0, f"rt_driver, no failures: exit code {rc}: {err.strip()[-300:]}")
    check(listed(ref) is None, "rt_driver, no failures: OUTPUT_FAILURES.txt exists")
    check("OUTPUT LOST" not in err and "output error" not in err, "rt_driver, no failures: a failure is reported")

    # a binary field, the buffered stats.txt, and both in the next step
    d = fresh(os.path.join(work, "rt_lost"))
    lost = ["step_0001/fHI.bin", "step_0001/stats.txt", "step_0002/rt_stats.txt", "step_0002/w_gas.bin"]
    for l in lost:
        full_link(os.path.join(d, l))
    case_lost("rt_driver, fields and stats.txt on a full device", base + [d] + tail, d, ref, lost, skip)
    for l in lost:
        check(os.path.islink(os.path.join(d, l)), f"rt_driver: the link {l} was removed")

    # a step directory that cannot be made: the directory and its 16 files
    d = fresh(os.path.join(work, "rt_nodir"))
    open(os.path.join(d, "step_0001"), "w").close()
    names = sorted(f for f in os.listdir(os.path.join(ref, "step_0001")))
    rc, out, err = run(base + [d] + tail)
    got = listed(d)
    print(f"  rt_driver, a step directory that cannot be made: exit {rc}")
    check(rc == EXIT_LOST, f"rt_driver, no step directory: exit code {rc}: {err.strip()[-300:]}")
    want = sorted(os.path.join(d, "step_0001", f) for f in names)
    check(got is not None and got[0] == os.path.join(d, "step_0001") and sorted(got[1:]) == want,
          f"rt_driver, no step directory: OUTPUT_FAILURES.txt lists {got}")
    check(same_files("rt_driver, no step directory", os.path.join(ref, "step_0002"),
                     os.path.join(d, "step_0002"), set()) == len(names), "rt_driver: step_0002 is not complete")

    # the log
    d = fresh(os.path.join(work, "rt_log"))
    full_link(os.path.join(d, "ray.log"))
    case_lost("rt_driver, ray.log on a full device", base + [d] + tail, d, ref, ["ray.log"], skip)

    # strict: stops at the first failure
    d = fresh(os.path.join(work, "rt_strict"))
    full_link(os.path.join(d, "step_0001/temp.bin"))
    rc, out, err = run(base + [d] + tail + ["--strict-output"])
    print(f"  rt_driver --strict-output: exit {rc}: {err.strip().splitlines()[-1] if err.strip() else ''}")
    check(rc == 1, f"rt_driver --strict-output: exit code {rc}, expected 1")
    check(listed(d) == [os.path.join(d, "step_0001/temp.bin")], f"rt_driver --strict-output: list {listed(d)}")
    check("--strict-output" in err, "rt_driver --strict-output: the error does not name the option")
    check(not os.path.exists(os.path.join(d, "step_0002")), "rt_driver --strict-output: the run went on")
    check(not os.path.exists(os.path.join(d, "step_0001", "rhog.bin")),
          "rt_driver --strict-output: files after the failed one were written")
    # without failures the option changes nothing
    d2 = fresh(os.path.join(work, "rt_strict_ok"))
    rc, out, err = run(base + [d2] + tail + ["--strict-output"])
    check(rc == 0 and listed(d2) is None, f"rt_driver --strict-output without failures: exit code {rc}")
    same_files("rt_driver --strict-output without failures", ref, d2, skip)

    # a new run in the directory of the strict one: the list starts afresh
    os.remove(os.path.join(d, "step_0001/temp.bin"))
    rc, out, err = run(base + [d] + tail)
    check(rc == 0 and listed(d) is None, f"rt_driver, rerun: exit code {rc}, list {listed(d)}")
    same_files("rt_driver, rerun", ref, d, skip)

    # ---- radhydro: step stats.txt, fields, timing.txt, the logs, Pk ----
    if a.radhydro:
        print("radhydro")
        prob = os.path.join(src, "tests", "problems_full", "smoke")
        base = [a.radhydro, prob]
        tail = ["--quiet", "--set", "run_steps=2", "--set", "fields_every=1"]
        skip = {"timing.txt", "params_effective.txt"}  # wall times; the header
        ref = fresh(os.path.join(work, "full_ref"))
        rc, out, err = run(base + [ref] + tail)
        check(rc == 0, f"radhydro, no failures: exit code {rc}: {err.strip()[-300:]}")
        check(listed(ref) is None, "radhydro, no failures: OUTPUT_FAILURES.txt exists")
        check("OUTPUT LOST" not in err, "radhydro, no failures: a failure is reported")

        d = fresh(os.path.join(work, "full_lost"))
        lost = ["step_0000/stats.txt", "step_0001/u_gas.bin", "step_0001/stats.txt", "timing.txt",
                "Log/hydro.log", "step_0002/fHI.bin"]
        for l in lost:
            full_link(os.path.join(d, l))
        case_lost("radhydro, stats.txt, fields and logs on a full device", base + [d] + tail, d, ref, lost, skip)

        d = fresh(os.path.join(work, "full_strict"))
        full_link(os.path.join(d, "step_0001/stats.txt"))
        rc, out, err = run(base + [d] + tail + ["--strict-output"])
        print(f"  radhydro --strict-output: exit {rc}: {err.strip().splitlines()[-1] if err.strip() else ''}")
        check(rc == 1, f"radhydro --strict-output: exit code {rc}, expected 1")
        check(listed(d) == [os.path.join(d, "step_0001/stats.txt")], f"radhydro --strict-output: list {listed(d)}")
        check(not os.path.exists(os.path.join(d, "step_0002")), "radhydro --strict-output: the run went on")

    if fails:
        print(f"\n{len(fails)} FAILED")
        for f in fails:
            print("  " + f)
        return 1
    shutil.rmtree(work, ignore_errors=True)
    print("OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
