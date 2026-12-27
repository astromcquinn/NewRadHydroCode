#!/usr/bin/env python3
"""rt_method = m1 | otvet holds no rays: nray_max_factor does not limit it.

usage: moment_pool_check.py RT_DRIVER PROBLEM_DIR WORKDIR

A ray pool of nray_max_factor x N^3 = 2^31 slots (N = 32, factor 65536) is
more than the int32 ray links hold. The moment methods run with it and give
the files of the default factor, byte for byte; the rays still refuse it.
(params_effective.txt names the factor; ray.log is skipped as in the other
whole-directory comparisons: its Nray/Nray_max depends on it.)
"""
import filecmp
import os
import shutil
import subprocess
import sys

exe, prob, work = sys.argv[1:4]
BIG = "nray_max_factor=65536"
SKIP = {"params_effective.txt", "ray.log"}
bad = []


def run(name, *sets):
    out = os.path.join(work, name)
    shutil.rmtree(out, ignore_errors=True)
    cmd = [exe, prob, out, "--nsteps", "2"]
    for s in sets:
        cmd += ["--set", s]
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return out, r.returncode, r.stdout


os.makedirs(work, exist_ok=True)
for m in ("m1", "otvet"):
    a, ra, ta = run(m, "rt_method=" + m)
    b, rb, tb = run(m + "_big", "rt_method=" + m, BIG)
    if ra or rb:
        bad.append(f"{m}: exit codes {ra}, {rb}: {(tb if rb else ta).strip()[-200:]}")
        continue
    files = [os.path.relpath(os.path.join(r, f), a) for r, _, fs in os.walk(a) for f in fs if f not in SKIP]
    diff = [f for f in files if not filecmp.cmp(os.path.join(a, f), os.path.join(b, f), shallow=False)]
    print(f"{m}: {len(files)} files compared, {len(diff)} differ")
    if diff or not files:
        bad.append(f"{m}: differs with {BIG}: {diff[:4]}")
_, rc, text = run("rays_big", BIG)
if rc == 0 or "Nray_max" not in text:
    bad.append(f"rays: {BIG} was not refused (exit code {rc})")
for x in bad:
    print("FAIL " + x)
print("OK" if not bad else "FAILED")
sys.exit(1 if bad else 0)
