#!/usr/bin/env python3
"""Restart with the ray_lside_init key (docs/rt_moments.md section 8.13).

usage: ray_geo_restart_check.py RESTART_CHECK RADHYDRO PROBLEM WORKDIR STEP [--set key=value ...]

The key is not stored in the checkpoint. Requires
  - a run with ray_lside_init = 0 to restart bit-identically with the same
    value (restart_check.py, whose run A is reused below);
  - the restart of that checkpoint without the key (the default, 2) to be
    refused with a message that names the key: the checkpoint holds rays
    below the default's lowest level.
Exit 0 if both hold.
"""
import os
import shutil
import subprocess
import sys


def main():
    rc, exe, prob, work, step = sys.argv[1:6]
    sets = sys.argv[6:]
    key = ["--set", "ray_lside_init=0"]
    r = subprocess.run([sys.executable, rc, exe, prob, work, step] + sets + key)
    if r.returncode != 0:
        sys.exit("FAIL: the restart with the same ray_lside_init is not identical")
    ck = os.path.join(work, "A", "restart", f"checkpoint_{int(step):04d}.bin")
    c = os.path.join(work, "C")
    if os.path.isdir(c):
        shutil.rmtree(c)
    os.makedirs(c)
    r = subprocess.run([exe, prob, c, "--quiet", "--restart", ck] + sets + ["--set", "fields_every=1"],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    open(c + ".log", "w").write(r.stdout)
    if r.returncode == 0 or "ray_lside_init" not in r.stdout:
        print(r.stdout[-2000:])
        sys.exit("FAIL: the restart with the default ray_lside_init was not refused")
    print("refused:", [x for x in r.stdout.splitlines() if "ray_lside_init" in x][-1])
    print("OK")


if __name__ == "__main__":
    main()
