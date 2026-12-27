#!/usr/bin/env python3
"""Ray storage slots beyond 2^31 (RADRAY_RAY_LINK64 builds, docs/parallel.md
section 4.1): no result may depend on the slots.

usage: ray_slot_base_check.py WORKDIR DRIVER PROBLEM BASE [driver args ...]

DRIVER is run twice as `DRIVER PROBLEM <WORKDIR>/{plain,shifted} [driver
args]`, the second time with RADRAY_RAY_SLOT_BASE = BASE, which makes the
deterministic pool hand out the slots BASE + 1 ... BASE + Nray_max. Every
output file must be byte-identical between the two (timing files and logs
with wall-clock times are skipped). The shifted run reserves (BASE +
Nray_max) rays of address space, 96 B each, and its loops over the storage
pass BASE empty slots per substep: a test for a machine that maps a few
hundred GB, not for a CI runner. Exit 0 if identical.
"""
import glob
import os
import shutil
import subprocess
import sys

SKIP = ("timing.txt", "ray.log", "rt.log", "stdout.log", "params_effective.txt")


def main():
    work, drv, prob, base = sys.argv[1:5]
    args = sys.argv[5:]
    outs = {}
    for name, env in (("plain", {}), ("shifted", {"RADRAY_RAY_SLOT_BASE": base})):
        o = os.path.join(work, name)
        if os.path.isdir(o):
            shutil.rmtree(o)
        os.makedirs(o)
        e = {k: v for k, v in os.environ.items() if k != "RADRAY_RAY_SLOT_BASE"}
        e.update(env)
        with open(o + ".log", "w") as f:
            r = subprocess.run([drv, prob, o] + args, env=e, stdout=f, stderr=subprocess.STDOUT)
        if r.returncode != 0:
            print(open(o + ".log").read()[-2000:])
            sys.exit(f"driver failed ({name})")
        outs[name] = o
    files = sorted(os.path.relpath(f, outs["plain"])
                   for f in glob.glob(os.path.join(outs["plain"], "**", "*"), recursive=True)
                   if os.path.isfile(f) and os.path.basename(f) not in SKIP)
    bad = [rel for rel in files
           if not os.path.exists(os.path.join(outs["shifted"], rel))
           or open(os.path.join(outs["shifted"], rel), "rb").read() != open(os.path.join(outs["plain"], rel), "rb").read()]
    print(f"{len(files)} files compared, slots shifted by {base}")
    for x in bad[:20]:
        print("  DIFF", x)
    print("IDENTICAL" if not bad and files else "DIFFERENT")
    sys.exit(0 if not bad and files else 1)


if __name__ == "__main__":
    main()
