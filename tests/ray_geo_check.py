#!/usr/bin/env python3
"""The ray_lside_init and ray_per_cell keys (Config, docs/rt_moments.md section 8.13).

usage: ray_geo_check.py KEY WORKDIR DRIVER PROBLEM [driver args ...]

KEY = ray_lside_init: the rays of a stellar emission, 12 * 4^level (default 2, the
original's 192; 1 and 0). KEY = ray_per_cell: the rays per cell face at which a ray
splits (default 1, the original's; 0.5 and 0.25).
Runs DRIVER PROBLEM <WORKDIR>/<case> [driver args] (legacy_rt = 0) and requires
  - the default value byte-identical to no key (every output file but timing and
    logs, as nside_merge_check.py): the default keeps the original;
  - the other values to change the fields, with the volume-mean ionized fraction
    within 10 % of the default's;
  - ray_lside_init: the first casting substep of ray.log to cast 12 * 4^level
    rays per emitting cell (the default's count / 192 cells); ray_per_cell: the
    same first casts and fewer casts in total than the default;
  - an out-of-range value, and a non-default value with legacy_rt = 1 or
    rt_method = m1, to be refused.
Exit 0 if all hold.
"""
import glob
import os
import shutil
import subprocess
import sys

import numpy as np

SKIP = ("timing.txt", "ray.log", "rt.log", "stdout.log")
CASES = {
    "ray_lside_init": dict(default="2", other=("1", "0"), bad=("3", "-1")),
    "ray_per_cell": dict(default="1", other=("0.5", "0.25"), bad=("2", "0")),
}


def run(work, drv, prob, args, name, extra):
    o = os.path.join(work, name)
    if os.path.isdir(o):
        shutil.rmtree(o)
    os.makedirs(o)
    with open(o + ".log", "w") as f:
        r = subprocess.run([drv, prob, o] + args + extra, stdout=f, stderr=subprocess.STDOUT)
    return o, r.returncode


def files(o):
    return sorted(os.path.relpath(f, o) for f in glob.glob(os.path.join(o, "**", "*"), recursive=True)
                  if os.path.isfile(f) and os.path.basename(f) not in SKIP)


def same(a, b):
    fa = files(a)
    return bool(fa) and fa == files(b) and all(
        open(os.path.join(a, r), "rb").read() == open(os.path.join(b, r), "rb").read() for r in fa)


def xmean(o):
    c = sorted(glob.glob(os.path.join(o, "**", "*fHI*.bin"), recursive=True)) or \
        sorted(glob.glob(os.path.join(o, "**", "*xHII*.bin"), recursive=True))
    if not c:
        return None
    a = np.fromfile(c[-1], dtype=np.float32)
    return float(1 - a.mean()) if "fHI" in os.path.basename(c[-1]) else float(a.mean())


def casts(o):
    """(source cells, casts) of the first substep that casts, and the total of the casts, from ray.log."""
    logs = glob.glob(os.path.join(o, "**", "ray.log"), recursive=True)
    if not logs:
        return None, None, None
    nsrc, first, total = 0, None, 0
    for line in open(logs[0]):
        t = line.split()
        if len(t) >= 3 and t[0] == "Sources":
            nsrc = int(t[2])
        elif len(t) >= 3 and t[0] == "Cast":
            n = int(t[2])
            total += n
            if first is None and n > 0:
                first = (nsrc, n)
    return (first or (0, 0)) + (total,)


def main():
    key, work, drv, prob = sys.argv[1:5]
    args = sys.argv[5:]
    case = CASES[key]
    os.makedirs(work, exist_ok=True)
    out, ok = {}, True
    todo = [("nokey", []), ("default", ["--set", f"{key}={case['default']}"])]
    todo += [("v" + v, ["--set", f"{key}={v}"]) for v in case["other"]]
    for name, extra in todo:
        out[name], rc = run(work, drv, prob, args, name, extra)
        if rc != 0:
            print(open(out[name] + ".log").read()[-2000:])
            sys.exit(f"driver failed for {name}")
    v1 = case["other"][0]
    refuse = [(f"{key} = {b}", ["--set", f"{key}={b}"]) for b in case["bad"]]
    refuse += [(f"{key} = {v1} with legacy_rt = 1", ["--set", f"{key}={v1}", "--set", "legacy_rt=1"]),
               (f"{key} = {v1} with rt_method = m1", ["--set", f"{key}={v1}", "--set", "rt_method=m1"])]
    for i, (what, extra) in enumerate(refuse):
        _, rc = run(work, drv, prob, args, f"bad{i}", extra)
        print(f"{what} refused: {rc != 0}")
        ok &= rc != 0
    s = same(out["nokey"], out["default"])
    print(f"{key} = {case['default']} byte-identical to no key ({len(files(out['nokey']))} files): {s}")
    ok &= s
    x0 = xmean(out["nokey"])
    n0, c0, t0 = casts(out["nokey"])
    print(f"default: first casting substep {c0} casts from {n0} source cells, {t0} casts in total")
    # (the optically thick source cells deposit in place and emit no rays)
    ok &= n0 > 0 and c0 > 0 and c0 % 192 == 0
    for v in case["other"]:
        o = out["v" + v]
        d = not same(out["nokey"], o)
        x = xmean(o)
        close = x0 is not None and x is not None and abs(x / x0 - 1) < 0.1
        n, c, t = casts(o)
        if key == "ray_lside_init":
            geo = c * 192 == c0 * 12 * 4 ** int(v) and n == n0
            what = f"first casting substep {c} casts against the default's {c0} (12 * 4^{v} per emitting cell: {geo})"
        else:
            geo = c == c0 and t < t0
            what = f"{t} casts in total (fewer than the default's {t0}, the same {c} in the first casting substep: {geo})"
        print(f"{key} = {v}: changes the outputs {d}; <x_HII> {x} against {x0}: within 10 % {close}; {what}")
        ok &= d and close and geo
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
