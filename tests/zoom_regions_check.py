#!/usr/bin/env python3
"""Several zoom regions per level, end to end (docs/zoom_turbulence.md 4.2,
"Several disjoint regions per level"; label zoom).

Initial conditions: make_ics.py Zel'dovich at FINE^3 (128), cut by
tools/ics/zoom_from_uniform.py to a base of BASE^3 (32) with two regions
refined to level 2 (base cells 6..9 and 16..19 on every axis) and PAD 6:
their level-1 grids touch and are merged into one shared level-1 patch,
level 2 has two patches.

1. The initial conditions: the patch tree (one level-1 patch, two level-2
   patches with parent 0); each level-2 patch's files byte-identical to
   those of its region cut alone, the base level's too; the mass of the
   classes adds up to the box's (sum of npart 8^-l = BASE^3, exactly).
2. A run of STEPS steps with the hydro, the sink, the RT and the
   sub-cycled level solve (pm_level_regions = -1: one solve per region):
   zoom.txt has two tag boxes on level 1 (one per region, rtags), the
   hierarchy two separate regions on level 2, no base particle inside
   either finest region, one gas slice per finest region
   (zoom_gas_slice.r0/r1), and the timers' level solve per region.
3. The same with pm_level_regions = 0 (one solve over the level): the
   finest regions' gas slices agree with 2. to the solver tolerance (the
   two solve the same problems; reported, with the V-cycles of both).

WORK/problem is the problem the rank, thread and restart checks run
(fixture zoom_regions_problem).

usage: zoom_regions_check.py WORK SRC RADHYDRO
"""
import glob
import os
import re
import shutil
import subprocess
import sys

import numpy as np

BASE, FINE, PAD, BOX, STEPS = 32, 128, 6, 10.0, 4
REGIONS = ("6,6,6,9,9,9", "16,16,16,19,19,19")
SETS = ["legacy_rt=0", "legacy_physics=0", "fields_every=1", "rt_backend=amrex", "hydro_scheme=unsplit",
        "hydro_backend=amrex", "amrex_hydro_max_grid_size=0", "pm_backend=amrex", "amrex_state=1",
        "amrex_max_grid_size=16", "amrex_max_level=2", "pm_level_solve=1", "pm_refine=1", "pm_level_subcycle=1",
        "zoom_levels=1", "sf_overdensity=1.02", "sf_efficiency=1", "movie_dz=0", f"run_steps={STEPS}",
        "step_timers=1"]


def sets(*kv):
    out = []
    for x in kv:
        out += ["--set", x]
    return out


def run(cmd, log):
    with open(log, "w") as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        print(open(log).read()[-4000:])
        sys.exit(f"failed: {' '.join(cmd)}")


def levels(path):
    """[(level, patch, {key: value})] of an ics_levels.txt"""
    out = []
    for line in open(path):
        line = line.split("#")[0].strip()
        m = re.match(r"\[level (\d+)(?: patch (\d+))?\]", line)
        if m:
            out.append((int(m.group(1)), int(m.group(2) or 0), {}))
        elif out and "=" in line:
            k, v = (x.strip() for x in line.split("=", 1))
            out[-1][2][k] = v
    return out


def last_step(run_dir, name):
    ds = sorted(d for d in glob.glob(os.path.join(run_dir, "step_*")) if os.path.exists(os.path.join(d, name)))
    if not ds:
        sys.exit(f"{run_dir}: no step with {name}")
    return ds[-1]


def zoom_lines(path, key):
    return [ln.split() for ln in open(path) if ln.startswith(key + " ")]


def slice_rho(d, r):
    kv = {}
    for ln in open(os.path.join(d, f"zoom_gas_slice.r{r}.txt")):
        if "=" in ln and not ln.startswith("#"):
            k, v = (x.strip() for x in ln.split("=", 1))
            kv[k] = v
    na, nb = int(kv["na"]), int(kv["nb"])
    a = np.fromfile(os.path.join(d, f"zoom_gas_slice.r{r}.bin"), "<f4").reshape(int(kv["ncomp"]), na, nb, order="F")
    return kv, a


def main():
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    work, src, exe = sys.argv[1:]
    if os.path.isdir(work):
        shutil.rmtree(work)
    os.makedirs(work)
    ics = os.path.join(src, "tools", "ics")
    fails = []

    # ---- 1. the initial conditions
    fine = os.path.join(work, "fine")
    run([sys.executable, os.path.join(ics, "make_ics.py"), fine, "--kind", "zeldovich", "--Ngas", str(FINE),
         "--Ndm", str(FINE), "--z-init", "100", "--box", str(BOX), "--seed", "7"], os.path.join(work, "ics_fine.log"))
    prob = os.path.join(work, "problem")
    zr = [sys.executable, os.path.join(ics, "zoom_from_uniform.py"), fine]
    run(zr + [os.path.join(prob, "ics"), "--base", str(BASE), "--pad", str(PAD)] +
        [x for r in REGIONS for x in ("--region", r)], os.path.join(work, "ics_zoom.log"))
    print(open(os.path.join(work, "ics_zoom.log")).read().strip())
    for k, r in enumerate(REGIONS):
        run(zr + [os.path.join(work, f"single{k}"), "--base", str(BASE), "--pad", str(PAD), "--region", r],
            os.path.join(work, f"ics_single{k}.log"))
    shutil.rmtree(fine)
    lv = levels(os.path.join(prob, "ics", "ics_levels.txt"))
    shape = [(l, q, int(kv.get("parent", -1))) for l, q, kv in lv]
    print("patches (level, patch, parent):", shape)
    if shape != [(0, 0, -1), (1, 0, 0), (2, 0, 0), (2, 1, 0)]:
        fails.append(f"the patch tree is {shape}, not one level-1 patch and two level-2 patches")
    # (the base file holds all BASE^3 particles; those under level 1 are skipped)
    under = sum(np.prod([int(x) for x in kv["size"].split()]) // 8 for l, q, kv in lv if l == 1)
    mass = BASE ** 3 - under + sum(int(kv["npart"]) * 8.0 ** -l for l, q, kv in lv if l > 0)
    print(f"mass of the classes: {mass} base particles (BASE^3 = {BASE ** 3})")
    if mass != BASE ** 3:
        fails.append(f"the classes' mass {mass} is not BASE^3")
    for k in range(2):
        for a, b in (("xv_dm.L2", f"xv_dm.L2.p{k}"), ("u_gas.init.L2", f"u_gas.init.L2.p{k}"),
                     ("xv_dm.init", "xv_dm.init"), ("u_gas.init", "u_gas.init")):
            same = open(os.path.join(work, f"single{k}", a), "rb").read() == open(os.path.join(prob, "ics", b), "rb").read()
            if not same:
                fails.append(f"{b} differs from region {k}'s {a} cut alone")
        print(f"region {k}: level-2 and base files byte-identical to the region cut alone")
        shutil.rmtree(os.path.join(work, f"single{k}"))
    smoke = open(os.path.join(src, "tests", "problems_full", "smoke", "params.txt")).read()
    # (the RT from z = 70, the run's end at z = 66: step 4, also for a
    # restart, whose run_steps counts its own steps)
    for k, v in (("N", BASE), ("Ndm", BASE), ("box", f"{BOX:g}"), ("legacy_rt", 0), ("legacy_physics", 0),
                 ("zdata1", "70 66")):
        smoke = re.sub(rf"(?m)^{k} = .*$", f"{k} = {v}", smoke)
    open(os.path.join(prob, "params.txt"), "w").write(smoke)

    # ---- 2. and 3. the runs
    res = {}
    for name, extra in (("on", []), ("off", ["pm_level_regions=0"])):
        out = os.path.join(work, f"run_{name}")
        run([exe, prob, out, "--quiet"] + sets(*SETS, *extra), os.path.join(work, f"run_{name}.log"))
        log = open(os.path.join(work, f"run_{name}.log")).read()
        d = last_step(out, "zoom.txt")
        z = os.path.join(d, "zoom.txt")
        rt = zoom_lines(z, "rtags")
        rg = [x for x in zoom_lines(z, "region") if x[1] == "2"]
        leaves = zoom_lines(z, "leaf")
        print(f"[{name}] {os.path.basename(d)}: tag boxes " + "; ".join(" ".join(x[1:]) for x in rt))
        print(f"[{name}] level-2 regions: " + "; ".join(" ".join(x[2:]) for x in rg))
        for x in leaves:
            print(f"[{name}] " + " ".join(x))
        if len([x for x in rt if x[1] == "1"]) != 2:
            fails.append(f"[{name}] not two tag boxes on level 1")
        if len(rg) != 2:
            fails.append(f"[{name}] the hierarchy has {len(rg)} regions on level 2, not two")
        # (no base particle inside a finest region; the level-1 particles
        # inside the region and its tag box are reported: the region is the
        # IC patch rounded to the blocking factor, the tag box the patch's
        # particles' extent)
        for x in leaves:
            if x[2] == "class" and x[3] == "0" and x[5] != "0":
                fails.append(f"[{name}] base particles inside a finest region: {' '.join(x)}")
        ds = last_step(out, "zoom_gas_slice.r1.bin")
        sl = [slice_rho(ds, r) for r in range(2)]
        for r, (kv, a) in enumerate(sl):
            if kv["finest"] != "2" or not np.any(a[6] == 2):
                fails.append(f"[{name}] slice r{r} shows no finest-level cell")
        nreg = len(re.findall(r"\(2 regions:", log))
        print(f"[{name}] timers lines with a per-region solve: {nreg}")
        solves = re.findall(r"\[2: (\d+) cells, mg depth (\d+), bottom (\d+), sweeps (\d+), (\d+) iters, resid ([0-9.e+-]+)", log)
        if solves:
            print(f"[{name}] level 2 last solve: {solves[-1]}")
        if (nreg > 0) != (name == "on"):
            fails.append(f"[{name}] the per-region solve is {'missing' if name == 'on' else 'used with pm_level_regions = 0'}")
        res[name] = sl
    for r in range(2):
        a, b = res["on"][r][1][0], res["off"][r][1][0]
        if a.shape != b.shape:
            fails.append(f"region {r}: the slices of the two solves differ in shape")
            continue
        m = (a > 0) & (b > 0)
        dmax = float(np.max(np.abs(a[m] / b[m] - 1))) if m.any() else 0.0
        print(f"region {r}: gas density, per-region solve vs one solve: max relative difference {dmax:.2e}")
        if not dmax < 1e-3:
            fails.append(f"region {r}: the per-region and the single solve differ by {dmax:.2e}")
    if not fails:
        for name in ("on", "off"):
            shutil.rmtree(os.path.join(work, f"run_{name}"))
    if fails:
        print("FAIL:\n  " + "\n  ".join(fails))
        sys.exit(1)
    print("OK")


if __name__ == "__main__":
    main()
