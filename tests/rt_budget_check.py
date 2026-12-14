#!/usr/bin/env python3
"""The photon budget of the AMReX ray RT across refined levels, with and
without rt_level_cells_max (docs/zoom_turbulence.md section 4.4, "Deep
levels: the photons in flight").

usage: rt_budget_check.py RADHYDRO MAKE_IFRONT WORKDIR [--steps n] [--cells-max K]

The 8 sources of uniform_8src on 32^3 base cells with two nested levels
(tools/hyak/rt_amr_ifront8.slurm's BOX1 and BOX2), run twice with
RADRAY_RT_BUDGET = 1: today's transport (rt_level_cells_max = 0) and the
deep levels sub-cycled (default K = 2: level 2 in two substeps of 2 cells).
RADRAY_RT_BUDGET prints each RT step's photon budget (base units):
  loss    the photons the rays lost in cast_3, summed over every substep of
          every level
  absray  what the leaf cells absorbed of their deposits as the rays see it,
          deposit (1 - fgam)
  pre, post  the photons in flight at the step's end before and after the
          redshifting
From these, E = pre - post(previous step) + loss is what entered the rays in
the step: the sources' emission, plus whatever a migration, a merge, a
split or a parked ray adds or removes.

Checks (exit 1 on failure), on every RT step after the first (the first
holds the thick sources' direct deposits, which no ray carries):
  * both runs: |loss - absray| <= 2e-4 loss (what the rays lose, the cells
    absorb; measured 2e-6 to 7e-5, float deposits);
  * E of the two runs equal to 1e-5 relative per step (the sub-cycling,
    parking and deposit sharing neither create nor lose photons; the
    sources are the same; measured <= 1.1e-6, the float sums of merges);
and it prints the photons in flight of both (larger with the sub-cycling:
fewer cells per substep on the deep level absorb less, as k does on a
uniform grid; not a check).
"""
import os
import shutil
import subprocess
import sys


def parse(fn):
    out = {}
    for line in open(fn):
        if not line.startswith("RTBUDGET") or " all " not in line:
            continue
        t = line.split("|")[0].split()
        d = {t[i]: float(t[i + 1]) for i in range(4, len(t) - 1, 2)}
        out[int(t[2])] = d
    return out


def main():
    a = sys.argv[1:]
    exe, mk, work = a[0], a[1], a[2]
    a = a[3:]
    nsteps, K = 5, 2
    while a:
        if a[0] == "--steps":
            nsteps, a = int(a[1]), a[2:]
        elif a[0] == "--cells-max":
            K, a = int(a[1]), a[2:]
        else:
            sys.exit(f"unknown argument {a[0]}")
    if os.path.isdir(work):
        shutil.rmtree(work)
    os.makedirs(work)
    prob = os.path.join(work, "problem")
    r = subprocess.run([sys.executable, mk, prob, "--N", "32", "--sources", "8src"], stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, universal_newlines=True)
    if r.returncode != 0:
        print(r.stdout[-2000:])
        sys.exit("make_ifront.py failed")
    common = ["--set", "amrex_refine_mass=1e9", "--set", "amrex_n_error_buf=0", "--set", "amrex_max_level=2",
              "--set", "amrex_refine_box=0,4,4,15,19,19,2,6,6,13,17,17", "--set", f"run_steps={nsteps}"]
    env = dict(os.environ, RADRAY_RT_BUDGET="1")
    procs = {}
    for name, sets in (("k0", []), (f"k{K}", ["--set", f"rt_level_cells_max={K}"])):
        out = os.path.join(work, name)
        cmd = [exe, prob, out, "--quiet"] + common + sets
        procs[name] = (subprocess.Popen(cmd, stdout=open(out + ".stdout", "w"), stderr=subprocess.STDOUT, env=env),
                       cmd)
    for name, (p, cmd) in procs.items():
        if p.wait() != 0:
            print(open(os.path.join(work, name) + ".stdout").read()[-2000:])
            sys.exit(f"failed: {' '.join(cmd)}")
    b0, b1 = (parse(os.path.join(work, n) + ".stdout") for n in procs)
    ok = True

    def check(cond, msg):
        nonlocal ok
        print(("ok    " if cond else "FAIL  ") + msg)
        ok = ok and cond

    steps = sorted(set(b0) & set(b1))
    check(len(steps) >= 3, f"{len(steps)} RT steps with a budget in both runs")
    E = {}
    for name, b in (("k0", b0), (f"k{K}", b1)):
        prev = None
        E[name] = {}
        for st in steps:
            d = b[st]
            E[name][st] = d["pre"] - (b[prev]["post"] if prev is not None else 0.0) + d["loss"]
            prev = st
    print("step  in flight k0 / kK      E k0 / kK               loss - absray k0 / kK")
    for i, st in enumerate(steps):
        d0, d1 = b0[st], b1[st]
        r0, r1 = d0["loss"] - d0["absray"], d1["loss"] - d1["absray"]
        print(f"{st:4d}  {d0['post']:9.3f} {d1['post']:9.3f}  {E['k0'][st]:11.4f} {E[f'k{K}'][st]:11.4f}  "
              f"{r0:9.4f} {r1:9.4f}")
        if i == 0:
            continue  # the first RT step: the thick sources' direct deposits
        for name, d, rr in (("k0", d0, r0), (f"k{K}", d1, r1)):
            check(abs(rr) <= 2e-4 * d["loss"], f"step {st} {name}: what the rays lose, the cells absorb "
                  f"(|loss - absray| = {abs(rr):.3g} of {d['loss']:.6g})")
        e0, e1 = E["k0"][st], E[f"k{K}"][st]
        check(abs(e1 - e0) <= 1e-5 * abs(e0), f"step {st}: the photons entering the rays the same with and without "
              f"the sub-cycling ({e0:.6f}, {e1:.6f})")
    print("PASS" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
