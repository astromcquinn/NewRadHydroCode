#!/usr/bin/env python3
"""The deep RT levels, rt_level_cells_max (docs/zoom_turbulence.md section
4.4, "Deep levels"): a nested stack of refined levels too deep for the
plain coarse substep, with one source outside it, in the full loop with
rt_backend = amrex.

usage: rt_deep_levels_check.py RADHYDRO MAKE_IFRONT WORKDIR [--levels L] [--steps n]
                               [--cells-max K] [--launch LAUNCHER "FLAGS" NPFLAG "NP1 NP2 ..."]

The problem: make_ifront.py's uniform gas, 16^3 base cells of 125 kpc/h,
one source at base (2.5, 8.5, 8.5); levels 1..L (default 5) nested around
base point (8.5, 8.5, 8.5) with margins of at least 4 parent cells
(amrex_refine_box_fine; level 6 is 32^3 cells, half a base cell across).
With rt_cells_per_substep = 1 a level-l ray moves 2^l cells per coarse
substep, so levels 5 and deeper are refused without rt_level_cells_max;
with K = rt_level_cells_max (default 2) levels above log2 K take 2^l / K
substeps of their own.

Runs, all at once:
  plain      without rt_level_cells_max: must be refused (level 5 and up)
  np<R>      K on each rank count R (without --launch: 1), a checkpoint
             after every step
  t<T>       one rank, the other thread count
and then
  restart    the last step from np<R>'s checkpoint, on the second rank
             count if there are several.

Checks (exit 1 on failure):
  * the plain run is refused with the rt_level_cells_max hint (L >= 5);
  * the RT ran (photons in flight at the last step) and no nesting warning;
  * every file of the K runs is byte-identical across the rank and thread
    counts (checkpoints included), and the restart's files are those of the
    uninterrupted run.
"""
import glob
import os
import shutil
import subprocess
import sys

SKIP = ("timing.txt", "ray.log", "rt.log", "stdout.log", "params_effective.txt")
BOXES = ("4,4,4,13,13,13,12,12,12,21,21,21,28,28,28,39,39,39,62,62,62,73,73,73,"
         "130,130,130,141,141,141,264,264,264,279,279,279")


def parse(fn):
    d = {}
    for line in open(fn):
        if "=" in line:
            k, v = line.split("=", 1)
            try:
                d[k.strip()] = [float(x) for x in v.split()]
            except ValueError:
                pass
    return d


def files_of(out):
    return sorted(r for r in (os.path.relpath(f, out) for f in glob.glob(os.path.join(out, "**", "*"), recursive=True)
                              if os.path.isfile(f) and os.path.basename(f) not in SKIP)
                  if not r.startswith("Log/") and ".amr" + os.sep not in r)


def differ(a, b, files):
    return [f for f in files if not os.path.exists(os.path.join(b, f))
            or open(os.path.join(a, f), "rb").read() != open(os.path.join(b, f), "rb").read()]


def main():
    a = sys.argv[1:]
    exe, mk, work = a[0], a[1], a[2]
    a = a[3:]
    levels, nsteps, K, launch = 5, 4, 2, None
    while a:
        if a[0] == "--levels":
            levels, a = int(a[1]), a[2:]
        elif a[0] == "--steps":
            nsteps, a = int(a[1]), a[2:]
        elif a[0] == "--cells-max":
            K, a = int(a[1]), a[2:]
        elif a[0] == "--launch":
            launch, a = a[1:5], a[5:]
        else:
            sys.exit(f"unknown argument {a[0]}")
    if os.path.isdir(work):
        shutil.rmtree(work)
    os.makedirs(os.path.join(work, "srcdef"))
    with open(os.path.join(work, "srcdef", "params.txt"), "w") as f:
        f.write("N = 16\n")
    with open(os.path.join(work, "srcdef", "sources.txt"), "w") as f:
        f.write("3 9 9 1.0 0.01\n")
    prob = os.path.join(work, "problem")
    r = subprocess.run([sys.executable, mk, prob, "--N", "16", "--box", "2", "--L", "8e27",
                        "--sources", os.path.join(work, "srcdef", "sources.txt")],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    if r.returncode != 0:
        print(r.stdout[-2000:])
        sys.exit("make_ifront.py failed")
    common = ["--set", "amrex_refine_mass=1e9", "--set", "amrex_n_error_buf=0", "--set", "amrex_blocking_factor=4",
              "--set", f"amrex_max_level={levels}", "--set", f"amrex_refine_box_fine={BOXES}",
              "--set", "amrex_max_grid_size=8", "--set", "amrex_fine_max_grid_size=16",
              "--set", "fields=fHI,temp", "--set", "fields_every=1", "--set", f"run_steps={nsteps}"]
    deep = ["--set", f"rt_level_cells_max={K}", "--set", "restart_every=1", "--set", "restart_keep_latest=0"]

    nps, pre = [1], {1: []}
    if launch:
        launcher, flags, npflag, npstr = launch
        flags = [f for f in flags.replace(";", " ").split() if f]
        if launcher.endswith("srun") and not any("cpus-per-task" in f for f in flags):
            flags.append("--cpus-per-task=" + os.environ.get("OMP_NUM_THREADS", "1"))
        nps = [int(x) for x in npstr.split()]
        pre = {n: ([launcher] + flags + [npflag, str(n)] if n > 1 else []) for n in nps}
    nt = int(os.environ.get("OMP_NUM_THREADS", "1"))
    nt2 = 1 if nt > 1 else 2
    runs = {}
    if levels >= 5:
        runs["plain"] = ([], [], None)
    same = []
    for n in nps:
        runs[f"np{n}"] = (pre[n], deep, None)
        same.append(f"np{n}")
    runs[f"t{nt2}"] = ([], deep, str(nt2))
    same.append(f"t{nt2}")

    def start(name, pre_, sets, omp, extra=()):
        out = os.path.join(work, name)
        cmd = pre_ + [exe, prob, out, "--quiet"] + common + sets + list(extra)
        env = dict(os.environ, OMP_NUM_THREADS=omp) if omp else None
        return subprocess.Popen(cmd, stdout=open(out + ".stdout", "w"), stderr=subprocess.STDOUT, env=env), cmd

    def finish(name, p, cmd, expect_fail=False):
        rc = p.wait()
        if (rc != 0) != expect_fail:
            print(open(os.path.join(work, name) + ".stdout").read()[-2000:])
            sys.exit(f"{'did not fail' if expect_fail else 'failed'}: {' '.join(cmd)}")

    procs = {name: start(name, *v) for name, v in runs.items()}
    for name, (p, cmd) in procs.items():
        finish(name, p, cmd, expect_fail=(name == "plain"))
    ref = same[0]
    o = os.path.join(work, ref)
    kstep = nsteps - 1
    ck = os.path.join(o, "restart", f"checkpoint_{kstep:04d}.bin")
    nb = nps[1] if len(nps) > 1 else nps[0]
    pr = start("restart", pre[nb], deep, None, ["--set", f"run_steps={nsteps - kstep}", "--restart", ck])
    finish("restart", *pr)

    ok = True

    def check(cond, msg):
        nonlocal ok
        print(("ok    " if cond else "FAIL  ") + msg)
        ok = ok and cond

    if "plain" in runs:
        msg = open(os.path.join(work, "plain.stdout")).read()
        check("rt_level_cells_max" in msg, "without rt_level_cells_max the deep levels are refused")
    print("step  photons in flight   rays   x_HII,V")
    last = None
    for s in range(1, nsteps + 1):
        st = parse(os.path.join(o, f"step_{s:04d}", "stats.txt"))
        last = st
        print(f"{s:4d} {st['ngam_rays_total'][0]:18.6f} {st['nray_active'][0]:6.0f} {st['xHII_V'][0]:.6f}")
    check(last is not None and last["ngam_rays_total"][0] > 0, "the RT ran (photons in flight at the last step)")
    log = open(o + ".stdout").read()
    check("nesting margin should be" not in log, "no level's ghost region beyond its parent's grids")
    files = files_of(o)
    check(any(f.startswith("restart/") for f in files), "the checkpoints are among the compared files")
    for other in same[1:]:
        bad = differ(o, os.path.join(work, other), files)
        check(not bad, f"{ref} = {other} in {len(files)} files" + (f", differ: {bad[:5]}" if bad else ""))
    ob = os.path.join(work, "restart")
    fb = files_of(ob)
    bad = differ(ob, o, fb)
    nb_steps = len(glob.glob(os.path.join(ob, "step_*")))
    check(nb_steps > 0 and not bad, f"restart from step {kstep} on {nb} rank(s): {nb_steps} steps, {len(fb)} files "
          "identical to the uninterrupted run's" + (f", differ: {bad[:5]}" if bad else ""))
    print("PASS" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
