#!/usr/bin/env python3
"""The HEALPix cap of the rays, ray_lside_max (docs/zoom_turbulence.md 4.4),
in the full loop with rt_backend = amrex: rank and thread counts, the
checkpoint (version 12) and, with --amr, refined levels.

usage: ray_cap_full_check.py RADHYDRO MAKE_IFRONT WORKDIR [--amr] [--steps n] [--min-loss x]
                             [--launch LAUNCHER "FLAGS" NPFLAG "NP1 NP2 ..."]

The problem is ray_cap_check.py's in the full loop (make_ifront.py: one
bright source in uniform gas at z = 31, a periodic box of 8 cells of
1.56 kpc/h, c_reduced = 1): the box is ionised within the first step and
the photons then circle it, 2500 cells per step (rt_substeps_max = 1250,
rt_cells_per_substep = 2), so that after 4 steps of the RT they are beyond
r_max(8192) = 8004 cells (5 steps of the RT by default): the original cap (lside 13) deletes them at
r_max(4096) = 4003 cells, and with ray_lside_max = 17 they are at nside
16384.

--amr: 16^3 cells with two refined levels around the source cell
(amrex_refine_box: 8^3 base cells on level 1, the source's cell on level
2), 1000 base cells per step. A ray's level follows its distance in the
cells of the level it is on, so a ray on level l needs 2^l times the nside
of its distance in base cells: the original cap deletes it there
r_max(4096) / 2^l = 2001 (level 1) or 1001 (level 2) base cells from its
source, the case of the zoom runs. Measured 2026-12-10 (8 steps, 7000
base cells): the original cap has deleted 1.5 % of the photons in flight
by then, far fewer than that argument gives, and no ray above nside 8192
is on any level at a step's end with ray_lside_max = 17. Explained
2026-12-11 (docs/zoom_turbulence.md section 4.4, "The two-level cap
puzzle"): a ray's r is its split radius, not its distance. The base
level merges 7.7 million rays a step in this problem, each merge sets r
to the merged rays' photon-weighted radius (merge_finish), and arriving
rays are split on entry from that r, so the photon-weighted mean r stays
at 600 (base), 1000 (level 1) and 1900 (level 2) level cells after 7000
base cells of travel, and only 0.08 % (level 1) and 0.004 % (base) of the
photons are beyond the original cap's r_max(4096) at a step's end. So
--amr checks the identities, a loss between 0.5 % and 5 %, and that every
level holds rays above the original cap (nside 8192) but none above 8192.

Runs, all at once:
  cap13      ray_lside_max = 13 (the default, the original)
  cap17_npR  ray_lside_max = 17 on each rank count R (without --launch: 1),
             a checkpoint after every step
  cap17_t    one rank, the other thread count (1 if OMP_NUM_THREADS > 1,
             else 2)
and then
  restart    the last step from cap17's checkpoint (which holds rays above
             nside 8192), on the second rank count if there are several.

Checks (exit 1 on failure):
  * the first step is the same with both caps (byte-identical step
    directory);
  * at the last step cap13's photons in flight are < 1 - min-loss of
    cap17's (the deleted photons);
  * cap17 has rays above nside 8192 (the backend's census in its report;
    with --amr: every level at nside 8192 and none above, and cap13's
    loss below 5 %);
  * every file of the cap17 runs is byte-identical across the rank and
    thread counts (checkpoints included);
  * the restarted run's files are byte-identical to the uninterrupted
    run's;
  * a run with ray_lside_max = 13 refuses the cap-17 checkpoint.
The rays per cell of each level (the census) are printed.
"""
import glob
import os
import re
import shutil
import subprocess
import sys

SKIP = ("timing.txt", "ray.log", "rt.log", "stdout.log", "params_effective.txt")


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


def files_of(out, only=None):
    return sorted(r for r in (os.path.relpath(f, out) for f in glob.glob(os.path.join(out, "**", "*"), recursive=True)
                              if os.path.isfile(f) and os.path.basename(f) not in SKIP)
                  # <checkpoint>.amr/: the refined levels' VisMF files, laid out by rank
                  if not r.startswith("Log/") and ".amr" + os.sep not in r and (only is None or r.startswith(only)))


def differ(a, b, files):
    return [f for f in files if not os.path.exists(os.path.join(b, f))
            or open(os.path.join(a, f), "rb").read() != open(os.path.join(b, f), "rb").read()]


def main():
    a = sys.argv[1:]
    exe, mk, work = a[0], a[1], a[2]
    a = a[3:]
    amr, nsteps, launch, min_loss = False, 0, None, 0.0
    while a:
        if a[0] == "--amr":
            amr, a = True, a[1:]
        elif a[0] == "--steps":
            nsteps, a = int(a[1]), a[2:]
        elif a[0] == "--min-loss":
            min_loss, a = float(a[1]), a[2:]
        elif a[0] == "--launch":
            launch, a = a[1:5], a[5:]
        else:
            sys.exit(f"unknown argument {a[0]}")
    nsteps = nsteps or (8 if amr else 6)
    min_loss = min_loss or (0.005 if amr else 0.1)
    if os.path.isdir(work):
        shutil.rmtree(work)
    os.makedirs(work)
    prob = os.path.join(work, "problem")
    N = 16 if amr else 8
    r = subprocess.run([sys.executable, mk, prob, "--N", str(N), "--box", str(0.0125 * N / 8),
                        "--L", str(1e25 * (N / 8) ** 3), "--z-init", "31", "--zdata1", "30.999 30.5 30 29 28"],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    if r.returncode != 0:
        print(r.stdout[-2000:])
        sys.exit("make_ifront.py failed")
    common = ["--set", "c_reduced=1", "--set", "nside_merge=1", "--set", "nray_max_factor=64",
              "--set", "fields=fHI,temp,gammaHI", "--set", "fields_every=1"]
    if amr:
        common += ["--set", "rt_substeps_max=500", "--set", "rt_cells_per_substep=2",
                   "--set", "amrex_max_grid_size=8", "--set", "amrex_max_level=2",
                   "--set", "amrex_refine_mass=1e9", "--set", "amrex_refine_box=5,5,5,12,12,12,8,8,8,8,8,8",
                   "--set", "amrex_n_error_buf=0", "--set", "amrex_blocking_factor=4"]
        per_step = 1000
    else:
        common += ["--set", "rt_substeps_max=1250", "--set", "rt_cells_per_substep=2",
                   "--set", "amrex_max_grid_size=4"]
        per_step = 2500
    ckpt = ["--set", "restart_every=1", "--set", "restart_keep_latest=0"]
    cap17 = ["--set", "ray_lside_max=17"] + ckpt
    full = ["--set", f"run_steps={nsteps}"]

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
    runs = {"cap13": (pre[nps[0]], ["--set", "ray_lside_max=13"] + full, None)}
    same = []
    for n in nps:
        runs[f"cap17_np{n}"] = (pre[n], cap17 + full, None)
        same.append(f"cap17_np{n}")
    runs[f"cap17_t{nt2}"] = ([], cap17 + full, str(nt2))
    same.append(f"cap17_t{nt2}")

    def start(name, pre_, sets, omp):
        out = os.path.join(work, name)
        cmd = pre_ + [exe, prob, out, "--quiet"] + sets + common
        env = dict(os.environ, OMP_NUM_THREADS=omp) if omp else None
        return subprocess.Popen(cmd, stdout=open(out + ".stdout", "w"), stderr=subprocess.STDOUT, env=env), cmd

    def finish(name, p, cmd, expect_fail=False):
        rc = p.wait()
        if (rc != 0) != expect_fail:
            print(open(os.path.join(work, name) + ".stdout").read()[-2000:])
            sys.exit(f"{'did not fail' if expect_fail else 'failed'}: {' '.join(cmd)}")

    procs = {name: start(name, *v) for name, v in runs.items()}
    for name, (p, cmd) in procs.items():
        finish(name, p, cmd)
    ref = same[0]
    o13, o17 = os.path.join(work, "cap13"), os.path.join(work, ref)
    kstep = nsteps - 1  # a checkpoint that holds rays above nside 8192
    ck = os.path.join(o17, "restart", f"checkpoint_{kstep:04d}.bin")
    nb = nps[1] if len(nps) > 1 else nps[0]
    rest = ["--set", f"run_steps={nsteps - kstep}", "--restart", ck]
    pr = start("restart", pre[nb], cap17 + rest, None)
    p13 = start("restart_cap13", [], ["--set", "ray_lside_max=13"] + rest, None)
    finish("restart", *pr)
    finish("restart_cap13", *p13, expect_fail=True)

    ok = True

    def check(cond, msg):
        nonlocal ok
        print(("ok    " if cond else "FAIL  ") + msg)
        ok = ok and cond

    print("step  base cells   cap13: in flight   rays | cap17: in flight   rays")
    f13 = f17 = 0.0
    for s in range(1, nsteps + 1):
        s13 = parse(os.path.join(o13, f"step_{s:04d}", "stats.txt"))
        s17 = parse(os.path.join(o17, f"step_{s:04d}", "stats.txt"))
        f13, f17 = s13["ngam_rays_total"][0], s17["ngam_rays_total"][0]
        print(f"{s:4d} {(s - 1) * per_step:11d}   {f13:16.3f} {s13['nray_active'][0]:6.0f} | "
              f"{f17:16.3f} {s17['nray_active'][0]:6.0f}")
    # the RT starts in the second step (the first zdata1 redshift)
    first = files_of(o17, only="step_0002")
    bad = differ(o17, o13, first)
    check(len(first) > 0 and not bad, f"step 2 (the first of the RT): cap13 = cap17 in {len(first)} files"
          + (f", differ: {bad[:5]}" if bad else ""))
    check(f13 < (1 - min_loss) * f17, f"cap 13 deleted photons: in flight {f13 / f17:.3f} of cap 17's at the last step")
    log = open(o17 + ".stdout").read()
    census = re.findall(r"rays (\d+) at the last post \(([\d.]+) per cell of (\d+); mean over the posts ([\d.]+) per cell\), "
                        r"nside up to (\d+), (\d+) rays above nside 8192", log)
    check(len(census) == (3 if amr else 1), f"the census of {len(census)} level(s) in the report")
    for lev, c in enumerate(census):
        print(f"      level {lev}: {c[0]} rays, {c[1]} per cell of {c[2]} (mean over the steps {c[3]}), "
              f"nside up to {c[4]}, {c[5]} rays above nside 8192")
    deep = sum(int(c[5]) for c in census)
    top = max([int(c[4]) for c in census] or [0])
    # --amr: none at the step ends, the levels' r being reset by the base
    # level's merges (see the docstring)
    if amr:
        check(f13 > 0.95 * f17, f"cap 13 deleted less than 5 % of the photons ({1 - f13 / f17:.3f}): r is not the distance")
        check(len(census) == 3 and all(int(c[4]) == 8192 and int(c[5]) == 0 for c in census),
              "every level reaches nside 8192 (beyond the original cap) and none goes above it")
    else:
        check(deep > 0 and top > 8192, f"{deep} rays above nside 8192 at the end (the deepest nside at a step's end {top})")
    files = files_of(o17)
    check(any(f.startswith("restart/") for f in files), "the checkpoints are among the compared files")
    for other in same[1:]:
        bad = differ(o17, os.path.join(work, other), files)
        check(not bad, f"{ref} = {other} in {len(files)} files" + (f", differ: {bad[:5]}" if bad else ""))
    ob = os.path.join(work, "restart")
    fb = files_of(ob)
    bad = differ(ob, o17, fb)
    nb_steps = len(glob.glob(os.path.join(ob, "step_*")))
    check(nb_steps > 0 and not bad, f"restart from step {kstep} on {nb} rank(s): {nb_steps} steps, {len(fb)} files "
          "identical to the uninterrupted run's" + (f", differ: {bad[:5]}" if bad else ""))
    msg = open(os.path.join(work, "restart_cap13.stdout")).read()
    check("ray_lside_max" in msg, "ray_lside_max = 13 refuses the cap-17 checkpoint")
    print("PASS" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
