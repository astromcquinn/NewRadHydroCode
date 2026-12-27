#!/usr/bin/env python3
"""The HEALPix cap of the rays, ray_lside_max (docs/zoom_turbulence.md 4.4):
an RT run whose rays need nside > 8192.

usage: ray_cap_check.py RT_DRIVER UNIFORM_PROBLEM_DIR WORKDIR [--N 8] [--steps 4] [--threads 0]
                        [--min-loss 0.25] [--launch LAUNCHER "FLAGS" NPFLAG "NP1 NP2 ..."]
                        [--set key=value ...]

A ray's level follows its distance from the source, nside ~ r in RT cells,
and a ray that reaches the cap is deleted (rrk::classify, the original):
with the original cap (lside 13) no photon travels further than
r_max(4096) = 4003 cells. The test makes photons travel further on a grid
that costs nothing: one bright source in an 8^3 box of 12.5 kpc/h (--N 16:
16^3, 25 kpc/h; uniform
gas at the mean density of z = 10, from UNIFORM_PROBLEM_DIR), which it
ionises within a few substeps, so the photons then circle the periodic box
unabsorbed, 2 cells per substep (rt_cells_per_substep = 2), 2440 cells per
hydro step; the faint rays of a cell merge in 12 cones (nside_merge = 1),
which keeps about 25 rays per cell, and a merged ray takes the level of its
(rms) distance. After 4 steps the oldest photons have travelled 9800 cells:
levels 14 and 15 (nside 16384, pixel indices beyond 2^31) are needed.

Runs (legacy_rt = legacy_physics = 0), all at once:
  cap13     ray_lside_max = 13 (the default; the original)
  cap17     ray_lside_max = 17, with ray dumps every 1200 substeps
and with --threads n > 1 (the serial backend's deterministic_parallel needs
N >= 16: --N 16, 8 times the work)
  cap17_t1  cap17 with deterministic_parallel = 1 on one thread
  cap17_tn  and on n threads.
With --launch (rt_backend = amrex, set by the caller's --set): cap17 on
every rank count, and with --threads n once more on one rank with
OMP_NUM_THREADS = n, instead.

Photon budget per H atom of the box, cumulative: emitted E (rt_stats ngam),
absorbed A (the photo-ionisations nion of HI, HeI, HeII), in flight F
(ngam_rays_total / N^3); the deficit (E - A - F) / E is what was deleted.

Checks (exit 1 on failure):
  * step 1 (2448 cells of travel, below the cap radius): cap13 and cap17
    are byte-identical in every output file;
  * cap13 deletes the photons beyond 4003 cells: at the last step its
    photons in flight are < 1 - min-loss of cap17's;
  * cap17 keeps them: deficit < 2 % at every step (the faint-ray cuts);
  * the cap17 ray dump (serial backend): 64-bit pixel indices, rays at
    nside > 8192, some with ipix >= 2^31 (when the photons travelled more
    than 9000 cells: --steps >= 4), every ray's pixel within
    0 .. 12 nside^2 - 1 and holding its direction (the pixel's parent at
    nside 8192 is the 32-bit routine's pixel of the direction: checked with
    healpy when it is installed, to the neighbouring pixel);
  * cap17_t1 and cap17_tn (or the rank and thread counts) are
    byte-identical.
"""
import glob
import os
import shutil
import subprocess
import sys

import numpy as np

N = 8          # --N
BOX = 0.0125   # Mpc/h, for N = 8 (the cell size is kept for another N)
LUV = 1e25     # for N = 8 (the photons per atom are kept)
DA = 2e-4
SKIP = ("timing.txt", "ray.log", "rt.log", "stdout.log", "params_effective.txt")


def make_problem(src, dst, nsteps):
    os.makedirs(dst, exist_ok=True)
    g = np.fromfile(os.path.join(src, "gas.bin"), dtype=np.float32)
    n0 = round((g.size // 9) ** (1 / 3))
    g = g.reshape((9, n0, n0, n0), order="F")[:, :N, :N, :N]  # uniform: any corner
    g.flatten(order="F").tofile(os.path.join(dst, "gas.bin"))
    with open(os.path.join(dst, "params.txt"), "w") as f:
        f.write(f"N = {N}\nz_init = 10.0\nda_sim = {DA}\nnsteps = {nsteps}\nbox = {BOX * N / 8}\n"
                "legacy_rt = 0\nlegacy_physics = 0\nrt_cells_per_substep = 2\nnside_merge = 1\n")
    with open(os.path.join(dst, "sources.txt"), "w") as f:
        f.write(f"{N // 2} {N // 2} {N // 2} {LUV * (N / 8) ** 3:e} 1.0\n")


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


def budget(out, step):
    sd = os.path.join(out, f"step_{step:04d}")
    rs, st = parse(os.path.join(sd, "rt_stats.txt")), parse(os.path.join(sd, "stats.txt"))
    emitted = rs["ngam"][0]
    he = rs["nHe_avg"][0] / rs["nH_avg"][0]
    absorbed = rs["nion"][0] + he * (rs["nion"][1] + rs["nion"][2])
    inflight = st["ngam_rays_total"][0] / N**3
    return emitted, absorbed, inflight, st["nray_active"][0]


def files_of(out):
    return sorted(os.path.relpath(f, out) for f in glob.glob(os.path.join(out, "**", "*"), recursive=True)
                  if os.path.isfile(f) and os.path.basename(f) not in SKIP and "raydump" not in f)


def same(a, b, only=None):
    fa = [f for f in files_of(a) if only is None or f.startswith(only)]
    bad = [f for f in fa if not os.path.exists(os.path.join(b, f))
           or open(os.path.join(a, f), "rb").read() != open(os.path.join(b, f), "rb").read()]
    return len(fa), bad


def main():
    a = sys.argv[1:]
    drv, src, work = a[0], a[1], a[2]
    a = a[3:]
    global N
    nsteps, threads, launch, extra, min_loss = 4, 0, None, [], 0.25
    while a:
        if a[0] == "--N":
            N, a = int(a[1]), a[2:]
        elif a[0] == "--min-loss":
            min_loss, a = float(a[1]), a[2:]
        elif a[0] == "--steps":
            nsteps, a = int(a[1]), a[2:]
        elif a[0] == "--threads":
            threads, a = int(a[1]), a[2:]
        elif a[0] == "--launch":
            launch, a = a[1:5], a[5:]
        elif a[0] == "--set":
            extra += a[:2]
            a = a[2:]
        else:
            sys.exit(f"unknown argument {a[0]}")
    if os.path.isdir(work):
        shutil.rmtree(work)
    os.makedirs(work)
    prob = os.path.join(work, "problem")
    make_problem(src, prob, nsteps)

    runs = {"cap13": ([], ["--set", "ray_lside_max=13"], None), "cap17": ([], ["--set", "ray_lside_max=17"], None)}
    pair = []
    if launch:
        launcher, flags, npflag, nps = launch
        flags = [f for f in flags.replace(";", " ").split() if f]
        if launcher.endswith("srun") and not any("cpus-per-task" in f for f in flags):
            flags.append("--cpus-per-task=" + os.environ.get("OMP_NUM_THREADS", "1"))
        for npr in [int(x) for x in nps.split()]:
            pre = [launcher] + flags + [npflag, str(npr)] if npr > 1 else []
            runs[f"cap17_np{npr}"] = (pre, ["--set", "ray_lside_max=17"], None)
            pair.append(f"cap17_np{npr}")
        del runs["cap17"]
        runs["cap13"] = (runs[pair[0]][0], runs["cap13"][1], None)
        ref17 = pair[0]
        if threads > 1:
            runs[f"cap17_np1_t{threads}"] = ([], ["--set", "ray_lside_max=17"], str(threads))
            pair.append(f"cap17_np1_t{threads}")
    else:
        # ray dumps every 1200 substeps: the last one late in step 4, when the
        # oldest photons have travelled more than 9000 cells
        runs["cap17"][1].extend(["--set", "ray_dump_dir=" + os.path.join(work, "raydump"),
                                 "--set", "ray_dump_every=1200"])
        for name, nt in (("cap17_t1", 1), ("cap17_tn", threads)) if threads > 1 else ():
            runs[name] = ([], ["--set", "ray_lside_max=17", "--set", "deterministic_parallel=1",
                               "--set", f"threads={nt}"], None)
            pair.append(name)
        ref17 = "cap17"
    # ray_cap_keep = 1 at the original cap: the rays that reach it stay in flight
    runs["cap13_keep"] = (runs["cap13"][0], ["--set", "ray_lside_max=13", "--set", "ray_cap_keep=1"], None)
    procs = {}
    for name, (pre, sets, omp) in runs.items():
        out = os.path.join(work, name)
        cmd = pre + [drv, prob, out] + sets + extra
        env = dict(os.environ, OMP_NUM_THREADS=omp) if omp else None
        procs[name] = (subprocess.Popen(cmd, stdout=open(out + ".stdout", "w"), stderr=subprocess.STDOUT, env=env), cmd)
    for name, (p, cmd) in procs.items():
        if p.wait() != 0:
            print(open(os.path.join(work, name) + ".stdout").read()[-2000:])
            sys.exit(f"failed: {' '.join(cmd)}")

    ok = True

    def check(cond, msg):
        nonlocal ok
        print(("ok    " if cond else "FAIL  ") + msg)
        ok = ok and cond

    o13, o17 = os.path.join(work, "cap13"), os.path.join(work, ref17)
    print("step  cells   cap13: in flight  deficit  rays | cap17: in flight  deficit  rays   (per H atom)")
    cells = 0
    d13 = d17 = f13 = f17 = 0.0
    worst17 = 0.0
    for s in range(1, nsteps + 1):
        cells += 2 * parse(os.path.join(o17, f"step_{s:04d}", "stats.txt"))["nstep_rt"][0]
        e, ab, f13, n13 = budget(o13, s)
        d13 = (e - ab - f13) / e
        e, ab, f17, n17 = budget(o17, s)
        d17 = (e - ab - f17) / e
        worst17 = max(worst17, abs(d17))
        print(f"{s:4d} {cells:6.0f}   {f13:16.3f} {d13:8.4f} {n13:5.0f} | {f17:16.3f} {d17:8.4f} {n17:5.0f}")
    n, bad = same(o13, o17, only="step_0001")
    check(n > 0 and not bad, f"step 1 (below the cap radius): cap13 = cap17 in {n} files" + (f", differ: {bad[:5]}" if bad else ""))
    far = cells > 8004 + 1000
    check(cells > 4003 + 500, f"the photons travelled {cells:.0f} cells (r_max(4096) = 4003, r_max(8192) = 8004)")
    check(f13 < (1 - min_loss) * f17,
          f"cap 13 deleted {100 * d13:.1f} % of the photons (in flight {f13 / f17:.3f} of cap 17's)")
    check(worst17 < 0.02, f"cap 17 conserves them: largest deficit {100 * worst17:.2f} % of the emitted photons")
    ok_ = os.path.join(work, "cap13_keep")
    worstk = 0.0
    for s in range(1, nsteps + 1):
        e, ab, fk, nk = budget(ok_, s)
        worstk = max(worstk, abs((e - ab - fk) / e))
    n, bad = same(o13, ok_, only="step_0001")
    check(n > 0 and not bad, f"step 1: cap13 with ray_cap_keep = 1 equals cap13 in {n} files" + (f", differ: {bad[:5]}" if bad else ""))
    check(worstk < 0.02, f"cap 13 with ray_cap_keep = 1 conserves them: largest deficit {100 * worstk:.2f} % of the emitted "
          f"photons; in flight at the end {fk / f17:.3f} of cap 17's, {nk:.0f} rays per H atom unit against {n17:.0f}")

    if not launch:
        dumps = sorted(glob.glob(os.path.join(work, "raydump", "rays_s*.npy")))
        check(len(dumps) > 0, f"{len(dumps)} ray dumps")
        if dumps:
            r = np.load(dumps[-1])
            ns, ip = r["nside"].astype(np.int64), r["ipix"]
            check(ip.dtype == np.int64, f"the dump's ipix is {ip.dtype}")
            deep = ns > 8192
            check(deep.sum() > 0 and ((ip >= 2**31).sum() > 0 or not far),
                  f"{len(r)} rays in {os.path.basename(dumps[-1])}: {deep.sum()} at nside > 8192 "
                  f"(largest {ns.max()}), {(ip >= 2**31).sum()} with ipix >= 2^31 (largest {ip.max()})")
            check(bool(np.all((ip >= 0) & (ip < 12 * ns * ns))), "every pixel index within 0 .. 12 nside^2 - 1")
            check(bool(np.all(ns == 2 ** np.round(np.log2(ns)).astype(np.int64))) and ns.max() <= 2**17,
                  "every nside a power of two <= 2^17")
            try:
                import healpy as hp
                d = r["dx"].astype(np.float64)
                miss = 0
                for nside in np.unique(ns):
                    m = ns == nside
                    c = np.array(hp.pix2vec(int(nside), ip[m], nest=True)).T
                    ang = np.arccos(np.clip(np.sum(c * d[m], axis=1) / np.linalg.norm(d[m], axis=1), -1, 1))
                    miss += int(np.sum(ang > 1.5 * np.sqrt(np.pi / 3) / nside))
                check(miss == 0, f"healpy: every ray's direction within its pixel ({miss} outside)")
            except ImportError:
                print("      (healpy not installed: the pixel-direction check is skipped)")
    for other in pair[1:]:
        n, bad = same(os.path.join(work, pair[0]), os.path.join(work, other))
        check(n > 0 and not bad, f"{pair[0]} = {other} in {n} files" + (f", differ: {bad[:5]}" if bad else ""))
    print("PASS" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
