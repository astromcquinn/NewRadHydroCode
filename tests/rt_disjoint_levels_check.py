#!/usr/bin/env python3
"""Several disjoint deep sub-regions with rt_level_cells_max
(docs/zoom_turbulence.md section 4.4, "Several disjoint boxes at one
level"): one shared level-1 region holding 2 or 3 separate chains of nested
boxes, each to the finest level, in the full loop with rt_backend = amrex.

usage: rt_disjoint_levels_check.py RADHYDRO MAKE_IFRONT WORKDIR [--levels L] [--steps n]
                                   [--cells-max K] [--chains 2|3] [--layout-only]
                                   [--launch LAUNCHER "FLAGS" NPFLAG "NP1 NP2 ..."]

The problem: make_ifront.py's uniform gas, 24^3 base cells of 125 kpc/h.
Level 1 covers base cells 2..17 x 2..17 x 2..13 (amrex_refine_box_fine,
chains separated by ';', the same level-0 box in every chain). Inside it
the chains A, B (and C) centred on base points (6.5, 6.5, 6.5),
(12.5, 6.5, 6.5) and (9.5, 12.5, 6.5): from level 2 down, 16^3 cells per
level per chain, nested with margins of 4 parent cells, a gap of 2 level-1
cells between the chains' level-2 grids. amrex_grid_eff = 0.95: the box
around A's and B's level-1 tags is 91 % tagged, so at 0.9 or the default
0.7 AMReX's clustering makes one level-2 region of both. The RT starts at
the problem's first zdata1 redshift, step 3. Two sources: one at A's centre
and one at base (0.5, 6.5, 6.5), outside every refined level, whose rays
cross A, the level-1 gap and B along x (and A's source's rays the gap
from A to B).

Runs, all at once:
  np<R>   K on each rank count R (without --launch: 1), a checkpoint after
          every step
  t<T>    one rank, the other thread count
  short   2 chains, K = 4 (a nesting margin of 3 parent cells needed from
          level 2 down), B's deepest box moved 2 cells along x (level L's
          grid 2 level-(L-1) cells from its parent's edge): the nesting
          check must warn for B's region of level L and for nothing else
and then
  restart the last step from np<R>'s checkpoint, on the second rank count
          if there are several.

Checks (exit 1 on failure):
  * the levels are as laid out: every refined level >= 2 has one connected
    region per chain (RADRAY_RT_GRIDS), and with several rank counts the
    chains' grids of the finest level sit on different ranks;
  * the RT ran (photons in flight at the last step) and no nesting warning;
  * the short run warns once, for level L's region of chain B only;
  * every file of the K runs is byte-identical across the rank and thread
    counts (checkpoints included), and the restart's files are those of the
    uninterrupted run.
"""
import glob
import os
import re
import shutil
import subprocess
import sys

SKIP = ("timing.txt", "ray.log", "rt.log", "stdout.log", "params_effective.txt")
N = 24
LEVEL0 = (2, 2, 2, 17, 17, 13)
# chain centres in level-1 cells (the corner between two level-1 cells)
CENTRES = {"A": (13, 13, 13), "B": (25, 13, 13), "C": (19, 25, 13)}


def chain_boxes(c1, levels, shift=0):
    """amrex_refine_box_fine of one chain: the shared level-0 box, then box l
    (l = 1 .. levels-1) of 8^3 level-l cells around the centre c1 << (l-1);
    shift moves the last box along x."""
    v = list(LEVEL0)
    for lev in range(1, levels):
        c = [x << (lev - 1) for x in c1]
        b = [c[0] - 4, c[1] - 4, c[2] - 4, c[0] + 3, c[1] + 3, c[2] + 3]
        if lev == levels - 1:
            b[0] += shift
            b[3] += shift
        v += b
    return ",".join(str(x) for x in v)


def boxes_key(names, levels, short=None):
    return ";".join(chain_boxes(CENTRES[n], levels, 2 if n == short else 0) for n in names)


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


def grids(log):
    """the last RTGRIDS listing: level -> [(lo, hi, rank)]"""
    out = {}
    for line in open(log):
        m = re.match(r"RTGRIDS level (\d+):(.*)", line)
        if m:
            g = []
            for t in m.group(2).split():
                b, r = t.split("@")
                lo, hi = b.split("..")
                g.append((tuple(int(x) for x in lo.split(",")), tuple(int(x) for x in hi.split(",")), int(r)))
            out[int(m.group(1))] = g
    return out


def regions(g):
    """connected regions (grids touching or overlapping) of a level's grids"""
    reg = list(range(len(g)))

    def root(i):
        while reg[i] != i:
            i = reg[i]
        return i

    for a in range(len(g)):
        for b in range(a + 1, len(g)):
            if all(g[a][0][d] - 1 <= g[b][1][d] and g[b][0][d] <= g[a][1][d] + 1 for d in range(3)):
                ra, rb = root(a), root(b)
                if ra != rb:
                    reg[max(ra, rb)] = min(ra, rb)
    out = {}
    for i in range(len(g)):
        out.setdefault(root(i), []).append(g[i])
    return list(out.values())


def chain_of(region, lev):
    """the chain whose centre (level-lev cells) lies in the region's hull"""
    lo = [min(b[0][d] for b in region) for d in range(3)]
    hi = [max(b[1][d] for b in region) for d in range(3)]
    for n, c1 in CENTRES.items():
        c = [x << (lev - 1) for x in c1]
        if all(lo[d] <= c[d] <= hi[d] + 1 for d in range(3)):
            return n
    return None


def files_of(out):
    return sorted(r for r in (os.path.relpath(f, out) for f in glob.glob(os.path.join(out, "**", "*"), recursive=True)
                              if os.path.isfile(f) and os.path.basename(f) not in SKIP)
                  if not r.startswith("Log/") and ".amr" + os.sep not in r)


def differ(a, b, files):
    return [f for f in files if not os.path.exists(os.path.join(b, f))
            or open(os.path.join(a, f), "rb").read() != open(os.path.join(b, f), "rb").read()]


def make_problem(mk, work):
    os.makedirs(os.path.join(work, "srcdef"))
    with open(os.path.join(work, "srcdef", "params.txt"), "w") as f:
        f.write(f"N = {N}\n")
    with open(os.path.join(work, "srcdef", "sources.txt"), "w") as f:
        f.write("7 7 7 1.0 0.01\n1 7 7 1.0 0.01\n")
    prob = os.path.join(work, "problem")
    r = subprocess.run([sys.executable, mk, prob, "--N", str(N), "--box", str(N / 8), "--L", "8e27",
                        "--sources", os.path.join(work, "srcdef", "sources.txt")],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    if r.returncode != 0:
        print(r.stdout[-2000:])
        sys.exit("make_ifront.py failed")
    return prob


def common_sets(levels, nsteps, key):
    return ["--set", "amrex_refine_mass=1e9", "--set", "amrex_n_error_buf=0", "--set", "amrex_blocking_factor=4",
            "--set", f"amrex_max_level={levels}", "--set", f"amrex_refine_box_fine={key}",
            "--set", "amrex_max_grid_size=8", "--set", "amrex_fine_max_grid_size=16", "--set", "amrex_grid_eff=0.95",
            "--set", "fields=fHI,temp", "--set", "fields_every=1", "--set", f"run_steps={nsteps}"]


def main():
    a = sys.argv[1:]
    exe, mk, work = a[0], a[1], a[2]
    a = a[3:]
    levels, nsteps, K, nchain, launch = 5, 4, 2, 3, None
    while a:
        if a[0] == "--levels":
            levels, a = int(a[1]), a[2:]
        elif a[0] == "--steps":
            nsteps, a = int(a[1]), a[2:]
        elif a[0] == "--cells-max":
            K, a = int(a[1]), a[2:]
        elif a[0] == "--chains":
            nchain, a = int(a[1]), a[2:]
        elif a[0] == "--launch":
            launch, a = a[1:5], a[5:]
        else:
            sys.exit(f"unknown argument {a[0]}")
    names = "ABC"[:nchain]
    if os.path.isdir(work):
        shutil.rmtree(work)
    prob = make_problem(mk, work)
    common = common_sets(levels, nsteps, boxes_key(names, levels))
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
    runs, same = {}, []
    for n in nps:
        runs[f"np{n}"] = (pre[n], common + deep, None)
        same.append(f"np{n}")
    runs[f"t{nt2}"] = ([], common + deep, str(nt2))
    same.append(f"t{nt2}")
    short = common_sets(levels, nsteps, boxes_key("AB", levels, short="B")) + ["--set", "rt_level_cells_max=4"]
    runs["short"] = ([], short, None)

    def start(name, pre_, sets, omp, extra=()):
        out = os.path.join(work, name)
        cmd = pre_ + [exe, prob, out, "--quiet"] + sets + list(extra)
        env = dict(os.environ, RADRAY_RT_GRIDS="1")
        if omp:
            env["OMP_NUM_THREADS"] = omp
        return subprocess.Popen(cmd, stdout=open(out + ".stdout", "w"), stderr=subprocess.STDOUT, env=env), cmd

    def finish(name, p, cmd):
        if p.wait() != 0:
            print(open(os.path.join(work, name) + ".stdout").read()[-2000:])
            sys.exit(f"failed: {' '.join(cmd)}")

    procs = {name: start(name, *v) for name, v in runs.items()}
    for name, (p, cmd) in procs.items():
        finish(name, p, cmd)
    ref = same[0]
    o = os.path.join(work, ref)
    kstep = nsteps - 1
    ck = os.path.join(o, "restart", f"checkpoint_{kstep:04d}.bin")
    nb = nps[1] if len(nps) > 1 else nps[0]
    pr = start("restart", pre[nb], common + deep, None, ["--set", f"run_steps={nsteps - kstep}", "--restart", ck])
    finish("restart", *pr)

    ok = True

    def check(cond, msg):
        nonlocal ok
        print(("ok    " if cond else "FAIL  ") + msg)
        ok = ok and cond

    # the layout
    g = grids(o + ".stdout")
    lay = True
    for lev in range(2, levels + 1):
        regs = regions(g.get(lev, []))
        found = sorted(chain_of(r, lev) or "?" for r in regs)
        print(f"level {lev}: {len(g.get(lev, []))} grids, regions of chains {''.join(found)}")
        lay = lay and found == sorted(names)
    check(lay and len(g) == levels, f"levels 2..{levels}: one region per chain ({names})")
    if len(nps) > 1:
        gn = grids(os.path.join(work, f"np{nps[-1]}") + ".stdout")
        ranks = {chain_of(r, levels): {b[2] for b in r} for r in regions(gn.get(levels, []))}
        print(f"level {levels} on {nps[-1]} ranks: " + ", ".join(f"{n} on {sorted(v)}" for n, v in sorted(ranks.items())))
        check(len(set().union(*ranks.values())) > 1, f"the chains' finest grids on different ranks ({nps[-1]} ranks)")

    print("step  photons in flight   rays   x_HII,V")
    last = None
    for s in range(1, nsteps + 1):
        st = parse(os.path.join(o, f"step_{s:04d}", "stats.txt"))
        last = st
        print(f"{s:4d} {st['ngam_rays_total'][0]:18.6f} {st['nray_active'][0]:6.0f} {st['xHII_V'][0]:.6f}")
    check(last is not None and last["ngam_rays_total"][0] > 0, "the RT ran (photons in flight at the last step)")
    log = open(o + ".stdout").read()
    check("nesting margin should be" not in log, "no level's ghost region beyond its parent's grids")

    # the short margin: one warning, level L, chain B's region
    w = [line for line in open(os.path.join(work, "short.stdout")) if "nesting margin should be" in line]
    for line in w:
        print("  short: " + line.strip()[:200])
    good = len(w) == 1 and f"level {levels}'s ghost region (region" in w[0]
    if good:
        m = re.search(r"cells (-?\d+),(-?\d+),(-?\d+)\.\.(-?\d+),(-?\d+),(-?\d+)", w[0])
        hull = [(int(m.group(1 + d)), int(m.group(4 + d))) for d in range(3)]
        cb = [x << (levels - 1) for x in CENTRES["B"]]
        good = all(hull[d][0] <= cb[d] + 8 and cb[d] - 8 <= hull[d][1] for d in range(3))
    check(good, f"the short margin warns once, for level {levels}'s region of chain B only")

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
