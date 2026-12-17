#!/usr/bin/env python3
"""Static zoom levels (zoom_levels = 1, docs/zoom_turbulence.md section 4.2)
on the committed MUSIC zoom (tests/data/music/zoom2.npz: 4 Mpc/h, base 32^3,
levels 1 and 2 over a 0.5 Mpc/h region, z = 100; tests/music_zoom_check.py).

usage: zoom_levels_check.py WORKDIR SRC RADHYDRO FIND_HALOS [--steps 4]

Writes WORKDIR/problem (the converted initial conditions and a params.txt;
the rank and restart tests of tests/CMakeLists.txt run from it) and checks:

1. The run from the zoom set (multi-mass dark matter, tags by particle mass
   class, the levels' gas from u_gas.init.L<l>) for STEPS steps:
   - the particle count of the snapshot is the classes' total, and the
     summed class masses the box's dark matter;
   - step 1's zoom.txt: no base-class particle inside the finest level,
     every finest-class particle inside it, and few particles of the
     coarser classes inside the finest class's bounding box; the tag box of each level covers the
     cells of the initial conditions' next level and each level's grids
     cover its tag box refined (the nesting);
   - the gas of the finest level after one step is the level file's and not
     the parent's interpolation: on the plane through the middle of the
     region, the rms difference of the density from u_gas.init.L2 is well
     under the rms difference of the file from its parent;
   - the gas mass of the base level is conserved by the fill (the mean
     density after one step is the base file's mean to 1e-5).
2. zoom_gas_ics = 0 runs (the levels from the parent), and its finest level
   differs from the level file by about the file's difference from its
   parent.
3. The refusals: the serial PM, pm_refine = 2; a region across the periodic
   boundary; zoom_tag_trim against one stray particle; zoom_density_level:
   a density-only level above the zoom stays inside the finest zoom level
   and leaves the zoom levels unchanged.
4. find_halos --zoom reads the last snapshot.
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys

import numpy as np

ZOOM = ["--quiet", "--set", "legacy_rt=0", "--set", "legacy_physics=0", "--set", "rt_backend=amrex",
        "--set", "hydro_scheme=unsplit", "--set", "hydro_backend=amrex", "--set", "amrex_hydro_max_grid_size=0",
        "--set", "pm_backend=amrex", "--set", "amrex_state=1", "--set", "amrex_max_grid_size=16",
        "--set", "amrex_max_level=2", "--set", "pm_level_solve=1", "--set", "pm_refine=1",
        "--set", "zoom_levels=1", "--set", "movie_dz=0", "--set", "tvir_min=1e30"]


def levels(path):
    out, cur = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith("[level"):
            cur = int(line.split()[1].rstrip("]"))
            out[cur] = {}
        elif cur is not None and "=" in line:
            k, v = (x.strip() for x in line.split("=", 1))
            out[cur][k] = v
    return out


def keyvals(path):
    out = {}
    for line in open(path):
        if line.startswith("#") or "=" not in line:
            continue
        k, v = (x.strip() for x in line.split("=", 1))
        out[k] = v
    return out


def run(cmd, log, expect_fail=False):
    with open(log, "w") as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    if expect_fail:
        return r.returncode, open(log).read()
    if r.returncode != 0:
        print(open(log).read()[-3000:])
        sys.exit(f"failed: {' '.join(cmd)}")
    return 0, ""


def read_zoom_slice(step_dir):
    """zoom_gas_slice.bin embedded in the plane's n x n fine cells (level -1 outside the region's window)"""
    kv = keyvals(os.path.join(step_dir, "zoom_gas_slice.txt"))
    n, nc, na, nb = int(kv["n"]), int(kv["ncomp"]), int(kv["na"]), int(kv["nb"])
    a0, b0 = (int(x) for x in kv["origin"].split())
    w = np.fromfile(os.path.join(step_dir, "zoom_gas_slice.bin"), "<f4").reshape((nc, na, nb), order="F")
    a = np.zeros((nc, n, n), dtype="<f4")
    a[nc - 1] = -1
    a[:, a0:a0 + na, b0:b0 + nb] = w
    return kv, a


def slice_density(step_dir):
    kv, a = read_zoom_slice(step_dir)
    nc = a.shape[0]
    return a[0].astype(float), a[nc - 1], int(kv["plane"]), int(kv["finest"])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("work")
    ap.add_argument("src")
    ap.add_argument("exe")
    ap.add_argument("find_halos")
    ap.add_argument("--steps", type=int, default=4)
    a = ap.parse_args()
    work, src = os.path.abspath(a.work), os.path.abspath(a.src)
    sys.path.insert(0, os.path.join(src, "tools", "ics"))
    import music_convert as mc
    import pmcosmo as pc

    if os.path.isdir(work):
        shutil.rmtree(work)
    prob = os.path.join(work, "problem")
    os.makedirs(prob)
    md = mc.MusicData(os.path.join(src, "tests", "data", "music", "zoom2.npz"))
    ics = os.path.join(prob, "ics")
    info, _ = mc.convert(md, ics, pc.ORIGINAL)
    N = int(info["N"])
    txt = open(os.path.join(src, "tests", "problems_full", "smoke", "params.txt")).read()
    for k, v in (("N", N), ("Ndm", N), ("box", md.boxlength), ("z_init", md.zstart), ("zdata1", "75"),
                 ("legacy_rt", 0), ("legacy_physics", 0)):
        txt = re.sub(rf"(?m)^{k} = .*$", f"{k} = {v}", txt)
    open(os.path.join(prob, "params.txt"), "w").write(txt)
    L = levels(os.path.join(ics, "ics_levels.txt"))
    nlev = len(L)
    fails = []
    ivec = lambda s: np.array([int(x) for x in s.split()])  # noqa: E731

    # the classes
    off1, size1 = ivec(L[1]["offset"]), ivec(L[1]["size"])
    nbase = N ** 3 - int((size1 // 2).prod())
    counts = [nbase] + [int(L[lv]["npart"]) for lv in range(1, nlev)]
    ntot = sum(counts)
    mass = sum(c * 8.0 ** (-lv) for lv, c in enumerate(counts))
    print(f"classes: {counts} particles, total {ntot}; summed mass {mass / N ** 3:.12f} of the box's dark matter")
    if abs(mass / N ** 3 - 1) > 1e-12:
        fails.append("the classes do not tile the box")

    # 1. the zoom run; the slice through the middle of the finest level's grid
    offf, sizef = ivec(L[nlev - 1]["offset"]), ivec(L[nlev - 1]["size"])
    sc = 1 << (nlev - 1)
    kbase = int(((offf[2] + sizef[2] // 2) // sc) % N)
    sl = ["--set", "fields_levels_axis=z", "--set", f"fields_levels_index={kbase}",
          "--set", "fields_every=1"]
    o = os.path.join(work, "zoom")
    run([a.exe, prob, o] + ZOOM + sl + ["--set", f"run_steps={a.steps}"], o + ".log")
    z1 = keyvals(os.path.join(o, "step_0001", "zoom.txt"))
    print("step 1: level {level}, {cells} cells; coarse particles inside it {contamination}, inside the finest "
          "class's box {contamination_box}; fine particles inside {fine_inside} of {fine_total} "
          "({fine_fraction})".format(**z1))
    if int(z1["level"]) != nlev - 1:
        fails.append(f"the finest level in use is {z1['level']}, not {nlev - 1}")
    # (the level is its tag box refined, buffered and blocked, so it holds
    # particles of the next coarser class around the region; inside the box
    # of the finest class only the few the displacements carried across)
    if int(z1["class 0"].split()[0]) != 0:
        fails.append(f"base-class particles inside the finest level at step 1: {z1['class 0']}")
    if int(z1["contamination_box"]) > 0.05 * counts[-1]:
        fails.append(f"contamination of the finest class's box {z1['contamination_box']} at step 1")
    if int(z1["fine_inside"]) != int(z1["fine_total"]) or int(z1["fine_total"]) != counts[-1]:
        fails.append(f"fine particles inside {z1['fine_inside']} of {z1['fine_total']} (class count {counts[-1]})")
    for lv in range(nlev - 1):
        t = ivec(z1[f"tags {lv}"])
        g = ivec(z1[f"grid {lv + 1}"])
        nl = N << lv
        # the cells of level lv under the next level of the initial conditions
        no, ns = ivec(L[lv + 1]["offset"]) // 2, ivec(L[lv + 1]["size"]) // 2
        rel = np.mod(no - t[:3], nl)
        cover = np.all(rel + ns <= t[3:] + 2) and np.all(np.minimum(rel, nl - rel) <= 2)
        print(f"level {lv}: tag box {t[:3]} + {t[3:]} (the initial conditions' level {lv + 1}: {no % nl} + {ns}); "
              f"level {lv + 1} grids {g[:3]}..{g[3:6]}, {g[6]} cells")
        if not cover:
            fails.append(f"level {lv}: the tag box is not the initial conditions' level {lv + 1} to 2 cells")
        if g[6] < 8 * t[3:].prod():
            fails.append(f"level {lv + 1}: {g[6]} cells, fewer than its tag box refined ({8 * t[3:].prod()})")
    last = sorted(glob.glob(os.path.join(o, "step_*")))[-1]
    zl = keyvals(os.path.join(last, "zoom.txt"))
    print(f"{os.path.basename(last)}: coarse particles inside the level {zl['contamination']}, inside the finest class's "
          f"box {zl['contamination_box']}, fine fraction {zl['fine_fraction']}")

    # the finest level's gas against the level file and against the parent's
    def fine_plane(run_dir):
        rho, lev, plane, finest = slice_density(os.path.join(run_dir, "step_0001"))
        nf = N << finest
        u = np.fromfile(os.path.join(ics, L[finest]["gas_file"]), "<f4").reshape((5,) + tuple(sizef), order="F")
        up = np.fromfile(os.path.join(ics, L[finest - 1]["gas_file"]), "<f4").reshape(
            (5,) + tuple(ivec(L[finest - 1]["size"])), order="F")
        kk = (plane - offf[2]) % nf
        ii = (offf[0] + np.arange(sizef[0])) % nf
        jj = (offf[1] + np.arange(sizef[1])) % nf
        got = rho[np.ix_(ii, jj)]
        lv = lev[np.ix_(ii, jj)]
        want = u[0][:, :, kk].astype(float)
        po = ivec(L[finest - 1]["offset"])
        pi = ((offf[0] + np.arange(sizef[0])) // 2 - po[0]) % (nf // 2)
        pj = ((offf[1] + np.arange(sizef[1])) // 2 - po[1]) % (nf // 2)
        pk = ((offf[2] + kk) // 2 - po[2]) % (nf // 2)
        par = up[0][np.ix_(pi, pj, [pk])][:, :, 0].astype(float)
        m = lv == finest
        return (float(np.sqrt(((got - want)[m] ** 2).mean())), float(np.sqrt(((want - par)[m] ** 2).mean())),
                float(m.mean()), finest)

    d_file, d_par, frac, finest = fine_plane(o)
    print(f"finest level's gas density after one step, plane z = {kbase} (base cell), {frac:.2f} of the level file's "
          f"plane on level {finest}: rms difference from the file {d_file:.3e}; the file from its parent {d_par:.3e}")
    if finest != nlev - 1 or frac < 0.5:
        fails.append("the slice does not reach the finest level")
    elif not d_file < 0.3 * d_par:
        fails.append(f"the finest level's gas is not the level file's: {d_file:.3e} vs {d_par:.3e}")
    gas = sorted(glob.glob(os.path.join(o, "Gas", "u_gas*")))
    u0 = np.fromfile(os.path.join(ics, "u_gas.init"), "<f4").reshape(5, N, N, N, order="F")[0].astype(float).mean()
    xvf = sorted(glob.glob(os.path.join(o, "DM", "xv_dm*")))
    if xvf:
        npart = os.path.getsize(xvf[-1]) // 24
        print(f"snapshot {os.path.basename(xvf[-1])}: {npart} particles")
        if npart != ntot:
            fails.append(f"the snapshot holds {npart} particles, the classes {ntot}")
    if gas:
        rho = np.fromfile(gas[-1], "<f4")[: 5 * N ** 3].reshape(5, N, N, N, order="F")[0].astype(float).mean()
        print(f"mean base gas density {rho:.8f} (initial {u0:.8f})")
        if abs(rho / u0 - 1) > 1e-4:
            fails.append(f"the base gas mass changed: {rho / u0 - 1:.3e}")

    # 2. the levels from the parent
    o2 = os.path.join(work, "zoom_parent")
    run([a.exe, prob, o2] + ZOOM + sl + ["--set", "run_steps=1", "--set", "zoom_gas_ics=0"], o2 + ".log")
    d2, _, _, _ = fine_plane(o2)
    print(f"zoom_gas_ics = 0: rms difference from the file {d2:.3e}")
    if not d2 > 2 * d_file:
        fails.append(f"zoom_gas_ics = 0 is as close to the level file ({d2:.3e}) as zoom_gas_ics = 1 ({d_file:.3e})")

    # 3. refusals
    for name, extra in (("serial PM", ["--set", "pm_backend=serial"]), ("pm_refine = 2", ["--set", "pm_refine=2"])):
        rc, logt = run([a.exe, prob, os.path.join(work, "refuse")] + ZOOM + extra + ["--set", "run_steps=1"],
                       os.path.join(work, "refuse.log"), expect_fail=True)
        ok = rc != 0 and "zoom_levels" in logt
        print(f"{name}: " + ("refused: " + [x for x in logt.splitlines() if "zoom_levels" in x][0].strip()
                              if ok else "NOT refused"))
        if not ok:
            fails.append(f"{name} with zoom_levels = 1 was not refused")

    # 3b. a zoom region across the periodic boundary is refused: the same
    # problem with the class particles moved by half the box along x
    prob_w = os.path.join(work, "problem_wrap")
    shutil.copytree(prob, prob_w, symlinks=False)
    nbase = int(keyvals(os.path.join(prob_w, "params.txt"))["N"])
    for fn in sorted(glob.glob(os.path.join(prob_w, "ics", "xv_dm.L*"))):
        xv = np.fromfile(fn, "<f4").reshape(-1, 6)
        x = np.mod(xv[:, 0].astype(np.float64) + 0.5 * nbase, nbase).astype(np.float32)
        x[x >= nbase] = 0.0
        xv[:, 0] = x
        xv.tofile(fn)
    rc, logt = run([a.exe, prob_w, os.path.join(work, "refuse_wrap")] + ZOOM + ["--set", "run_steps=1"],
                   os.path.join(work, "refuse_wrap.log"), expect_fail=True)
    ok = rc != 0 and "cross the periodic boundary" in logt
    print("region across the periodic boundary: " +
          ("refused: " + [x for x in logt.splitlines() if "periodic boundary" in x][0].strip()[:160] if ok else "NOT refused"))
    if not ok:
        fails.append("a zoom region across the periodic boundary was not refused")

    # 3c. zoom_tag_trim: one stray particle of the finest class, moved near
    # the low x face, stretches the boxes only with zoom_tag_trim = 0
    prob_s = os.path.join(work, "problem_stray")
    shutil.copytree(prob, prob_s, symlinks=False)
    fn = sorted(glob.glob(os.path.join(prob_s, "ics", "xv_dm.L*")))[-1]
    xv = np.fromfile(fn, "<f4").reshape(-1, 6)
    xv[0, 0] = np.float32(nbase / 16.0)  # near the low x face, outside every level's region
    xv.tofile(fn)
    tagx = {}
    for name, trim in (("trim", "0.01"), ("notrim", "0")):
        os_ = os.path.join(work, "stray_" + name)
        run([a.exe, prob_s, os_] + ZOOM + ["--set", "run_steps=1", "--set", f"zoom_tag_trim={trim}"], os_ + ".log")
        zs = keyvals(os.path.join(os_, "step_0001", "zoom.txt"))
        tagx[name] = [ivec(zs[f"tags {lv}"]) for lv in range(nlev - 1)]
    for lv in range(nlev - 1):
        t0_, t1_, tn_ = ivec(z1[f"tags {lv}"]), tagx["trim"][lv], tagx["notrim"][lv]
        print(f"one stray, tags {lv}: no stray {t0_[3:]}, zoom_tag_trim = 0.01 {t1_[3:]}, 0 {tn_[3:]}")
        if not np.array_equal(t0_, t1_):
            fails.append(f"zoom_tag_trim = 0.01: one stray particle changed the tag box of level {lv}")
        if not tn_[3] > t0_[3]:
            fails.append(f"zoom_tag_trim = 0: the stray particle did not stretch the tag box of level {lv}")

    # 3d. zoom_density_level: one density-only level above the zoom
    # (amrex_max_level = nlev, zoom_density_tag = 1); refine_mass 8^-(nlev-1)
    # puts the threshold at the mean density on the finest zoom level, so
    # about half of its cells are tagged. With zoom_density_level = nlev - 1
    # the zoom levels stay the class boxes and the new level lies inside the
    # finest zoom level; with 0 the same threshold refines the base by
    # density outside the region.
    # (blocking factor 4: the density tags keep blocking factor + 2 error
    # buffers = 6 cells of the finest zoom level from its faces, which
    # leaves 6 of this small region's 18)
    bf4 = ["--set", "amrex_blocking_factor=4", "--set", "run_steps=1"]
    dens = bf4 + ["--set", f"amrex_max_level={nlev}", "--set", "zoom_density_tag=1",
                  "--set", f"amrex_refine_mass={8.0 ** -(nlev - 1)!r}"]
    zd = {}
    ob = os.path.join(work, "density_none")
    run([a.exe, prob, ob] + ZOOM + bf4, ob + ".log")
    zb4 = keyvals(os.path.join(ob, "step_0001", "zoom.txt"))
    for name, dl in (("dlev", nlev - 1), ("dlev0", 0)):
        od = os.path.join(work, "density_" + name)
        run([a.exe, prob, od] + ZOOM + dens + ["--set", f"zoom_density_level={dl}"], od + ".log")
        zd[name] = keyvals(os.path.join(od, "step_0001", "zoom.txt"))
    for name, dl in (("dlev", nlev - 1), ("dlev0", 0)):
        print(f"zoom_density_level = {dl}: " +
              "; ".join(f"grid {lv} {zd[name].get(f'grid {lv}', '-')}" for lv in range(1, nlev + 1)))
    d1 = zd["dlev"]
    for lv in range(1, nlev):
        if d1[f"grid {lv}"] != zb4[f"grid {lv}"]:
            fails.append(f"zoom_density_level: zoom level {lv} changed ({d1[f'grid {lv}']} vs {zb4[f'grid {lv}']})")
    if f"grid {nlev}" not in d1:
        fails.append("zoom_density_level: no density level above the zoom")
    else:
        gz, gd = ivec(d1[f"grid {nlev - 1}"]), ivec(d1[f"grid {nlev}"])
        if not (np.all(gd[:3] >= 2 * gz[:3]) and np.all(gd[3:6] <= 2 * gz[3:6] + 1)):
            fails.append(f"zoom_density_level: the density level {gd[:6]} is not inside the finest zoom level {gz[:6]}")
    if ivec(zd["dlev0"]["grid 1"])[6] <= ivec(zb4["grid 1"])[6]:
        fails.append("zoom_density_level = 0 did not refine the base by density (the test's threshold is too high)")

    # 4. the halo finder on the multi-mass snapshot
    if xvf:
        z = float(re.search(r"z=(\d+\.\d+)", os.path.basename(xvf[-1])).group(1))
        run([a.find_halos, xvf[-1], str(z), os.path.join(work, "halos.bin"), "--b", "0.2", "--nmin", "8",
             "--box", str(md.boxlength), "--zoom", ics], os.path.join(work, "halos.log"))
        n = int(np.fromfile(os.path.join(work, "halos.bin"), "<i8", 1)[0])
        print(f"find_halos --zoom: {n} halos at z = {z}")
    if fails:
        print("FAIL:\n  " + "\n  ".join(fails))
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
