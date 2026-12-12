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
3. The refusals: the serial PM, pm_refine = 2.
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

    # 3d. zoom_movie and zoom_cube (docs/zoom_turbulence.md section 4.6): the
    # frames and the cube of the refined region, here derived from the gas
    # state (no RT), against zoom_gas_slice.bin of the same step and plane;
    # and the same run without them, whose every file must be unchanged
    # (the steps are about 10 in z here: a frame after each of the two steps,
    # the zdata1 output and its cube in the second, no RT stage after it)
    dsets = sl + ["--set", "run_steps=2", "--set", "zdata1=85 75", "--set", "movie_dz=12", "--set", "movie_z0=100",
                  "--set", "movie_fields=fHI,temp,rhog"]
    od0, od1 = os.path.join(work, "zoom_diag_off"), os.path.join(work, "zoom_diag")
    run([a.exe, prob, od0] + ZOOM + dsets, od0 + ".log")
    zfields = ["rho", "temp", "xHI", "gammaHI", "vx", "vy", "vz"]
    run([a.exe, prob, od1] + ZOOM + dsets + ["--set", "zoom_movie=1", "--set", "zoom_cube=1", "--set",
                                             "zoom_movie_fields=" + ",".join(zfields)], od1 + ".log")
    skip = ("timing.txt", "ray.log", "rt.log", "stdout.log")
    rel0 = sorted(os.path.relpath(f, od0) for f in glob.glob(os.path.join(od0, "**", "*"), recursive=True)
                  if os.path.isfile(f) and os.path.basename(f) not in skip and not os.path.relpath(f, od0).startswith("Log/"))
    diff = [r for r in rel0 if not os.path.exists(os.path.join(od1, r)) or
            open(os.path.join(od1, r), "rb").read() != open(os.path.join(od0, r), "rb").read()]
    new = sorted(os.path.relpath(f, od1) for f in glob.glob(os.path.join(od1, "**", "*"), recursive=True)
                 if os.path.isfile(f) and not os.path.exists(os.path.join(od0, os.path.relpath(f, od1))))
    print(f"zoom_movie + zoom_cube: {len(rel0) - len(diff)} of {len(rel0)} files of the run without them unchanged; "
          f"{len(new)} new files")
    if diff or not rel0:
        fails.append(f"zoom_movie/zoom_cube changed the run's other outputs: {diff[:5]}")
    if any(not (r.startswith("Zoom" + os.sep) or r.startswith(os.path.join("movie", "zoom_"))) for r in new):
        fails.append(f"unexpected new files: {new[:8]}")

    def slice_window(step):
        kv = keyvals(os.path.join(od1, "step_%04d" % step, "zoom_gas_slice.txt"))
        nc, na, nb = int(kv["ncomp"]), int(kv["na"]), int(kv["nb"])
        w = np.fromfile(os.path.join(od1, "step_%04d" % step, "zoom_gas_slice.bin"), "<f4").reshape((nc, na, nb), order="F")
        return kv, w

    def spread(x):
        return float((x.max() - x.min()) / abs(x.mean())) if x.size else 0.0

    zf = keyvals(os.path.join(od1, "movie", "zoom_frame.txt"))
    ncz = int(zf["ncomp"])
    rows = [ln.split() for ln in open(os.path.join(od1, "movie", "zoom_frames.txt")) if not ln.startswith("#")]
    if not rows or zf["components"].split() != zfields + ["level"]:
        fails.append(f"zoom frames: {len(rows)} lines, components {zf['components']}")
    frame_of = {}
    for r in rows:
        fr, ist = int(r[0]), int(r[1])
        fin, rl, pl, a0, b0, na, nb = (int(x) for x in r[4:11])
        fa = np.fromfile(os.path.join(od1, "movie", "zoom_frame_%05d.bin" % fr), "<f4")
        if fa.size != ncz * na * nb or r[11] != "gas":
            fails.append(f"zoom frame {fr}: size {fa.size}, source {r[11]}")
            break
        fa = fa.reshape((ncz, na, nb), order="F")
        frame_of[ist] = (fa, pl, a0, b0, na, nb)
        kv, w = slice_window(ist)
        sa0, sb0 = (int(x) for x in kv["origin"].split())
        if pl != int(kv["plane"]) or fin != int(kv["finest"]) or rl != fin:
            fails.append(f"zoom frame {fr}: plane {pl}, finest {fin}, region level {rl} (slice: {kv['plane']}, {kv['finest']})")
            break
        if a0 < sa0 or b0 < sb0 or a0 + na > sa0 + w.shape[1] or b0 + nb > sb0 + w.shape[2]:
            fails.append(f"zoom frame {fr}: its window is not inside the gas slice's")
            break
        sub = w[:, a0 - sa0:a0 - sa0 + na, b0 - sb0:b0 - sb0 + nb].astype(np.float64)
        lev_ok = np.array_equal(fa[ncz - 1], sub[6].astype(np.float32))
        rho_sp = spread(fa[0] / sub[0])
        vsp = []
        for m in range(3):
            big = np.abs(sub[1 + m]) > 1e-2 * np.abs(sub[1 + m]).max()
            vsp.append(spread((fa[4 + m] * sub[0] / sub[1 + m])[big]))
        ffin = float((fa[ncz - 1] == fin).mean())
        print(f"zoom frame {fr} (step {ist}, plane {pl}, window {a0},{b0} + {na} x {nb}, {ffin:.2f} on level {fin}): level "
              f"{'identical to' if lev_ok else 'DIFFERS from'} zoom_gas_slice; rho / u(1) constant to {rho_sp:.1e}, "
              f"v rho / momentum to {max(vsp):.1e}; T {fa[1].min():.4g} .. {fa[1].max():.4g} K, x_HI {fa[2].min():.4g} .. "
              f"{fa[2].max():.4g}")
        if not lev_ok or rho_sp > 2e-6 or max(vsp) > 2e-5 or ffin < 0.5:
            fails.append(f"zoom frame {fr} is not the gas slice's cells")
        if not (np.all(np.isfinite(fa)) and fa[1].min() > 0 and fa[2].min() >= 0 and fa[2].max() <= 1):
            fails.append(f"zoom frame {fr}: temperature or x_HI out of range")
    heads = sorted(glob.glob(os.path.join(od1, "Zoom", "cube.*.txt")))
    if not heads:
        fails.append("no zoom cube written")
    else:
        hc = keyvals(heads[0])
        tagc, istc = hc["tag"], int(hc["istep"])
        org, nn = ivec(hc["origin"]), np.array([int(hc["nx"]), int(hc["ny"]), int(hc["nz"])])
        gz = ivec(keyvals(os.path.join(od1, "step_%04d" % istc, "zoom.txt"))[f"grid {nlev - 1}"])
        cube = {q: np.fromfile(os.path.join(od1, "Zoom", f"{q}.{tagc}"), "<f4").reshape(tuple(nn), order="F")
                for q in hc["fields"].split()}
        clev = np.fromfile(os.path.join(od1, "Zoom", f"level.{tagc}"), np.uint8).reshape(tuple(nn), order="F")
        nfin = int((clev == nlev - 1).sum())
        print(f"zoom cube {tagc} (step {istc}): origin {org}, {nn} cells, {nfin} on level {nlev - 1} (grids: {gz[6]}), "
              f"{os.path.getsize(os.path.join(od1, 'Zoom', 'rho.' + tagc))} bytes per field")
        if not (np.array_equal(org, gz[:3]) and np.array_equal(org + nn - 1, gz[3:6])):
            fails.append(f"zoom cube: box {org} + {nn}, the finest level's grids {gz[:6]}")
        if nfin != gz[6] or nfin != int(hc["cells_on_finest"]):
            fails.append(f"zoom cube: {nfin} cells on the finest level, the grids hold {gz[6]}")
        if istc in frame_of:
            fa, pl, a0, b0, na, nb = frame_of[istc]
            kz = pl - org[2]
            same = (a0, b0, na, nb) == (org[0], org[1], nn[0], nn[1]) and all(
                np.array_equal(cube[q][:, :, kz], fa[zfields.index(q)]) for q in zfields) and np.array_equal(
                clev[:, :, kz], fa[ncz - 1].astype(np.uint8))
            print(f"zoom cube plane {pl} against the frame of step {istc}: {'identical' if same else 'DIFFERENT'}")
            if not same:
                fails.append("the zoom cube's plane is not the frame of the same step")
        else:
            fails.append(f"no zoom frame at the cube's step {istc}")
        if cube["gammaHI"].max() != 0 or cube["gammaHI"].min() != 0:
            fails.append("zoom cube: Gamma_HI not zero without RT")

    # 3e. the whole-box movie of a zoom run as slabs through the refined region
    # (movie_slab_centre = zoom), and the vorticity field `vort` in the frames
    # and the cube. The run of 3d without the diagnostics wrote the whole-box
    # frames as full cubes: the slabs must be their planes through the centre
    # that slab.txt records, the zoom frames must stay on the plane through
    # that base cell, and every other file must be unchanged.
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    sys.path.insert(0, os.path.join(root, "tools", "analysis"))
    sys.path.insert(0, os.path.join(root, "tools", "movies"))
    import movie_frames as mf
    import zoom_region_stats as zrs
    od2 = os.path.join(work, "zoom_diag_slab")
    vfields = zfields + ["vort"]
    run([a.exe, prob, od2] + ZOOM + dsets + ["--set", "zoom_movie=1", "--set", "zoom_cube=1", "--set",
                                             "zoom_movie_fields=" + ",".join(vfields), "--set",
                                             "zoom_cube_fields=" + ",".join(vfields), "--set", "movie_slab=1",
                                             "--set", "movie_slab_centre=zoom"], od2 + ".log")
    # (not the full-cube frames, and frames.txt, whose first line names the kind of frame file)
    relc = [r for r in rel0 if not (r.startswith(os.path.join("movie", "frame_")) and r.endswith(".bin"))
            and r != os.path.join("movie", "frames.txt")]
    diff = [r for r in relc if not os.path.exists(os.path.join(od2, r)) or
            open(os.path.join(od2, r), "rb").read() != open(os.path.join(od0, r), "rb").read()]
    print(f"movie_slab_centre = zoom + vort: {len(relc) - len(diff)} of {len(relc)} other files of the run unchanged")
    if diff:
        fails.append(f"movie_slab_centre/vort changed the run's other outputs: {diff[:5]}")
    info = mf.run_slab_info(od2)
    st = keyvals(os.path.join(od2, "movie", "slab.txt"))
    rows2 = [ln.split() for ln in open(os.path.join(od2, "movie", "zoom_frames.txt")) if not ln.startswith("#")]
    if not rows or not rows2 or "centre" not in (info or {}) or st.get("centre_from") != "zoom":
        fails.append(f"movie_slab_centre = zoom: slab.txt {st}, {len(rows2)} zoom frames")
    else:
        cen = info["centre"]
        fin0, pl0, a00, b00, na0, nb0 = (int(rows[0][q]) for q in (4, 6, 7, 8, 9, 10))   # (the run of 3d: the moving plane)
        Fc = 1 << fin0
        want = [(a00 + na0 // 2) >> fin0, (b00 + nb0 // 2) >> fin0, pl0 >> fin0]
        planes = sorted(set(int(r[6]) for r in rows2))
        print(f"movie_slab_centre = zoom: centre {cen} (the finest level's box at the first frame: {want}), starts "
              f"{info['starts']}; zoom frames on plane(s) {planes} (base cell {planes[0] // Fc}), the moving plane of 3d: "
              f"{sorted(set(int(r[6]) for r in rows))}")
        if cen != want or info["starts"] != dict(zip("xyz", cen)) or planes != [cen[2] * Fc + Fc // 2]:
            fails.append(f"movie_slab_centre = zoom: centre {cen} (expected {want}), zoom frame planes {planes}")
        nsl, zero = 0, True
        N0 = info["N"]
        for ln in open(os.path.join(od0, "movie", "frames.txt")):
            if ln.startswith("#"):
                continue
            fr = int(ln.split()[0])
            for fld in ("fHI", "temp", "rhog"):
                full = np.fromfile(os.path.join(od0, "movie", "frame_%05d_%s.bin" % (fr, fld)), "<f4").reshape((N0,) * 3, order="F")
                ps = os.path.join(od2, "movie", "frame_%05d_%s.slab" % (fr, fld))
                wantb = b"".join(np.take(full, [cen[d]], axis=d).ravel(order="F").tobytes() for d in range(3))
                ok = os.path.exists(ps) and open(ps, "rb").read() == wantb and all(
                    np.array_equal(mf.read_cells(ps, d, cen[d], 1), np.take(full, [cen[d]], axis=d)) for d in range(3))
                nsl += 1
                if not ok:
                    fails.append(f"frame {fr} {fld}: the slab is not the plane of the full cube through {cen}")
                zero = zero and not full.any()
        # (this run has no RT step: with amrex_state = 1 the whole-box frames are the RT level's
        # cells, which are filled by the first RT step and zero before it; the slabs with data are
        # compared in tests/zoom_region_check.py)
        print(f"  {nsl} slab files are the planes of the full-cube frames through the centre (read with movie_frames too)"
              + ("; the whole-box frames are all zero here (no RT step yet)" if zero else ""))
        if nsl == 0:
            fails.append("no whole-box frame compared")
        fl = lambda d: [ln for ln in open(os.path.join(d, "movie", "frames.txt")) if not ln.startswith("#")]  # noqa: E731
        if fl(od2) != fl(od0):
            fails.append("frames.txt differs between the slab and the full-cube run")
        # vort: the cube's against the statistics tool's from the cube's velocities, and the frame's
        h2 = sorted(glob.glob(os.path.join(od2, "Zoom", "cube.*.txt")))
        if not h2:
            fails.append("no zoom cube in the run with vort")
        else:
            tag2 = keyvals(h2[0])["tag"]
            ist2 = int(keyvals(h2[0])["istep"])
            zc = zrs.Cube(od2, tag2)
            vp = os.path.join(od2, "vort_tool.bin")
            wst = zrs.vorticity(zc, vp)
            wt = np.fromfile(vp, "<f4").reshape(zc.shape, order="F")
            wc = np.asarray(zc.f["vort"])
            dmax = float(np.abs(wc - wt).max() / wt.max())
            print(f"zoom cube vort against the tool's |curl v| of the cube's velocities: max difference {dmax:.2e} of the "
                  f"maximum {wt.max():.4g} km/s/kpc; rms {wst['rms']:.4g} km/s/kpc = {wst['rms_over_H']:.4g} H(z) over "
                  f"{wst['mask_fraction']:.3f} of the cells")
            if not (dmax < 2e-6 and wt.max() > 0 and np.all(np.isfinite(wc))):
                fails.append(f"zoom cube vort differs from the tool's ({dmax})")
            o2 = ivec(keyvals(h2[0])["origin"])
            r2 = [r for r in rows2 if int(r[1]) == ist2]
            if not r2:
                fails.append("no zoom frame at the step of the cube with vort")
            else:
                r = r2[-1]
                na, nb = int(r[9]), int(r[10])
                fa = np.fromfile(os.path.join(od2, "movie", "zoom_frame_%05d.bin" % int(r[0])), "<f4").reshape(
                    (len(vfields) + 1, na, nb), order="F")
                kz = int(r[6]) - o2[2]
                same_v = all(np.array_equal(fa[vfields.index(q)], np.asarray(zc.f[q])[:, :, kz]) for q in ("vx", "vy", "vz"))
                dv = float(np.abs(fa[vfields.index("vort")] - wc[:, :, kz]).max() / wt.max())
                print(f"zoom frame vort on plane {r[6]} (cube plane {kz} of {zc.shape[2]}): velocities "
                      f"{'identical to' if same_v else 'DIFFER from'} the cube's, vort max difference {dv:.2e} of the maximum")
                if not (same_v and 0 < kz < zc.shape[2] - 1 and dv < 2e-6):
                    fails.append(f"zoom frame vort is not the cube's on its plane ({dv})")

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
