#!/usr/bin/env python3
"""zoom_movie and zoom_cube (radhydro; docs/zoom_turbulence.md section 4.6)
with the RT running on two refined levels.

usage: zoom_region_check.py WORK LAUNCH FLAGS NPFLAG "NP1 NP2 ..." DRIVER SRC

Makes the one-source problem of tests/problems_full/make_ifront.py at 16^3
(zdata1 moved up so that the RT starts in the second step), runs it with two
refined levels over fixed nested boxes, fields_levels = 1, zoom_movie = 1
with a frame after every RT substep, and zoom_cube = 1 with the region the
bounding box of level 1, once per rank count, and checks on the first:

* the cube's header and files: the region is level 1's box at the finest
  resolution, the level of every cell follows from the boxes, and the cells
  a coarser level filled are constant over that level's cells (piecewise
  constant injection), in every field;
* the cube's plane through the fields_levels plane equals levels_slice.bin
  of the same step there, value for value: rho, temp and xHI are derived
  from the gas state by the cube and are the RT cells' in the slice;
* Gamma_HI is finite, not negative and not zero everywhere; the velocities
  are finite;
* the frames: one line and one file of the right size per frame, written
  from the RT levels' cells inside the RT steps; the levels in the frame
  are the slice's, and the frame after the last RT substep of the cube's
  step has the cube's Gamma_HI on that plane, byte for byte, and the slice's
  rho, xHI and temp to rounding (post_rt recomputes them from the gas);
* every rank count gives the same bytes in Zoom/ and movie/zoom_*.

The frames and the cube from the gas state against zoom_gas_slice.bin are
checked in tests/zoom_levels_check.py (the zoom problem, no RT).
"""
import glob
import os
import shutil
import subprocess
import sys

import numpy as np

N = 16
BOX1 = (4, 4, 4, 11, 11, 11)  # base cells, inclusive (level 1)
BOX2 = (6, 6, 6, 9, 9, 9)     # level 2
INDEX = 7                      # the plane: base cell 7 along z, inside both boxes
FIELDS = ["rho", "temp", "xHI", "gammaHI", "vx", "vy", "vz"]
STEPS = 4


def keyvals(path):
    out = {}
    for line in open(path):
        if line.startswith("#") or "=" not in line:
            continue
        k, v = (x.strip() for x in line.split("=", 1))
        out[k] = v
    return out


def main():
    work, launch, flags, npflag, nps, drv, src = sys.argv[1:8]
    flags = [f for f in flags.replace(";", " ").split() if f]
    if launch.endswith("srun") and not any("cpus-per-task" in f for f in flags):
        flags.append("--cpus-per-task=" + os.environ.get("OMP_NUM_THREADS", "1"))
    if os.path.isdir(work):
        shutil.rmtree(work)
    prob = os.path.join(work, "prob")
    subprocess.check_call([sys.executable, os.path.join(src, "tests/problems_full/make_ifront.py"), prob,
                           "--N", str(N), "--box", "2"], stdout=subprocess.DEVNULL)
    # the RT starts after the first zdata1 output: put the outputs right after z_init = 35
    p = os.path.join(prob, "params.txt")
    txt = open(p).read().replace("zdata1 = 30 28 26 24 22 20 18 16 14 12", "zdata1 = 34.9 34.5 34 33.5 33 32 31 30")
    open(p, "w").write(txt)
    box = ",".join(str(v) for v in BOX1 + BOX2)
    sets = ["run_steps=%d" % STEPS, "land_outputs=1", "amrex_max_level=2", "amrex_refine_mass=1e9", "amrex_n_error_buf=0",
            "amrex_refine_box=" + box, "amrex_max_grid_size=8", "fields_levels=1", f"fields_levels_index={INDEX}",
            "fields=fHI,temp,rhog", "movie_dz=0.5", "movie_every_substep=1", "zoom_movie=1",
            "zoom_movie_fields=" + ",".join(FIELDS), "zoom_cube=1", "zoom_region_level=1"]
    outs = {}
    for npr in [int(x) for x in nps.split()]:
        out = os.path.join(work, f"np{npr}")
        cmd = ([launch] + flags + [npflag, str(npr)] if (launch and npr > 1) else []) + [drv, prob, out, "--quiet"]
        for s in sets:
            cmd += ["--set", s]
        with open(out + ".log", "w") as f:
            r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
        if r.returncode != 0:
            print(open(out + ".log").read()[-3000:])
            sys.exit(f"driver failed with {npr} ranks")
        outs[npr] = out
    out = outs[min(outs)]
    print([x.strip() for x in open(out + ".log") if "zoom" in x][-3:])
    bad = []
    F, nf = 4, N * 4
    plane = INDEX * F + F // 2

    # ---- the cube: the last one written after an RT step
    heads = sorted(glob.glob(os.path.join(out, "Zoom", "cube.*.txt")), key=lambda q: int(keyvals(q)["istep"]))
    heads = [q for q in heads if keyvals(q)["rt_levels"] == "1"]
    if not heads:
        sys.exit("FAIL: no cube after an RT step")
    h = keyvals(heads[-1])
    tag, istep = h["tag"], int(h["istep"])
    o0 = [BOX1[d] * F for d in range(3)]
    n0 = [(BOX1[3 + d] - BOX1[d] + 1) * F for d in range(3)]
    geo = ([int(x) for x in h["origin"].split()], [int(h["nx"]), int(h["ny"]), int(h["nz"])], int(h["finest"]),
           int(h["region_level"]), int(h["n"]), h["fields"].split())
    if geo != (o0, n0, 2, 1, nf, FIELDS):
        bad.append(f"cube geometry {geo}")
    cube = {}
    for name in FIELDS:
        a = np.fromfile(os.path.join(out, "Zoom", f"{name}.{tag}"), "<f4")
        if a.size != np.prod(n0):
            sys.exit(f"FAIL: {name}.{tag} holds {a.size} values")
        cube[name] = a.reshape(n0, order="F")
    lev = np.fromfile(os.path.join(out, "Zoom", f"level.{tag}"), np.uint8).reshape(n0, order="F")
    want = np.ones(n0, np.uint8)
    c = [(o0[d] + np.arange(n0[d]) + 0.5) / F for d in range(3)]
    ins = [(c[d] >= BOX2[d]) & (c[d] < BOX2[3 + d] + 1) for d in range(3)]
    want[np.ix_(*ins)] = 2
    if not np.array_equal(lev, want):
        bad.append(f"cube level map: {int((lev != want).sum())} cells differ")
    if int(h["cells_on_finest"]) != int((want == 2).sum()):
        bad.append(f"cells_on_finest {h['cells_on_finest']}")
    blk = lambda a: a.reshape(n0[0] // 2, 2, n0[1] // 2, 2, n0[2] // 2, 2)  # noqa: E731
    l1 = (blk(lev) == 1).all(axis=(1, 3, 5))
    for name in FIELDS:
        a = cube[name]
        if not np.all(np.isfinite(a)):
            bad.append(f"cube {name}: non-finite values")
        b = blk(a)
        if not (np.array_equal((b.max(axis=(1, 3, 5)) == b.min(axis=(1, 3, 5)))[l1], np.ones(int(l1.sum()), bool))):
            bad.append(f"cube {name}: level-1 cells not constant over their 2^3 fine cells")
        if not (b.max(axis=(1, 3, 5)) > b.min(axis=(1, 3, 5)))[~l1].any() and name in ("rho", "temp", "gammaHI"):
            bad.append(f"cube {name}: the level-2 cells carry no structure below a level-1 cell")
    g = cube["gammaHI"]
    if g.min() < 0 or not g.max() > 0:
        bad.append(f"cube gammaHI range {g.min()} .. {g.max()}")
    # the plane of fields_levels: the RT cells of the same step
    sd = os.path.join(out, "step_%04d" % istep)
    t = keyvals(os.path.join(sd, "levels_slice.txt"))
    if int(t["plane"]) != plane or int(t["n"]) != nf:
        bad.append(f"levels_slice geometry {t}")
    sl = np.fromfile(os.path.join(sd, "levels_slice.bin"), "<f4").reshape((int(t["ncomp"]), nf, nf), order="F")
    win = (slice(o0[0], o0[0] + n0[0]), slice(o0[1], o0[1] + n0[1]))
    kz = plane - o0[2]
    for name, m in (("rho", 0), ("xHI", 1), ("temp", 4)):
        a, b = cube[name][:, :, kz], sl[m][win]
        ok = np.array_equal(a, b)
        print(f"cube {name} against levels_slice (step {istep}, plane {plane}): "
              f"{'identical' if ok else 'max |diff| %g' % np.abs(a - b).max()}; range {a.min():.6g} .. {a.max():.6g}")
        if not ok:
            bad.append(f"cube {name} differs from the RT cells' plane")
    if not np.array_equal(lev[:, :, kz], sl[5][win].astype(np.uint8)):
        bad.append("cube level differs from levels_slice on the plane")
    print(f"cube {tag} (step {istep}): {n0}, levels {dict(zip(*np.unique(lev, return_counts=True)))}, "
          f"gammaHI max {g.max():.4g}, x_HI min {cube['xHI'].min():.4g}, |v| max "
          f"{max(np.abs(cube[q]).max() for q in ('vx', 'vy', 'vz')):.4g} km/s")

    # ---- the frames
    zf = keyvals(os.path.join(out, "movie", "zoom_frame.txt"))
    ncomp = int(zf["ncomp"])
    if zf["components"].split() != FIELDS + ["level"] or zf["axis"] != "z" or zf["in_plane"] != "x y":
        bad.append(f"zoom_frame.txt {zf}")
    rows = [ln.split() for ln in open(os.path.join(out, "movie", "zoom_frames.txt")) if not ln.startswith("#")]
    files = sorted(glob.glob(os.path.join(out, "movie", "zoom_frame_*.bin")))
    if len(rows) != len(files) or not rows:
        bad.append(f"{len(rows)} frame lines, {len(files)} frame files")
    nrt = 0
    last = None
    for r in rows:
        fr, ist, irt = int(r[0]), int(r[1]), int(r[2])
        fin, rl, pl, a0, b0, na, nb = (int(x) for x in r[4:11])
        if (fin, rl, pl, a0, b0, na, nb) != (2, 1, plane, o0[0], o0[1], n0[0], n0[1]):
            bad.append(f"frame {fr}: geometry {r[4:11]}")
            break
        if os.path.getsize(os.path.join(out, "movie", "zoom_frame_%05d.bin" % fr)) != 4 * ncomp * na * nb:
            bad.append(f"frame {fr}: file size")
            break
        nrt += r[11] == "rt"
        if ist == istep and r[11] == "rt":
            last = fr
    if nrt == 0 or last is None:
        bad.append("no frame from the RT substeps of the cube's step")
    else:
        a = np.fromfile(os.path.join(out, "movie", "zoom_frame_%05d.bin" % last), "<f4").reshape(
            (ncomp, n0[0], n0[1]), order="F")
        if not np.array_equal(a[ncomp - 1], sl[5][win]):
            bad.append("frame level differs from levels_slice")
        # Gamma_HI is not touched between the last substep and the output: the
        # same bytes show that the RT cells inside the step are gathered as
        # the cube gathers them. rho, xHI and temp are recomputed from the gas
        # by post_rt at the end of the step (the temperature then differs by
        # up to 3 % here from the value the cell held inside the step)
        q = a[FIELDS.index("gammaHI")]
        ok = np.array_equal(q, cube["gammaHI"][:, :, kz])
        print(f"frame {last} (after the last RT substep of step {istep}) gammaHI: "
              f"{'identical to the cube' if ok else 'max |diff| %g' % np.abs(q - cube['gammaHI'][:, :, kz]).max()}")
        if not ok:
            bad.append("frame gammaHI differs from the cube's of the same step")
        for name, m, tol in (("rho", 0, 1e-6), ("xHI", 1, 1e-5), ("temp", 4, 5e-2)):
            q, ref = a[FIELDS.index(name)], sl[m][win]
            d = float((np.abs(q - ref) / np.maximum(np.abs(ref), 1e-30)).max()) if name != "xHI" else float(np.abs(q - ref).max())
            print(f"frame {last} {name}: max {'relative ' if name != 'xHI' else ''}difference from the end of the step {d:.3g}")
            if not d <= tol:
                bad.append(f"frame {name} is not the RT cells' at the end of the step ({d})")
    print(f"{len(rows)} frames, {nrt} from RT substeps")

    # ---- the rank counts
    rel = sorted(os.path.relpath(f, out) for f in glob.glob(os.path.join(out, "Zoom", "*")) +
                 glob.glob(os.path.join(out, "movie", "zoom_*")))
    for npr, o in outs.items():
        if o == out:
            continue
        nd = [r for r in rel if not os.path.exists(os.path.join(o, r)) or
              open(os.path.join(o, r), "rb").read() != open(os.path.join(out, r), "rb").read()]
        print(f"{npr} ranks against {min(outs)}: {len(rel) - len(nd)} of {len(rel)} zoom files identical")
        if nd:
            bad.append(f"{npr} ranks: {len(nd)} files differ, first {nd[0]}")
    if bad:
        print("FAIL:\n  " + "\n  ".join(bad))
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
