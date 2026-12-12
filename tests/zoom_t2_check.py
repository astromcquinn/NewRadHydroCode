#!/usr/bin/env python3
"""T2 of the zoom ladder (docs/zoom_turbulence.md section 5 and section 4.2):
a coarse base with two static zoom levels over the central eighth, with
multi-mass dark matter, hydrodynamics and the star-formation sink, against
the uniform run at the finest resolution.

usage: zoom_t2_check.py WORKDIR LAUNCH "LAUNCH_FLAGS" NPFLAG NP RADHYDRO FIND_HALOS SRC
                        [--base 32] [--fine 128] [--box 10] [--zend 5] [--max-steps 400] [--pad 4] [--keep]

Initial conditions: make_ics.py Zel'dovich at fine^3 particles and fine^3 gas
cells (seed 7, BOX Mpc/h, z = 100), and the zoom set
tools/ics/zoom_from_uniform.py makes from them (the base and intermediate
levels are block means of the fine ones, the finest level is the fine run's
own particles and gas in the region). Two runs to ZEND, no RT, the sink on:
  A  uniform fine^3: gas fine^3, fine^3 particles (the reference);
  Z  base^3 with levels 1 and 2 (zoom_levels = 1: the tags by particle mass
     class, the levels' gas from the level files, the level Poisson solve,
     the levels sub-cycled).
Compared inside the region (the central eighth, in fine cells):
  - the finest-class particles of Z against the same particles of A (by
    lattice index): rms and maximum displacement, also in the inner half
    (Chebyshev distance below 3/4 of the half-width);
  - the contamination diagnostic of Z's last step;
  - the gas density on the finest level's plane through the centre
    (zoom_gas_slice.bin) against A's: the rms of log10
    of the ratio, the mass in the plane, the fractions above overdensities
    1, 10, 100; the mass-weighted specific thermal energy of the plane;
  - the FoF halos (find_halos; Z with --zoom, mass-weighted) with centres
    in the region and >= 4 NMIN fine particles' mass: matched within 2 fine
    cells, masses within 40 %;
  - the stars formed in the region (the sink's count and mass).

Passes when Z's finest-class particles in the inner half stay within 0.3
fine cells rms of A's, 90 % of A's halos in the region have a Z halo within
2 fine cells and 75 % within 40 % in mass (when A has >= 5), the mass of
coarser particles inside the inner half of the region is under 1 % of its
dark matter at the end, and the plane's
gas density PDF fractions agree to 25 % where A has >= 100 cells above the
threshold, and the sink's mass in the region is within a factor 2 of A's
(when A has >= 20 stars there).
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys

import numpy as np

BASE = ["--quiet", "--set", "legacy_rt=0", "--set", "legacy_physics=0", "--set", "rt_backend=amrex",
        "--set", "hydro_scheme=unsplit", "--set", "hydro_backend=amrex", "--set", "amrex_hydro_max_grid_size=0",
        "--set", "pm_backend=amrex", "--set", "amrex_state=1", "--set", "amrex_max_grid_size=16",
        "--set", "deterministic_parallel=0", "--set", "tvir_min=1e30", "--set", "movie_dz=0",
        "--set", "pm_refine=1"]
NMIN = 32


def run(cmd, log):
    with open(log, "w") as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        print(open(log).read()[-3000:])
        sys.exit(f"failed: {' '.join(cmd)}")


def sets(*kv):
    out = []
    for x in kv:
        out += ["--set", x]
    return out


def keyvals(path):
    out = {}
    for line in open(path):
        if line.startswith("#") or "=" not in line:
            continue
        k, v = (x.strip() for x in line.split("=", 1))
        out[k] = v
    return out


def read_catalog(path):
    raw = open(path, "rb").read()
    n = int(np.frombuffer(raw[:8], "<i8")[0])
    rec = np.dtype([("x", "<f4", 3), ("v", "<f4", 3), ("N", "<i4"), ("M", "<f4"), ("R", "<f4"), ("T", "<f4"),
                    ("L", "<f4"), ("sfr", "<f4"), ("mstar", "<f4"), ("fgas", "<f4")])
    return np.frombuffer(raw[8:8 + 56 * n], rec)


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


def last_slice(run_dir):
    """Z: the gas levels' plane of the last step (rho, e, level), the finest level, the fine plane index"""
    d = sorted(x for x in glob.glob(os.path.join(run_dir, "step_*")) if os.path.exists(os.path.join(x, "zoom_gas_slice.bin")))[-1]
    kv, a = read_zoom_slice(d)
    a = a.astype(float)
    return d, (a[0], a[5], a[6]), int(kv["finest"]), int(kv["plane"])


def uniform_plane(run_dir, n, plane):
    """A: the same plane of the uniform run's last step (rho, e)"""
    d = sorted(x for x in glob.glob(os.path.join(run_dir, "step_*")) if os.path.exists(os.path.join(x, "u_gas.bin")))[-1]
    u = np.memmap(os.path.join(d, "u_gas.bin"), "<f4", "r", shape=(5, n, n, n), order="F")
    e = np.memmap(os.path.join(d, "e_gas.bin"), "<f4", "r", shape=(n, n, n), order="F")
    return d, (np.array(u[0][:, :, plane], dtype=float), np.array(e[:, :, plane], dtype=float))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    pos = ("work", "launch", "flags", "npflag", "np", "exe", "find_halos", "src")
    if len(sys.argv) < 9:
        ap.error("usage: zoom_t2_check.py " + " ".join(p.upper() for p in pos) + " [options]")
    ap.add_argument("--base", type=int, default=32)
    ap.add_argument("--fine", type=int, default=128)
    ap.add_argument("--box", type=float, default=10.0)
    ap.add_argument("--zend", type=float, default=5.0)
    ap.add_argument("--max-steps", type=int, default=400)
    ap.add_argument("--pad", type=int, default=4)
    ap.add_argument("--sf-overdensity", type=float, default=50.0, help="the sink's threshold (gas overdensity)")
    ap.add_argument("--keep", action="store_true", help="reuse existing runs")
    a = ap.parse_args(sys.argv[9:])
    for name, val in zip(pos, sys.argv[1:9]):
        setattr(a, name, val)
    flags = [f for f in a.flags.replace(";", " ").split() if f]
    if a.launch.endswith("srun") and not any("cpus-per-task" in f for f in flags):
        flags.append("--cpus-per-task=" + os.environ.get("OMP_NUM_THREADS", "1"))
    mpi = [a.launch] + flags + [a.npflag, a.np]
    work = a.work
    if os.path.isdir(work) and not a.keep:
        shutil.rmtree(work)
    os.makedirs(work, exist_ok=True)
    nb, nf = a.base, a.fine
    ratio = nf // nb
    if nf % nb or ratio & (ratio - 1):
        sys.exit("fine/base must be a power of 2")
    nlev = ratio.bit_length() - 1
    fails = []
    ics = os.path.join(a.src, "tools", "ics")
    smoke = open(os.path.join(a.src, "tests", "problems_full", "smoke", "params.txt")).read()
    q = nb // 4
    region = f"{q},{q},{q},{3 * q - 1},{3 * q - 1},{3 * q - 1}"
    pa, pz = os.path.join(work, "pA"), os.path.join(work, "pZ")
    if not (a.keep and os.path.isfile(os.path.join(pz, "params.txt"))):
        run([sys.executable, os.path.join(ics, "make_ics.py"), os.path.join(pa, "ics"), "--kind", "zeldovich",
             "--Ngas", str(nf), "--Ndm", str(nf), "--z-init", "100", "--box", str(a.box), "--seed", "7"],
            os.path.join(work, "icsA.log"))
        run([sys.executable, os.path.join(ics, "zoom_from_uniform.py"), os.path.join(pa, "ics"),
             os.path.join(pz, "ics"), "--base", str(nb), "--region", region, "--pad", str(a.pad)],
            os.path.join(work, "icsZ.log"))
        print(open(os.path.join(work, "icsZ.log")).read().strip())
        for p, n in ((pa, nf), (pz, nb)):
            txt = smoke
            for k, v in (("N", n), ("Ndm", n), ("box", f"{a.box:g}"), ("zdata1", f"{a.zend:g}"), ("legacy_rt", 0),
                         ("legacy_physics", 0)):
                txt = re.sub(rf"(?m)^{k} = .*$", f"{k} = {v}", txt)
            open(os.path.join(p, "params.txt"), "w").write(txt)
    sink = sets(f"sf_overdensity={a.sf_overdensity:g}", "sf_efficiency=0.1")
    common = sets(f"run_steps={a.max_steps}", "step_timers=1", "fields_every=0")
    runs = {"A": (pa, sets("amrex_max_level=0")),
            "Z": (pz, sets("fields_levels_axis=z", f"fields_levels_index={nb // 2}",
                           f"amrex_max_level={nlev}", "pm_level_solve=1", "pm_level_subcycle=1", "zoom_levels=1",
                           "amrex_fine_max_grid_size=32"))}
    for name, (p, extra) in runs.items():
        o = os.path.join(work, name)
        if a.keep and glob.glob(os.path.join(o, "DM", "xv_dm*")):
            continue
        run(mpi + [a.exe, p, o] + BASE + sink + common + extra, os.path.join(work, name + ".log"))

    # particles: Z's finest class is A's particles of the region's lattice cells
    lo, hi = q * ratio, 3 * q * ratio
    fa = sorted(glob.glob(os.path.join(work, "A", "DM", "xv_dm*")))[-1]
    fz = sorted(glob.glob(os.path.join(work, "Z", "DM", "xv_dm*")))[-1]
    xa = np.fromfile(fa, "<f4")[: 6 * nf ** 3].reshape(-1, 6).astype(float) * 1.0
    L = {}
    cur = None
    for line in open(os.path.join(pz, "ics", "ics_levels.txt")):
        line = line.strip()
        if line.startswith("[level"):
            cur = int(line.split()[1].rstrip("]"))
            L[cur] = {}
        elif cur is not None and "=" in line:
            k, v = (x.strip() for x in line.split("=", 1))
            L[cur][k] = v
    ivec = lambda s: np.array([int(x) for x in s.split()])  # noqa: E731
    counts = [nb ** 3 - int((ivec(L[1]["size"]) // 2).prod())] + [int(L[lv]["npart"]) for lv in range(1, nlev + 1)]
    ntot = sum(counts)
    xz_all = np.fromfile(fz, "<f4")
    if xz_all.size < 6 * ntot:
        sys.exit(f"Z's snapshot holds {xz_all.size // 6} particles, the classes {ntot}")
    xz = xz_all[6 * (ntot - counts[-1]): 6 * ntot].reshape(-1, 6).astype(float) * ratio  # fine cells
    m = hi - lo
    ii, jj, kk = np.meshgrid(np.arange(lo, hi), np.arange(lo, hi), np.arange(lo, hi), indexing="ij")
    idx = (ii + nf * (jj + nf * kk)).ravel(order="F")
    xa_r = xa[idx]
    d = xz[:, :3] - xa_r[:, :3]
    d -= nf * np.round(d / nf)
    dist = np.sqrt((d ** 2).sum(axis=1))
    half = m / 2
    rc = np.abs(xa_r[:, :3] - (lo + half)).max(axis=1)
    inner = rc < 0.75 * half
    inreg = rc < half
    rms_all, rms_in = float(np.sqrt((dist ** 2).mean())), float(np.sqrt((dist[inner] ** 2).mean()))
    print(f"particles: {len(xz)} of the finest class ({counts} per class); Z vs A: rms {rms_all:.3e}, in the inner half "
          f"of the region ({inner.sum()}) {rms_in:.3e}, max {dist.max():.3e} fine cells")
    shells = [(0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1), (1, 1.5)]
    print("   rms displacement by A's Chebyshev distance from the centre (half-widths): " +
          ", ".join(f"{s0:g}-{s1:g}: {np.sqrt((dist[(rc >= s0 * half) & (rc < s1 * half)] ** 2).mean()):.3f}"
                    for s0, s1 in shells if ((rc >= s0 * half) & (rc < s1 * half)).any()))
    if not rms_in < 0.3:
        fails.append(f"finest-class particles in the inner half: rms {rms_in:.3e} >= 0.3 fine cells")

    # contamination
    zsteps = sorted(glob.glob(os.path.join(work, "Z", "step_*", "zoom.txt")))
    z0, z1 = keyvals(zsteps[0]), keyvals(zsteps[-1])
    # the contaminating mass inside the finest class's box, in fine particle masses
    cont_mass = sum(int(z1[f"class {c}"].split()[2]) * 8.0 ** (nlev - c) for c in range(nlev))
    box_fine = int(z1[f"class {nlev}"].split()[2])
    cfrac = cont_mass / max(1.0, box_fine + cont_mass)
    print(f"contamination: first step: {z0['contamination']} coarse particles in level {z0['level']}, "
          f"{z0['contamination_box']} in the finest class's box, fine fraction {z0['fine_fraction']}; last step "
          f"({len(zsteps)} steps): {z1['contamination']} in the level, {z1['contamination_box']} in the box "
          f"({cfrac:.3e} of the box's dark matter mass), fine fraction {z1['fine_fraction']}; level "
          f"{z1['level']} has {z1['cells']} cells")
    # (the box is the bounding box of the displaced finest-class particles: its
    # outer planes hold particles of the next class from the first step on.
    # The criterion is on the region itself, from the snapshot.)
    xc = xz_all[: 6 * (ntot - counts[-1])].reshape(-1, 6)[:, :3].astype(float) * ratio
    wc = np.concatenate([np.full(counts[c], 8.0 ** (nlev - c)) for c in range(nlev)])
    rcz = np.abs(xz[:, :3] - (lo + half)).max(axis=1)
    rcc = np.abs(xc - (lo + half)).max(axis=1)
    cin = {}
    for name, f in (("the region", 1.0), ("its inner half", 0.75)):
        mc, mf = float(wc[rcc < f * half].sum()), float((rcz < f * half).sum())
        cin[name] = mc / max(1.0, mc + mf)
        print(f"   coarse-class particles in {name} at the end: {int((rcc < f * half).sum())}, "
              f"{cin[name]:.3e} of its dark matter mass")
    if int(z0["class 0"].split()[0]) != 0:
        fails.append("base-class particles inside the finest level at the first step")
    if not cin["its inner half"] < 0.01:
        fails.append(f"contaminating mass fraction in the inner half {cin['its inner half']:.3e} >= 0.01")

    # gas on the central plane
    dz, sz, finz, plane = last_slice(os.path.join(work, "Z"))
    nz = nb << finz
    if nz != nf:
        fails.append(f"Z's slice is not at the fine resolution (finest level {finz})")
    else:
        da, sa = uniform_plane(os.path.join(work, "A"), nf, plane)
        if os.path.basename(da) != os.path.basename(dz):
            print(f"note: the last steps differ: A {os.path.basename(da)}, Z {os.path.basename(dz)}")
        r = slice(lo, hi)
        ra, rz = sa[0][r, r], sz[0][r, r]
        # the specific thermal energy; velocities are in level-0 cells per time,
        # Z's base cell is fine/base of A's
        ta, tz = sa[1][r, r] / ra, sz[1][r, r] / rz * ratio ** 2
        tlog = float(np.sqrt((np.log10(tz / ta) ** 2).mean()))
        onfine = float((sz[2][r, r] == finz).mean())
        mean_b = sa[0].mean()
        rlog = float(np.sqrt((np.log10(rz / ra) ** 2).mean()))
        # the same comparison at 4-cell smoothing
        blk = lambda x: x.reshape(m // 4, 4, m // 4, 4).mean(axis=(1, 3))  # noqa: E731
        rlog4 = float(np.sqrt((np.log10(blk(rz) / blk(ra)) ** 2).mean()))
        ref4 = float(np.sqrt((np.log10(blk(ra) / mean_b) ** 2).mean()))
        fr = {n: [float((x > t * mean_b).mean()) for t in (2, 11, 101)] for n, x in (("A", ra), ("Z", rz))}
        print(f"gas, fine plane z = {plane} of the region ({onfine:.2f} on level {finz}): mass Z/A {rz.sum() / ra.sum():.4f}; rms "
              f"log10(rho_Z/rho_A) {rlog:.3f} per cell, {rlog4:.3f} in 4-cell blocks (A's rms log10 overdensity in "
              f"blocks {ref4:.3f}); mass-weighted specific thermal energy Z/A {(np.sum(rz * tz) / rz.sum()) / (np.sum(ra * ta) / ra.sum()):.4f}, rms log10 of "
              f"its ratio per cell {tlog:.3f}")
        for n in ("A", "Z"):
            print(f"   {n}: cells above overdensity 1 / 10 / 100: {fr[n][0]:.4f} / {fr[n][1]:.4f} / {fr[n][2]:.5f}; max "
                  f"{(ra if n == 'A' else rz).max() / mean_b:.1f}")
        for t, (x, y) in enumerate(zip(fr["A"], fr["Z"])):
            if x * m * m >= 100 and not abs(y / x - 1) < 0.25:
                fails.append(f"gas density PDF fraction {t}: Z {y:.4g} vs A {x:.4g}")

    # halos
    zred = float(re.search(r"z=(\d+\.\d+)", os.path.basename(fa)).group(1))
    cats = {}
    mfine = None  # the fine particle's mass (Msun), from A's catalogue
    for name, f, extra in (("A", fa, ["--ngas", str(nf)]), ("Z", fz, ["--zoom", os.path.join(pz, "ics")])):
        if name == "Z":
            # (by default a zoom's catalogue keeps the base run's floor, NMIN base
            # particle masses; here the floor of A's: NMIN fine particle masses)
            extra = extra + ["--min-mass", repr(0.999 * NMIN * mfine)]
        out = os.path.join(work, f"halos_{name}.bin")
        if name == "Z" and xz_all.size > 6 * ntot:  # (the snapshot's particles only)
            xz_all[: 6 * ntot].tofile(os.path.join(work, "xv_Z.bin"))
            f = os.path.join(work, "xv_Z.bin")
        run([a.find_halos, f, str(zred), out, "--b", "0.2", "--nmin", str(NMIN), "--box", str(a.box)] + extra,
            os.path.join(work, f"halos_{name}.log"))
        c = read_catalog(out)
        if name == "A":
            if not len(c):
                sys.exit("A has no halo")
            mfine = float(np.median(c["M"] / c["N"]))
        x = c["x"] / a.box * nf
        keep = np.all((x >= lo) & (x < hi), axis=1)
        cats[name] = (x[keep], c["M"][keep].astype(float), c["N"][keep])
        print(f"{name}: {len(c)} halos, {keep.sum()} with centres in the region")
    xa_h, ma_h, na_h = cats["A"]
    xz_h, mz_h, _ = cats["Z"]
    big = na_h >= 4 * NMIN
    npos = nmass = 0
    ratios = []
    for i in np.nonzero(big)[0]:
        dd = xz_h - xa_h[i]
        dd -= nf * np.round(dd / nf)
        r2 = np.sqrt((dd ** 2).sum(axis=1))
        j = int(np.argmin(r2)) if len(r2) else -1
        if j >= 0 and r2[j] < 2.0:
            npos += 1
            ratios.append(mz_h[j] / ma_h[i])
            if abs(np.log10(ratios[-1])) < np.log10(1.4):
                nmass += 1
    nbig = max(1, int(big.sum()))
    print(f"halos with >= {4 * NMIN} particles in the region at z = {zred}: {npos} of {big.sum()} of A's have a Z halo within "
          f"2 fine cells, {nmass} within 40 % in mass; mass ratios Z/A " + " ".join(f"{x:.2f}" for x in ratios))
    if big.sum() >= 5:
        if not npos / nbig >= 0.9:
            fails.append(f"halos matched {npos / nbig:.3f} < 0.9")
        if not nmass / nbig >= 0.75:
            fails.append(f"halos within 40 % in mass {nmass / nbig:.3f} < 0.75")

    # stars of the sink: those in the region, masses in A's cells (mean matter
    # density x fine cell volume)
    star = np.dtype([("id", "<i8"), ("x", "<f4", 3), ("v", "<f4", 3), ("mass", "<f4"), ("a", "<f4")])
    sm = {}
    for name, sc, mc in (("A", 1.0, 1.0), ("Z", float(ratio), float(ratio) ** 3)):
        fs = sorted(glob.glob(os.path.join(work, name, "DM", "stars*")))
        st = np.fromfile(fs[-1], star, offset=8) if fs else np.zeros(0, star)
        xs = st["x"].astype(float) * sc
        inr = np.all((xs >= lo) & (xs < hi), axis=1) if len(st) else np.zeros(0, bool)
        sm[name] = (int(inr.sum()), float(st["mass"][inr].sum() * mc), len(st), float(st["mass"].sum() * mc))
        print(f"{name} sink: {sm[name][0]} stars in the region, mass {sm[name][1]:.4g} fine cells of mean matter density "
              f"(whole box: {sm[name][2]}, {sm[name][3]:.4g})")
    if sm["A"][0] >= 20 and not 0.5 < sm["Z"][1] / sm["A"][1] < 2.0:
        fails.append(f"the sink's mass in the region: Z {sm['Z'][1]:.4g} vs A {sm['A'][1]:.4g}")
    if fails:
        print("FAIL:\n  " + "\n  ".join(fails))
        sys.exit(1)
    print("PASS")


if __name__ == "__main__":
    main()
