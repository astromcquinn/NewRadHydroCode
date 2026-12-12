#!/usr/bin/env python3
"""A zoom set of initial conditions made by coarsening uniform fine ones
(docs/zoom_turbulence.md section 4.2 and section 5, the T2 rung): the
restriction a zoom generator applies, without the generator. For tests: the
zoom run then starts from exactly the uniform fine run's field inside its
finest region and from its block averages outside, so the two can be
compared cell by cell and particle by particle.

Input: a directory FINE written by tools/ics/make_ics.py with Ngas = Ndm =
NF (xv_dm.init: NF^3 particles in lattice order; u_gas.init: NF^3 cells).

Output, in OUTDIR, the files tools/ics/music_convert.py writes for a zoom
(tools/ics/music/README.md), read by zoom_levels = 1:

  xv_dm.init, u_gas.init   the base level, N^3 (N = NF / 2^(levels - 1)):
                           every base particle is the mean of the NF/N cubed
                           fine particles of its lattice cell (position and
                           velocity), every base gas cell the block mean of
                           the density and the momentum, the kinetic energy
                           that of the mean momentum;
  xv_dm.L<l>               class l: the level-l lattice cells of the level's
                           grid not covered by level l + 1, each the mean of
                           its fine particles (the fine particles themselves
                           on the finest level), in the grid's order, the
                           covered cells skipped; base units;
  u_gas.init.L<l>          the level's whole grid, block means; velocities in
                           base-cell units;
  ics_levels.txt           the grids, counts and class masses;
  ics_info.txt             FINE's, with N, Ngas, Ndm replaced.

The finest level's grid is the region (base cells, inclusive) refined; each
coarser level's grid is the next finer one halved, grown by PAD of its own
cells per side and rounded outward to even cells (MUSIC's rule). The grids
must not cross the periodic boundary.

Usage:
  zoom_from_uniform.py FINE OUTDIR --base 32 --region 8,8,8,23,23,23 [--pad 4]
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pmcosmo as pc  # noqa: E402


def block_mean(a, f):
    """Mean over f^3 blocks of the last three axes."""
    if f == 1:
        return a
    s = a.shape
    n = [x // f for x in s[-3:]]
    return a.reshape(s[:-3] + (n[0], f, n[1], f, n[2], f)).mean(axis=(-5, -3, -1))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fine")
    ap.add_argument("out")
    ap.add_argument("--base", type=int, required=True, help="the base grid N")
    ap.add_argument("--region", required=True, help="i0,j0,k0,i1,j1,k1: the finest level's region, base cells, inclusive")
    ap.add_argument("--pad", type=int, default=4, help="cells of each intermediate level around the next finer one")
    ap.add_argument("--fb", type=float, default=None, help="Omega_b/Omega_m (default: the original cosmology's)")
    a = ap.parse_args(argv)
    N = a.base
    xv = np.fromfile(os.path.join(a.fine, "xv_dm.init"), "<f4")
    nf = int(round((xv.size // 6) ** (1 / 3)))
    if 6 * nf ** 3 != xv.size or nf % N or (nf // N) & (nf // N - 1):
        sys.exit("FINE's xv_dm.init is not NF^3 particles with NF = N 2^L")
    ratio = nf // N
    L = ratio.bit_length() - 1                         # the finest level
    u = np.fromfile(os.path.join(a.fine, "u_gas.init"), "<f4")
    if u.size != 5 * nf ** 3:
        sys.exit("FINE's u_gas.init is not 5 NF^3 floats (Ngas must equal Ndm)")
    fb = pc.FB if a.fb is None else a.fb
    # (component, i, j, k), float64; positions unwrapped around each
    # particle's lattice point q = (i + 1/2) fine cells, so that block means
    # are means of the displacements
    xv = xv.reshape(6, nf, nf, nf, order="F").astype(np.float64)
    q = np.arange(nf) + 0.5
    for c, sh in enumerate(((nf, 1, 1), (1, nf, 1), (1, 1, nf))):
        d = xv[c] - q.reshape(sh)
        xv[c] = q.reshape(sh) + (d - nf * np.round(d / nf))
    u = u.reshape(5, nf, nf, nf, order="F").astype(np.float64)

    r = [int(x) for x in a.region.split(",")]
    lo = np.array(r[:3]) << L
    hi = (np.array(r[3:]) + 1) << L                    # exclusive, level-L cells
    grids = {L: (lo, hi)}
    for lv in range(L - 1, 0, -1):
        flo, fhi = grids[lv + 1]
        glo = ((flo // 2 - a.pad) // 2) * 2
        ghi = -((-(fhi // 2 + a.pad)) // 2) * 2
        grids[lv] = (glo, ghi)
    for lv, (glo, ghi) in grids.items():
        if np.any(glo < 0) or np.any(ghi > (N << lv)):
            sys.exit(f"level {lv}'s grid {glo}..{ghi} crosses the box boundary; move the region or reduce --pad")
    os.makedirs(a.out, exist_ok=True)

    def particles(lv):
        """The level-lv lattice: means of the fine particles, base units"""
        f = 1 << (L - lv)
        return block_mean(xv, f) / ratio

    def gas(lv):
        f = 1 << (L - lv)
        g = block_mean(u, f)
        g[1:4] /= ratio                                # momenta: fine cells -> base cells per time
        g[4] = 0.5 * (g[1] ** 2 + g[2] ** 2 + g[3] ** 2) / g[0]
        return g

    def wr(name, arr):
        np.asarray(arr, dtype="<f4").ravel(order="F").tofile(os.path.join(a.out, name))

    info = []
    for lv in range(L + 1):
        p, g = particles(lv), gas(lv)
        nl = N << lv
        if lv == 0:
            glo, ghi = np.zeros(3, dtype=int), np.full(3, N)
        else:
            glo, ghi = grids[lv]
        sl = tuple(slice(glo[c], ghi[c]) for c in range(3))
        p, g = p[(slice(None),) + sl], g[(slice(None),) + sl]
        size = ghi - glo
        nxt = None
        keep = np.ones(tuple(size), dtype=bool)
        if lv < L:
            flo, fhi = grids[lv + 1]
            nxt = (flo // 2 - glo, (fhi - flo) // 2)
            if lv > 0:
                keep[tuple(slice(nxt[0][c], nxt[0][c] + nxt[1][c]) for c in range(3))] = False
        pos = np.mod(p[:3], N)
        out = np.concatenate([pos, p[3:]]).reshape(6, -1, order="F")
        if lv > 0:
            out = out[:, keep.ravel(order="F")]
        wr("xv_dm.init" if lv == 0 else f"xv_dm.L{lv}", out)
        wr("u_gas.init" if lv == 0 else f"u_gas.init.L{lv}", g)
        info.append(dict(level=lv, offset=glo, size=size, next=nxt, npart=out.shape[1],
                         mass=(1 - fb) * 8.0 ** (-lv)))
        del p, g, nl

    with open(os.path.join(a.out, "ics_levels.txt"), "w") as f:
        f.write("# written by tools/ics/zoom_from_uniform.py (the format of tools/ics/music_convert.py)\n")
        f.write(f"levels = {L + 1}\nN = {N}\n")
        box = None
        fi = os.path.join(a.fine, "ics_info.txt")
        if os.path.exists(fi):
            for line in open(fi):
                if line.split("=")[0].strip() == "box":
                    box = float(line.split("=")[1])
        f.write(f"box = {box if box is not None else 0.0!r}\n")
        for d in info:
            lv = d["level"]
            f.write(f"\n[level {lv}]\n")
            f.write("offset = " + " ".join(map(str, d["offset"])) + "\n")
            f.write("size = " + " ".join(map(str, d["size"])) + "\n")
            if d["next"] is not None:
                f.write("next_offset = " + " ".join(map(str, d["next"][0])) + "\n")
                f.write("next_size = " + " ".join(map(str, d["next"][1])) + "\n")
            f.write(f"gas_file = {'u_gas.init' if lv == 0 else f'u_gas.init.L{lv}'}\n")
            f.write(f"dm_file = {'xv_dm.init' if lv == 0 else f'xv_dm.L{lv}'}\n")
            f.write(f"npart = {d['npart']}\nmass = {d['mass']!r}\n")
    fi = os.path.join(a.fine, "ics_info.txt")
    if os.path.exists(fi):
        with open(os.path.join(a.out, "ics_info.txt"), "w") as f:
            for line in open(fi):
                k = line.split("=")[0].strip()
                f.write(f"{k} = {N}\n" if k in ("N", "Ngas", "Ndm") else line)
            f.write(f"# coarsened by tools/ics/zoom_from_uniform.py from NF = {nf}: region {a.region}, pad {a.pad}\n")
    print(f"wrote {a.out}: base {N}^3, levels 1..{L}: " +
          ", ".join(f"{lv}: {tuple(int(x) for x in grids[lv][1] - grids[lv][0])} at {tuple(int(x) for x in grids[lv][0])}"
                    for lv in range(1, L + 1)) + "; particles " + " ".join(str(d["npart"]) for d in info))


if __name__ == "__main__":
    main()
