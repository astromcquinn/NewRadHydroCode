#!/usr/bin/env python3
"""Grid-aligned structure in the output of tools/analysis/moment_transfer.cpp
(docs/rt_moments.md section 10.5).

Two measurements on PREFIX.L and PREFIX.N (float32, N^3):

  shells   one source (nsrc = 1; a single cell or, with the driver's sigma,
           a Gaussian around one cell): N over the exact field, the source
           convolved with sum_images exp(-r/lambda) / (4 pi r^2) at the cell
           centres, both normalised to the same total, on shells around the
           source's brightest cell: the mean, the rms over the shell, and
           the means within 10 degrees of a grid axis, near a face diagonal
           and near a body diagonal. An isotropic source has rms 0 and 1 in
           every column.

  aniso    any source field: T(k) = (P_N / P_L)^(1/2) of the modes with one
           wavevector component zero over that of the modes with all three
           nonzero. A beam along a grid axis puts its power in the first
           set. The exact transfer function is isotropic (ratio 1).

  slices   one source: a figure of N / exact in the grid plane through the
           source, one panel per run (docs/rt_moments.md section 10.7).

  moment_point_source.py shells N lambda PREFIX [PREFIX ...]
  moment_point_source.py aniso  N lambda PREFIX [PREFIX ...]
  moment_point_source.py slices N lambda OUT.png NCOLS PREFIX:title [PREFIX:title ...]
"""
import sys

import numpy as np


def load(prefix, n):
    lum = np.fromfile(prefix + ".L", dtype=np.float32).astype(float).reshape(n, n, n)
    num = np.fromfile(prefix + ".N", dtype=np.float32).astype(float).reshape(n, n, n)
    return lum, num


def exact_field(lum, lam):
    """The source's brightest cell c, the offsets (x, y, z) from it and the exact field."""
    n = lum.shape[0]
    c = np.unravel_index(lum.argmax(), lum.shape)
    d = [((np.arange(n) - ci + n // 2) % n) - n // 2 for ci in c]
    x, y, z = np.meshgrid(d[0], d[1], d[2], indexing="ij")
    exact = np.zeros((n, n, n))
    for ix in (-1, 0, 1):
        for iy in (-1, 0, 1):
            for iz in (-1, 0, 1):
                r = np.sqrt((x + ix * n) ** 2 + (y + iy * n) ** 2 + (z + iz * n) ** 2)
                r[r == 0] = 0.5
                exact += np.exp(-r / lam) / (4 * np.pi * r**2)
    if np.count_nonzero(lum) != 1:
        # an extended source: the kernel (centred on c) convolved with the source (periodic)
        ax = (0, 1, 2)
        exact = np.fft.irfftn(np.fft.rfftn(np.roll(exact, [-ci for ci in c], axis=ax), axes=ax)
                              * np.fft.rfftn(lum, axes=ax), s=lum.shape, axes=ax)
    return c, (x, y, z), exact


def shells(n, lam, prefixes):
    for p in prefixes:
        lum, num = load(p, n)
        c, (x, y, z), exact = exact_field(lum, lam)
        r0 = np.sqrt(x * x + y * y + z * z)
        mu = np.sort(np.abs(np.stack([x, y, z])) / np.where(r0 > 0, r0, 1), axis=0)
        q = num / num.sum() * exact.sum() / exact
        print(f"\n{p}: N / exact")
        print("  shell (cells)  mean  rms/mean   axis  face diag  body diag    min    max")
        for a in (4, 6, 8, 12, 16, 24, 32, 48):
            if a + 0.5 >= n / 2:
                break
            m = (r0 >= a - 0.5) & (r0 < a + 0.5)
            qq, mm = q[m], mu[:, m]
            sel = (mm[2] > 0.985,
                   (mm[0] < 0.15) & (np.abs(mm[1] - mm[2]) < 0.12),
                   (mm[2] - mm[0]) < 0.12)
            col = [f"{qq[s].mean():7.2f}" if s.any() else "      -" for s in sel]
            print(f"  {a - 0.5:5.1f}-{a + 0.5:5.1f} {qq.mean():6.2f} {qq.std() / qq.mean():8.2f} "
                  f"{col[0]}   {col[1]}    {col[2]} {qq.min():6.2f} {qq.max():6.2f}")


def aniso(n, lam, prefixes):
    k1 = 2 * np.pi * np.fft.fftfreq(n)
    kz, ky, kx = np.meshgrid(k1, k1, k1, indexing="ij")
    kk = np.sqrt(kx**2 + ky**2 + kz**2)
    nonzero = (kx != 0).astype(int) + (ky != 0) + (kz != 0)
    edges = np.array([0.14, 0.28, 0.56, 1.12, 2.24])
    kc = np.sqrt(edges[1:] * edges[:-1])
    print("T(one k component zero) / T(all three nonzero)")
    print(f"{'k dx':40s} " + " ".join(f"{k:5.2f}" for k in kc))
    print(f"{'k lambda':40s} " + " ".join(f"{k * lam:5.1f}" for k in kc))
    for p in prefixes:
        lum, num = load(p, n)
        pl = np.abs(np.fft.fftn(lum / lum.mean() - 1)) ** 2
        pn = np.abs(np.fft.fftn(num / num.mean() - 1)) ** 2

        def t(sel):
            return np.array([np.sqrt(pn[(kk >= a) & (kk < b) & sel].sum() / pl[(kk >= a) & (kk < b) & sel].sum())
                             for a, b in zip(edges[:-1], edges[1:])])

        print(f"{p:40s} " + " ".join(f"{v:5.2f}" for v in t(nonzero == 2) / t(nonzero == 3)))


def slices(n, lam, out, ncols, items):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm

    nrows = -(-len(items) // ncols)
    fig, axs = plt.subplots(nrows, ncols, figsize=(3.1 * ncols + 0.9, 3.25 * nrows + 0.5), squeeze=False)
    h = n // 2
    for ax, item in zip(axs.flat, items):
        p, _, title = item.partition(":")
        lum, num = load(p, n)
        c, _, exact = exact_field(lum, lam)
        q = num / num.sum() * exact.sum() / exact
        # the plane through the source, the source moved to the centre
        sl = np.roll(q[c[0]], (h - c[1], h - c[2]), axis=(0, 1))
        im = ax.imshow(sl, origin="lower", cmap="RdBu_r", norm=LogNorm(0.1, 10), extent=(-h, n - h, -h, n - h),
                       interpolation="nearest")
        ax.set_title(title.replace("\\n", "\n") or p, fontsize=10)
        t = 3 * n // 16
        ax.set_xticks([-2 * t, -t, 0, t, 2 * t])
        ax.set_yticks([-2 * t, -t, 0, t, 2 * t])
        ax.tick_params(labelsize=8)
    for ax in axs.flat[len(items):]:
        ax.axis("off")
    for ax in axs[-1]:
        ax.set_xlabel("cells from the source", fontsize=9)
    fig.subplots_adjust(left=0.05, right=0.9, bottom=0.08, top=0.9, wspace=0.18, hspace=0.32)
    cb = fig.colorbar(im, cax=fig.add_axes([0.925, 0.2, 0.014, 0.6]))
    cb.set_label("photon density over the exact field", fontsize=9)
    cb.set_ticks([0.1, 0.3, 1, 3, 10])
    cb.set_ticklabels(["0.1", "0.3", "1", "3", "10"])
    fig.savefig(out, dpi=150)
    print("wrote", out)


if __name__ == "__main__":
    if len(sys.argv) > 6 and sys.argv[1] == "slices":
        slices(int(sys.argv[2]), float(sys.argv[3]), sys.argv[4], int(sys.argv[5]), sys.argv[6:])
        sys.exit(0)
    if len(sys.argv) < 5 or sys.argv[1] not in ("shells", "aniso"):
        sys.exit(__doc__)
    (shells if sys.argv[1] == "shells" else aniso)(int(sys.argv[2]), float(sys.argv[3]), sys.argv[4:])
