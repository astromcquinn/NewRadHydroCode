#!/usr/bin/env python3
"""Grid-aligned structure of Gamma_HI in full runs: does a moment run collect
its radiation into beams along the grid axes (docs/rt_moments.md sections
10.5 and 10.6)?

  gamma_beams.py aniso  RUN:label [...] --outdir DIR [--zlist 9.1,7.3] [--field gammaHI_avg]
                        [--kmin 0.3] [--kmax 16] [--test M1_o2] [--base M1]
  gamma_beams.py stacks RUN:label [...] --outdir DIR [--zlist ...] [--ntop 100,1000]
  gamma_beams.py slices RUN:label [...] --out FILE.png --z Z [--nsrc 3] [--half 40]
  gamma_beams.py nsrc   RUN:label:IGM.json [...] --outdir DIR [--zlist ...]

RUN is a run directory (<problem>/run) with gamma_power.py's layout, whose
loaders are used; the first run is the reference (the rays). For each
reference snapshot (all between --zmin and --zmax, or the ones nearest to
--zlist) every other run's snapshot nearest in redshift is taken (--tol).

aniso   A(k) = the mean power of the modes with exactly one wavevector
        component zero over that of the modes with all three nonzero, in
        gamma_power.py's |k| bins, for delta = Gamma/<Gamma>_V - 1 and for
        x_HII/<x_HII>_V - 1. A beam along a grid axis is narrow across two
        axes and long along one, so its power is in the first set; an
        isotropic field has A = 1 up to the different mean |k| of the two
        sets within a bin and the scatter of the few modes at low k, which
        the reference's own A shows. Reported: A of every run, R = A/A_ref,
        and an error of R from the three coordinate planes taken one at a
        time (the standard deviation of the three R_p over sqrt(3)); the
        independent modes of each set; A_ref - 1 beside its Gaussian
        expectation (2/n_plane + 2/n_gen)^(1/2). Files gamma_aniso.txt and
        gamma_aniso.png. gamma_aniso_dir.txt: P(run)/P(reference) for all
        modes, the plane modes, and the modes with no zero component within
        6 degrees of a coordinate plane ("near") and more than 17 degrees
        from all three ("far"); a beam of finite length also puts power in
        the near set, so "far" is the power that is not beams. --test/--base: the labels of the second- and
        first-order runs, for the list of bins where R(test) - 1 exceeds
        0.05 and three times its error while R(base) - 1 does not.

stacks  Gamma around the brightest source cells (Luv.bin of the first run
        that has it), by direction: the cells within 10 degrees of a grid
        axis, of a face diagonal and of a body diagonal, in the shells
        0.8 r <= |d| < 1.25 r for r = 2, 4, 8, 16, 32 cells. For each run
        and class: the mean over the class's cells for each source, divided
        by the reference's in the same cells; the median over the sources
        and the ratio of the sums over the sources. File gamma_stacks.txt.

slices  log10 Gamma in the plane through each of the --nsrc brightest source
        cells (farther apart than the panel), the runs side by side.

nsrc    sources per mean free path volume: N_src lambda^3 / V and the
        luminosity-weighted effective number (sum L)^2 / sum L^2 lambda^3 / V,
        with lambda the 1/e mean free path from ionised starts of
        igm_stats.py (the json of each run) and the sources of Luv.bin.
        File gamma_nsrc.txt.
"""
import argparse
import json
import os
import sys

import numpy as np
import scipy.fft as sfft

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gamma_power as gp  # noqa: E402

COS10 = float(np.cos(np.radians(10.0)))
RADII = (2, 4, 8, 16, 32)
CLASSES = ("axis", "face diagonal", "body diagonal", "all")
COLORS = ["#000000", "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#8b5cf6"]


def parse_runs(runs, extra=False):
    specs, labels, more = [], [], []
    for r in runs:
        t = r.split(":")
        specs.append(t[0])
        labels.append(t[1] if len(t) > 1 and t[1] else os.path.basename(os.path.dirname(t[0].rstrip("/"))))
        more.append(t[2] if len(t) > 2 else None)
    return (specs, labels, more) if extra else (specs, labels)


def match(specs, a):
    """[(z_ref, [step dir or None per run])] as gamma_power.py picks them."""
    snaps = [gp.snapshots(s, a.zmin, a.zmax) for s in specs]
    if not snaps[0]:
        sys.exit("no snapshots in the reference for %g <= z <= %g" % (a.zmin, a.zmax))
    zref = sorted(snaps[0], reverse=True)
    if a.zlist:
        zref = sorted({min(zref, key=lambda z: abs(z - float(t))) for t in a.zlist.split(",")}, reverse=True)
    out = []
    for z0 in zref:
        pick = []
        for sn in snaps:
            zn = min(sn, key=lambda z: abs(z - z0)) if sn else None
            pick.append(sn[zn] if zn is not None and abs(zn - z0) <= a.tol else None)
        out.append((z0, pick))
    return out


def xhii(d):
    x = 1 - np.fromfile(os.path.join(d, "fHI.bin"), dtype=np.float32)
    N = round(x.size ** (1 / 3))
    return x.reshape(N, N, N)


class ModeSets:
    """The |k| bins of gamma_power.Binner split by the number of zero wavevector components."""

    def __init__(self, N, box, nbins):
        self.b = b = gp.Binner(N, box, nbins)
        n = np.fft.fftfreq(N, 1.0 / N)
        nz = np.arange(N // 2 + 1)
        zx = np.broadcast_to((n == 0)[:, None, None], (N, N, N // 2 + 1)).ravel()
        zy = np.broadcast_to((n == 0)[None, :, None], (N, N, N // 2 + 1)).ravel()
        zz = np.broadcast_to((nz == 0)[None, None, :], (N, N, N // 2 + 1)).ravel()
        ok = b.ok
        # "plane p": the component along p is zero, the other two are not
        self.sel = {"gen": ok & ~zx & ~zy & ~zz, "px": ok & zx & ~zy & ~zz, "py": ok & ~zx & zy & ~zz,
                    "pz": ok & ~zx & ~zy & zz}
        self.sel["plane"] = self.sel["px"] | self.sel["py"] | self.sel["pz"]
        # by direction among the modes with no zero component: "near" within 6 degrees of a
        # coordinate plane (min |k_i| < 0.1 |k|), "far" more than 17 degrees from all three (>= 0.3 |k|)
        kk = self._kmag(N, 2 * np.pi)
        mn = np.minimum(np.minimum(np.broadcast_to(np.abs(n)[:, None, None], (N, N, N // 2 + 1)),
                                   np.broadcast_to(np.abs(n)[None, :, None], (N, N, N // 2 + 1))),
                        np.broadcast_to(nz[None, None, :], (N, N, N // 2 + 1))).ravel()
        self.sel["near"] = self.sel["gen"] & (mn < 0.1 * kk)
        self.sel["far"] = self.sel["gen"] & (mn >= 0.3 * kk)
        self.sel["all"] = ok
        del kk, mn
        self.cnt = {k: np.bincount(b.idx[s], weights=b.w[s], minlength=b.nb) for k, s in self.sel.items()}
        self.kmean = {k: np.bincount(b.idx[s], weights=(b.w * self._kmag(N, box))[s], minlength=b.nb)
                      / np.maximum(self.cnt[k], 1) for k, s in self.sel.items() if k in ("gen", "plane")}

    @staticmethod
    def _kmag(N, box):
        n = np.fft.fftfreq(N, 1.0 / N)
        nz = np.arange(N // 2 + 1)
        return np.sqrt(n[:, None, None] ** 2 + n[None, :, None] ** 2 + nz[None, None, :] ** 2).ravel() * 2 * np.pi / box

    def power(self, f):
        p = (f.real.astype(np.float64) ** 2 + f.imag.astype(np.float64) ** 2).ravel()
        b = self.b
        with np.errstate(invalid="ignore", divide="ignore"):
            return {k: np.bincount(b.idx[s], weights=(b.w * p)[s], minlength=b.nb) / self.cnt[k] * b.norm
                    for k, s in self.sel.items()}


def aniso_of(P):
    with np.errstate(invalid="ignore", divide="ignore"):
        return P["plane"] / P["gen"], np.array([P[p] / P["gen"] for p in ("px", "py", "pz")])


def do_aniso(a):
    specs, labels = parse_runs(a.runs)
    gp.FIELD = a.field
    box = a.box or gp.box_of(specs[0])
    if not box:
        sys.exit("box unknown: use --box")
    os.makedirs(a.outdir, exist_ok=True)
    sets = match(specs, a)
    ms = None
    rep = ["# gamma_beams.py aniso: A(k) = <P>(exactly one wavevector component zero) / <P>(all three nonzero); "
           "R = A / A(%s); err = std of the three single-plane R over sqrt(3); box %g Mpc/h; field %s" % (labels[0], box, a.field)]
    res = []  # (z0, field, k, {label: (A, A3, R, err)}, xV per run)
    pdir = {}  # (z0, field) -> {label: {class: P(k)}}
    verdict = []
    for z0, pick in sets:
        if pick[0] is None:
            continue
        per = {"Gamma": {}, "xHII": {}}
        info = []
        for lab, d in zip(labels, pick):
            if d is None:
                continue
            g = gp.load_gamma(d)
            x = xhii(d)
            if ms is None or ms.b.N != g.shape[0]:
                ms = ModeSets(g.shape[0], box, a.nbins)
            info.append("#   %-10s z = %.4f  x_HII,V = %.4f  %s" % (lab, gp.read_z(d), x.mean(dtype=np.float64), d))
            for name, fld in (("Gamma", g), ("xHII", x)):
                m = fld.mean(dtype=np.float64)
                f = sfft.rfftn((fld / np.float32(m) - np.float32(1)).astype(np.float32), workers=a.workers)
                Pd = ms.power(f)
                per[name][lab] = aniso_of(Pd)
                pdir.setdefault((z0, name), {})[lab] = {c: Pd[c] for c in ("all", "plane", "near", "far")}
                del f
            del g, x
        k = ms.b.k
        use = (k >= a.kmin * 0.85) & (k <= a.kmax * 1.15) & (ms.cnt["plane"] > 0) & (ms.cnt["gen"] > 0)
        for name in ("Gamma", "xHII"):
            A0, A03 = per[name][labels[0]]
            gauss = np.sqrt(2.0 / np.maximum(ms.cnt["plane"] / 2, 1) + 2.0 / np.maximum(ms.cnt["gen"] / 2, 1))
            rep.append("\n# z_ref = %.4f  field %s" % (z0, name))
            rep += info
            runs = [l for l in labels if l in per[name]]
            rep.append("# n_plane, n_gen: independent modes of the two sets (half the full-grid counts); "
                       "gauss = (2/n_plane + 2/n_gen)^(1/2); Ax Ay Az: the reference's A with the plane normal to x, y, z alone")
            rep.append("# %8s %8s %9s %8s %7s %7s  %-20s" % ("k", "n_plane", "n_gen", "A_" + labels[0][:6], "A-1", "gauss", "Ax Ay Az")
                       + "".join("  %7s %7s %6s" % ("A_" + l[:5], "R_" + l[:5], "err") for l in runs[1:]))
            out = {}
            for l in runs:
                A, A3 = per[name][l]
                with np.errstate(invalid="ignore", divide="ignore"):
                    R = A / A0
                    err = np.std(A3 / A03, axis=0, ddof=1) / np.sqrt(3.0)
                out[l] = (A, A3, R, err)
            for i in np.flatnonzero(use):
                s = "  %8.4f %8d %9d %8.4f %+7.4f %7.4f  %6.3f %6.3f %6.3f" % (
                    k[i], ms.cnt["plane"][i] / 2, ms.cnt["gen"][i] / 2, A0[i], A0[i] - 1, gauss[i], *A03[:, i])
                for l in runs[1:]:
                    s += "  %7.4f %7.4f %6.4f" % (out[l][0][i], out[l][2][i], out[l][3][i])
                rep.append(s)
            res.append((z0, name, k[use], {l: tuple(v[..., use] for v in out[l]) for l in runs}))
            if a.test in out and a.base in out:
                Rt, et, Rb, eb = out[a.test][2][use], out[a.test][3][use], out[a.base][2][use], out[a.base][3][use]
                hit_t = (Rt - 1 > 0.05) & (Rt - 1 > 3 * et)
                hit_b = (Rb - 1 > 0.05) & (Rb - 1 > 3 * eb)
                kk = k[use]
                verdict.append("z_ref = %.4f %-5s: %d of %d bins with R(%s) - 1 > 0.05 and > 3 err while R(%s) is not: k = %s"
                               % (z0, name, int((hit_t & ~hit_b).sum()), len(kk), a.test, a.base,
                                  " ".join("%.2f (%.3f +- %.3f; %s %.3f)" % (kk[i], Rt[i], et[i], a.base, Rb[i])
                                           for i in np.flatnonzero(hit_t & ~hit_b)) or "none")
                               + "; bins where both do: %d; max R(%s) = %.3f at k = %.2f"
                               % (int((hit_t & hit_b).sum()), a.test, np.nanmax(Rt), kk[np.nanargmax(Rt)]))
    if verdict:
        rep.append("\n# criterion (per bin, k = %g-%g h/Mpc):" % (a.kmin, a.kmax))
        rep += ["#   " + v for v in verdict]
    path = os.path.join(a.outdir, "gamma_aniso.txt")
    with open(path, "w") as fp:
        fp.write("\n".join(rep) + "\n")
    print("\n".join(verdict))
    print("wrote", path)

    # the power of each run over the reference's by the direction of the wavevector
    cls = ("all", "plane", "near", "far")
    rep = ["# gamma_beams.py aniso: P(run)/P(%s) in gamma_power.py's |k| bins by the direction of the wavevector. all: every mode; "
           "plane: exactly one component zero; near: no component zero and min|k_i| < 0.1|k| (within 6 degrees of a coordinate "
           "plane); far: min|k_i| >= 0.3|k| (more than 17 degrees from all three planes). n_*: modes of the full grid's half."
           % labels[0]]
    k = ms.b.k
    use = (k >= a.kmin * 0.85) & (k <= a.kmax * 1.15) & (ms.cnt["far"] > 0) & (ms.cnt["plane"] > 0)
    for (z0, name), d in pdir.items():
        runs = [l for l in labels if l in d]
        rep.append("\n# z_ref = %.4f  field %s" % (z0, name))
        rep.append("# %8s %8s %8s %8s" % ("k", "n_plane", "n_near", "n_far")
                   + "".join("  " + " ".join("%7s" % (c[:3] + "_" + l[:3] + l[-1:]) for c in cls) for l in runs[1:]))
        for i in np.flatnonzero(use):
            s = "  %8.4f %8d %8d %8d" % (k[i], ms.cnt["plane"][i] / 2, ms.cnt["near"][i] / 2, ms.cnt["far"][i] / 2)
            for l in runs[1:]:
                with np.errstate(invalid="ignore", divide="ignore"):
                    s += "  " + " ".join("%7.3f" % (d[l][c][i] / d[labels[0]][c][i]) for c in cls)
            rep.append(s)
    path = os.path.join(a.outdir, "gamma_aniso_dir.txt")
    with open(path, "w") as fp:
        fp.write("\n".join(rep) + "\n")
    print("wrote", path)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    zs = sorted({r[0] for r in res}, reverse=True)
    fig, ax = plt.subplots(2, len(zs), figsize=(3.3 * len(zs) + 0.8, 6.4), squeeze=False, sharex=True, sharey="row")
    for z0, name, k, out in res:
        c, r_ = zs.index(z0), 0 if name == "Gamma" else 1
        for j, l in enumerate(labels):
            if l not in out:
                continue
            col = COLORS[j % len(COLORS)]
            if j == 0:
                ax[r_, c].semilogx(k, out[l][0], "-", color=col, lw=1.2, label="A(%s)" % l)
            else:
                ax[r_, c].errorbar(k * (1 + 0.02 * (j - 2)), out[l][2], yerr=out[l][3], color=col, lw=1.6, capsize=2,
                                   label="A(%s)/A(%s)" % (l, labels[0]))
        ax[r_, c].axhline(1, color="0.6", lw=1)
        ax[r_, c].set_xscale("log")
        ax[r_, c].spines[["top", "right"]].set_visible(False)
        if r_ == 0:
            ax[0, c].set_title("z = %.2f" % z0, fontsize=10)
        else:
            ax[1, c].set_xlabel(r"$k$ [$h$ Mpc$^{-1}$]")
    ax[0, 0].set_ylabel(r"$\delta_\Gamma$: plane modes / general modes")
    ax[1, 0].set_ylabel(r"$x_{\rm HII}$: plane modes / general modes")
    ax[0, 0].set_ylim(0.7, 2.2)
    ax[1, 0].set_ylim(0.7, 1.6)
    ax[0, 0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(a.outdir, "gamma_aniso.png"), dpi=130)
    print("wrote", os.path.join(a.outdir, "gamma_aniso.png"))


def offsets(r, rng):
    """{class: (M, 3) integer offsets} in the shell 0.8 r <= |d| < 1.25 r."""
    h = int(np.ceil(1.25 * r))
    g = np.arange(-h, h + 1)
    d = np.stack(np.meshgrid(g, g, g, indexing="ij"), axis=-1).reshape(-1, 3)
    rr = np.sqrt((d.astype(np.float64) ** 2).sum(axis=1))
    m = (rr >= 0.8 * r) & (rr < 1.25 * r)
    d, rr = d[m], rr[m]
    s = np.sort(np.abs(d), axis=1) / rr[:, None]  # ascending |components| of the unit vector
    out = {"axis": d[s[:, 2] >= COS10],
           "face diagonal": d[(s[:, 1] + s[:, 2]) / np.sqrt(2.0) >= COS10],
           "body diagonal": d[s.sum(axis=1) / np.sqrt(3.0) >= COS10]}
    out["all"] = d if len(d) <= 20000 else d[rng.choice(len(d), 20000, replace=False)]
    return out


def do_stacks(a):
    specs, labels = parse_runs(a.runs)
    gp.FIELD = a.field
    os.makedirs(a.outdir, exist_ok=True)
    ntops = [int(t) for t in a.ntop.split(",")]
    rep = ["# gamma_beams.py stacks: Gamma (%s) around the brightest source cells, by direction (within 10 deg of a grid axis, "
           "a face diagonal, a body diagonal; 'all': every direction, at most 20000 cells), shells 0.8 r <= |d| < 1.25 r; "
           "per run: the median over the sources of (mean over the class's cells) / (the same of %s) [the ratio of the sums "
           "over the sources]" % (a.field, labels[0])]
    for z0, pick in match(specs, a):
        if pick[0] is None:
            continue
        dl = next((d for d in pick if d and os.path.exists(os.path.join(d, "Luv.bin"))), None)
        if dl is None:
            sys.exit("no Luv.bin at z = %.3f" % z0)
        L = np.fromfile(os.path.join(dl, "Luv.bin"), dtype=np.float32)
        N = round(L.size ** (1 / 3))
        src = np.flatnonzero(L > 0)
        order = src[np.argsort(-L[src].astype(np.float64), kind="stable")]
        G = {lab: gp.load_gamma(d) for lab, d in zip(labels, pick) if d}
        rep.append("\n# z_ref = %.4f; %d source cells (%s); x_HII,V: %s" % (
            z0, len(src), dl, " ".join("%s %.4f" % (lab, xhii(d).mean(dtype=np.float64)) for lab, d in zip(labels, pick) if d)))
        rng = np.random.default_rng(1)
        offs = {r: offsets(r, rng) for r in RADII if 1.25 * r < N / 2}
        for nt in ntops:
            cells = np.stack(np.unravel_index(order[:nt], (N, N, N)), axis=1)
            rep.append("# the %d brightest source cells (%.3f of the total luminosity)" % (
                len(cells), L[order[:nt]].sum(dtype=np.float64) / L.sum(dtype=np.float64)))
            rep.append("# %3s %-14s %6s" % ("r", "class", "cells") + "".join("  %-17s" % l[:17] for l in labels[1:] if l in G)
                       + "  | axis / face diagonal of the sums' ratios")
            for r in offs:
                sums = {}
                for cl in CLASSES:
                    o = offs[r][cl]
                    if len(o) == 0:
                        rep.append("  %3d %-14s %6d" % (r, cl, 0))
                        continue
                    idx = (cells[:, None, :] + o[None, :, :]) % N  # (S, M, 3)
                    v = {lab: g[idx[..., 0], idx[..., 1], idx[..., 2]].mean(axis=1, dtype=np.float64) for lab, g in G.items()}
                    s = "  %3d %-14s %6d" % (r, cl, len(o))
                    for lab in labels[1:]:
                        if lab in G:
                            with np.errstate(invalid="ignore", divide="ignore"):
                                q = v[lab] / v[labels[0]]
                            sums[(cl, lab)] = v[lab].sum() / v[labels[0]].sum()
                            s += "  %6.3f [%6.3f]  " % (np.nanmedian(q), sums[(cl, lab)])
                    rep.append(s)
                t = "  %3d %-14s %6s" % (r, "axis/face", "")
                for lab in labels[1:]:
                    if ("axis", lab) in sums and ("face diagonal", lab) in sums:
                        t += "  %6.3f           " % (sums[("axis", lab)] / sums[("face diagonal", lab)])
                    elif lab in G:
                        t += "  %6s           " % "-"
                rep.append(t)
    path = os.path.join(a.outdir, "gamma_stacks.txt")
    with open(path, "w") as fp:
        fp.write("\n".join(rep) + "\n")
    print("wrote", path)


def do_slices(a):
    specs, labels = parse_runs(a.runs)
    gp.FIELD = a.field
    a.zlist = str(a.z)
    z0, pick = match(specs, a)[0]
    dl = next((d for d in pick if d and os.path.exists(os.path.join(d, "Luv.bin"))), None)
    L = np.fromfile(os.path.join(dl, "Luv.bin"), dtype=np.float32)
    N = round(L.size ** (1 / 3))
    src = np.flatnonzero(L > 0)
    order = src[np.argsort(-L[src].astype(np.float64), kind="stable")]
    chosen = []
    for c in order:
        p = np.array(np.unravel_index(c, (N, N, N)))
        if all(np.max(np.abs((p - q + N // 2) % N - N // 2)) > 2 * a.half for q in chosen):
            chosen.append(p)
        if len(chosen) == a.nsrc:
            break
    runs = [(lab, d) for lab, d in zip(labels, pick) if d]
    G = {lab: gp.load_gamma(d) for lab, d in runs}
    xv = {lab: xhii(d).mean(dtype=np.float64) for lab, d in runs}
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    h = a.half
    fig, ax = plt.subplots(len(chosen), len(runs), figsize=(2.6 * len(runs) + 0.9, 2.6 * len(chosen) + 0.5), squeeze=False)
    win = np.arange(-h, h + 1)
    for i, p in enumerate(chosen):
        tiles = {lab: G[lab][np.ix_((p[0] + win) % N, (p[1] + win) % N, [p[2]])][:, :, 0] for lab, _ in runs}
        vmax = float(np.quantile(tiles[runs[0][0]], 0.999))
        norm = LogNorm(vmin=vmax / 1e3, vmax=vmax)
        for j, (lab, _) in enumerate(runs):
            im = ax[i, j].imshow(np.maximum(tiles[lab], vmax / 1e3).T, origin="lower", cmap="magma", norm=norm,
                                 extent=(-h - 0.5, h + 0.5, -h - 0.5, h + 0.5), interpolation="nearest")
            ax[i, j].set_xticks([-h, 0, h])
            ax[i, j].set_yticks([-h, 0, h] if j == 0 else [])
            if i == 0:
                ax[i, j].set_title("%s ($x_V$ = %.2f)" % (lab, xv[lab]), fontsize=9)
            if i < len(chosen) - 1:
                ax[i, j].set_xticklabels([])
        ax[i, 0].set_ylabel("source %d (%d, %d, %d)\ncells" % (i + 1, *p), fontsize=8)
        cb = fig.colorbar(im, ax=list(ax[i, :]), fraction=0.02, pad=0.01)
        cb.set_label(r"$\Gamma_{\rm HI}$ [s$^{-1}$]", fontsize=8)
    fig.suptitle("z = %.2f: %s in the plane of the %d brightest source cells (grid axes along the panel edges)"
                 % (z0, a.field, len(chosen)), fontsize=10, x=0.45)
    fig.savefig(a.out, dpi=a.dpi, bbox_inches="tight")
    print("wrote", a.out)


def do_nsrc(a):
    specs, labels, jsons = parse_runs(a.runs, extra=True)
    os.makedirs(a.outdir, exist_ok=True)
    rep = ["# gamma_beams.py nsrc: sources per mean free path volume. lambda: the 1/e mean free path from ionised starts "
           "(igm_stats.py, mfp.ionized.lambda_e) in cells; N_src: cells with Luv > 0; N_eff = (sum L)^2 / sum L^2; "
           "n = N lambda^3 / N_grid^3; d_src = (N_grid^3 / N)^(1/3) cells",
           "# %-10s %7s %7s %9s %8s %8s %9s %10s %10s %10s %10s" % ("run", "z", "x_V", "lam[pMpc]", "lam[cell]", "N_src", "N_eff",
                                                               "n_src", "n_eff", "d_src", "d_eff")]
    for z0, pick in match(specs, a):
        for lab, d, js in zip(labels, pick, jsons):
            if d is None or js is None:
                continue
            snaps = json.load(open(js))["snapshots"]
            z = gp.read_z(d)
            s = min(snaps, key=lambda t: abs(t["z"] - z))
            if abs(s["z"] - z) > a.tol or "mfp" not in s:
                continue
            lam = s["mfp"]["ionized"]["lambda_e"]
            lc = lam / s["dl_pmpc"]
            dl = d if os.path.exists(os.path.join(d, "Luv.bin")) else next(
                (q for q in pick if q and os.path.exists(os.path.join(q, "Luv.bin"))), None)
            L = np.fromfile(os.path.join(dl, "Luv.bin"), dtype=np.float32).astype(np.float64)
            L = L[L > 0]
            ns, ne = len(L), L.sum() ** 2 / (L ** 2).sum()
            V = float(round((os.path.getsize(os.path.join(dl, "Luv.bin")) / 4) ** (1 / 3))) ** 3
            rep.append("  %-10s %7.4f %7.4f %9.4f %8.2f %8d %9.1f %10.3g %10.3g %10.2f %10.2f" % (
                lab, z, s["xHII_V"], lam, lc, ns, ne, ns * lc ** 3 / V, ne * lc ** 3 / V, (V / ns) ** (1 / 3), (V / ne) ** (1 / 3)))
        rep.append("")
    path = os.path.join(a.outdir, "gamma_nsrc.txt")
    with open(path, "w") as fp:
        fp.write("\n".join(rep) + "\n")
    print("\n".join(rep))
    print("wrote", path)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("mode", choices=("aniso", "stacks", "slices", "nsrc"))
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--outdir", default=".")
    ap.add_argument("--out", default="gamma_slices.png")
    ap.add_argument("--zmin", type=float, default=4.5)
    ap.add_argument("--zmax", type=float, default=12.0)
    ap.add_argument("--zlist", default="")
    ap.add_argument("--z", type=float, default=5.0)
    ap.add_argument("--tol", type=float, default=0.05)
    ap.add_argument("--box", type=float, default=None)
    ap.add_argument("--field", default="gammaHI_avg")
    ap.add_argument("--nbins", type=int, default=24)
    ap.add_argument("--kmin", type=float, default=0.3)
    ap.add_argument("--kmax", type=float, default=16.0)
    ap.add_argument("--test", default="M1_o2")
    ap.add_argument("--base", default="M1")
    ap.add_argument("--ntop", default="100,1000")
    ap.add_argument("--nsrc", type=int, default=3)
    ap.add_argument("--half", type=int, default=40)
    ap.add_argument("--dpi", type=int, default=140)
    ap.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "1")))
    a = ap.parse_args()
    {"aniso": do_aniso, "stacks": do_stacks, "slices": do_slices, "nsrc": do_nsrc}[a.mode](a)


if __name__ == "__main__":
    main()
