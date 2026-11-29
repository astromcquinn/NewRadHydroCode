#!/usr/bin/env python3
"""Comparison figures: moment_inject = 0 (before the transport, 256^3 only), 1 (after it, the default) and
2 (first cell of travel), each beside the rays.

usage: RUNS=... moment_inject_plots.py {512|256} OUTDIR
512: the late-end suite (reion512late, _m1, _m1_fc, paper_view/reion512late_otvet_ga01, _otvet_ga01_fc);
256: the convergence series (rtconv_N256_rays_f120, _m1{,_inj0,_inj2}, _otvet{,_inj0,_inj2}).
Figures: maps.png, ratio_maps.png, power.png, sources.png, pdf.png, history.png (+ plots.txt with the numbers).
"""
import glob
import os
import sys
import numpy as np
import scipy.fft as sfft
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.ticker  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rt_convergence_cmp import Binner  # noqa: E402

R = os.environ.get("RUNS", "runs")  # the directory that holds the run directories
which, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
NW = int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))
if which == "512":
    N, BOX, STEPS, SMAP, HALF = 512, 40.0, (69, 84, 93, 99), 84, 40
    RAYS = R + "/reion512late/run"
    CL = {"M1": {1: R + "/reion512late_m1/run", 2: R + "/reion512late_m1_fc/run"},
          "OTVET": {1: R + "/paper_view/reion512late_otvet_ga01/run", 2: R + "/reion512late_otvet_ga01_fc/run"}}
    TITLE = r"512$^3$, 40 Mpc/$h$ (late-end suite)"
else:
    N, BOX, STEPS, SMAP, HALF = 256, 20.0, (37, 42, 45, 49), 42, 28
    RAYS = R + "/rtconv_N256_rays_f120/run"
    CL = {"M1": {0: R + "/rtconv_N256_rays_m1_inj0/run", 1: R + "/rtconv_N256_rays_m1/run", 2: R + "/rtconv_N256_rays_m1_inj2/run"},
          "OTVET": {0: R + "/rtconv_N256_rays_otvet_inj0/run", 1: R + "/rtconv_N256_rays_otvet/run",
                    2: R + "/rtconv_N256_rays_otvet_inj2/run"}}
    TITLE = r"256$^3$, 20 Mpc/$h$ (rays: $f$ = 120)"
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#dddcd6"
COL = {"rays": INK, 0: "#1baf7a", 1: "#2a78d6", 2: "#eb6834"}
LAB = {"rays": "rays", 0: "inject 0 (before transport)", 1: "inject 1 (after transport, default)", 2: "inject 2 (first cell)"}
plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 1.8,
                     "legend.frameon": False, "figure.facecolor": "white", "savefig.dpi": 150})
log = open(os.path.join(out, "plots.txt"), "w")


def say(*a):
    print(*a)
    print(*a, file=log)
    log.flush()


def cube(d, step, name):
    return np.fromfile(os.path.join(d, "step_%04d" % step, name + ".bin"), dtype=np.float32).reshape(N, N, N)


def stat(d, step, key):
    for line in open(os.path.join(d, "step_%04d" % step, "stats.txt")):
        k, _, v = line.partition("=")
        if k.strip() == key:
            return float(v)
    return float("nan")


def runs_of(c):
    return [("rays", RAYS)] + [(m, CL[c][m]) for m in sorted(CL[c])]


# ---------------------------------------------------------------- maps
def maps():
    L = cube(CL["M1"][2], SMAP, "Luv")
    i0, j0, k0 = np.unravel_index(np.argmax(L), L.shape)
    ii = np.arange(i0 - HALF, i0 + HALF + 1) % N
    jj = np.arange(j0 - HALF, j0 + HALF + 1) % N
    ext = np.array([-HALF - 0.5, HALF + 0.5, -HALF - 0.5, HALF + 0.5]) * BOX / N
    z = stat(RAYS, SMAP, "redshift")
    sl = {}
    for c in CL:
        for m, d in runs_of(c):
            sl[c, m] = cube(d, SMAP, "gammaHI_avg")[np.ix_(ii, jj, [k0])][:, :, 0].astype(np.float64) / 1e-12
    src = (L[np.ix_(ii, jj, [k0])][:, :, 0] > 0)
    sy, sx = np.nonzero(src.T)
    say("# maps: step %d z = %.3f, one-cell slice through the brightest source cell (%d, %d, %d); %d source cells in the slice"
        % (SMAP, z, i0, j0, k0, src.sum()))
    vmax = max(np.percentile(v, 99.95) for v in sl.values())
    vmin = vmax / 3e3
    fig, ax = plt.subplots(2, 3, figsize=(11.5, 7.9), sharex=True, sharey=True, constrained_layout=True)
    for r, c in enumerate(CL):
        for q, m in enumerate(("rays", 1, 2)):
            a = ax[r, q]
            im = a.imshow(np.maximum(sl[c, m], vmin).T, origin="lower", extent=ext, cmap="magma", norm=LogNorm(vmin, vmax),
                          interpolation="nearest")
            a.grid(False)
            a.set_title(LAB[m] if m == "rays" else "%s, %s" % (c, LAB[m]), fontsize=10, color=INK)
            if q == 0:
                a.set_ylabel(r"$y$ [Mpc/$h$]")
            if r == 1:
                a.set_xlabel(r"$x$ [Mpc/$h$]")
    fig.colorbar(im, ax=ax, shrink=0.8, pad=0.01, label=r"$\Gamma_{\rm HI}$ [$10^{-12}$ s$^{-1}$]")
    fig.suptitle(r"$\Gamma_{\rm HI}$, one-cell slice through the brightest source, $z$ = %.2f; %s" % (z, TITLE), color=INK)
    fig.savefig(os.path.join(out, "maps.png"))
    plt.close(fig)

    mods = [m for m in sorted(CL["M1"])]
    fig, ax = plt.subplots(2, len(mods), figsize=(3.9 * len(mods) + 0.8, 7.9), sharex=True, sharey=True, constrained_layout=True)
    for r, c in enumerate(CL):
        ref = sl[c, "rays"]
        for q, m in enumerate(mods):
            a = ax[r, q]
            rat = np.log10(np.maximum(sl[c, m], 1e-30) / np.maximum(ref, 1e-30))
            rat[(ref < vmin) & (sl[c, m] < vmin)] = np.nan
            cm = plt.get_cmap("coolwarm").copy()
            cm.set_bad("#f1f0ec")
            im = a.imshow(rat.T, origin="lower", extent=ext, cmap=cm, vmin=-0.6, vmax=0.6, interpolation="nearest")
            a.scatter((sy - HALF) * BOX / N * 0 + (np.nonzero(src)[0] - HALF) * BOX / N, (np.nonzero(src)[1] - HALF) * BOX / N,
                      s=3, facecolors="none", edgecolors=INK, linewidths=0.4)
            a.grid(False)
            a.set_title("%s, %s" % (c, LAB[m]), fontsize=10, color=INK)
            if q == 0:
                a.set_ylabel(r"$y$ [Mpc/$h$]")
            if r == 1:
                a.set_xlabel(r"$x$ [Mpc/$h$]")
    fig.colorbar(im, ax=ax, shrink=0.8, pad=0.01, label=r"$\log_{10}\,\Gamma/\Gamma_{\rm rays}$")
    fig.suptitle(r"$\Gamma$ over the rays' in the same slice, $z$ = %.2f; %s" % (z, TITLE)
                 + "\n(circles: source cells; pale: neutral in both)", color=INK, fontsize=11)
    fig.savefig(os.path.join(out, "ratio_maps.png"))
    plt.close(fig)


# ---------------------------------------------------------------- power
def power():
    kf = 2 * np.pi / BOX
    edges = kf * 2.0 ** (np.arange(0, 4 * np.log2(N / 2) + 1) / 4.0)
    edges[0] *= 0.999
    B = Binner(N, BOX, edges)
    ok = B.cnt > 0
    k = B.k[ok]
    fig, ax = plt.subplots(4, 4, figsize=(14, 10.5), sharex=True, sharey="row", constrained_layout=True)
    say("\n# power: P_Gamma/P_Gamma(rays) and r(k) with the rays; k [h/Mpc] = " + " ".join("%.2f" % x for x in k))
    rmin = [0.6, 0.6]
    for q, st in enumerate(STEPS):
        g = cube(RAYS, st, "gammaHI_avg").astype(np.float64)
        fr = sfft.rfftn(g / g.mean() - 1.0, workers=NW)
        pr = B.power(fr)[ok]
        z, xv = stat(RAYS, st, "redshift"), stat(RAYS, st, "xHII_V")
        for r, c in enumerate(CL):
            a0, a1 = ax[2 * r, q], ax[2 * r + 1, q]
            for m in sorted(CL[c]):
                g = cube(CL[c][m], st, "gammaHI_avg").astype(np.float64)
                f = sfft.rfftn(g / g.mean() - 1.0, workers=NW)
                p = B.power(f)[ok]
                rr = B.power(f, fr)[ok] / np.sqrt(p * pr)
                a0.plot(k, p / pr, color=COL[m], label=LAB[m])
                a1.plot(k, rr, color=COL[m], label=LAB[m])
                say("step %d z %.3f %-5s inject %d  P/Pref " % (st, z, c, m) + " ".join("%.2f" % x for x in p / pr))
                say("step %d z %.3f %-5s inject %d  r      " % (st, z, c, m) + " ".join("%.2f" % x for x in rr))
            a0.axhline(1.0, color=INK, lw=1.0)
            a1.axhline(1.0, color=INK, lw=1.0)
            a0.set_xscale("log")
            a0.set_yscale("log")
            a0.set_ylim(0.3, 4.0) if xv < 0.995 else a0.set_ylim(0.01, 20)
            rmin[r] = min(rmin[r], np.nanmin(rr[k > 0.3]) if q < 3 else 1.0)
            if r == 0:
                a0.set_title(r"$z$ = %.2f, rays' $x_{\rm HII,V}$ = %.3f" % (z, xv), fontsize=10, color=INK)
            if q == 0:
                a0.set_ylabel(c + r": $P_\Gamma/P_\Gamma^{\rm rays}$")
                a1.set_ylabel(c + r": $r(k)$ with the rays")
    # the last epoch has a much wider range: do not share its y axis with the others
    for r in (0, 2):
        for q in range(4):
            ax[r, q].set_ylim(0.2, 12)
        ax[r, 0].set_yticks([0.3, 0.5, 1, 2, 5, 10])
        ax[r, 0].set_yticklabels(["0.3", "0.5", "1", "2", "5", "10"])
    for r in (0, 1):
        ax[2 * r + 1, 0].set_ylim(np.floor(rmin[r] * 10) / 10, 1.02)
    for q in range(4):
        ax[3, q].set_xlabel(r"$k$ [$h$/Mpc]")
    ax[0, 0].legend(fontsize=9, loc="upper left")
    fig.suptitle(r"$\Gamma$ fluctuations against the rays (black line: the rays); %s" % TITLE, color=INK)
    fig.savefig(os.path.join(out, "power.png"))
    plt.close(fig)


# ---------------------------------------------------------------- sources
def offsets(rmax):
    o = np.arange(-rmax, rmax + 1)
    dx, dy, dz = np.meshgrid(o, o, o, indexing="ij")
    r2 = (dx ** 2 + dy ** 2 + dz ** 2).ravel()
    keep = r2 <= rmax ** 2
    return dx.ravel()[keep], dy.ravel()[keep], dz.ravel()[keep], r2[keep]


def sources():
    st = SMAP
    z = stat(RAYS, st, "redshift")
    fig, ax = plt.subplots(2, 4, figsize=(15.5, 7.6), constrained_layout=True)
    dx, dy, dz, r2 = offsets(8)
    rb = np.where(r2 <= 4, np.sqrt(r2), np.round(np.sqrt(r2)))
    rs = np.unique(rb)
    NB = 2000
    say("\n# sources: step %d z = %.3f; source cells = Luv > 0 in the closure's inject-2 run" % (st, z))
    for r, c in enumerate(CL):
        L = cube(CL[c][2], st, "Luv").astype(np.float64)
        m = L > 0
        Ls = L[m]
        G = {lab: cube(d, st, "gammaHI_avg").astype(np.float64) for lab, d in runs_of(c)}
        F = {lab: cube(d, st, "fHI")[m].astype(np.float64) for lab, d in runs_of(c)}
        gr = G["rays"][m]
        ok = gr > 0
        # (a) distribution of the cell ratios
        a = ax[r, 0]
        bins = np.linspace(-1.5, 1.5, 91)
        for lab in sorted(CL[c]):
            q = np.log10(np.maximum(G[lab][m][ok], 1e-30) / gr[ok])
            h, _ = np.histogram(q, bins=bins, density=True)
            a.step(0.5 * (bins[1:] + bins[:-1]), h, where="mid", color=COL[lab], label=LAB[lab])
            med = np.median(q)
            a.plot([med], [h.max() * 1.04], marker="v", ms=7, color=COL[lab], ls="none")
            say("%-5s inject %d: median G/G_rays %.3f, 16-84 %% %.3f %.3f, ratio of sums %.3f, n = %d"
                % (c, lab, 10 ** med, 10 ** np.percentile(q, 16), 10 ** np.percentile(q, 84), G[lab][m].sum() / gr.sum(), ok.sum()))
        a.axvline(0.0, color=INK, lw=1.0)
        a.set_xlabel(r"$\log_{10}\,\Gamma/\Gamma_{\rm rays}$ in the source cells")
        a.set_ylabel(c + ": PDF of source cells")
        a.set_title("all %d source cells (triangles: medians)" % ok.sum(), fontsize=10, color=INK)
        # (b) against the cell's luminosity
        a = ax[r, 1]
        qe = np.quantile(Ls[ok], np.linspace(0, 1, 13))
        qc = np.sqrt(qe[1:] * qe[:-1]) / Ls.mean()
        ib = np.clip(np.digitize(Ls[ok], qe) - 1, 0, 11)
        for lab in sorted(CL[c]):
            q = G[lab][m][ok] / gr[ok]
            p = np.array([np.percentile(q[ib == b], [16, 50, 84]) for b in range(12)])
            a.fill_between(qc, p[:, 0], p[:, 2], color=COL[lab], alpha=0.15, lw=0)
            a.plot(qc, p[:, 1], color=COL[lab], marker="o", ms=4)
        a.axhline(1.0, color=INK, lw=1.0)
        a.set_xscale("log")
        a.set_yscale("log")
        a.set_ylim(0.2, 5)
        a.set_yticks([0.2, 0.5, 1, 2, 5])
        a.set_yticklabels(["0.2", "0.5", "1", "2", "5"])
        a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        a.set_xlabel(r"$L_{\rm UV}$ of the cell / mean over source cells")
        a.set_ylabel(r"$\Gamma/\Gamma_{\rm rays}$: median, 16–84 %")
        a.set_title("by luminosity (12 equal-count bins)", fontsize=10, color=INK)
        # (c) stacked profile around the brightest source cells
        a = ax[r, 2]
        idx = np.argwhere(m)
        top = np.argsort(Ls)[::-1][:NB]
        ci = idx[top]
        I = (ci[:, 0][:, None] + dx[None, :]) % N
        J = (ci[:, 1][:, None] + dy[None, :]) % N
        K = (ci[:, 2][:, None] + dz[None, :]) % N
        prof = {}
        for lab in G:
            v = G[lab][I, J, K]
            prof[lab] = np.array([v[:, rb == x].mean(axis=1) for x in rs]).T
        for lab in sorted(CL[c]):
            q = prof[lab] / np.maximum(prof["rays"], 1e-300)
            p = np.percentile(q, [16, 50, 84], axis=0)
            a.fill_between(rs, p[0], p[2], color=COL[lab], alpha=0.15, lw=0)
            a.plot(rs, p[1], color=COL[lab], marker="o", ms=4)
            say("%-5s inject %d: median shell G/G_rays around the %d brightest source cells, r [cells] = %s: %s"
                % (c, lab, NB, " ".join("%.2f" % x for x in rs), " ".join("%.2f" % x for x in p[1])))
        a.axhline(1.0, color=INK, lw=1.0)
        a.set_ylim(0.4, 2.5)
        a.set_yscale("log")
        a.set_yticks([0.5, 0.7, 1, 1.5, 2])
        a.set_yticklabels(["0.5", "0.7", "1", "1.5", "2"])
        a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        a.set_xlabel("distance from the source cell [cells of %.0f kpc/$h$]" % (1e3 * BOX / N))
        a.set_ylabel(r"shell mean $\Gamma/\Gamma_{\rm rays}$: median, 16–84 %")
        a.set_title("around the %d brightest source cells" % NB, fontsize=10, color=INK)
        # (d) neutral fraction of the source cells
        a = ax[r, 3]
        xs = np.logspace(-4.5, 0, 200)
        for lab in ["rays"] + sorted(CL[c]):
            f = np.sort(F[lab])
            a.plot(xs, 1.0 - np.searchsorted(f, xs) / f.size, color=COL[lab], label=LAB[lab], lw=1.4 if lab == "rays" else 1.8)
            say("%-5s %-6s: source cells' fHI mean %.3e median %.3e, fraction > 0.01 %.4f, > 0.5 %.4f"
                % (c, lab, f.mean(), np.median(f), (f > 0.01).mean(), (f > 0.5).mean()))
        a.set_xscale("log")
        a.set_yscale("log")
        a.set_ylim(3e-3, 1.2)
        a.set_xlabel(r"$x_{\rm HI}$")
        a.set_ylabel(r"fraction of source cells above $x_{\rm HI}$")
        a.set_title("neutral fraction of the source cells", fontsize=10, color=INK)
        if r == 0:
            a.legend(fontsize=8.5, loc="lower left")
    fig.suptitle(r"Source cells at $z$ = %.2f (black: the rays); %s" % (z, TITLE), color=INK)
    fig.savefig(os.path.join(out, "sources.png"))
    plt.close(fig)


# ---------------------------------------------------------------- PDF
def pdf():
    fig, ax = plt.subplots(2, 2, figsize=(11, 7.8), sharey="row", constrained_layout=True)
    for r, st in enumerate((SMAP, STEPS[-1])):
        z = stat(RAYS, st, "redshift")
        for q, c in enumerate(CL):
            a = ax[r, q]
            for lab, d in runs_of(c):
                g = cube(d, st, "gammaHI_avg").astype(np.float64).ravel()
                x = 1.0 - cube(d, st, "fHI").ravel()
                g = g[x > 0.5]
                mean = g.mean()
                h, e = np.histogram(np.log10(np.maximum(g / mean, 1e-12)), bins=np.linspace(-2.5, 3.0, 166), density=True)
                a.plot(0.5 * (e[1:] + e[:-1]), np.maximum(h, 1e-12), color=COL[lab], label=LAB[lab], lw=1.4 if lab == "rays" else 1.8)
            a.set_yscale("log")
            a.set_ylim(1e-7, 6)
            a.set_xlabel(r"$\log_{10}\,\Gamma/\langle\Gamma\rangle$ (cells with $x_{\rm HII} > 0.5$)")
            a.set_title("%s, $z$ = %.2f" % (c, z), fontsize=10, color=INK)
            if q == 0:
                a.set_ylabel(r"volume PDF per dex")
            if r == 0 and q == 0:
                a.legend(fontsize=8.5, loc="lower center")
    fig.suptitle(r"PDF of $\Gamma_{\rm HI}$ in ionised cells; %s" % TITLE, color=INK)
    fig.savefig(os.path.join(out, "pdf.png"))
    plt.close(fig)


# ---------------------------------------------------------------- history
def hist_of(d):
    rows = []
    for s in sorted(glob.glob(os.path.join(d, "step_[0-9][0-9][0-9][0-9]", "stats.txt"))):
        v = {}
        for line in open(s):
            k, _, x = line.partition("=")
            if k.strip() in ("redshift", "xHII_V", "xHII_M"):
                v[k.strip()] = float(x)
        if "xHII_V" in v and np.isfinite(v.get("xHII_M", np.nan)):
            rows.append((v["redshift"], v["xHII_V"]))
    return np.array(rows)


def history():
    fig, ax = plt.subplots(2, 2, figsize=(11, 7.4), sharex=True, sharey="row", constrained_layout=True)
    hr = hist_of(RAYS)
    for q, c in enumerate(CL):
        a0, a1 = ax[0, q], ax[1, q]
        a0.plot(hr[:, 0], 1 - hr[:, 1], color=INK, lw=1.4, label=LAB["rays"])
        for m in sorted(CL[c]):
            h = hist_of(CL[c][m])
            a0.plot(h[:, 0], 1 - h[:, 1], color=COL[m], label=LAB[m])
            xi = np.interp(hr[:, 0][::-1], h[:, 0][::-1], h[:, 1][::-1])[::-1]
            a1.plot(hr[:, 0], xi - hr[:, 1], color=COL[m])
        a1.axhline(0.0, color=INK, lw=1.0)
        a0.set_yscale("log")
        a0.set_ylim(1e-5, 1.2)
        a0.set_xlim(9.0, 4.95)
        a0.set_title(c, fontsize=10, color=INK)
        a1.set_xlabel("$z$")
        if q == 0:
            a0.set_ylabel(r"$1 - x_{\rm HII,V}$")
            a1.set_ylabel(r"$x_{\rm HII,V} - x_{\rm HII,V}^{\rm rays}$")
            a0.legend(fontsize=8.5, loc="lower left")
    fig.suptitle("Reionization history; %s" % TITLE, color=INK)
    fig.savefig(os.path.join(out, "history.png"))
    plt.close(fig)


for f in (history, maps, sources, pdf, power):
    f()
    say("done: " + f.__name__)
