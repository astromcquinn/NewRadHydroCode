#!/usr/bin/env python3
"""Compare reduced-c runs, with and without the correction rays
(rsla_correction), against a full-c run of the same problem
(docs/rsla_correction.md section 5, the 256^3 test).

usage: rsla256_compare.py REF:label RUN:label [...] --outdir DIR [--box 20]

REF and RUN are run directories (<problem>/run). Uses
  * movie/frames.txt (whole-box x_HII,V and the mean Gamma_HI of the ionised
    cells, x_HII > 0.5, at the last RT substep, every movie_dz); duplicate
    frames from restarted legs are dropped, the last copy kept;
  * the step_NNNN directories that hold fHI.bin and gammaHI_avg.bin (Gamma_HI
    averaged over the hydro step's RT substeps); each RUN snapshot is paired
    with the REF snapshot of the same istep.
Writes DIR/history.txt (x_V and <Gamma>_ion on the REF frames' redshifts),
DIR/cells.txt (per snapshot: x_V of REF, mean Gamma_HI over REF's ionised
cells x_HI < 0.01 relative to REF, rms and mean of log10(Gamma/Gamma_REF)
over those cells, P_Gamma ratio in four k ranges and r(k) at the
largest scales) and DIR/rsla256.png.
"""
import argparse
import glob
import os

import numpy as np


def frames(run):
    rows = {}
    for line in open(os.path.join(run, "movie", "frames.txt")):
        if line.startswith("#"):
            continue
        f = line.split()
        rows[int(f[0])] = [float(v) for v in f[3:10]]
    a = np.array([rows[k] for k in sorted(rows)])
    # z, xV, xM, G_V, G_ion_med, G_ion_mean, fV
    return a


def snaps(run):
    out = {}
    for d in sorted(glob.glob(os.path.join(run, "step_[0-9][0-9][0-9][0-9]"))):
        if os.path.exists(os.path.join(d, "gammaHI_avg.bin")) and os.path.exists(os.path.join(d, "fHI.bin")):
            z = None
            for line in open(os.path.join(d, "stats.txt")):
                if line.startswith("redshift"):
                    z = float(line.split("=")[1])
            out[int(d[-4:])] = (z, d)
    return out


def load(d, name, N):
    return np.fromfile(os.path.join(d, name + ".bin"), dtype=np.float32).reshape(N, N, N)


def pk(delta, box):
    N = delta.shape[0]
    fk = np.fft.rfftn(delta)
    kx = np.fft.fftfreq(N, d=box / N) * 2 * np.pi
    kz = np.fft.rfftfreq(N, d=box / N) * 2 * np.pi
    kk = np.sqrt(kx[:, None, None] ** 2 + kx[None, :, None] ** 2 + kz[None, None, :] ** 2)
    w = np.full(kk.shape, 2.0)
    w[..., 0] = 1.0
    if N % 2 == 0:
        w[..., -1] = 1.0
    return fk, kk, w


def binned(x, kk, w, edges):
    i = np.digitize(kk.ravel(), edges) - 1
    ok = (i >= 0) & (i < len(edges) - 1)
    s = np.bincount(i[ok], weights=(x.ravel() * w.ravel())[ok], minlength=len(edges) - 1)
    n = np.bincount(i[ok], weights=w.ravel()[ok], minlength=len(edges) - 1)
    return s / np.maximum(n, 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("runs", nargs="+")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--box", type=float, default=20.0)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    runs = [s.rsplit(":", 1) for s in a.runs]
    ref_run, ref_lab = runs[0]

    # ---- histories on the reference frames' redshifts
    F = {lab: frames(r) for r, lab in runs}
    zr = F[ref_lab][:, 0]
    with open(os.path.join(a.outdir, "history.txt"), "w") as fo:
        fo.write("# z " + " ".join(f"xV_{l} Gion_{l}" for _, l in runs) + "\n")
        cols = []
        for _, l in runs:
            f = F[l]
            o = np.argsort(f[:, 0])
            cols.append(np.interp(zr, f[o, 0], f[o, 1]))
            cols.append(np.interp(zr, f[o, 0], f[o, 5]))
        for j, z in enumerate(zr):
            fo.write(f"{z:.4f} " + " ".join(f"{c[j]:.6e}" for c in cols) + "\n")

    # ---- cells and power spectra
    S = {lab: snaps(r) for r, lab in runs}
    N = int(round((os.path.getsize(os.path.join(next(iter(S[ref_lab].values()))[1], "fHI.bin")) / 4) ** (1 / 3)))
    edges = np.logspace(np.log10(2 * np.pi / a.box * 0.99), np.log10(np.pi * N / a.box * 1.01), 21)
    kc = np.sqrt(edges[1:] * edges[:-1])
    kranges = [(0, 1), (1, 3), (3, 10), (10, 100)]
    lines = ["# istep z_ref xV_ref | per run: dz meanG/meanG_ref-1 rms_dex mean_dex Pratio[k<1] [1-3] [3-10] [>10 h/Mpc] r(k<1)"]
    pkdata = {}
    for istep in sorted(S[ref_lab]):
        zref, dref = S[ref_lab][istep]
        fhi = load(dref, "fHI", N)
        gref = load(dref, "gammaHI_avg", N).astype(np.float64)
        ion = fhi < 0.01
        xv = float(np.mean(1 - fhi))
        if ion.sum() < 1000:
            continue
        dref_k, kk, w = pk(gref / gref.mean() - 1, a.box)
        pref = binned(np.abs(dref_k) ** 2, kk, w, edges)
        row = f"{istep} {zref:.3f} {xv:.4f}"
        pkdata[istep] = {"z": zref, "xv": xv, ref_lab: pref}
        for r, lab in runs[1:]:
            if istep not in S[lab]:
                row += " | nan"
                continue
            z, d = S[lab][istep]
            g = load(d, "gammaHI_avg", N).astype(np.float64)
            m = gref[ion] > 0
            gi, gr = g[ion][m], gref[ion][m]
            mean_rel = gi.mean() / gr.mean() - 1
            pos = gi > 0
            lr = np.log10(gi[pos] / gr[pos])
            dk, _, _ = pk(g / g.mean() - 1, a.box)
            p = binned(np.abs(dk) ** 2, kk, w, edges)
            cross = binned((dk * np.conj(dref_k)).real, kk, w, edges)
            rk = cross / np.sqrt(p * pref)
            pkdata[istep][lab] = p
            pkdata[istep][lab + "_r"] = rk
            pr = []
            for lo, hi in kranges:
                s = (kc >= lo) & (kc < hi)
                pr.append(np.mean(p[s] / pref[s]) if s.any() else np.nan)
            row += (f" | {lab} {z - zref:+.3f} {mean_rel:+.4f} {lr.std():.4f} {lr.mean():+.4f} "
                    + " ".join(f"{v:.3f}" for v in pr) + f" {np.mean(rk[kc < 1]):.4f}"
                    + (f" (neg {np.sum(~pos)})" if np.sum(~pos) else ""))
        lines.append(row)
        print(row, flush=True)
    open(os.path.join(a.outdir, "cells.txt"), "w").write("\n".join(lines) + "\n")
    np.savez(os.path.join(a.outdir, "pk.npz"), k=kc,
             **{f"{s}_{l}": v for s, dct in pkdata.items() for l, v in dct.items() if not np.isscalar(v)})

    # ---- figure
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 2, figsize=(10, 7.5))
    cols = ["k", "C3", "C0", "C2", "C1"]
    zlo, zhi = 4.85, 8.5
    for (r, lab), c in zip(runs, cols):
        f = F[lab]
        ax[0, 0].plot(f[:, 0], f[:, 1], color=c, label=lab)
    ax[0, 0].set_xlim(zhi, zlo)
    ax[0, 0].set_xlabel("z")
    ax[0, 0].set_ylabel(r"$x_{\rm HII,V}$")
    ax[0, 0].legend(fontsize=8)
    ax[0, 0].set_title("(a) ionised volume fraction", fontsize=9)
    s = F[ref_lab][:, 1] > 0.01
    for (r, lab), c in zip(runs[1:], cols[1:]):
        f = F[lab]
        o = np.argsort(f[:, 0])
        xv = np.interp(zr, f[o, 0], f[o, 1])
        ax[0, 1].plot(zr[s], xv[s] / F[ref_lab][s, 1] - 1, color=c, label=lab)
    ax[0, 1].axhline(0, color="0.6", lw=0.5)
    ax[0, 1].set_xlim(12, zlo)
    ax[0, 1].set_xlabel("z")
    ax[0, 1].set_ylabel(r"$x_{\rm HII,V}/x_{\rm HII,V}(c) - 1$")
    ax[0, 1].set_title("(b) relative to full c", fontsize=9)
    s = F[ref_lab][:, 1] > 0.5
    for (r, lab), c in zip(runs[1:], cols[1:]):
        f = F[lab]
        o = np.argsort(f[:, 0])
        g = np.interp(zr, f[o, 0], f[o, 5])
        ax[1, 0].plot(zr[s], g[s] / F[ref_lab][s, 5] - 1, color=c, label=lab)
    zov = [z for z, x in zip(F[ref_lab][:, 0], F[ref_lab][:, 1]) if x >= 0.99 and z < 10]
    if zov:
        ax[1, 0].axvline(max(zov), color="0.6", ls=":", lw=0.8)
    ax[1, 0].axhline(0, color="0.6", lw=0.5)
    ax[1, 0].set_xlim(7.2, zlo)
    ax[1, 0].set_ylim(-0.4, 0.4)
    ax[1, 0].set_xlabel("z  (dotted: $x_{\\rm HII,V}(c) = 0.99$)")
    ax[1, 0].set_ylabel(r"$\langle\Gamma_{\rm HI}\rangle_{\rm ion}/\langle\Gamma_{\rm HI}\rangle_{\rm ion}(c) - 1$")
    ax[1, 0].set_title("(c) mean $\\Gamma_{\\rm HI}$ of the ionised cells ($x_{\\rm HII} > 0.5$)", fontsize=9)
    late = [st for st in sorted(pkdata) if pkdata[st]["z"] < 6.5]
    for st, ls in zip(late, ["-", "--", ":", "-."]):
        for (r, lab), c in zip(runs[1:], cols[1:]):
            if lab in pkdata[st]:
                ax[1, 1].loglog(kc, pkdata[st][lab] / pkdata[st][ref_lab], color=c, ls=ls,
                                label=f"z = {pkdata[st]['z']:.2f}" if c == cols[2] else None)
    ax[1, 1].axhline(1, color="0.6", lw=0.5)
    ax[1, 1].set_xlabel(r"k [h/Mpc]")
    ax[1, 1].set_ylabel(r"$P_\Gamma / P_\Gamma(c)$")
    ax[1, 1].set_title("(d) power spectrum of $\\Gamma_{\\rm HI}$ (hydro-step average)", fontsize=9)
    ax[1, 1].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(a.outdir, "rsla256.png"), dpi=130)


if __name__ == "__main__":
    main()
