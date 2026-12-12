#!/usr/bin/env python3
"""Summary statistics of the refined region of a zoom run, from the cube that
radhydro writes with zoom_cube = 1 (docs/zoom_turbulence.md section 4.6, WP6).

usage: zoom_region_stats.py ZOOMDIR --tag z=06.0000 [--out stats.json]
                            [--finest-only] [--nbins 24] [--fit-range K0 K1]
                            [--z-re 7.0] [--nskew 4096] [--delta-max 100]
       zoom_region_stats.py --selftest

ZOOMDIR is the run's Zoom directory (or the run directory holding it); the
cube is Zoom/cube.<tag>.txt (the header: geometry, redshift, units) with
Zoom/<field>.<tag> (float32 (nx, ny, nz), Fortran order) and Zoom/level.<tag>
(uint8: the level each cell's values come from). Needs numpy only.

The cube is at the finest resolution, so every cell has the same volume and
a plain mean is a volume mean, also where a coarser level filled the cells
(piecewise constant). --finest-only first shrinks the cube to a box whose
cells are all on the finest level (faces are removed, the one with the most
coarse cells first).

What is measured, and the definitions:

* Clumping factors: C_gas = <rho^2>/<rho>^2 of all gas; C_HII =
  <n_HII^2>/<n_HII>^2 with n_HII = rho (1 - x_HI); C_HII_cut the same over
  the cells with rho < --delta-max mean baryon densities (default 100). Not
  given when less than 1e-4 of the mass is ionized.
* Temperature: the volume mean <T> and the mass-weighted <rho T>/<rho>, and
  the T-Delta histogram in the bins of the code's on-the-fly diagnostic
  (include/radray/igm_diag.hpp: 0.05 dex, log10 Delta from -2, log10 T from
  0, with Delta = rho over the cube's mean rho): cell counts and summed
  Delta.
* Velocity energy spectrum E(k) per component and in total. The region is
  not periodic, so: the field is multiplied by a separable Hann window
  (apodized, not zero-padded) after subtracting the bulk velocity, here the
  window-weighted mean velocity (so the windowed field has no k = 0
  component; the plain volume mean is reported too), Fourier transformed,
  and the shell sums are divided by the window's mean square, so that sum E
  dk is the window-weighted <|v - v_bulk|^2>/2 (v2_windowed), which
  estimates the cube's for a statistically homogeneous field; with a red
  spectrum the two differ by the sample variance of the largest modes. k is comoving in h/kpc and E in
  (km/s)^2 kpc/h, as tools/analysis/velocity_power.py. The window mixes
  modes within about 2 fundamentals, and subtracting the mean removes the
  power on the scale of the cube, so the spectrum is trusted from 4
  fundamentals of the shortest side (k_trust_lo). Above, it is trusted to
  the Nyquist wavenumber of the coarsest level that fills more than 1 % of
  the cube (k_trust_hi): cells injected from a coarser level carry no
  information below that level's cell and add spurious power at the block
  scale. The numerical dissipation range of the hydro scheme (the last
  factor of several below the Nyquist) is not judged here.
* Eddy turnover. This tool's definitions (C26's equations B1 and B2 were
  not at hand when it was written and must be compared before a number is
  quoted against that paper): the one-dimensional rms velocity u' =
  sqrt(<|v - v_bulk|^2>/3) from sum E dk over the trusted k, the integral scale L_int = (3 pi / 4)
  sum(E/k dk) / sum(E dk) (isotropic turbulence; proper kpc), the turnover
  time tau_eddy = L_int / u', and per wavenumber tau(k) = l / v_l with l =
  2 pi / k and v_l = sqrt(2 k E(k)). With --z-re: N_tau = (t(z) - t(z_re))
  / tau_eddy, the number of turnovers at today's rate since the region was
  reionized (flat matter + Lambda universe from the header's omegam and
  hubble0).
* Mean free path at 912 A, from the HI density along skewers through the
  cube parallel to the three axes: tau = sigma_912 n_HI dl per cell with
  sigma_912 = 6.30e-18 cm^2 (no frequency dependence, as
  tools/analysis/igm_stats.py). For a start cell s and a distance of r
  cells, tau(s, r) is the sum over the r cells from s on; <F(r)> = <exp(-
  tau)> over every skewer, both directions, and every start cell in the
  first half of the skewer (so each start reaches every r up to half the
  cube, the largest distance measured). lambda_e: the r with <F> = 1/e,
  interpolated in ln<F>; when <F> stays above 1/e within half the cube,
  lambda_e is null and lambda_fit = -r_max / ln<F(r_max)> is the
  extrapolation of an exponential. lambda_kappa = 1 / (sigma_912 <n_HI>) is
  the optically thin value from the mean opacity. Proper kpc. Two sets of
  start cells: all, and the ionized ones (x_HI < 0.01).
"""
import argparse
import json
import os
import sys

import numpy as np

SIGMA_912 = 6.30e-18  # cm^2 (tools/analysis/igm_stats.py)
KPC = 3.08560e21      # cm
H0_CGS = 3.24086e-18  # 100 km/s/Mpc in 1/s
MYR = 3.15576e13      # s
# include/radray/igm_diag.hpp
TD_ND, TD_NT, TD_D0, TD_T0, TD_BIN = 120, 160, -2.0, 0.0, 0.05


# ---------------------------------------------------------------- the cube
def read_header(path):
    d = {}
    for line in open(path):
        if line.startswith("#") or "=" not in line:
            continue
        k, v = (x.strip() for x in line.split("=", 1))
        d[k] = v
    return d


class Cube:
    """The fields of a cube as arrays [x, y, z] (memory maps of the files)."""

    def __init__(self, zoomdir=None, tag=None, arrays=None, header=None):
        if arrays is not None:
            self.h, self.f = dict(header), dict(arrays)
        else:
            if os.path.isdir(os.path.join(zoomdir, "Zoom")):
                zoomdir = os.path.join(zoomdir, "Zoom")
            self.h = read_header(os.path.join(zoomdir, f"cube.{tag}.txt"))
            shape = tuple(int(self.h[k]) for k in ("nx", "ny", "nz"))
            self.f = {}
            for name in self.h["fields"].split():
                self.f[name] = np.memmap(os.path.join(zoomdir, f"{name}.{tag}"), dtype="<f4", mode="r",
                                         shape=shape, order="F")
            self.f["level"] = np.memmap(os.path.join(zoomdir, f"level.{tag}"), dtype=np.uint8, mode="r",
                                        shape=shape, order="F")
        self.shape = self.f["rho"].shape
        self.z = float(self.h["redshift"])
        self.finest = int(self.h["finest"])
        self.hub = float(self.h["hubble0"])
        self.om = float(self.h["omegam"])
        self.cell_cm = float(self.h["cell_cm"])        # proper
        self.nH_mean = float(self.h["nH_mean"])        # proper cm^-3
        # comoving kpc/h per fine cell
        self.cell_ckpch = float(self.h["box"]) * 1e3 / int(self.h["n"])

    def crop(self, lo, hi):
        sl = tuple(slice(a, b) for a, b in zip(lo, hi))
        return Cube(arrays={k: v[sl] for k, v in self.f.items()}, header=self.h)


def crop_to_finest(level, finest):
    """The box [lo, hi) left after removing faces until every cell is on the finest level:
    at each step the face with the largest fraction of coarser cells goes."""
    coarse = np.asarray(level) != finest
    lo, hi = [0, 0, 0], list(coarse.shape)
    while True:
        sub = coarse[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]]
        if sub.size == 0 or not sub.any():
            return lo, hi
        best, arg = -1.0, None
        for d in range(3):
            for side in (0, 1):
                face = np.take(sub, 0 if side == 0 else sub.shape[d] - 1, axis=d)
                fr = face.mean()
                if fr > best:
                    best, arg = fr, (d, side)
        if best <= 0:  # coarse cells in the interior only: take the largest face's axis in turn
            arg = (int(np.argmax([hi[d] - lo[d] for d in range(3)])), 0)
        d, side = arg
        if side == 0:
            lo[d] += 1
        else:
            hi[d] -= 1


# ------------------------------------------------- one-point statistics
def one_point(cube, delta_max=100.0, chunk=16):
    """Clumping factors, mean temperatures, the T-Delta histogram, the bulk velocity; sums in
    float64 over z-chunks."""
    nx, ny, nz = cube.shape
    n = nx * ny * nz
    s = dict(rho=0.0, rho2=0.0, hii=0.0, hii2=0.0, hi=0.0, T=0.0, rhoT=0.0, ncut=0, hii_c=0.0, hii2_c=0.0)
    vsum, mvsum, v2 = np.zeros(3), np.zeros(3), np.zeros(3)
    have_v = all(k in cube.f for k in ("vx", "vy", "vz"))
    for k0 in range(0, nz, chunk):
        sl = (slice(None), slice(None), slice(k0, min(k0 + chunk, nz)))
        rho = np.asarray(cube.f["rho"][sl], dtype=np.float64)
        x = np.asarray(cube.f["xHI"][sl], dtype=np.float64)
        T = np.asarray(cube.f["temp"][sl], dtype=np.float64)
        hii = rho * (1 - x)
        s["rho"] += rho.sum()
        s["rho2"] += (rho * rho).sum()
        s["hii"] += hii.sum()
        s["hii2"] += (hii * hii).sum()
        s["hi"] += (rho * x).sum()
        s["T"] += T.sum()
        s["rhoT"] += (rho * T).sum()
        m = rho < delta_max
        s["ncut"] += int(m.sum())
        s["hii_c"] += hii[m].sum()
        s["hii2_c"] += (hii[m] ** 2).sum()
        if have_v:
            for d, name in enumerate(("vx", "vy", "vz")):
                v = np.asarray(cube.f[name][sl], dtype=np.float64)
                vsum[d] += v.sum()
                mvsum[d] += (rho * v).sum()
                v2[d] += (v * v).sum()
    mean_rho = s["rho"] / n
    out = {
        "ncell": n,
        "mean_rho": mean_rho,
        "C_gas": (s["rho2"] / n) / mean_rho ** 2,
        # (not given for neutral gas: below an ionized mass fraction of 1e-4, n_HII is the
        # rounding of 1 - x_HI in float32)
        "C_HII": (s["hii2"] / n) / (s["hii"] / n) ** 2 if s["hii"] > 1e-4 * s["rho"] else None,
        "C_HII_cut": (s["hii2_c"] / s["ncut"]) / (s["hii_c"] / s["ncut"]) ** 2 if s["hii_c"] > 1e-4 * s["rho"] else None,
        "delta_max": delta_max,
        "frac_below_delta_max": s["ncut"] / n,
        "xHI_V": 1 - s["hii"] / s["rho"] if False else None,  # (set below)
        "T_V": s["T"] / n,
        "T_M": s["rhoT"] / s["rho"],
        "mean_nHI": s["hi"] / n * cube.nH_mean,
    }
    out["xHI_M"] = s["hi"] / s["rho"]
    # the volume-weighted neutral fraction needs its own sum
    xs = 0.0
    for k0 in range(0, nz, chunk):
        xs += np.asarray(cube.f["xHI"][:, :, k0:k0 + chunk], dtype=np.float64).sum()
    out["xHI_V"] = xs / n
    if have_v:
        vb = vsum / n
        out["v_bulk"] = vb.tolist()
        out["v_bulk_mass"] = (mvsum / s["rho"]).tolist()
        out["v2_minus_bulk"] = (v2 / n - vb * vb).tolist()  # per component, (km/s)^2
    # T-Delta (Delta relative to the cube's mean density)
    cnt = np.zeros((TD_ND, TD_NT), dtype=np.int64)
    mass = np.zeros((TD_ND, TD_NT))
    for k0 in range(0, nz, chunk):
        sl = (slice(None), slice(None), slice(k0, min(k0 + chunk, nz)))
        d = np.asarray(cube.f["rho"][sl], dtype=np.float64).ravel() / mean_rho
        T = np.asarray(cube.f["temp"][sl], dtype=np.float64).ravel()
        with np.errstate(divide="ignore", invalid="ignore"):
            iD = np.clip(np.floor((np.log10(d) - TD_D0) / TD_BIN), 0, TD_ND - 1)
            iT = np.clip(np.floor((np.log10(T) - TD_T0) / TD_BIN), 0, TD_NT - 1)
        iD = np.nan_to_num(iD).astype(np.int64)
        iT = np.nan_to_num(iT).astype(np.int64)
        idx = iD * TD_NT + iT
        cnt += np.bincount(idx, minlength=TD_ND * TD_NT).reshape(TD_ND, TD_NT)
        mass += np.bincount(idx, weights=d, minlength=TD_ND * TD_NT).reshape(TD_ND, TD_NT)
    return out, cnt, mass


# --------------------------------------------------- the energy spectrum
def hann(n):
    """The periodic Hann window sampled at the cell centres."""
    return 0.5 * (1 - np.cos(2 * np.pi * (np.arange(n) + 0.5) / n))


def energy_spectrum(cube, nbins=24, level_frac=0.01):
    """E(k) per component of v - v_bulk under a separable Hann window; see the module text."""
    nx, ny, nz = cube.shape
    dx = cube.cell_ckpch
    w = [hann(nx), hann(ny), hann(nz)]
    w2 = np.mean(w[0] ** 2) * np.mean(w[1] ** 2) * np.mean(w[2] ** 2)
    kx = 2 * np.pi * np.fft.fftfreq(nx, d=dx)
    ky = 2 * np.pi * np.fft.fftfreq(ny, d=dx)
    kz = 2 * np.pi * np.fft.rfftfreq(nz, d=dx)
    kf = [2 * np.pi / (m * dx) for m in (nx, ny, nz)]
    knyq = np.pi / dx
    edges = np.logspace(np.log10(max(kf)), np.log10(knyq), nbins + 1)
    # each mode of the half-space transform counts twice, except k_z = 0 and (even nz) the Nyquist plane
    mult = np.full(kz.size, 2.0)
    mult[0] = 1.0
    if nz % 2 == 0:
        mult[-1] = 1.0
    ntot = float(nx) * ny * nz
    E = np.zeros((3, nbins))
    cnt = np.zeros(nbins)
    kacc = np.zeros(nbins)
    kyz = ky[:, None] ** 2 + kz[None, :] ** 2
    wsum = w[0].sum() * w[1].sum() * w[2].sum()
    vbw, v2w = np.zeros(3), np.zeros(3)
    for d, name in enumerate(("vx", "vy", "vz")):
        v = np.asarray(cube.f[name], dtype=np.float64)
        v *= w[0][:, None, None]
        v *= w[1][None, :, None]
        v *= w[2][None, None, :]
        # the window-weighted mean velocity is the bulk velocity removed: the
        # windowed field then has no k = 0 component to leak
        vbw[d] = v.sum() / wsum
        v -= vbw[d] * (w[0][:, None, None] * w[1][None, :, None] * w[2][None, None, :])
        v2w[d] = (v * v).sum() / ntot / w2
        vh = np.fft.rfftn(v)
        del v
        for i in range(nx):  # shell sums plane by plane (memory)
            kk = np.sqrt(kx[i] ** 2 + kyz)
            p = (vh[i].real ** 2 + vh[i].imag ** 2) * mult[None, :]
            b = np.searchsorted(edges, kk.ravel(), side="right") - 1
            # the fundamental bin's lower edge and the Nyquist's upper edge are inclusive
            b[np.isclose(kk.ravel(), edges[-1])] = nbins - 1
            ok = (b >= 0) & (b < nbins)
            E[d] += np.bincount(b[ok], weights=p.ravel()[ok], minlength=nbins)
            if d == 0:
                m = np.broadcast_to(mult[None, :], kk.shape).ravel()
                cnt += np.bincount(b[ok], weights=m[ok], minlength=nbins)
                kacc += np.bincount(b[ok], weights=(m * kk.ravel())[ok], minlength=nbins)
        del vh
    dk = np.diff(edges)
    # sum over modes of |v_hat|^2 / N^2 = <(w v)^2>; divided by <w^2>: the estimate of <v^2>
    E = E / ntot ** 2 / w2 / 2 / dk[None, :]
    kmean = np.where(cnt > 0, kacc / np.maximum(cnt, 1), np.sqrt(edges[:-1] * edges[1:]))
    # the trusted range
    lev = np.asarray(cube.f["level"])
    fr = np.bincount(lev.ravel(), minlength=cube.finest + 1) / lev.size
    coarsest = min([l for l in range(cube.finest + 1) if fr[l] > level_frac] or [cube.finest])
    return {
        "k": kmean.tolist(), "k_edges": edges.tolist(), "modes": cnt.tolist(),
        "E_x": E[0].tolist(), "E_y": E[1].tolist(), "E_z": E[2].tolist(), "E": E.sum(axis=0).tolist(),
        "k_fundamental": kf, "k_nyquist": knyq,
        "k_trust_lo": 4 * max(kf), "k_trust_hi": knyq / 2 ** (cube.finest - coarsest),
        "level_fractions": fr.tolist(),
        "window": "hann, apodized (no zero padding), window-weighted mean velocity subtracted",
        "window_mean_square": w2, "v_bulk_windowed": vbw.tolist(),
        # <w^2 |v - v_bulk|^2> / <w^2> per component, (km/s)^2: what sum E dk adds up to, less the
        # modes beyond the Nyquist sphere
        "v2_windowed": v2w.tolist(),
    }


def fit_slope(k, E, k0, k1):
    k, E = np.asarray(k), np.asarray(E)
    m = (k >= k0) & (k <= k1) & (E > 0)
    if m.sum() < 3:
        return None
    return float(np.polyfit(np.log(k[m]), np.log(E[m]), 1)[0])


def cosmic_time_myr(z, om, h):
    """Age of a flat matter + Lambda universe at z [Myr]."""
    ol = 1 - om
    a = 1 / (1 + z)
    t = 2 / (3 * np.sqrt(ol)) * np.arcsinh(np.sqrt(ol / om) * a ** 1.5) / (H0_CGS * h)
    return t / MYR


def turnover(cube, spec, z_re=None):
    """u', the integral scale, tau_eddy, tau(k) and N_tau; see the module text for the definitions."""
    k, E, dk = np.asarray(spec["k"]), np.asarray(spec["E"]), np.diff(spec["k_edges"])
    m = (E > 0) & (k >= spec["k_trust_lo"])
    if m.sum() < 2:
        m = E > 0
    if not m.any():  # gas at rest in the bulk frame
        return None
    etot = (E[m] * dk[m]).sum()                      # <v^2>/2, (km/s)^2
    u1 = np.sqrt(2 * etot / 3)                       # km/s
    lint_c = 3 * np.pi / 4 * (E[m] / k[m] * dk[m]).sum() / etot   # comoving kpc/h
    to_proper = 1 / cube.hub / (1 + cube.z)
    lint = lint_c * to_proper                        # proper kpc
    kms_to_kpc_per_myr = 1e5 * MYR / KPC
    tau = lint / (u1 * kms_to_kpc_per_myr)           # Myr
    with np.errstate(divide="ignore", invalid="ignore"):
        vl = np.sqrt(2 * k * E)
        tau_k = (2 * np.pi / k * to_proper) / (vl * kms_to_kpc_per_myr)
    out = {"u_rms_1d": float(u1), "L_int_kpc": float(lint), "tau_eddy_myr": float(tau),
           "tau_k_myr": [float(x) if np.isfinite(x) else None for x in tau_k],
           "k_range": [float(k[m].min()), float(k[m].max())]}
    if z_re is not None:
        dt = cosmic_time_myr(cube.z, cube.om, cube.hub) - cosmic_time_myr(z_re, cube.om, cube.hub)
        out.update(z_re=z_re, dt_myr=float(dt), N_tau=float(dt / tau))
    return out


# -------------------------------------------------- the mean free path
def mean_free_path(cube, nskew=4096, seed=1, ion_thresh=0.01, nr=48):
    """<F(r)> along axis-parallel skewers and the mean free paths; see the module text."""
    rng = np.random.default_rng(seed)
    c = SIGMA_912 * cube.nH_mean * cube.cell_cm      # tau per cell per unit rho x_HI
    cell_kpc = cube.cell_cm / KPC
    hmin = min(cube.shape) // 2
    if hmin < 1:
        return None
    rs = np.unique(np.round(np.logspace(0, np.log10(hmin), nr)).astype(int))
    rs = rs[rs <= hmin]
    acc = {"all": [np.zeros(rs.size), np.zeros(rs.size)], "ionized": [np.zeros(rs.size), np.zeros(rs.size)]}
    for ax in range(3):
        na, nb = [cube.shape[d] for d in range(3) if d != ax]
        ncol = na * nb
        pick = np.arange(ncol) if ncol <= nskew else np.sort(rng.choice(ncol, nskew, replace=False))
        ia, ib = pick // nb, pick % nb
        idx = [None, None, None]
        oth = [d for d in range(3) if d != ax]
        idx[oth[0]], idx[oth[1]] = ia, ib
        cols = []
        for name in ("rho", "xHI"):
            a = cube.f[name]
            if ax == 0:
                cols.append(np.asarray(a[:, ia, ib], dtype=np.float64).T)
            elif ax == 1:
                cols.append(np.asarray(a[ia, :, ib], dtype=np.float64))
            else:
                cols.append(np.asarray(a[ia, ib, :], dtype=np.float64))
        rho, x = cols
        n = rho.shape[1]
        h = n // 2
        for direction in (1, -1):
            t = (c * rho * x)[:, ::direction]
            xi = x[:, ::direction]
            cum = np.concatenate([np.zeros((t.shape[0], 1)), np.cumsum(t, axis=1)], axis=1)
            ion = xi[:, :h] < ion_thresh
            for q, r in enumerate(rs):
                if r > h:
                    break
                F = np.exp(-(cum[:, r:r + h] - cum[:, :h]))
                acc["all"][0][q] += F.sum()
                acc["all"][1][q] += F.size
                acc["ionized"][0][q] += F[ion].sum()
                acc["ionized"][1][q] += ion.sum()
    out = {"r_kpc": (rs * cell_kpc).tolist(), "sigma_912": SIGMA_912, "r_max_kpc": float(hmin * cell_kpc)}
    for key, (fs, ns) in acc.items():
        if ns[0] == 0:
            out[key] = None
            continue
        ok = ns > 0
        F = np.where(ok, fs / np.maximum(ns, 1), np.nan)
        r = rs[ok] * cell_kpc
        Fv = F[ok]
        lam_e = None
        below = np.nonzero(Fv <= np.exp(-1))[0]
        if below.size:
            j = below[0]
            if j == 0:
                lam_e = float(r[0] * 1.0 / max(-np.log(max(Fv[0], 1e-300)), 1e-300))
            else:
                l0, l1 = np.log(Fv[j - 1]), np.log(max(Fv[j], 1e-300))
                lam_e = float(r[j - 1] + (r[j] - r[j - 1]) * (-1 - l0) / (l1 - l0))
        lam_fit = float(-r[-1] / np.log(Fv[-1])) if 0 < Fv[-1] < 1 else None
        out[key] = {"F": [float(v) for v in Fv], "nstart": int(ns[0]), "lambda_e_kpc": lam_e,
                    "lambda_fit_kpc": lam_fit}
    return out


# ------------------------------------------------------------- driver
def analyse(cube, args):
    res = {"redshift": cube.z, "shape": list(cube.shape), "finest": cube.finest,
           "cell_ckpc_h": cube.cell_ckpch, "cell_proper_kpc": cube.cell_cm / KPC}
    lev = np.asarray(cube.f["level"])
    res["fraction_on_finest"] = float((lev == cube.finest).mean())
    op, cnt, mass = one_point(cube, args.delta_max)
    res.update(op)
    res["lambda_kappa_kpc"] = (1 / (SIGMA_912 * op["mean_nHI"]) / KPC) if op["mean_nHI"] > 0 else None
    res["tdelta"] = {"log10_delta0": TD_D0, "log10_T0": TD_T0, "bin": TD_BIN, "count": cnt.tolist(),
                     "mass": mass.tolist()}
    if "v_bulk" in op:
        spec = energy_spectrum(cube, args.nbins)
        # the default fit: the lower part of the trusted range (away from the grid scale), at
        # least a factor 2 in k where the range allows
        k0, k1 = args.fit_range if args.fit_range else (
            spec["k_trust_lo"], min(spec["k_trust_hi"], max(spec["k_trust_hi"] / 4, 2 * spec["k_trust_lo"])))
        spec["fit_range"] = [k0, k1]
        spec["slope"] = fit_slope(spec["k"], spec["E"], k0, k1)
        res["spectrum"] = spec
        res["turnover"] = turnover(cube, spec, args.z_re)
    res["mfp"] = mean_free_path(cube, args.nskew)
    return res


def summary(res):
    L = [f"z = {res['redshift']:.4f}, cube {res['shape']}, {res['fraction_on_finest']:.4f} of the cells on the finest level",
         f"clumping: C_gas = {res['C_gas']:.4f}, C_HII = {res['C_HII']}, C_HII(rho < {res['delta_max']:g}) = {res['C_HII_cut']}",
         f"x_HI: volume {res['xHI_V']:.4e}, mass {res['xHI_M']:.4e}; T: volume {res['T_V']:.4e} K, mass {res['T_M']:.4e} K"]
    if "spectrum" in res:
        s, t = res["spectrum"], res["turnover"]
        L.append(f"E(k): trusted for k = {s['k_trust_lo']:.4g} to {s['k_trust_hi']:.4g} h/kpc (comoving); slope "
                 f"{s['slope']} over {s['fit_range'][0]:.4g} to {s['fit_range'][1]:.4g}")
        if t:
            L.append(f"turnover: u' = {t['u_rms_1d']:.4g} km/s, L_int = {t['L_int_kpc']:.4g} proper kpc, tau_eddy = "
                     f"{t['tau_eddy_myr']:.4g} Myr" + (f", N_tau = {t['N_tau']:.3g} since z_re = {t['z_re']}" if "N_tau" in t else ""))
    m = res["mfp"]
    if m:
        for key in ("all", "ionized"):
            if m[key]:
                L.append(f"mfp 912 A ({key} starts): lambda_e = {m[key]['lambda_e_kpc']} kpc, lambda_fit = "
                         f"{m[key]['lambda_fit_kpc']} kpc (measured to {m['r_max_kpc']:.4g} kpc)")
        L.append(f"mfp 912 A from the mean opacity: {res['lambda_kappa_kpc']} proper kpc")
    return "\n".join(L)


# ----------------------------------------------------------- self-test
def synth_header(n, box_mpch=0.2, z=6.0, finest=2, nbase=None):
    h, om = 0.7, 0.27
    nf = nbase if nbase else n
    cell_cm = box_mpch / h / (1 + z) * 3.08560e24 / nf
    nH = 1.878e-29 * 0.045 * h * h * 0.76 / 1.6726e-24 * (1 + z) ** 3
    return {"redshift": repr(z), "finest": str(finest), "hubble0": repr(h), "omegam": repr(om),
            "cell_cm": repr(cell_cm), "nH_mean": repr(nH), "box": repr(box_mpch), "n": str(nf),
            "nx": str(n), "ny": str(n), "nz": str(n), "fields": "rho temp xHI gammaHI vx vy vz"}


def kolmogorov_field(n, dx, slope, rng):
    """Three independent periodic Gaussian fields with E(k) ~ k^slope on an n^3 grid."""
    k1 = 2 * np.pi * np.fft.fftfreq(n, d=dx)
    kz = 2 * np.pi * np.fft.rfftfreq(n, d=dx)
    kk = np.sqrt(k1[:, None, None] ** 2 + k1[None, :, None] ** 2 + kz[None, None, :] ** 2)
    kk[0, 0, 0] = 1.0
    amp = kk ** ((slope - 2) / 2)  # E(k) ~ k^2 |v_k|^2
    amp[0, 0, 0] = 0.0
    out = []
    for _ in range(3):
        f = np.fft.irfftn(np.fft.rfftn(rng.standard_normal((n, n, n))) * amp, s=(n, n, n), axes=(0, 1, 2))
        out.append(f / f.std())
    return out


def selftest():
    fails = []

    def check(name, ok, detail=""):
        print(f"  {'ok  ' if ok else 'FAIL'} {name} {detail}")
        if not ok:
            fails.append(name)

    class A:
        delta_max, nbins, fit_range, z_re, nskew = 100.0, 24, None, 7.0, 4096

    rng = np.random.default_rng(7)
    # 1. uniform gas at rest, uniform x_HI: C = 1, the analytic mean free path, the T-Delta bin
    n = 32
    hd = synth_header(n, box_mpch=0.4)
    x0, rho0, T0 = 2e-4, 1.5, 1.2e4
    f = {"rho": np.full((n, n, n), rho0, np.float32), "xHI": np.full((n, n, n), x0, np.float32),
         "temp": np.full((n, n, n), T0, np.float32), "gammaHI": np.zeros((n, n, n), np.float32),
         "level": np.full((n, n, n), 2, np.uint8)}
    for name in ("vx", "vy", "vz"):
        f[name] = np.full((n, n, n), 30.0, np.float32)
    cu = Cube(arrays=f, header=hd)
    r = analyse(cu, A)
    lam = 1 / (SIGMA_912 * float(np.float32(rho0)) * float(np.float32(x0)) * cu.nH_mean) / KPC
    check("uniform: C_gas = C_HII = 1", abs(r["C_gas"] - 1) < 1e-6 and abs(r["C_HII"] - 1) < 1e-6,
          f"({r['C_gas']:.8f}, {r['C_HII']:.8f})")
    check("uniform: T_V = T_M = T0", abs(r["T_V"] / T0 - 1) < 1e-6 and abs(r["T_M"] / T0 - 1) < 1e-6)
    cnt = np.array(r["tdelta"]["count"])
    iD, iT = int(np.floor((0 - TD_D0) / TD_BIN)), int(np.floor(np.log10(T0) / TD_BIN))
    check("uniform: T-Delta in one bin", cnt[iD, iT] == n ** 3 or cnt[iD - 1, iT] == n ** 3)
    check("uniform: bulk velocity removed, E = 0", max(r["spectrum"]["E"]) < 1e-8 and abs(r["v_bulk"][0] - 30) < 1e-4)
    m = r["mfp"]["all"]
    rmax = r["mfp"]["r_max_kpc"]
    check("uniform: lambda_kappa analytic", abs(r["lambda_kappa_kpc"] / lam - 1) < 1e-5, f"({lam:.4f} kpc)")
    check("uniform: optically thin within the cube, lambda_fit analytic",
          lam > rmax and m["lambda_e_kpc"] is None and abs(m["lambda_fit_kpc"] / lam - 1) < 1e-6,
          f"(fit {m['lambda_fit_kpc']:.4f}, r_max {rmax:.4f})")
    # 2. more neutral: the 1/e crossing inside the cube
    x1 = float(np.float32(x0 * lam / (0.3 * rmax)))
    f2 = dict(f)
    f2["xHI"] = np.full((n, n, n), x1, np.float32)
    r2 = analyse(Cube(arrays=f2, header=hd), A)
    lam2 = 1 / (SIGMA_912 * float(np.float32(rho0)) * x1 * cu.nH_mean) / KPC
    m2 = r2["mfp"]["all"]
    check("uniform: lambda_e analytic", m2["lambda_e_kpc"] is not None and abs(m2["lambda_e_kpc"] / lam2 - 1) < 1e-3,
          f"({m2['lambda_e_kpc']:.5f} vs {lam2:.5f} kpc)")
    check("uniform: no ionized start above the threshold", (r2["mfp"]["ionized"] is None) == (x1 >= 0.01))
    # 3. lognormal density, half neutral: the clumping factors against direct sums
    g = rng.standard_normal((n, n, n))
    rho = np.exp(0.8 * g).astype(np.float32)
    xh = np.where(rng.random((n, n, n)) < 0.5, 1.0, 1e-4).astype(np.float32)
    f3 = dict(f)
    f3["rho"], f3["xHI"] = rho, xh
    r3 = analyse(Cube(arrays=f3, header=hd), A)
    r64, hii = rho.astype(np.float64), rho.astype(np.float64) * (1 - xh.astype(np.float64))
    check("lognormal: C_gas", abs(r3["C_gas"] / ((r64 ** 2).mean() / r64.mean() ** 2) - 1) < 1e-10,
          f"({r3['C_gas']:.4f}; exp(sigma^2) = {np.exp(0.64):.4f})")
    check("lognormal: C_HII", abs(r3["C_HII"] / ((hii ** 2).mean() / hii.mean() ** 2) - 1) < 1e-10, f"({r3['C_HII']:.4f})")
    check("lognormal: T-Delta counts and mass", np.array(r3["tdelta"]["count"]).sum() == n ** 3 and
          abs(np.array(r3["tdelta"]["mass"]).sum() / n ** 3 - 1) < 1e-10)
    # 4. a Kolmogorov velocity field: periodic on 96^3, the cube a non-periodic 64^3 part with a bulk velocity
    nb, nc = 96, 64
    hd4 = synth_header(nc, box_mpch=0.3, nbase=nb)
    dx = float(hd4["box"]) * 1e3 / nb
    v = kolmogorov_field(nb, dx, -5.0 / 3, rng)
    f4 = {"rho": np.ones((nc, nc, nc), np.float32), "xHI": np.full((nc, nc, nc), 1e-4, np.float32),
          "temp": np.full((nc, nc, nc), 1e4, np.float32), "gammaHI": np.zeros((nc, nc, nc), np.float32),
          "level": np.full((nc, nc, nc), 2, np.uint8)}
    bulk = (40.0, -15.0, 5.0)
    for d, name in enumerate(("vx", "vy", "vz")):
        f4[name] = (10 * v[d][:nc, :nc, :nc] + bulk[d]).astype(np.float32)
    cu4 = Cube(arrays=f4, header=hd4)
    r4 = analyse(cu4, A)
    s4 = r4["spectrum"]
    slope = fit_slope(s4["k"], s4["E"], s4["k_trust_lo"], s4["k_trust_hi"] / 2)
    check("Kolmogorov: slope -5/3 recovered in the trusted range", slope is not None and abs(slope + 5.0 / 3) < 0.15,
          f"(slope {slope:.3f}, k = {s4['k_trust_lo']:.3f} to {s4['k_trust_hi'] / 2:.3f} h/kpc)")
    for d, name in enumerate(("E_x", "E_y", "E_z")):
        sx = fit_slope(s4["k"], s4[name], s4["k_trust_lo"], s4["k_trust_hi"] / 2)
        check(f"Kolmogorov: slope of {name}", abs(sx + 5.0 / 3) < 0.25, f"({sx:.3f})")
    etot = (np.array(s4["E"]) * np.diff(s4["k_edges"])).sum()
    v2w = sum(s4["v2_windowed"]) / 2
    v2 = sum(r4["v2_minus_bulk"]) / 2
    check("Kolmogorov: sum E dk = the window-weighted <|v - v_bulk|^2>/2 within 3 %", abs(etot / v2w - 1) < 0.03,
          f"(ratio {etot / v2w:.4f}; to the unweighted variance of the cube {etot / v2:.3f}: a red spectrum, one realisation)")
    check("Kolmogorov: the unweighted variance within a factor 2", 0.5 < etot / v2 < 2)
    t4 = r4["turnover"]
    check("Kolmogorov: turnover numbers finite", all(np.isfinite([t4["u_rms_1d"], t4["L_int_kpc"], t4["tau_eddy_myr"], t4["N_tau"]]))
          and t4["N_tau"] > 0, f"(u' {t4['u_rms_1d']:.2f} km/s, L {t4['L_int_kpc']:.3f} kpc, tau {t4['tau_eddy_myr']:.2f} Myr)")
    # a single mode: all its power in the bin of its wavenumber
    f5 = dict(f4)
    xx = (np.arange(nc) + 0.5) * dx
    kmode = 2 * np.pi * 8 / (nc * dx)
    f5["vx"] = (7 * np.sin(kmode * xx)[:, None, None] * np.ones((nc, nc, nc))).astype(np.float32)
    f5["vy"] = np.zeros((nc, nc, nc), np.float32)
    f5["vz"] = np.zeros((nc, nc, nc), np.float32)
    r5 = analyse(Cube(arrays=f5, header=hd4), A)
    s5 = r5["spectrum"]
    E5, e5 = np.array(s5["E"]), np.array(s5["k_edges"])
    ib = int(np.searchsorted(e5, kmode) - 1)
    part = (E5 * np.diff(e5))[max(ib - 2, 0):ib + 3].sum()
    check("single mode: power at its wavenumber, sum E dk = A^2/4 (Hann: within 30 %)",
          part / (E5 * np.diff(e5)).sum() > 0.95 and abs((E5 * np.diff(e5)).sum() / (49 / 4) - 1) < 0.3,
          f"(sum {((E5 * np.diff(e5)).sum()):.3f} vs {49 / 4:.3f})")
    # 5. the trusted range and --finest-only with coarse cells at one side
    f6 = dict(f4)
    lev = np.full((nc, nc, nc), 2, np.uint8)
    lev[:6] = 1
    lev[:, :, -3:] = 1
    f6["level"] = lev
    cu6 = Cube(arrays=f6, header=hd4)
    s6 = energy_spectrum(cu6)
    check("coarse cells: k_trust_hi is the coarser level's Nyquist", abs(s6["k_trust_hi"] / (s6["k_nyquist"] / 2) - 1) < 1e-12)
    lo, hi = crop_to_finest(lev, 2)
    check("finest-only crop", lo == [6, 0, 0] and hi == [nc, nc, nc - 3], f"({lo}, {hi})")
    c6 = cu6.crop(lo, hi)
    check("cropped cube all finest", c6.shape == (nc - 6, nc, nc - 3) and bool((np.asarray(c6.f['level']) == 2).all()))
    # 6. the file round trip (header and Fortran order)
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        os.makedirs(os.path.join(td, "Zoom"))
        tag = "z=06.0000"
        a = (np.arange(4 * 5 * 6, dtype=np.float32).reshape((4, 5, 6), order="F") + 1)
        with open(os.path.join(td, "Zoom", f"cube.{tag}.txt"), "w") as fo:
            hh = dict(synth_header(4))
            hh.update(nx="4", ny="5", nz="6", fields="rho temp xHI")
            fo.write("# test\n" + "".join(f"{k} = {v}\n" for k, v in hh.items()))
        for name in ("rho", "temp", "xHI"):
            a.ravel(order="F").tofile(os.path.join(td, "Zoom", f"{name}.{tag}"))
        np.full(120, 2, np.uint8).tofile(os.path.join(td, "Zoom", f"level.{tag}"))
        cf = Cube(td, tag)
        check("files: Fortran order", cf.shape == (4, 5, 6) and cf.f["rho"][1, 0, 0] == 2 and cf.f["rho"][0, 1, 0] == 5
              and cf.f["rho"][0, 0, 1] == 21)
    print("zoom_region_stats selftest:", "FAILED " + ", ".join(fails) if fails else "all passed")
    return 1 if fails else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("zoomdir", nargs="?")
    ap.add_argument("--tag")
    ap.add_argument("--out")
    ap.add_argument("--finest-only", action="store_true")
    ap.add_argument("--nbins", type=int, default=24)
    ap.add_argument("--fit-range", type=float, nargs=2)
    ap.add_argument("--z-re", type=float)
    ap.add_argument("--nskew", type=int, default=4096)
    ap.add_argument("--delta-max", type=float, default=100.0)
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest())
    if not a.zoomdir or not a.tag:
        ap.error("ZOOMDIR and --tag are needed")
    cube = Cube(a.zoomdir, a.tag)
    if a.finest_only:
        lo, hi = crop_to_finest(cube.f["level"], cube.finest)
        if min(h - l for l, h in zip(lo, hi)) < 8:
            sys.exit(f"--finest-only: the all-finest box {lo} .. {hi} is too small")
        cube = cube.crop(lo, hi)
        print(f"finest-only: cells {lo} .. {hi} of the cube")
    res = analyse(cube, a)
    print(summary(res))
    if a.out:
        with open(a.out, "w") as fo:
            json.dump(res, fo)
        print("wrote", a.out)


if __name__ == "__main__":
    main()
