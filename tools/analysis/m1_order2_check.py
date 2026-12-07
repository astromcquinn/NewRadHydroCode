#!/usr/bin/env python3
"""An independent M1 transport solver for the constant-opacity test of
tools/analysis/moment_transfer.cpp, to check the grid-axis beams of
moment_order = 2 (docs/rt_moments.md sections 10.5 and 10.7).

It shares no code with the solver (numpy, double precision, N and F only) and
runs the same test: per step nsub subcycles of transport with Courant number
1/nsub (one cell of light travel), then the sources (N += L, isotropic: the
driver's inject = 1), then N, F *= exp(-1/lambda). The source field is read
from PREFIX.L of a moment_transfer run, so the two can be compared cell by
cell; the result goes to OUT.L, OUT.N in the driver's format, for
moment_point_source.py.

  m1_order2_check.py N lambda nsteps SRC_PREFIX OUT_PREFIX [options]

  --order 1|2        piecewise constant or linear reconstruction (default 2)
  --limiter mc|minmod|vanleer|none     slope limiter (default mc, the solver's)
  --recon comp|scaled
        comp    the solver's: the slope of each component limited on its own;
                a face state with |F| > N is clamped (F rescaled to |F| = N)
        scaled  the slopes of a cell along an axis are multiplied by one
                factor theta in [0, 1], the largest for which both face states
                have |F| <= N. No clamp is needed: with realizable face
                states and C <= 1/6 the GLF update is a convex combination of
                realizable states.
  --flux glf|hll
        glf     Phi = (f_L + f_R)/2 - (U_R - U_L)/2 (the solver's; speed c)
        hll     Harten-Lax-van Leer with the smallest and largest
                characteristic speed of the M1 system, from a table in
                (|F|/N, the cosine of F to the face normal) made here from
                the numerical Jacobian of the closure
  --time heun|split
        heun    unsplit in the three axes, two stages (the solver's)
        split   one axis at a time (two-stage each), in the order xyz, zyx
                on alternate subcycles
  --nsub n           subcycles per step (default 6; 4 for --order 1 as the solver)

The log (stderr) gives the fraction of face states and of cells that the
realizability clamp changed, summed over the run.
"""
import argparse
import sys

import numpy as np


def chi_of(f):
    return (3 + 4 * f * f) / (5 + 2 * np.sqrt(4 - 3 * f * f))


def pressure_col(n, fv, d, clip=True):
    """P_id, i = 0..2, of the M1 closure for the states (n, fv[0..2])."""
    fn = np.sqrt(fv[0] ** 2 + fv[1] ** 2 + fv[2] ** 2)
    pos = n > 0
    ns = np.where(pos, n, 1.0)
    f = fn / ns
    if clip:
        f = np.minimum(f, 1.0)
    chi = chi_of(f)
    a, b = (1 - chi) / 2, (3 * chi - 1) / 2
    fs = np.where(fn > 0, fn, 1.0)
    ud = fv[d] / fs
    out = []
    for i in range(3):
        p = b * (fv[i] / fs) * ud
        if i == d:
            p = p + a
        out.append(np.where(pos, n * p, 0.0))
    return out


def speed_table(nf=201, nmu=201):
    """min and max eigenvalue of d(F_x, P_xx, P_xy, P_xz)/d(N, F_x, F_y, F_z) at N = 1,
    F = f (mu, sqrt(1 - mu^2), 0), on a grid in f (0..1) and mu (-1..1)."""
    fg = np.linspace(0, 1, nf)
    mg = np.linspace(-1, 1, nmu)
    f, mu = np.meshgrid(fg, mg, indexing="ij")
    u0 = np.stack([np.ones_like(f), f * mu, f * np.sqrt(np.clip(1 - mu * mu, 0, 1)), np.zeros_like(f)])

    def flux(u):
        p = pressure_col(u[0], u[1:], 0, clip=False)
        return np.stack([u[1], p[0], p[1], p[2]])

    h = 1e-6
    jac = np.empty(f.shape + (4, 4))
    for j in range(4):
        up, um = u0.copy(), u0.copy()
        up[j] += h
        um[j] -= h
        jac[..., :, j] = np.moveaxis((flux(up) - flux(um)) / (2 * h), 0, -1)
    ev = np.linalg.eigvals(jac)
    imag = np.abs(ev.imag).max()
    ev = np.clip(ev.real, -1, 1)
    return fg, mg, ev.min(-1), ev.max(-1), imag


class Speeds:
    def __init__(self):
        self.fg, self.mg, self.lo, self.hi, imag = speed_table()
        i0, im, i1 = 0, len(self.mg) // 2, len(self.mg) - 1
        print(f"speed table: max |Im lambda| {imag:.2e}; f = 0: {self.lo[0, im]:.4f}, {self.hi[0, im]:.4f} "
              f"(-+1/sqrt 3 = 0.5774); f = 1: mu = 1: {self.lo[-1, i1]:.4f}, {self.hi[-1, i1]:.4f}; "
              f"mu = 0: {self.lo[-1, im]:.4f}, {self.hi[-1, im]:.4f}; mu = -1: {self.lo[-1, i0]:.4f}, "
              f"{self.hi[-1, i0]:.4f}; f = 0.5, mu = 1: {self.lo[100, i1]:.4f}, {self.hi[100, i1]:.4f}",
              file=sys.stderr)

    def __call__(self, n, fv, d):
        fn = np.sqrt(fv[0] ** 2 + fv[1] ** 2 + fv[2] ** 2)
        pos = n > 0
        f = np.where(pos, np.minimum(fn / np.where(pos, n, 1.0), 1.0), 0.0)
        mu = np.where(fn > 0, fv[d] / np.where(fn > 0, fn, 1.0), 0.0)
        x = f * (len(self.fg) - 1)
        y = (mu + 1) * 0.5 * (len(self.mg) - 1)
        i = np.minimum(x.astype(int), len(self.fg) - 2)
        j = np.minimum(y.astype(int), len(self.mg) - 2)
        tx, ty = x - i, y - j

        def interp(t):
            return ((1 - tx) * (1 - ty) * t[i, j] + tx * (1 - ty) * t[i + 1, j]
                    + (1 - tx) * ty * t[i, j + 1] + tx * ty * t[i + 1, j + 1])

        return interp(self.lo), interp(self.hi)


def slope(dl, dr, limiter):
    if limiter == "none":
        return 0.5 * (dl + dr)
    same = dl * dr > 0
    if limiter == "minmod":
        s = np.where(np.abs(dl) < np.abs(dr), dl, dr)
    elif limiter == "vanleer":
        s = 2 * dl * dr / np.where(same, dl + dr, 1.0)
    else:  # monotonized central
        c = 0.5 * (dl + dr)
        m = 2.0 * np.where(np.abs(dl) < np.abs(dr), dl, dr)
        s = np.where(np.abs(c) < np.abs(m), c, m)
    return np.where(same, s, 0.0)


class Solver:
    def __init__(self, a):
        self.a = a
        self.speeds = Speeds() if a.flux == "hll" else None
        self.face_clamped = self.faces = self.cell_clamped = self.cells = 0

    def clamp(self, u, count_as):
        """Realizability: N > 0 or all zero, |F| <= N. Returns the state; counts the changes."""
        n, fv = u[0], u[1:]
        fn = np.sqrt(fv[0] ** 2 + fv[1] ** 2 + fv[2] ** 2)
        empty = ~(n > 0)
        over = (~empty) & (fn > n * (1 + 1e-12))
        r = np.where(fn > n, n / np.where(fn > 0, fn, 1.0), 1.0)
        r = np.where(empty, 0.0, r)
        changed = int(np.count_nonzero(over | (empty & ((n != 0) | (fn != 0)))))
        if count_as == "face":
            self.face_clamped += changed
            self.faces += n.size
        else:
            self.cell_clamped += changed
            self.cells += n.size
        return np.stack([np.where(empty, 0.0, n), fv[0] * r, fv[1] * r, fv[2] * r])

    def face_states(self, u, d):
        """Left and right states at the face i + 1/2 along axis d (arrays indexed by i)."""
        a = self.a
        if a.order == 1:
            return u, np.roll(u, -1, axis=d + 1)
        dl = u - np.roll(u, 1, axis=d + 1)
        dr = np.roll(u, -1, axis=d + 1) - u
        s = slope(dl, dr, a.limiter)
        if a.recon == "scaled":
            theta = np.ones_like(u[0])
            g0 = u[0] ** 2 - (u[1] ** 2 + u[2] ** 2 + u[3] ** 2)
            for sign in (0.5, -0.5):
                an, bv = sign * s[0], sign * s[1:]
                qa = an**2 - (bv[0] ** 2 + bv[1] ** 2 + bv[2] ** 2)
                qb = 2 * (u[0] * an - (u[1] * bv[0] + u[2] * bv[1] + u[3] * bv[2]))
                bad = (g0 + qb + qa < 0) | (u[0] + an < 0)
                # the root of g0 + qb t + qa t^2 in [0, 1): 2 g0 / (-qb + sqrt(qb^2 - 4 qa g0))
                disc = np.sqrt(np.maximum(qb * qb - 4 * qa * np.maximum(g0, 0.0), 0.0))
                den = -qb + disc
                t = np.where(den > 0, 2 * np.maximum(g0, 0.0) / np.where(den > 0, den, 1.0), 0.0)
                # a state on the boundary (|F| = N) whose slope points inward first: the other root
                edge = (g0 <= 1e-14 * u[0] ** 2) & (qb > 0) & (qa < 0)
                t = np.where(edge, -qb / np.where(qa < 0, qa, -1.0), t)
                theta = np.where(bad, np.minimum(theta, np.clip(t, 0.0, 1.0) * (1 - 1e-12)), theta)
            s = s * theta
        left = self.clamp(u + 0.5 * s, "face")
        right = self.clamp(np.roll(u - 0.5 * s, -1, axis=d + 1), "face")
        return left, right

    def face_flux(self, u, d):
        left, right = self.face_states(u, d)

        def f(v):
            p = pressure_col(v[0], v[1:], d)
            return np.stack([v[1 + d], p[0], p[1], p[2]])

        fl, fr = f(left), f(right)
        if self.a.flux == "glf":
            return 0.5 * (fl + fr) - 0.5 * (right - left)
        lo_l, hi_l = self.speeds(left[0], left[1:], d)
        lo_r, hi_r = self.speeds(right[0], right[1:], d)
        sp = np.maximum(0.0, np.maximum(hi_l, hi_r))
        sm = np.minimum(0.0, np.minimum(lo_l, lo_r))
        w = sp - sm
        ok = w > 1e-12
        ws = np.where(ok, w, 1.0)
        return np.where(ok, (sp * fl - sm * fr + sp * sm * (right - left)) / ws, 0.5 * (fl + fr))

    def stage(self, u, c, axes):
        out = u.copy()
        for d in axes:
            phi = self.face_flux(u, d)
            out -= c * (phi - np.roll(phi, 1, axis=d + 1))
        return self.clamp(out, "cell")

    def advance(self, u, c, axes):
        if self.a.order == 1:
            return self.stage(u, c, axes)
        return 0.5 * (u + self.stage(self.stage(u, c, axes), c, axes))

    def subcycle(self, u, c, it):
        if self.a.time == "heun":
            return self.advance(u, c, (0, 1, 2))
        for d in ((0, 1, 2) if it % 2 == 0 else (2, 1, 0)):
            u = self.advance(u, c, (d,))
        return u


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("N", type=int)
    ap.add_argument("lam", type=float)
    ap.add_argument("nsteps", type=int)
    ap.add_argument("src")
    ap.add_argument("out")
    ap.add_argument("--order", type=int, default=2, choices=(1, 2))
    ap.add_argument("--limiter", default="mc", choices=("mc", "minmod", "vanleer", "none"))
    ap.add_argument("--recon", default="comp", choices=("comp", "scaled"))
    ap.add_argument("--flux", default="glf", choices=("glf", "hll"))
    ap.add_argument("--time", default="heun", choices=("heun", "split"))
    ap.add_argument("--nsub", type=int, default=0)
    a = ap.parse_args()
    nsub = a.nsub or (6 if a.order == 2 else 4)
    n = a.N
    lum = np.fromfile(a.src + ".L", dtype=np.float32).astype(float).reshape(n, n, n)
    u = np.zeros((4, n, n, n))
    surv = np.exp(-1.0 / a.lam)
    s = Solver(a)
    for step in range(a.nsteps):
        for it in range(nsub):
            u = s.subcycle(u, 1.0 / nsub, it)
        u[0] += lum
        if step == a.nsteps - 1:
            break
        u *= surv
        if step % 50 == 0 or step == a.nsteps - 2:
            print(f"step {step} photons {u[0].sum():.6g}", file=sys.stderr, flush=True)
    lum.astype(np.float32).tofile(a.out + ".L")
    u[0].astype(np.float32).tofile(a.out + ".N")
    print(f"{a.out}: order {a.order} limiter {a.limiter} recon {a.recon} flux {a.flux} time {a.time} nsub {nsub}: "
          f"faces clamped {s.face_clamped / max(s.faces, 1):.3e}, cells clamped {s.cell_clamped / max(s.cells, 1):.3e}, "
          f"min N {u[0].min():.3e}", file=sys.stderr)


if __name__ == "__main__":
    main()
