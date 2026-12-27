#!/usr/bin/env python3
"""A source that switches off (docs/sources_off.md).

usage: source_off_check.py RADHYDRO WORKDIR [--method rays|m1|otvet] [--amrex]

Uniform gas with one source at the box centre (tests/problems_full/
make_ifront.py, N = 16, fixed physics); its catalogue is empty from z = 20 on.
The run goes to z = 10. Checked:

1. rt_without_sources = 0 (the default) and = 1 are byte-identical through the
   last step with the source.
2. With 0, the original behaviour: the photons in flight and the source
   luminosity in the statistics stay at their last values, and the gas does
   not recombine.
3. With 1: the luminosity is 0, the photons in flight decay to < 1e-3 of
   their number at the switch-off, the ionized volume shrinks.
4. With 1, the recombination and cooling of the cell at the source against an
   independent integration (below), from the first output at which the photons
   are gone.
5. With 1, restarts from the last step with the source, from the first and
   the second without: byte-identical to the uninterrupted run.

The independent solution: d(x_HII, x_HeII, x_HeIII, u)/da of a gas element at
the cell's comoving density, integrated here with RK4 in small
steps of a, with the time from the Friedmann equation. The rate
fits are written out again in Python from the forms and references listed in
src/rt_rates.cpp (Hui & Gnedin 1997 case B recombination, its cooling and
collisional ionization; Cen 1992 HI and HeII excitation cooling; Compton
cooling from sigma_T): the check is of the time integration, of which
steps the chemistry runs in and of the couplings, not of the fits.
"""
import argparse
import filecmp
import math
import os
import re
import shutil
import struct
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
N = 16
fails = []


def check(ok, msg):
    print(("  ok    " if ok else "  FAIL  ") + msg)
    if not ok:
        fails.append(msg)


def run(exe, prob, out, sets, restart=None):
    cmd = [exe, prob, out, "--quiet"]
    for s in sets:
        cmd += ["--set", s]
    if restart:
        cmd += ["--restart", restart]
    with open(out.rstrip("/") + ".log", "w") as f:
        r = subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode != 0:
        print(open(f.name).read()[-3000:])
        sys.exit("failed: " + " ".join(cmd))


def stats(d):
    kv = {}
    for line in open(os.path.join(d, "stats.txt")):
        k, _, v = line.partition("=")
        try:
            kv[k.strip()] = float(v)
        except ValueError:
            pass
    return kv


def steps(out):
    return sorted(x for x in os.listdir(out) if re.fullmatch(r"step_\d+", x))


def field(out, step, name):
    return np.fromfile(os.path.join(out, step, name + ".bin"), dtype="<f4").astype(float).reshape(N, N, N)


def params(out):
    kv = {}
    for line in open(os.path.join(out, "Log", "params_effective.txt")):
        k, _, v = line.split("#")[0].partition("=")
        kv[k.strip()] = v.strip()
    return kv


# --- the independent solution ---------------------------------------------
K, MH, C = 1.380649e-16, 1.6726e-24, 2.99792458e10
T_HI, T_HEI, T_HEII = 157807.0, 285335.0, 631515.0
SIGMA_T, A_R, ME, TCMB = 6.6524587e-25, 7.5657e-15, 9.1093837e-28, 2.726
Y = 0.24


def alpha_b(T, T_ion):
    lam = 2 * T_ion / T
    return 2.753e-14 * lam ** 1.5 / (1 + (lam / 2.740) ** 0.407) ** 2.242


def alpha_cool(T, T_ion):
    lam = 2 * T_ion / T
    return 3.435e-30 * T * lam ** 1.970 / (1 + (lam / 2.250) ** 0.376) ** 3.720


def gamma_hi(T):
    lam = 2 * T_HI / T
    if lam > 200:
        return 0.0
    return 21.11 * T ** -1.5 * math.exp(-lam / 2) * lam ** -1.089 / (1 + (lam / 0.354) ** 0.874) ** 1.101


def evolve(y, a0, a1, om, h, nh0, fhe, n=4000):
    """y = [xHII, xHeII, xHeIII, T] from a0 to a1"""
    h0 = h * 1e7 / 3.0857e24

    def temp(u, x):
        return u / (1.5 * K * (1 + fhe + x[0] + fhe * (x[1] + 2 * x[2])))

    def rhs(a, s):
        x, u = s[:3], s[3]
        T = temp(u, x)
        nh = nh0 / a ** 3
        H = h0 * math.sqrt(om / a ** 3 + 1 - om)
        xe = x[0] + fhe * (x[1] + 2 * x[2])
        ne = nh * xe
        a_he1 = 1.26e-14 * (2 * T_HEI / T) ** 0.75
        g = gamma_hi(T)
        d3 = -2 * alpha_b(T, T_HEII) * ne * x[2]
        d2 = -d3 - a_he1 * ne * x[1]
        d1 = (g * (1 - x[0]) - alpha_b(T, T_HI) * x[0]) * ne
        # per hydrogen nucleus [erg/s]
        lam = ne * (alpha_cool(T, T_HI) * x[0] + a_he1 * K * T * fhe * x[1]
                    + 8 * alpha_cool(T, T_HEII) * fhe * x[2]
                    + (7.5e-19 * math.exp(-118348 / T) / (1 + math.sqrt(T / 1e5)) + g * K * T_HI) * (1 - x[0])
                    + 5.54e-17 * T ** -0.397 * math.exp(-473638 / T) / (1 + math.sqrt(T / 1e5)) * fhe * x[1]
                    + 1.42e-27 * math.sqrt(T) * (1.1 + 0.34 * math.exp(-(5.5 - math.log10(T)) ** 2 / 3))
                    * (x[0] + fhe * (x[1] + 4 * x[2])))
        tc = TCMB / a
        lam += 4 * SIGMA_T * A_R * tc ** 4 * K * (T - tc) / (ME * C) * xe
        dt = 1 / (a * H)
        return np.array([d1 * dt, d2 * dt, d3 * dt, -lam * dt - 2 * u / a])

    s = np.array([y[0], y[1], y[2], 0.0])
    s[3] = y[3] * 1.5 * K * (1 + fhe + y[0] + fhe * (y[1] + 2 * y[2]))
    da, a = (a1 - a0) / n, a0
    for _ in range(n):
        k1 = rhs(a, s)
        k2 = rhs(a + da / 2, s + da / 2 * k1)
        k3 = rhs(a + da / 2, s + da / 2 * k2)
        k4 = rhs(a + da, s + da * k3)
        s = s + da / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        a += da
    return [s[0], s[1], s[2], temp(s[3], s[:3])]


# ---------------------------------------------------------------------------
def same_steps(a, b, which):
    bad, n = [], 0
    for s in which:
        for f in sorted(os.listdir(os.path.join(a, s))):
            n += 1
            q = os.path.join(b, s, f)
            if not (os.path.exists(q) and filecmp.cmp(os.path.join(a, s, f), q, shallow=False)):
                bad.append(f"{s}/{f}")
    return n, bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("exe")
    ap.add_argument("work")
    ap.add_argument("--method", default="rays")
    ap.add_argument("--amrex", action="store_true")
    ap.add_argument("--rtol", type=float, default=0.05, help="against the independent solution")
    a = ap.parse_args()
    shutil.rmtree(a.work, ignore_errors=True)
    os.makedirs(a.work)
    prob = os.path.join(a.work, "problem")
    subprocess.check_call([sys.executable, os.path.join(HERE, "problems_full", "make_ifront.py"), prob, "--N", str(N),
                           "--z-init", "35", "--zdata1", "30 10"], stdout=subprocess.DEVNULL)
    # the catalogue from z = 20 on is empty; the row at z = 5 ends the search
    halo = os.path.join(prob, "Halo")
    for f in os.listdir(halo):
        if f.startswith("halo.z=") and "40" not in f:
            os.remove(os.path.join(halo, f))
    with open(os.path.join(halo, "halo.z=20.0000"), "wb") as f:
        f.write(struct.pack("<q", 0))
    with open(os.path.join(halo, "sfr.txt"), "w") as f:
        for z in (40.0, 20.0, 5.0):
            f.write(f"{z:10.4f}" + " 0" * 8 + " 1.0e-02\n")
    sets = [f"rt_method={a.method}", "fields=fHI,fHeI,fHeII,temp,rhog", "restart_every=1", "restart_keep_latest=0"]
    if a.amrex:
        sets += ["amrex_slab=1"] if a.method != "rays" else []
    else:
        sets += ["rt_backend=serial", "hydro_backend=serial", "pm_backend=serial", "amrex_state=0"]
    off, on = os.path.join(a.work, "flag0"), os.path.join(a.work, "flag1")
    run(a.exe, prob, off, sets)
    run(a.exe, prob, on, sets + ["rt_without_sources=1"])
    st = steps(on)
    s1 = {s: stats(os.path.join(on, s)) for s in st}
    s0 = {s: stats(os.path.join(off, s)) for s in steps(off)}
    lit = [s for s in st if s1[s]["Nsource"] > 0]
    dark = [s for s in st if s > lit[-1]]
    print(f"{a.method}: source on in {len(lit)} steps to z = {s1[lit[-1]]['redshift']:.2f}, off in {len(dark)}")
    check(len(lit) >= 2 and len(dark) >= 4, "the source is on, then off")
    before = [s for s in st if s <= lit[-1]]
    n, bad = same_steps(off, on, before)
    check(not bad, f"flag 0 and 1 identical while the source is on ({n} files) {bad[:4]}")

    e, z0 = lit[-1], s0[st[-1]]
    check(z0["ngam_rays_total"] == s0[e]["ngam_rays_total"] > 0 and z0["Luv"] == s0[e]["Luv"] > 0,
          "flag 0: photons in flight and Luv frozen (the original)")
    check(abs(z0["xHII_V"] / s0[e]["xHII_V"] - 1) < 0.02, "flag 0: no recombination (x_HII,V "
          f"{s0[e]['xHII_V']:.5f} -> {z0['xHII_V']:.5f})")

    print("  step      z     photons in flight   x_HII,V    T_V      (flag 1)")
    for s in [e] + dark:
        v = s1[s]
        print(f"  {s} {v['redshift']:6.2f}  {v['ngam_rays_total']:.6e}  {v['xHII_V']:.6f}  {v['T_V']:9.2f}")
    check(all(s1[s]["Luv"] == 0 for s in dark), "flag 1: Luv = 0 without a source")
    ng = [s1[s]["ngam_rays_total"] / s1[e]["ngam_rays_total"] for s in [e] + dark]
    check(all(q <= p for p, q in zip(ng, ng[1:])) and ng[-1] < 1e-3, "flag 1: the photons in flight decay")
    check(s1[st[-1]]["xHII_V"] < 0.9 * s1[e]["xHII_V"], "flag 1: the ionized volume recombines")

    # the source cell against the independent integration
    P = params(on)
    om, ob, h = float(P["omegam"]), float(P["omegab"]), float(P["hubble0"])
    h = h / 100 if h > 2 else h
    nh_mean = ob * 1.87834e-29 * h * h * (1 - Y) / MH
    fhe = Y / (4 * (1 - Y))
    start = next(s for s, q in zip([e] + dark, ng) if q < 1e-3)
    c = N // 2

    def cell(s):
        fh, f1, f2 = (field(on, s, q)[c, c, c] for q in ("fHI", "fHeI", "fHeII"))
        r = field(on, s, "rhog")
        return [1 - fh, f2, 1 - f1 - f2, field(on, s, "temp")[c, c, c]], r[c, c, c] / r.mean()

    y, dens = cell(start)
    a0 = 1 / (1 + s1[start]["redshift"])
    print(f"  the source cell from z = {s1[start]['redshift']:.2f} (density {dens:.4f} of the mean), run / independent:")
    worst = [0.0, 0.0]
    for s in [q for q in dark if q > start]:
        a1 = 1 / (1 + s1[s]["redshift"])
        r, d1 = cell(s)
        y = evolve(y, a0, a1, om, h, nh_mean * (dens + d1) / 2, fhe)
        a0, dens = a1, d1
        print(f"  {s} {s1[s]['redshift']:6.2f}  x_HII {r[0]:.5f} / {y[0]:.5f}   T {r[3]:9.1f} / {y[3]:9.1f}")
        worst = [max(worst[0], abs(r[0] / y[0] - 1)), max(worst[1], abs(r[3] / y[3] - 1))]
    check(0 < worst[0] <= a.rtol and 0 < worst[1] <= a.rtol,
          f"recombination and cooling: x_HII within {worst[0]:.2%}, T within {worst[1]:.2%} (allowed {a.rtol:.0%})")

    # restarts across the switch-off
    for s in [e] + dark[:2]:
        i = int(s.split("_")[1])
        out = os.path.join(a.work, f"restart_{i}")
        run(a.exe, prob, out, sets + ["rt_without_sources=1"], os.path.join(on, "restart", f"checkpoint_{i:04d}.bin"))
        want = [q for q in st if q > s]
        n, bad = same_steps(on, out, want)
        check(not bad and n > 0, f"restart from step {i}: {len(want)} steps, {n} files identical {bad[:4]}")
        shutil.rmtree(out)
    shutil.rmtree(os.path.join(on, "restart"), ignore_errors=True)
    shutil.rmtree(os.path.join(off, "restart"), ignore_errors=True)
    print("OK" if not fails else f"FAILED ({len(fails)})")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
