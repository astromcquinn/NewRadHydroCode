#!/usr/bin/env python3
"""Numerical dissipation of the hydro schemes: decaying subsonic turbulence
and advected shear waves (docs/hydro_tests.md section 13, docs/hydro_unsplit.md
section 11).

usage: turbulence.py turb   [--N 64,128] [--schemes legacy,plm,ppm] [common]
       turbulence.py shear  [--N 64] [--modes 1,2,3,4,6,8,12,16] [--schemes ...] [--oblique] [common]
       turbulence.py report [--results DIR]
       turbulence.py figures [--results DIR] [--out docs/figures/hydro_turbulence.png]
       turbulence.py check  --rundir DIR [--driver PATH]      (the CTest entry, 64^3)
  common: --rundir DIR (problems and runs; the field files are deleted once
          a run is analysed) --results DIR --driver PATH --reuse

Schemes: legacy (the original split scheme), plm (hydro_scheme = unsplit,
the default MC reconstruction), ppm (unsplit with hydro_recon = ppm),
ppm_ep (hydro_recon = ppm_ep).
Threads: OMP_NUM_THREADS of the environment (the results do not depend on it).

Problems (generate.gen_turb, gen_shear): uniform gas with sound speed c0 = 2
cells per code time; (turb) a solenoidal Gaussian random velocity field at
1 <= |k| <= 3 box modes, 3-D rms Mach 0.3, the same field at every N;
(shear) v_y = A c0 sin(2 pi m x/N) carried by a uniform Mach-0.3 flow.

Definitions (lengths in cells, L = N the box, k in box modes, kp = 2 pi k/N):
  E(k)      specific kinetic energy spectrum of the velocity (not density
            weighted), shells k - 1/2 <= |k| < k + 1/2, sum_k E(k) = <v^2>/2;
            E_s(k) its solenoidal part
  Omega     enstrophy <|curl v|^2>/2 = sum_k kp^2 E_s(k) (spectral derivative)
  eps       dissipation rate -d/dt of the kinetic energy per unit mass, a
            straight-line fit to the driver's per-step log over t -+ 0.1 T
  nu_eff    eps/(2 Omega): the viscosity of an incompressible Navier-Stokes
            flow with the same decay rate and enstrophy
  Re_eff    v_rms L/nu_eff (v_rms the 3-D rms velocity at that time)
  eta_eff   (nu_eff^3/eps)^(1/4): the Kolmogorov scale of that flow
  lam_Om    N/k at the maximum of the dissipation spectrum k^2 E_s(k)
            (parabola through the three bins around the largest)
  lam_half  N/k where the compensated spectrum k^(5/3) E(k) falls to half its
            plateau (its mean over 4 <= k <= max(6, N/32)), going up in k
  lam_ref   N/k where E(k)/E_ref(k) falls to 1/2, E_ref the spectrum of a
            reference run of the same initial field at the same time
            (report: the largest N of the least dissipative scheme present)
  T         N/(2 v_rms(0)), the unit of time
Shear wave: a(t) the amplitude of mode m of the (y, z)-averaged v_y;
  gamma = -d ln a/dt (fit over the outputs); nu_num = gamma/kp^2; the table
  gives nu_num/(u dx) (u the bulk speed) and the amplitude left after the
  wave has been carried over one wavelength, exp(-gamma lambda/u_x).
"""
import argparse
import json
import math
import os
import shutil
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hs_common as hc  # noqa: E402
import generate as gen  # noqa: E402

SCHEME_SETS = {"legacy": [], "plm": ["hydro_scheme=unsplit"],
               "ppm": ["hydro_scheme=unsplit", "hydro_recon=ppm"],
               "ppm_ep": ["hydro_scheme=unsplit", "hydro_recon=ppm_ep"]}
TURB_TIMES = (0.5, 1.0, 1.5, 2.0, 2.1)   # in T; the last one only closes the eps window


# ---------------------------------------------------------------- spectra
def spectra(vel):
    """k (1..N/2), E(k), E_s(k) of vel (3, N, N, N); sum over all shells of
    E = <v^2>/2 (returned as etot for the check)."""
    N = vel.shape[1]
    vk = [np.fft.rfftn(vel[a]) / N ** 3 for a in range(3)]
    kx = np.fft.fftfreq(N, 1.0 / N)[:, None, None]
    ky = np.fft.fftfreq(N, 1.0 / N)[None, :, None]
    kz = np.fft.rfftfreq(N, 1.0 / N)[None, None, :]
    k2 = kx * kx + ky * ky + kz * kz
    w = np.full(k2.shape, 2.0)
    w[:, :, 0] = 1.0
    if N % 2 == 0:
        w[:, :, -1] = 1.0
    p_tot = sum(np.abs(v) ** 2 for v in vk)
    kdotv = kx * vk[0] + ky * vk[1] + kz * vk[2]
    p_comp = np.abs(kdotv) ** 2 / np.where(k2 > 0, k2, 1.0)
    shell = np.rint(np.sqrt(k2)).astype(np.int64).ravel()
    nb = int(shell.max()) + 1
    e_tot = 0.5 * np.bincount(shell, weights=(w * p_tot).ravel(), minlength=nb)
    e_comp = 0.5 * np.bincount(shell, weights=(w * p_comp).ravel(), minlength=nb)
    k = np.arange(1, N // 2 + 1)
    return k, e_tot[1:N // 2 + 1], (e_tot - e_comp)[1:N // 2 + 1], float(e_tot.sum()), \
        float((e_tot - e_comp).sum()), float(((2 * np.pi / N) ** 2 * (np.arange(nb) ** 2) *
                                               (e_tot - e_comp)).sum())


def _cross_down(k, y, level, kstart):
    """first k >= kstart where y falls below level (log-log interpolation)"""
    for i in range(len(k)):
        if k[i] < kstart or i == 0:
            continue
        if y[i] < level <= y[i - 1]:
            f = math.log(y[i - 1] / level) / math.log(y[i - 1] / y[i])
            return float(math.exp(math.log(k[i - 1]) + f * math.log(k[i] / k[i - 1])))
    return float("nan")


def scales(N, k, e, es):
    """lam_Om, lam_half and the plateau of the compensated spectrum"""
    k = np.asarray(k, float)
    e = np.asarray(e, float)
    es = np.asarray(es, float)
    d = k * k * es
    i = int(np.argmax(d))
    kpk = k[i]
    if 0 < i < len(k) - 1:
        a, b, c = d[i - 1], d[i], d[i + 1]
        den = a - 2 * b + c
        if den < 0:
            kpk = k[i] + 0.5 * (a - c) / den
    comp = k ** (5.0 / 3.0) * e
    khi = max(6, N // 32)
    sel = (k >= 4) & (k <= khi)
    plateau = float(comp[sel].mean())
    kh = _cross_down(k, comp, 0.5 * plateau, khi)
    return dict(lam_Om=float(N / kpk), lam_half=float(N / kh), plateau=plateau, k_Om=float(kpk),
                k_half=kh)


def lam_ref(N, k, e, kr, er):
    """N/k where E(k)/E_ref(k) falls to 1/2 (k >= 4)"""
    n = min(len(k), len(er))
    r = np.asarray(e[:n], float) / np.asarray(er[:n], float)
    kk = _cross_down(np.asarray(k[:n], float), r, 0.5, 4)
    return float(N / kk)


# ---------------------------------------------------------------- turbulence
def analyze_turb(odir, meta):
    N, T = meta["N"], meta["T"]
    log = hc.read_log(odir)
    ek_log = (log["energy"] - log["thermal"]) / log["mass"]
    outs = []
    for d in hc.outputs(odir):
        if not os.path.exists(os.path.join(d, "u_gas.bin")):
            continue
        rho, vel, p, info = hc.read_state(d, N)
        t = info["t"]
        k, e, es, etot, estot, omega = spectra(vel)
        v2 = float((vel ** 2).sum(axis=0).mean())
        cs = np.sqrt(hc.GAMMA * p / rho)
        o = dict(t=t, t_T=t / T, vrms=math.sqrt(v2), mach=float(math.sqrt(v2) / cs.mean()),
                 ekin=0.5 * v2, ekin_mass=float((0.5 * rho * (vel ** 2).sum(axis=0)).sum() / rho.sum()),
                 e_sol=estot, e_comp=etot - estot, enstrophy=omega,
                 rho_rms=float(rho.std() / rho.mean()), k=k.tolist(), E=e.tolist(), Es=es.tolist())
        o.update(scales(N, k, e, es))
        # eps: straight-line fit of the logged kinetic energy over t -+ 0.1 T
        w = 0.1 * T
        sel = (log["t"] >= t - w) & (log["t"] <= t + w)
        if t > 0 and sel.sum() >= 4 and log["t"][sel].max() >= t + 0.9 * w:
            eps = -float(np.polyfit(log["t"][sel], ek_log[sel], 1)[0])
            nu = eps / (2 * omega)
            o.update(eps=eps, nu_eff=nu, Re_eff=o["vrms"] * N / nu, nu_grid=nu / o["vrms"],
                     eta_eff=(nu ** 3 / eps) ** 0.25 if eps > 0 and nu > 0 else float("nan"))
        outs.append(o)
    return dict(N=N, T=T, meta=meta, outputs=outs, nsteps=int(log["istep"][-1]),
                log_t=log["t"][::max(1, len(log["t"]) // 400)].tolist(),
                log_ekin=ek_log[::max(1, len(log["t"]) // 400)].tolist())


def run_turb(args, scheme, N, times=TURB_TIMES):
    name = f"turb_{scheme}_N{N}"
    rfile = os.path.join(args.results, name + ".json")
    if args.reuse and os.path.exists(rfile):
        return hc.load_json(rfile)
    pdir = os.path.join(args.rundir, "problems", f"turb_N{N}")
    odir = os.path.join(args.rundir, name)
    T0 = N / (2 * 0.3 * 2.0)
    meta = gen.gen_turb(pdir, N=N)
    # the output times of TURB_TIMES
    t_out = [x * T0 for x in times]
    meta["t_out"] = t_out
    print(f"  running {name} ...", flush=True)
    wall = hc.run_driver(pdir, odir, SCHEME_SETS[scheme] + ["t_out=" + " ".join(repr(x) for x in t_out)],
                         driver=args.driver)
    res = analyze_turb(odir, meta)
    res.update(scheme=scheme, wall=wall, threads=int(os.environ.get("OMP_NUM_THREADS", "0")))
    hyd = [ln for ln in open(os.path.join(odir, "timing.txt")) if ln.startswith("wall_hydro")]
    res["wall_hydro"] = float(hyd[0].split("=")[1])
    info = hc.read_info(hc.outputs(odir)[-1])
    res["substeps"] = info.get("unsplit_substeps", 0)
    hc.save_json(rfile, res)
    shutil.rmtree(odir, ignore_errors=True)
    shutil.rmtree(pdir, ignore_errors=True)
    for o in res["outputs"]:
        if "eps" in o:
            print(f"  {name} t/T={o['t_T']:.2f} Mach {o['mach']:.3f} Re_eff {o['Re_eff']:.0f} "
                  f"nu/(v dx) {o['nu_grid']:.4f} eta {o['eta_eff']:.3f} lam_Om {o['lam_Om']:.1f} "
                  f"lam_half {o['lam_half']:.1f}", flush=True)
    print(f"  {name}: {res['nsteps']} steps, wall {wall:.0f} s", flush=True)
    return res


# ---------------------------------------------------------------- shear wave
def analyze_shear(odir, meta):
    N, m = meta["N"], meta["mode"]
    ts, amps = [], []
    for d in hc.outputs(odir):
        rho, vel, p, info = hc.read_state(d, N)
        vy = vel[1].mean(axis=(1, 2))
        amps.append(float(2 * abs(np.fft.rfft(vy)[m]) / N))
        ts.append(info["t"])
    ts, amps = np.array(ts), np.array(amps)
    good = amps > 1e-4 * amps[0]
    gamma = -float(np.polyfit(ts[good], np.log(amps[good]), 1)[0]) if good.sum() >= 2 else float("inf")
    u = float(np.linalg.norm(meta["bulk"]))
    lam = N / m
    return dict(N=N, mode=m, cells=lam, t=ts.tolist(), amp=amps.tolist(), gamma=gamma,
                nu_num=gamma / meta["k"] ** 2, nu_grid=gamma / meta["k"] ** 2 / u,
                left_per_wavelength=math.exp(-gamma * lam / meta["bulk"][0]),
                left_end=float(amps[-1] / amps[0]))


def run_shear(args, scheme):
    tag = "_oblique" if args.oblique else ""
    rfile = os.path.join(args.results, f"shear_{scheme}{tag}.json")
    out = {}
    for N in args.N:
        for m in args.modes:
            if 2 * m > N // 2:
                continue
            name = f"shear_{scheme}{tag}_N{N}_m{m}"
            pdir = os.path.join(args.rundir, "problems", name)
            odir = os.path.join(args.rundir, name)
            meta = gen.gen_shear(pdir, N=N, mode=m, oblique=args.oblique)
            hc.run_driver(pdir, odir, SCHEME_SETS[scheme], driver=args.driver)
            r = analyze_shear(odir, meta)
            out[name] = r
            shutil.rmtree(odir, ignore_errors=True)
            shutil.rmtree(pdir, ignore_errors=True)
            print(f"  {name}: {r['cells']:.1f} cells/wavelength, nu/(u dx) {r['nu_grid']:.3e}, "
                  f"left per wavelength {r['left_per_wavelength']:.4f}", flush=True)
    hc.save_json(rfile, dict(scheme=scheme, oblique=args.oblique, cases=out))
    return out


# ---------------------------------------------------------------- report
def load_all(results, prefix):
    out = {}
    for f in sorted(os.listdir(results)):
        if f.startswith(prefix) and f.endswith(".json"):
            out[f[:-5]] = hc.load_json(os.path.join(results, f))
    return out


def pick(res, t_T):
    for o in res["outputs"]:
        if abs(o["t_T"] - t_T) < 1e-3:
            return o
    return None


def reference(runs):
    """the largest N of the least dissipative scheme present"""
    best = None
    for name, r in runs.items():
        key = (r["N"], {"legacy": 0, "plm": 1, "ppm": 2, "ppm_ep": 3}[r["scheme"]])
        if best is None or key > best[0]:
            best = (key, name)
    return best[1] if best else None


def report(args):
    runs = load_all(args.results, "turb_")
    ref = reference(runs)
    print(f"reference for lam_ref: {ref}")
    for t_T in (1.0, 1.5, 2.0):
        print(f"\nt = {t_T} T")
        print("| scheme | N | Mach | Re_eff | nu_eff/(v_rms dx) | eta_eff [cells] | lam_Om [cells] | "
              "lam_half [cells] | lam_ref [cells] | E_comp/E |")
        print("|---|---|---|---|---|---|---|---|---|---|")
        for name, r in sorted(runs.items(), key=lambda kv: (kv[1]["scheme"], kv[1]["N"])):
            o = pick(r, t_T)
            if o is None or "eps" not in o:
                continue
            lr = float("nan")
            if ref and name != ref:
                orf = pick(runs[ref], t_T)
                if orf and runs[ref]["N"] > r["N"]:
                    lr = lam_ref(r["N"], o["k"], o["E"], orf["k"], orf["E"])
            print(f"| {r['scheme']} | {r['N']} | {o['mach']:.3f} | {o['Re_eff']:.0f} | {o['nu_grid']:.4f} | "
                  f"{o['eta_eff']:.3f} | {o['lam_Om']:.1f} | {o['lam_half']:.1f} | {lr:.1f} | "
                  f"{o['e_comp'] / (o['e_sol'] + o['e_comp']):.4f} |")
    print("\ncost: | scheme | N | steps | substeps | wall_hydro [s] | threads | core-us per cell-step |")
    for name, r in sorted(runs.items(), key=lambda kv: (kv[1]["scheme"], kv[1]["N"])):
        n3 = r["N"] ** 3
        print(f"| {r['scheme']} | {r['N']} | {r['nsteps']} | {int(r.get('substeps', 0))} | {r['wall_hydro']:.0f} | "
              f"{r['threads']} | {1e6 * r['wall_hydro'] * max(1, r['threads']) / (n3 * r['nsteps']):.2f} |")
    for name, r in load_all(args.results, "shear_").items():
        print(f"\n{name}\n| N | cells per wavelength | nu_num/(u dx) | amplitude left per wavelength | left at the end |")
        print("|---|---|---|---|---|")
        for cn, c in sorted(r["cases"].items(), key=lambda kv: -kv[1]["cells"]):
            print(f"| {c['N']} | {c['cells']:.1f} | {c['nu_grid']:.3e} | {c['left_per_wavelength']:.4f} | "
                  f"{c['left_end']:.4f} |")


def figures(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    runs = load_all(args.results, "turb_")
    shear = load_all(args.results, "shear_")
    col = {"legacy": "C7", "plm": "C0", "ppm": "C3", "ppm_ep": "C2"}
    ls = {64: ":", 128: "--", 256: "-"}
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    for name, r in runs.items():
        o = pick(r, args.time)
        if o is None:
            continue
        k = np.array(o["k"], float)
        ax[0].loglog(k, k ** (5 / 3) * np.array(o["E"]), color=col[r["scheme"]], ls=ls.get(r["N"], "-"),
                     label=f"{r['scheme']} {r['N']}$^3$")
        ax[1].loglog(r["N"] / k, k ** (5 / 3) * np.array(o["E"]) / o["plateau"], color=col[r["scheme"]],
                     ls=ls.get(r["N"], "-"))
    ax[0].set_xlabel("k [box modes]")
    ax[0].set_ylabel(r"$k^{5/3} E(k)$")
    ax[0].set_title(f"compensated spectrum, t = {args.time} T")
    ax[0].legend(fontsize=7, ncol=2)
    ax[1].axhline(0.5, color="k", lw=0.5)
    ax[1].set_xlim(128, 2)
    ax[1].set_ylim(1e-3, 3)
    ax[1].set_xlabel("wavelength [cells]")
    ax[1].set_ylabel(r"$k^{5/3} E(k)$ / plateau")
    ax[1].set_title("the same against the wavelength in cells")
    for name, r in shear.items():
        c = sorted(r["cases"].values(), key=lambda c: c["cells"])
        ax[2].loglog([x["cells"] for x in c], [max(x["nu_grid"], 1e-9) for x in c], "o-",
                     color=col[r["scheme"]], ls="--" if r.get("oblique") else "-",
                     label=r["scheme"] + (" oblique" if r.get("oblique") else ""))
    ax[2].set_xlabel("cells per wavelength")
    ax[2].set_ylabel(r"$\nu_{\rm num}/(u\,\Delta x)$")
    ax[2].set_title("advected shear wave")
    ax[2].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(args.out, dpi=130)
    print("wrote", args.out)


# ---------------------------------------------------------------- CTest
def check(args):
    """64^3 turbulence to t = T and the shear waves at 16 and 8 cells per
    wavelength (32^3), plm and ppm: both within a band of the values
    measured on 2026-12-12 and ppm less dissipative than plm by the measured
    factors with margin (docs/hydro_unsplit.md section 11). Tolerances in
    tolerances.py (check_turbulence)."""
    import tolerances as tol
    args.N = [32]
    args.modes = [2, 4]
    args.oblique = True
    res = {s: run_turb(args, s, 64, times=(0.5, 1.0, 1.1)) for s in ("plm", "ppm")}
    sh = {s: run_shear(args, s) for s in ("plm", "ppm")}
    fails = tol.check_turbulence(res, sh)
    for f in fails:
        print("  FAIL: " + f)
    print("FAILED" if fails else "PASS")
    return 1 if fails else 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", choices=("turb", "shear", "report", "figures", "check"))
    ap.add_argument("--N", default="64")
    ap.add_argument("--schemes", default="plm")
    ap.add_argument("--modes", default="1,2,3,4,6,8,12,16")
    ap.add_argument("--oblique", action="store_true")
    ap.add_argument("--rundir", default=os.path.join(hc.ROOT, "build", "hydro_suite_runs", "turbulence"))
    ap.add_argument("--results", default=None)
    ap.add_argument("--driver", default=None)
    ap.add_argument("--reuse", action="store_true")
    ap.add_argument("--time", type=float, default=2.0)
    ap.add_argument("--out", default=os.path.join(hc.ROOT, "docs", "figures", "hydro_turbulence.png"))
    args = ap.parse_args()
    args.N = [int(x) for x in args.N.split(",")]
    args.modes = [int(x) for x in args.modes.split(",")]
    args.schemes = args.schemes.split(",")
    if args.results is None:
        args.results = os.path.join(args.rundir, "results") if args.cmd == "check" \
            else os.path.join(HERE, "results", "turbulence")
    os.makedirs(args.results, exist_ok=True)
    if args.cmd in ("turb", "shear", "check"):
        args.driver = args.driver or hc.driver_path()
        os.makedirs(args.rundir, exist_ok=True)
    if args.cmd == "turb":
        for N in args.N:
            for s in args.schemes:
                run_turb(args, s, N)
    elif args.cmd == "shear":
        for s in args.schemes:
            run_shear(args, s)
    elif args.cmd == "report":
        report(args)
    elif args.cmd == "figures":
        figures(args)
    else:
        return check(args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
