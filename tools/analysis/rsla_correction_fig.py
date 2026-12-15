#!/usr/bin/env python3
"""Figure and tables of docs/rsla_correction.md: the correction rays for the
reduced speed of light (rsla_correction = 1) against full-c runs.

usage: rsla_correction_fig.py RT_DRIVER REPO_ROOT WORKDIR [--plot PNG]

Two problems, both N = 32 from z = 10 with da_sim = 2e-4 (legacy_rt =
legacy_physics = 0):
  A. tests/problems/uniform_1src with one bright source (the problem of
     tests/ifront_rsla_check.py), 15 steps: the I-front radius.
  B. tests/problems/lognormal_16src, 30 steps: the ionised volume and the
     mean Gamma_HI in the cells that are ionised (fHI < 0.01) in the
     full-c run.
Each is run with c_reduced = 1, and with 0.3 and 0.1 with and without the
correction. Runs whose output directory exists in WORKDIR are not repeated.
"""
import argparse
import os
import shutil
import subprocess
import sys

import numpy as np

NB = 30


def run(driver, prob, out, sets):
    if os.path.isdir(out):
        return
    os.makedirs(out)
    cmd = [driver, prob, out]
    for s in sets:
        cmd += ["--set", s]
    with open(out + ".log", "w") as log:
        subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)


def seconds(out):
    for line in open(out + ".log"):
        if "Simulation completed" in line:
            return float(line.split()[3])
    return float("nan")


def rsla(out):
    last = [line for line in open(out + ".log") if line.startswith(" RSLA")]
    return int(last[-1].split()[3]) if last else 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("driver")
    ap.add_argument("root")
    ap.add_argument("work")
    ap.add_argument("--plot")
    a = ap.parse_args()
    sys.path.insert(0, os.path.join(a.root, "tests"))
    import ifront_rsla_check as ifr

    cases = [("c1", ["c_reduced=1"]), ("c0.3", ["c_reduced=0.3"]),
             ("c0.3_corr", ["c_reduced=0.3", "rsla_correction=1"]),
             ("c0.1", ["c_reduced=0.1"]), ("c0.1_corr", ["c_reduced=0.1", "rsla_correction=1"])]

    # A: the I-front
    pa = os.path.join(a.work, "A_prob")
    ifr.make_problem(os.path.join(a.root, "tests/problems/uniform_1src"), pa)
    A = {}
    for tag, sets in cases:
        out = os.path.join(a.work, "A_" + tag)
        run(a.driver, pa, out, sets)
        t, R, sec = [], [], 0.0
        for n in range(1, ifr.NSTEPS + 1):
            sd = os.path.join(out, f"step_{n:04d}")
            st = ifr.parse(os.path.join(sd, "rt_stats.txt"))
            sec += st["dtsec_rt"][0] * ifr.parse(os.path.join(sd, "stats.txt"))["nstep_rt"][0]
            fHI = np.fromfile(os.path.join(sd, "fHI.bin"), dtype=np.float32).astype(np.float64)
            t.append(sec)
            R.append((3 * np.sum(1 - fHI) / (4 * np.pi)) ** (1 / 3))
        A[tag] = (np.array(t), np.array(R))
    t1, R1 = A["c1"]
    print("A. I-front radius R/R(c=1) - 1 (R(c=1) interpolated to the run's time)")
    print(" step  R(c=1) " + "".join(f"{tag:>11s}" for tag, _ in cases[1:]))
    for n in range(ifr.NSTEPS):
        print(f" {n + 1:4d} {R1[n]:7.3f} " +
              "".join(f"{A[tag][1][n] / np.interp(A[tag][0][n], t1, R1) - 1:+11.3f}" for tag, _ in cases[1:]))

    # B: 16 sources
    pb = os.path.join(a.work, "B_prob")
    os.makedirs(pb, exist_ok=True)
    for f in ("gas.bin", "sources.txt"):
        shutil.copy(os.path.join(a.root, "tests/problems/lognormal_16src", f), os.path.join(pb, f))
    with open(os.path.join(pb, "params.txt"), "w") as f:
        f.write(f"N = 32\nz_init = 10.0\nda_sim = 2e-4\nnsteps = {NB}\nlegacy_rt = 0\nlegacy_physics = 0\n")
    B = {}
    for tag, sets in cases + [("c1_seed", ["c_reduced=1", "ray_rotate=3", "ray_rotate_seed=7"])]:
        out = os.path.join(a.work, "B_" + tag)
        run(a.driver, pb, out, sets)
        B[tag] = []
        for n in range(1, NB + 1):
            sd = os.path.join(out, f"step_{n:04d}")
            fHI = np.fromfile(os.path.join(sd, "fHI.bin"), dtype=np.float32).astype(np.float64)
            g = np.fromfile(os.path.join(sd, "gamma.bin"), dtype=np.float32).astype(np.float64).reshape(-1, 3)[:, 0]
            B[tag].append((fHI, g))
    tags = [t for t in B if t != "c1"]
    stat = {t: [] for t in tags}
    for n in range(NB):
        f0, g0 = B["c1"][n]
        m = f0 < 0.01
        for t in tags:
            f, g = B[t][n]
            ok = m & (g > 0) & (g0 > 0)
            stat[t].append((np.mean(1 - f) / np.mean(1 - f0) - 1,
                            np.mean(g[m]) / np.mean(g0[m]) - 1 if m.any() else np.nan,
                            np.sqrt(np.mean(np.log10(g[ok] / g0[ok]) ** 2)) if ok.any() else np.nan))
    print("\nB. 16 sources: x_HII/x_HII(c=1) - 1 | <Gamma>/<Gamma>(c=1) - 1 | rms log10(Gamma/Gamma(c=1))")
    print(" step x(c=1) " + "".join(f"| {t:^22s} " for t in tags))
    for n in (2, 4, 7, 11, 15, 19, 24, 29):
        print(f" {n + 1:4d} {np.mean(1 - B['c1'][n][0]):6.4f} " +
              "".join(f"| {stat[t][n][0]:+6.3f} {stat[t][n][1]:+6.3f} {stat[t][n][2]:6.3f} " for t in tags))
    print("\n run time [s] and correction rays at the end:")
    for tag in B:
        out = os.path.join(a.work, "B_" + tag)
        print(f"  {tag:10s} {seconds(out):8.1f} {rsla(out):8d}")

    if a.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
        sty = {"c0.3": ("C0", "--"), "c0.3_corr": ("C0", "-"), "c0.1": ("C3", "--"), "c0.1_corr": ("C3", "-"),
               "c1_seed": ("gray", ":")}
        lab = {"c0.3": "0.3c", "c0.3_corr": "0.3c + correction rays", "c0.1": "0.1c",
               "c0.1_corr": "0.1c + correction rays", "c1_seed": "c, other ray orientations"}
        my = 3.156e13
        for tag, _ in cases[1:]:
            t, R = A[tag]
            ax[0].plot(t / my, R / np.interp(t, t1, R1) - 1, color=sty[tag][0], ls=sty[tag][1], marker="o", ms=3,
                       label=lab[tag])
        ax[0].set_xlabel("t [Myr]")
        ax[0].set_ylabel("R / R(c) - 1")
        ax[0].set_title("A. one source: I-front radius", fontsize=10)
        steps = np.arange(1, NB + 1)
        for k, (yl, ttl) in enumerate((("x_HII / x_HII(c) - 1", "B. 16 sources: ionised volume"),
                                       ("<Gamma_HI> / <Gamma_HI>(c) - 1", "B. mean Gamma_HI of the ionised cells"))):
            for t in tags:
                ax[1 + k].plot(steps[2:], [s[k] for s in stat[t]][2:], color=sty[t][0], ls=sty[t][1], label=lab[t])
            ax[1 + k].set_xlabel("hydro step")
            ax[1 + k].set_ylabel(yl)
            ax[1 + k].set_title(ttl, fontsize=10)
        for x in ax:
            x.axhline(0, color="k", lw=0.5)
        ax[1].legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(a.plot, dpi=130)


if __name__ == "__main__":
    main()
