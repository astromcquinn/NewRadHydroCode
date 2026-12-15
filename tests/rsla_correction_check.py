#!/usr/bin/env python3
"""Correction rays for the reduced speed of light (rsla_correction = 1,
docs/rsla_correction.md).

usage: rsla_correction_check.py RT_DRIVER PROBLEM_DIR WORKDIR [--multi]

Default: the I-front of ifront_rsla_check.py (one source in uniform neutral
gas, N = 32, 15 steps), run with c_reduced = 1, with 0.1, and with 0.1 and
rsla_correction = 1. PROBLEM_DIR = tests/problems/uniform_1src. Checks:
  * the test resolves the error: without the correction the front radius is
    more than 8% behind the full-c front at every step;
  * with the correction it is within 3% of it from step 3 on (the first two
    steps are four substeps: the correction is emitted one interval of
    rsla_nsample = 2 substeps after the reduced-c field changes);
  * the photon budget of the correction rays closes: cast = absorbed +
    removed + redshifted + in flight to 1e-5, and the photons cast are the
    sampled (1 - c_hat/c) u_B plus its extrapolation (the telescoping sum)
    to 5%;
  * the fields do not depend on the number of threads (1 and 3: identical
    bytes).

--multi: 16 sources in a log-normal density field (PROBLEM_DIR =
tests/problems/lognormal_16src), 12 steps, c_reduced = 0.3. At the last
step, with the correction the ionised volume is within 2% and the mean
Gamma_HI of the ionised cells within 3% of the full-c run; without it the
ionised volume is more than 5% low.
"""
import argparse
import filecmp
import os
import shutil
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ifront_rsla_check as ifr  # noqa: E402


def rsla_line(log):
    """The last ' RSLA : ...' summary line of a run as {name: value}."""
    last = [line for line in open(log) if line.startswith(" RSLA")][-1].split()
    d = {}
    for k in ("cast", "absorbed", "removed", "redshifted", "inflight", "residual", "W", "dW", "debt"):
        d[k] = float(last[last.index(k) + 1])
    d["rays"] = int(last[last.index("rays") + 1])
    return d


def run_driver(driver, prob, out, sets, threads=None):
    if os.path.isdir(out):
        shutil.rmtree(out)
    os.makedirs(out)
    env = dict(os.environ)
    if threads:
        env["OMP_NUM_THREADS"] = str(threads)
    cmd = [driver, prob, out]
    for s in sets:
        cmd += ["--set", s]
    with open(out + ".stdout", "w") as log:
        subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT, env=env)


def ifront(a):
    ok = True
    prob = os.path.join(a.work, "ifront_uniform")
    ifr.make_problem(a.problem, prob)
    ifr.EXTRA[:] = []
    t1, R1, _, _ = ifr.run(a.driver, prob, os.path.join(a.work, "c1"), 1.0)
    t2, R2, _, _ = ifr.run(a.driver, prob, os.path.join(a.work, "c0.1"), 0.1)
    ifr.EXTRA[:] = ["--set", "rsla_correction=1"]
    t3, R3, _, _ = ifr.run(a.driver, prob, os.path.join(a.work, "corr"), 0.1)
    e2 = R2 / np.interp(t2, t1, R1) - 1
    e3 = R3 / np.interp(t3, t1, R1) - 1
    print(" step  R(c=1)  R(0.1c)  rel.err  R(0.1c, corrected)  rel.err")
    for n in range(ifr.NSTEPS):
        print(f" {n + 1:4d} {R1[n]:7.3f} {R2[n]:8.3f} {e2[n]:+8.3f} {R3[n]:12.3f} {e3[n]:+15.3f}")
    if not np.all(e2 < -0.08):
        print("  FAIL: the uncorrected front is not > 8% behind the full-c front at every step")
        ok = False
    if not np.all(np.abs(e3[2:]) < 0.03):
        print("  FAIL: the corrected front is not within 3% of the full-c front from step 3 on")
        ok = False
    b = rsla_line(os.path.join(a.work, "corr.stdout"))
    print(f" budget: cast {b['cast']:.6g} absorbed {b['absorbed']:.6g} removed {b['removed']:.3g} "
          f"redshifted {b['redshifted']:.3g} in flight {b['inflight']:.3g} residual {b['residual']:.2e}; "
          f"W {b['W']:.6g} dW {b['dW']:.4g}; correction rays {b['rays']}")
    if not abs(b["residual"]) < 1e-5 * abs(b["cast"]):
        print("  FAIL: the correction rays' photon budget does not close")
        ok = False
    want = b["W"] + 1.0 * b["dW"]  # rsla_extrap = 1
    if not abs(b["cast"] / want - 1) < 0.05:
        print(f"  FAIL: photons cast differ from W + p dW = {want:.6g} by more than 5%")
        ok = False
    # thread-count independence
    outs = []
    for nt in (1, 3):
        out = os.path.join(a.work, f"corr_t{nt}")
        run_driver(a.driver, prob, out, ["c_reduced=0.1", "rsla_correction=1"], threads=nt)
        outs.append(os.path.join(out, f"step_{ifr.NSTEPS:04d}"))
    for f in ("fHI.bin", "gamma.bin", "ngam.bin", "temp.bin"):
        if not filecmp.cmp(os.path.join(outs[0], f), os.path.join(outs[1], f), shallow=False):
            print(f"  FAIL: {f} differs between 1 and 3 threads")
            ok = False
    print(" 1 and 3 threads: " + ("identical fields" if ok else "see above"))
    return ok


def multi(a):
    ok = True
    nsteps = 12
    prob = os.path.join(a.work, "multi")
    os.makedirs(prob, exist_ok=True)
    for f in ("gas.bin", "sources.txt"):
        shutil.copy(os.path.join(a.problem, f), os.path.join(prob, f))
    with open(os.path.join(prob, "params.txt"), "w") as f:
        f.write(f"N = 32\nz_init = 10.0\nda_sim = 2e-4\nnsteps = {nsteps}\nlegacy_rt = 0\nlegacy_physics = 0\n")
    res = {}
    for tag, sets in (("c1", ["c_reduced=1"]), ("c0.3", ["c_reduced=0.3"]),
                      ("corr", ["c_reduced=0.3", "rsla_correction=1"])):
        out = os.path.join(a.work, tag)
        run_driver(a.driver, prob, out, sets)
        sd = os.path.join(out, f"step_{nsteps:04d}")
        fHI = np.fromfile(os.path.join(sd, "fHI.bin"), dtype=np.float32).astype(np.float64)
        gam = np.fromfile(os.path.join(sd, "gamma.bin"), dtype=np.float32).astype(np.float64).reshape(-1, 3)[:, 0]
        res[tag] = (fHI, gam)
    f0, g0 = res["c1"]
    m = f0 < 0.01
    x0 = np.mean(1 - f0)
    print(f" step {nsteps}: x_HII(c=1) = {x0:.4f}, ionised cells {m.sum()}")
    for tag in ("c0.3", "corr"):
        f, g = res[tag]
        dx = np.mean(1 - f) / x0 - 1
        dg = np.mean(g[m]) / np.mean(g0[m]) - 1
        print(f"  {tag:5s}: x_HII/x_HII(c=1) - 1 = {dx:+.4f}, <Gamma_HI>/<Gamma_HI>(c=1) - 1 = {dg:+.4f}")
        if tag == "c0.3" and not dx < -0.05:
            print("  FAIL: the uncorrected run is not > 5% low in the ionised volume")
            ok = False
        if tag == "corr" and not (abs(dx) < 0.02 and abs(dg) < 0.03):
            print("  FAIL: the corrected run is not within 2% (x_HII) and 3% (Gamma_HI) of full c")
            ok = False
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("driver")
    ap.add_argument("problem")
    ap.add_argument("work")
    ap.add_argument("--multi", action="store_true")
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    ok = multi(a) if a.multi else ifront(a)
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
