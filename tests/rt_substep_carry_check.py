#!/usr/bin/env python3
"""The at-least-one-substep rule with rt_substep_carry = 1: the warning, the
light-travel record and the debt limit (docs/rt_substep_carry.md).

    rt_substep_carry_check.py RT_DRIVER PROBLEM_DIR OUTDIR [RADHYDRO FULL_PROBLEM]

rt_driver on tests/problems/uniform_1src (N = 32, z = 10, da = 1e-4, 10
steps: 12.2 RT cells of light per hydro step at c), legacy_rt = 0:

1. c_reduced = 0.01, rt_substep_carry = 1 (0.12 substeps of light per step):
   every step takes one substep, so the radiation moves at 0.082 c, 8.2 times
   the request. stderr carries the warning for the 1st and the 10th such step
   and no other; stdout ends with the "rt_light" summary (guard_steps 10,
   actual_over_requested 8.19, c_eff_mean 0.082, carry -8.78).
2. The same with rt_light_diag = 1: one "rt_light_step" line per step whose
   c_eff is the step's own cell / light distance (from stats.txt's
   scalefactor), whose distances are the running sums, and every output file
   byte-identical to run 1 (the record is output only).
3. rt_carry_debt_max = 1 on run 1: the same substeps and output files (a
   step cannot take fewer than one), the carry held at -1, debt_cut 7.78.
4. c_reduced = 1 (12 substeps per step): no warning, no "rt_light" line on
   stdout; rt_light_diag = 1 and rt_carry_debt_max = 1 leave every output
   file byte-identical, and the record shows guard_steps 0 and the requested
   distance to within half a cell.
5. rt_substep_carry = 0, c_reduced = 0.01: calc_timestep's own warning in
   every step (as before), and the summary.
6. rt_carry_debt_max without rt_substep_carry, or below 0.5, is refused.

With RADHYDRO and a full-loop problem (tests/problems_full/smoke, 15 steps,
the RT in the last 3): c_reduced = 1e-4 with rt_substep_carry = 1; the
warning, timing.txt's "# rt_light_step" lines (rt_light_diag = 1) and
"# rt_light" summary for the 3 RT steps only, although the carry has been
falling since step 1; every file but timing.txt identical with and without
rt_light_diag.
"""
import filecmp
import math
import os
import shutil
import subprocess
import sys

OK = True


def check(cond, msg):
    global OK
    print(("ok   " if cond else "FAIL ") + msg)
    OK = OK and bool(cond)


def run(driver, prob, out, sets, expect_fail=False):
    if os.path.isdir(out):
        shutil.rmtree(out)
    cmd = [driver, prob, out]
    for kv in sets:
        cmd += ["--set", kv]
    env = dict(os.environ, OMP_NUM_THREADS="1")
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env)
    if expect_fail:
        return r
    if r.returncode != 0:
        print(r.stdout[-2000:], r.stderr[-2000:])
        sys.exit(f"failed: {' '.join(cmd)}")
    return r


def tree(d, skip=()):
    out = []
    for root, _, fs in os.walk(d):
        for f in fs:
            rel = os.path.relpath(os.path.join(root, f), d)
            if rel not in skip and f != "params_effective.txt":  # names the flags compared
                out.append(rel)
    return sorted(out)


def same(a, b, skip=()):
    fa, fb = tree(a, skip), tree(b, skip)
    return bool(fa) and fa == fb and all(filecmp.cmp(os.path.join(a, f), os.path.join(b, f), shallow=False) for f in fa)


def stats(path):
    d = {}
    for line in open(path):
        if " = " in line:
            k, v = line.split(" = ", 1)
            d[k.strip()] = v.split()[0]
    return d


def summary(text):
    """the "rt_light steps ..." line as a dict (None if absent)"""
    for line in text.splitlines():
        f = line.replace("#", " ").split()
        if f[:2] == ["rt_light", "steps"]:
            return {f[i]: float(f[i + 1]) for i in range(1, len(f) - 1, 2)}
    return None


def step_lines(text):
    rows = []
    for line in text.splitlines():
        f = line.replace("#", " ").split()
        if f and f[0] == "rt_light_step" and f[1] != "istep":
            rows.append([float(v) for v in f[1:]])
    return rows


def main():
    driver, prob, odir = sys.argv[1:4]
    os.makedirs(odir, exist_ok=True)
    base = ["legacy_rt=0"]
    slow = base + ["rt_substep_carry=1", "c_reduced=0.01"]

    # 1. the audit's case
    o1 = os.path.join(odir, "c001")
    r1 = run(driver, prob, o1, slow)
    ns = [int(stats(os.path.join(o1, f"step_{n:04d}", "stats.txt"))["nstep_rt"]) for n in range(1, 11)]
    check(ns == [1] * 10, f"c_reduced = 0.01: one substep in every step ({ns})")
    warn = [l for l in r1.stderr.splitlines() if "warning" in l]
    check(len(warn) == 2 and "step 1:" in warn[0] and "step 10:" in warn[1],
          f"the warning at the 1st and 10th guard step only ({len(warn)} lines)")
    check(all("rt_substep_carry = 1" in l and "c_reduced = 0.01" in l and "at 0.08" in l for l in warn),
          "the warning names rt_substep_carry, c_reduced and the speed 0.08 c")
    s1 = summary(r1.stdout)
    check(s1 is not None, "stdout carries the rt_light summary")
    if s1:
        check(s1["steps"] == 10 and s1["guard_steps"] == 10 and s1["guard_run_max"] == 10 and s1["x_lt_1_steps"] == 10,
              "summary: 10 steps, the rule acted in all of them")
        check(abs(s1["actual_over_requested"] - 8.19) < 0.02 and abs(s1["c_eff_mean"] - 0.0819) < 2e-4
              and s1["c_req_mean"] == 0.01,
              f"summary: the radiation moved {s1['actual_over_requested']:.3f} times the requested distance, "
              f"c_eff = {s1['c_eff_mean']:.4f} c")
        check(abs(s1["actual_Mpc_h"] - 10 * 5 / 32) < 1e-6, "summary: 10 cells of 5/32 Mpc/h")
        check(abs(s1["carry"] + 8.7787) < 1e-3 and s1["carry_min"] == s1["carry"] and s1["debt_cut"] == 0,
              f"summary: carry {s1['carry']:.4f}")

    # 2. the per-step record; output only
    o2 = os.path.join(odir, "c001_diag")
    r2 = run(driver, prob, o2, slow + ["rt_light_diag=1"])
    check(same(o1, o2), "rt_light_diag = 1: every output file byte-identical")
    rows = step_lines(r2.stdout)
    check(len(rows) == 10 and "rt_light_step istep c_req c_eff" in r2.stdout, f"10 rt_light_step lines ({len(rows)})")
    good = len(rows) == 10
    carry = 0.0
    for n, row in enumerate(rows, 1):
        istep, c_req, c_eff, x, want, nstep, guard, cr, req, act, ng, cmin = row
        st = stats(os.path.join(o2, f"step_{n:04d}", "stats.txt"))
        a2 = float(st["scalefactor"])
        # the step [a2 - da, a2]: light distance in Mpc/h over the cell
        dl = 2 * 2.99792458e5 / (100 * math.sqrt(0.27)) * (math.sqrt(a2) - math.sqrt(a2 - 1e-4))
        good = good and istep == n and c_req == 0.01 and nstep == 1 and guard == 1 and ng == n
        good = good and abs(c_eff - (5 / 32) / dl) < 1e-5 * c_eff and abs(x - 0.01 * dl / (5 / 32)) < 1e-5 * x  # 6 digits
        good = good and abs(want - (x + carry)) < 1e-4
        carry += x - 1
        good = good and abs(cr - carry) < 1e-4 and abs(cmin - carry) < 1e-4 and abs(act - n * 5 / 32) < 1e-7
    check(good, "the step lines: c_eff = cell / light distance of the step, the carry and the running sums")
    check(summary(r2.stdout) == s1, "the same summary")

    # 3. the debt limit where the steps stay short: same substeps, the carry held
    o3 = os.path.join(odir, "c001_debt")
    r3 = run(driver, prob, o3, slow + ["rt_carry_debt_max=1"])
    s3 = summary(r3.stdout)
    check(same(o1, o3), "rt_carry_debt_max = 1, light always short: every output file byte-identical")
    check(s3 and s3["carry"] == -1 and s3["carry_min"] == -1 and abs(s3["debt_cut"] - 7.7787) < 1e-3
          and s3["guard_steps"] == 10, "the carry is held at -1, debt_cut 7.78")

    # 4. c_reduced = 1: nothing reported, nothing changed
    o4 = os.path.join(odir, "c1")
    r4 = run(driver, prob, o4, base + ["rt_substep_carry=1"])
    check("warning" not in r4.stderr and "rt_light" not in r4.stdout,
          "c_reduced = 1: no warning and no rt_light line (the output of before)")
    o5 = os.path.join(odir, "c1_diag")
    r5 = run(driver, prob, o5, base + ["rt_substep_carry=1", "rt_light_diag=1", "rt_carry_debt_max=1"])
    check(same(o4, o5), "c_reduced = 1: rt_light_diag and rt_carry_debt_max leave every output file byte-identical")
    s5 = summary(r5.stdout)
    check(s5 and s5["guard_steps"] == 0 and s5["x_lt_1_steps"] == 0 and s5["debt_cut"] == 0
          and abs(s5["actual_Mpc_h"] - s5["requested_Mpc_h"]) <= 0.5 * 5 / 32 and abs(s5["carry"]) <= 0.5,
          "c_reduced = 1: the requested distance to within half a cell, guard_steps 0")

    # 5. without the carry: the original's warning, every step
    o6 = os.path.join(odir, "c001_nocarry")
    r6 = run(driver, prob, o6, base + ["c_reduced=0.01"])
    warn = [l for l in r6.stderr.splitlines() if "warning" in l]
    check(len(warn) == 10 and all("nstep_rt = 0 < 1" in l for l in warn),
          f"rt_substep_carry = 0: calc_timestep's warning in every step ({len(warn)})")
    s6 = summary(r6.stdout)
    check(s6 and s6["guard_steps"] == 10 and s6["carry"] == 0 and abs(s6["actual_over_requested"] - 8.19) < 0.02,
          "rt_substep_carry = 0: the summary")
    check(same(o1, o6), "one substep per step either way: the same output files")

    # 6. refused parameters
    for sets, what in ((base + ["rt_carry_debt_max=1"], "without rt_substep_carry"),
                       (slow + ["rt_carry_debt_max=0.2"], "below 0.5"),
                       (slow + ["rt_light_diag=2"], "rt_light_diag = 2")):
        r = run(driver, prob, os.path.join(odir, "refused"), sets, expect_fail=True)
        check(r.returncode != 0 and ("rt_carry_debt_max" in r.stderr or "rt_light_diag" in r.stderr),
              f"refused: {what}")

    # the full loop: timing.txt
    if len(sys.argv) >= 6:
        radhydro, full = sys.argv[4:6]
        sets = base + ["rt_substep_carry=1", "c_reduced=0.0001"]
        f1, f2 = os.path.join(odir, "full"), os.path.join(odir, "full_diag")
        q1 = run(radhydro, full, f1, sets)
        q2 = run(radhydro, full, f2, sets + ["rt_light_diag=1"])
        check(same(f1, f2, skip=("timing.txt",)), "radhydro: rt_light_diag = 1 changes no file but timing.txt")
        t1, t2 = open(os.path.join(f1, "timing.txt")).read(), open(os.path.join(f2, "timing.txt")).read()
        rows = step_lines(t2)
        nrt = sum(1 for l in t2.splitlines() if l.strip() and not l.startswith("#") and int(l.split()[3]) > 0)
        check(not step_lines(t1) and len(rows) == nrt == 3,
              f"radhydro: a '# rt_light_step' line for each of the {nrt} steps with RT, none without the flag")
        st = summary(t1)
        check(st is not None and st == summary(t2) and st["steps"] == 3 and st["guard_steps"] == 3,
              "radhydro: the '# rt_light' summary in timing.txt, 3 RT steps, the rule acted in all")
        # the carry has been falling since the first step of the run (no RT yet)
        check(st is not None and st["carry_max"] < -10 and st["actual_over_requested"] > 10,
              f"radhydro: the RT starts with a debt of {-st['carry_max']:.1f} substeps; "
              f"the radiation moved {st['actual_over_requested']:.1f} times the requested distance")
        check(all(len(l.split()) == 12 for l in t2.splitlines() if l.strip() and not l.startswith("#")),
              "radhydro: the step lines of timing.txt keep their 12 columns")
        warn = [l for l in q1.stderr.splitlines() if "warning" in l and "rt_substep_carry = 1" in l]
        check(len(warn) == 1 and summary(q1.stdout) == st and summary(q2.stdout) == st,
              "radhydro: the warning at the first RT step, the summary on stdout")

    for d in ("c001", "c001_diag", "c001_debt", "c1", "c1_diag", "c001_nocarry", "refused", "full", "full_diag"):
        shutil.rmtree(os.path.join(odir, d), ignore_errors=True)
    print("PASS" if OK else "FAILED")
    return 0 if OK else 1


if __name__ == "__main__":
    sys.exit(main())
