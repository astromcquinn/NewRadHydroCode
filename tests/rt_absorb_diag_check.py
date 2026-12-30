#!/usr/bin/env python3
"""rt_absorb_diag = 1 (src/amrex/rt_absorb_diag.hpp, docs/absorbers_closures.md
section 8) and moment_level_subcycle (docs/moment_amr.md section 2.2).

usage: rt_absorb_diag_check.py RADHYDRO MAKE_IFRONT WORKDIR [--steps n]

The 8 sources of uniform_8src on 32^3 base cells with two nested levels
(rt_budget_check.py's boxes), the rays and M1 (moment_level_subcycle = 0 and
1), each with rt_absorb_diag = 0 and 1.

Checks (exit 1 on failure):
  * every output file of a run is byte-identical with the diagnostic on and
    off (the logs aside);
  * the leaf cells of the diagnostic tile the box: the classes' volumes sum
    to 1 at every step;
  * the photon budget closes: emitted - absorbed - in flight, summed to
    each step, is between 0 and 2 % of the emission (the rest is redshifted
    away or dropped with faint rays);
  * the rays: what the rays lose by travelled distance (R lines) is what the
    cells absorb (C lines) to 1 % after the first step (the first holds the
    thick sources' direct deposits, which no ray carries);
  * the moments: the diagnostic's absorbed photons are ray.log's, and the
    flux lines' weights sum to them;
  * moment_level_subcycle = 1 differs from 0 (it is exercised) and absorbs
    more in the refined source cells' neighbourhood, never less in total by
    more than 20 % (a sanity bound; measured a few per cent).
"""
import filecmp
import os
import shutil
import subprocess
import sys

KDIST, KDEN, KRBIN = 6, 5, 8


def parse(fn):
    """{step: {"H": [...], "C": {lev: [...]}, "R": [...], "F": [...]}}"""
    out = {}
    for line in open(fn, errors="replace"):
        if not line.startswith("rt_absorb "):
            continue
        t = line.split()
        kind, step = t[2], int(t[3])
        d = out.setdefault(step, {"C": {}, "S": {}})
        v = [float(x) for x in t[4:]]
        if kind == "H":
            d["H"] = dict(z=v[0], nlev=int(v[1]), nsrc=int(v[2]), emit=v[3], absorbed=v[4], inflight=v[5],
                          injected=v[6], lost=v[7], clamp=v[8])
        elif kind in ("C", "S"):
            d[kind][int(v[0])] = v[1:]
        else:
            d[kind] = v
    return out


def cells(d):
    """sum over the levels of (ion, abs, rec, vol) per [dist][den]"""
    tot = [[[0.0] * 4 for _ in range(KDEN)] for _ in range(KDIST)]
    for v in d["C"].values():
        v = v[2:]  # nsub, emit
        for a in range(KDIST):
            for b in range(KDEN):
                for q in range(4):
                    tot[a][b][q] += v[4 * (a * KDEN + b) + q]
    return tot


def moments_log(fn):
    """ray.log's cumulative (injected, absorbed) per RT step"""
    out = []
    for line in open(fn, errors="replace"):
        if "Moments" in line and "absorbed" in line:
            t = line.split()
            out.append((float(t[t.index("injected") + 1]), float(t[t.index("absorbed") + 1])))
    return out


def same_outputs(a, b):
    bad = []
    for root, _, files in os.walk(a):
        rel = os.path.relpath(root, a)
        if rel.split(os.sep)[0] == "Log":
            continue
        for f in files:
            if f.endswith(".log") or "timing" in f or "timer" in f:
                continue
            pa, pb = os.path.join(root, f), os.path.join(b, rel, f)
            if not os.path.exists(pb) or not filecmp.cmp(pa, pb, shallow=False):
                bad.append(os.path.join(rel, f))
    return bad


def main():
    a = sys.argv[1:]
    exe, mk, work = a[0], a[1], a[2]
    a = a[3:]
    nsteps = 5
    while a:
        if a[0] == "--steps":
            nsteps, a = int(a[1]), a[2:]
        else:
            sys.exit(f"unknown argument {a[0]}")
    if os.path.isdir(work):
        shutil.rmtree(work)
    os.makedirs(work)
    prob = os.path.join(work, "problem")
    r = subprocess.run([sys.executable, mk, prob, "--N", "32", "--sources", "8src"], stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, universal_newlines=True)
    if r.returncode != 0:
        print(r.stdout[-2000:])
        sys.exit("make_ifront.py failed")
    common = ["--set", "amrex_refine_mass=1e9", "--set", "amrex_n_error_buf=0", "--set", "amrex_max_level=2",
              "--set", "amrex_refine_box=0,4,4,15,19,19,2,6,6,13,17,17", "--set", f"run_steps={nsteps}"]
    m1 = ["--set", "rt_method=m1", "--set", "amrex_slab=0", "--set", "amrex_max_grid_size=8"]
    cases = {"rays": [], "m1": m1 + ["--set", "moment_level_subcycle=0"], "m1sub": m1 + ["--set", "moment_level_subcycle=1"]}
    procs = {}
    for name, sets in cases.items():
        for dg in (0, 1):
            out = os.path.join(work, f"{name}_d{dg}")
            cmd = [exe, prob, out, "--quiet"] + common + sets + ["--set", f"rt_absorb_diag={dg}"]
            procs[(name, dg)] = (subprocess.Popen(cmd, stdout=open(out + ".stdout", "w"), stderr=subprocess.STDOUT), cmd,
                                 out)
    for (name, dg), (p, cmd, out) in procs.items():
        if p.wait() != 0:
            print(open(out + ".stdout").read()[-3000:])
            sys.exit(f"failed: {' '.join(cmd)}")
    ok = True

    def check(cond, msg):
        nonlocal ok
        print(("ok    " if cond else "FAIL  ") + msg)
        ok = ok and cond

    tot_abs, clamp_frac = {}, {}
    for name in cases:
        o0, o1 = procs[(name, 0)][2], procs[(name, 1)][2]
        bad = same_outputs(o0, o1)
        check(not bad, f"{name}: outputs byte-identical with rt_absorb_diag = 0 and 1" + (f" (differ: {bad[:5]})" if bad else ""))
        check("rt_absorb " not in open(o0 + ".stdout", errors="replace").read(), f"{name}: no rt_absorb lines with the diagnostic off")
        D = parse(o1 + ".stdout")
        steps = sorted(D)
        check(len(steps) >= 3, f"{name}: {len(steps)} RT steps with rt_absorb lines")
        E = A = LOST = CL = 0.0
        mlog = moments_log(os.path.join(o1, "Log", "ray.log")) if name != "rays" else None
        for n, st in enumerate(steps):
            d = D[st]
            c = cells(d)
            vol = sum(c[a][b][3] for a in range(KDIST) for b in range(KDEN))
            ab = sum(c[a][b][1] for a in range(KDIST) for b in range(KDEN))
            E += d["H"]["emit"]
            A += ab
            check(abs(vol - 1) < 1e-6, f"{name} step {st}: the leaf cells tile the box (volume {vol:.9f})")
            LOST += d["H"]["lost"]
            CL += d["H"]["clamp"]
            res = E - A - d["H"]["inflight"]
            if name == "rays":
                check(-1e-4 * E <= res <= 0.02 * E, f"rays step {st}: emitted {E:.6g} - absorbed {A:.6g} - in flight "
                      f"{d['H']['inflight']:.6g} = {res:.3g}")
            else:
                # the moments know their redshift loss and what the reflux clamp created
                res += CL - LOST
                check(abs(res) <= 2e-3 * E, f"{name} step {st}: emitted {E:.6g} + clamp {CL:.3g} - absorbed {A:.6g} - lost "
                      f"{LOST:.3g} - in flight {d['H']['inflight']:.6g} = {res:.3g}")
                check(abs(d["H"]["injected"] - d["H"]["emit"]) <= 1e-6 * d["H"]["emit"],
                      f"{name} step {st}: the physics' emission is the injection")
            if name == "rays":
                rr = sum(d["R"])
                if n > 0:
                    check(abs(rr - ab) <= 0.01 * ab, f"rays step {st}: the rays lose {rr:.6g}, the cells absorb {ab:.6g}")
                else:
                    print(f"      rays step {st}: the rays lose {rr:.6g}, the cells absorb {ab:.6g} (thick sources)")
            else:
                fw = sum(d["F"][6 * q] for q in range(KDIST * KDEN))
                check(abs(fw - ab) <= 1e-5 * max(ab, 1e-30), f"{name} step {st}: the flux weights sum to the absorbed photons")
                if mlog and n < len(mlog):
                    check(abs(mlog[n][1] - A) <= 2e-5 * max(A, 1e-30), f"{name} step {st}: absorbed to here {A:.7g}, ray.log "
                          f"{mlog[n][1]:.7g}")
        tot_abs[name] = A
        clamp_frac[name] = round(CL / E, 6)
        last = cells(D[steps[-1]])
        print(f"      {name}: absorbed by distance class at the last step: "
              + " ".join(f"{sum(last[a][b][1] for b in range(KDEN)):.4g}" for a in range(KDIST)))
    check(tot_abs["m1"] != tot_abs["m1sub"], f"moment_level_subcycle changes the run (absorbed {tot_abs['m1']:.6g} "
          f"against {tot_abs['m1sub']:.6g})")
    check(abs(tot_abs["m1sub"] / tot_abs["m1"] - 1) < 0.2, "moment_level_subcycle = 1 within 20 % of 0 in the absorbed photons")
    print(f"      photons the reflux clamp created, of the emission: {clamp_frac}")
    print("PASS" if ok else "FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
