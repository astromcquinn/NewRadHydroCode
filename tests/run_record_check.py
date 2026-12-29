#!/usr/bin/env python3
"""The run record and the RT loss counters (docs/production_run.md, sections
1 and 11).

usage: run_record_check.py --rt RT_DRIVER --radhydro RADHYDRO --src SRC --work DIR
                           [--amrex --mpiexec "mpiexec flags..."]

1. params_effective.txt has derived.git_commit (SRC's HEAD when SRC is a git
   checkout and the build is current), compiler, build_type, cxx_flags.
2. radhydro: Log/ics_xxh64.txt lists every *.init* file of the ICs with the
   XXH64 computed here on its own; a changed byte changes the line of that
   file only; ics_checksum = 0 writes none; a restart leaves the file alone.
3. rt_loss: the same line for 1 and 4 threads (rays and M1), dropped photons
   above zero and below 1e-3 of the absorbed; no cell at the iteration cap.
   With --amrex the AMReX backend on 1 and 2 ranks against the serial code.
4. make_production.py refuses a ray pool above 2^31 for rays, not for M1/OTVET.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys

M = (1 << 64) - 1
P1, P2, P3, P4, P5 = (0x9E3779B185EBCA87, 0xC2B2AE3D27D4EB4F, 0x165667B19E3779F9, 0x85EBCA77C2B2AE63,
                      0x27D4EB2F165667C5)
fails = []


def rotl(x, r):
    return ((x << r) | (x >> (64 - r))) & M


def xxh64(b):
    """XXH64, seed 0, from the published description of the algorithm"""
    rnd = lambda a, i: rotl((a + i * P2) & M, 31) * P1 & M
    n, p = len(b), 0
    if n >= 32:
        v = [(P1 + P2) & M, P2, 0, -P1 & M]
        while p + 32 <= n:
            v = [rnd(v[i], int.from_bytes(b[p + 8 * i:p + 8 * i + 8], "little")) for i in range(4)]
            p += 32
        h = sum(rotl(x, r) for x, r in zip(v, (1, 7, 12, 18))) & M
        for x in v:
            h = ((h ^ rnd(0, x)) * P1 + P4) & M
    else:
        h = P5
    h = (h + n) & M
    while p + 8 <= n:
        h = (rotl(h ^ rnd(0, int.from_bytes(b[p:p + 8], "little")), 27) * P1 + P4) & M
        p += 8
    if p + 4 <= n:
        h = (rotl(h ^ (int.from_bytes(b[p:p + 4], "little") * P1 & M), 23) * P2 + P3) & M
        p += 4
    for c in b[p:]:
        h = rotl(h ^ (c * P5 & M), 11) * P1 & M
    h = (h ^ (h >> 33)) * P2 & M
    h = (h ^ (h >> 29)) * P3 & M
    return h ^ (h >> 32)


def check(ok, what):
    print(("  ok    " if ok else "  FAIL  ") + what)
    if not ok:
        fails.append(what)


def run(cmd, threads=1, ok=True):
    r = subprocess.run(cmd, capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS=str(threads)))
    if ok and r.returncode != 0:
        sys.exit(f"failed: {' '.join(cmd)}\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
    return r


def derived(path):
    out = {}
    for line in open(path):
        if line.startswith("derived."):
            k, _, v = line.partition("=")
            out[k.strip()[8:]] = v.strip()
    return out


def loss(text):
    lines = [l for l in text.splitlines() if "rt_loss " in l]
    if len(lines) != 1:
        sys.exit(f"{len(lines)} rt_loss lines")
    w = lines[0].split("rt_loss ", 1)[1].split()
    return dict(zip(w[0::2], w[1::2]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rt", required=True)
    ap.add_argument("--radhydro", required=True)
    ap.add_argument("--src", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--amrex", action="store_true")
    ap.add_argument("--mpiexec", default="")
    a = ap.parse_args()
    if os.path.isdir(a.work):
        shutil.rmtree(a.work)
    os.makedirs(a.work)
    fixed = ["--set", "legacy_rt=0", "--set", "legacy_physics=0"]
    mpi = re.split(r"[ ;]+", a.mpiexec.strip()) if a.mpiexec else []

    # ---- 3. the counters
    prob = os.path.join(a.src, "tests", "problems", "uniform_1src")
    base = [a.rt, prob]
    for name, extra in (("rays", []), ("m1", ["--set", "rt_method=m1"])):
        o = os.path.join(a.work, name)
        ser = loss(run(base + [o + "_1", "--set", "threads=1"] + fixed + extra).stdout)
        print(f"  {name}: {ser}")
        check(0 < float(ser["dropped_over_absorbed"]) < 1e-3, f"{name}: dropped photons in (0, 1e-3) of the absorbed")
        check(ser["capped_cells"] == "0", f"{name}: no cell at the iteration cap")
        if not a.amrex:
            det = ["--set", "deterministic_parallel=1"] if name == "rays" else []
            t1 = loss(run(base + [o + "_d1", "--set", "threads=1"] + fixed + extra + det).stdout)
            t4 = loss(run(base + [o + "_d4", "--set", "threads=4"] + fixed + extra + det, 4).stdout)
            check(t1 == t4, f"{name}: 1 and 4 threads give the same rt_loss line")
        else:
            am = ["--set", "rt_backend=amrex", "--set", "amrex_max_grid_size=16"]
            am += ["--set", "amrex_slab=1"] if name == "m1" else []
            r = [loss(run(mpi + ["-np", str(n)] + base + [f"{o}_r{n}"] + fixed + extra + am).stdout) for n in (1, 2)]
            check(r[0] == r[1], f"{name}: 1 and 2 ranks give the same rt_loss line")
            d = abs(float(r[0]["dropped_per_H"]) / float(ser["dropped_per_H"]) - 1)
            check(d < 0.05, f"{name}: AMReX against serial, dropped photons within 5 % ({d:.2e})")

    # ---- 1. the build
    d = derived(os.path.join(a.work, "rays_1", "params_effective.txt"))
    print("  " + "; ".join(f"{k} = {d.get(k)}" for k in ("git_commit", "compiler", "build_type", "cxx_flags")))
    check(all(d.get(k) for k in ("git_commit", "compiler", "build_type", "cxx_flags")), "the record names the build")
    check("-ffp-contract=off" in d.get("cxx_flags", ""), "the record has the floating-point flags")
    g = subprocess.run(["git", "-C", a.src, "rev-parse", "HEAD"], capture_output=True, text=True)
    if g.returncode == 0:
        check(re.fullmatch(r"[0-9a-f]{40}(-dirty)?", d["git_commit"]) is not None, "git_commit is a commit")
        if d["git_commit"][:40] != g.stdout.strip():
            print("  note: the build is older than the checkout's HEAD")

    # ---- 2. the initial conditions
    p2 = os.path.join(a.work, "prob")
    shutil.copytree(os.path.join(a.src, "tests", "problems_full", "smoke"), p2)
    ics = os.path.join(p2, "ics")
    want = {f: f"{xxh64(open(os.path.join(ics, f), 'rb').read()):016x}" for f in sorted(os.listdir(ics)) if ".init" in f}
    listed = lambda o: dict(reversed(l.split()) for l in open(os.path.join(o, "Log", "ics_xxh64.txt")))
    full = lambda o, *more: run([a.radhydro, p2, os.path.join(a.work, o), "--quiet", "--set", "run_steps=1",
                                 "--set", "restart_every=1"] + list(more))
    full("A")
    got = listed(os.path.join(a.work, "A"))
    check(len(want) >= 2 and {k: v for k, v in got.items() if ".init" in k} == want,
          f"ics_xxh64.txt: the checksums of {', '.join(want)}")
    f = os.path.join(a.work, "A", "Log", "ics_xxh64.txt")
    before = open(f).read(), os.stat(f).st_mtime_ns
    ck = os.path.join(a.work, "A", "restart", "checkpoint.bin")
    full("A", "--restart", ck)
    check((open(f).read(), os.stat(f).st_mtime_ns) == before, "a restart leaves ics_xxh64.txt alone")
    full("B", "--set", "ics_checksum=0")
    check(not os.path.exists(os.path.join(a.work, "B", "Log", "ics_xxh64.txt")), "ics_checksum = 0: no file")
    u = os.path.join(ics, "u_gas.init")
    b = bytearray(open(u, "rb").read())
    b[len(b) // 2] ^= 1
    open(u, "wb").write(b)
    full("C")
    new = listed(os.path.join(a.work, "C"))
    check([k for k in got if new[k] != got[k]] == ["u_gas.init"], "one changed bit: only u_gas.init's checksum changes")

    # ---- 4. make_production.py
    mp = [sys.executable, os.path.join(a.src, "tools", "production", "make_production.py")]
    for m, good in (("rays", False), ("m1", True), ("otvet", True)):
        o = os.path.join(a.work, "mp_" + m)
        r = run(mp + [o, "--N", "1024", "--no-ics", "--rt-method", m], ok=False)
        text = open(os.path.join(o, "params.txt")).read() if good and r.returncode == 0 else ""
        check((r.returncode == 0) == good and (not good or f"\nrt_method = {m}\n" in text)
              and (good or "2^31" in r.stderr), f"make_production.py --N 1024 --rt-method {m}: "
              + ("written" if good else "refused (2^31 ray links)"))

    if fails:
        sys.exit("FAIL:\n  " + "\n  ".join(fails))
    print("OK")


main()
