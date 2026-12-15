#!/usr/bin/env python3
"""Tables of tools/hyak/cache_locality.slurm (docs/cache_locality.md).

    cache_locality_table.py OUT [--ref main]

Reads OUT/<case>/<bin>/r<rep>/t<threads>/timing.txt (repeats r1, r2, ...;
r0 is the sampled probe and is left out) and prints, per case and thread
count, the minimum and the median of every RT phase timer and of the step
over the repeats, the spread (max - min) of the reference binary, and
each binary's change of the median against the reference. Then the NUMA
and THP counters of the node (/proc/vmstat deltas, median over the
repeats) and the r0 samples (AnonHugePages, pages per NUMA node).
"""
import argparse
import glob
import os
import re
import statistics

RT_KEYS = ["prep", "calc_rt_1", "calc_ray_1", "ray_tracing_1", "radiative_physics",
           "ray_tracing_3", "sync", "post_rt"]
STEP_COLS = ["hydro", "pm", "halos", "rt", "summaries", "io", "total"]
VM_KEYS = ["numa_hint_faults", "numa_hint_faults_local", "numa_pages_migrated", "numa_local",
           "numa_other", "thp_fault_alloc", "thp_fault_fallback", "thp_collapse_alloc"]


def read_timing(path):
    out = {}
    try:
        lines = open(path).read().splitlines()
    except OSError:
        return None
    steps = [l.split() for l in lines if l.strip() and not l.startswith("#")]
    if not steps:
        return None
    r = steps[-1]
    for i, k in enumerate(STEP_COLS):
        out[k] = float(r[5 + i])
    out["nray"] = int(r[4])
    out["nstep_rt"] = int(r[2])
    out["z"] = float(r[1])
    for l in lines:
        if "RT timers" in l:
            for k in RT_KEYS:
                m = re.search(rf"{k} ([0-9.eE+-]+)", l)
                if m:
                    out[k] = float(m.group(1))
        m = re.search(r"peak_rss_MB ([0-9.]+)", l)
        if m:
            out["rss_GB"] = float(m.group(1)) / 1024
    return out


def read_vm(base):
    def snap(f):
        d = {}
        try:
            for l in open(f):
                k, v = l.split()
                d[k] = int(v)
        except OSError:
            pass
        return d
    a, b = snap(base + ".vm0"), snap(base + ".vm1")
    return {k: b.get(k, 0) - a.get(k, 0) for k in VM_KEYS if k in a}


def read_mem(path):
    """last r0 sample: AnonHugePages and Rss [GB], pages per node."""
    try:
        lines = [l.split() for l in open(path) if l.strip()]
    except OSError:
        return None
    best = None
    for f in lines:
        d = {f[i].rstrip(":"): f[i + 1] for i in range(1, len(f) - 1, 2)}
        if "N0" in d:
            best = d
    return best


def med(v):
    return statistics.median(v) if v else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("--ref", default="main")
    a = ap.parse_args()
    for case in sorted(os.listdir(a.out)):
        cdir = os.path.join(a.out, case)
        if not os.path.isdir(cdir):
            continue
        bins = sorted(os.listdir(cdir), key=lambda b: (b != a.ref, b))
        threads = sorted({int(os.path.basename(p)[1:]) for p in glob.glob(f"{cdir}/*/r*/t*")
                          if os.path.isdir(p)})
        for t in threads:
            data = {}
            for b in bins:
                runs = []
                for rd in sorted(glob.glob(f"{cdir}/{b}/r*")):
                    if rd.endswith("/r0"):
                        continue
                    x = read_timing(f"{rd}/t{t}/timing.txt")
                    if x:
                        x["vm"] = read_vm(f"{rd}/t{t}")
                        runs.append(x)
                if runs:
                    data[b] = runs
            if a.ref not in data:
                continue
            ref = data[a.ref]
            r0 = ref[0]
            print(f"\n### {case}, {t} threads: step to z = {r0['z']:.4f}, {r0['nstep_rt']} RT substeps, "
                  f"{r0['nray'] / 1e6:.2f} M live rays; {len(ref)} repeats\n")
            keys = RT_KEYS + ["rt", "total"]
            hdr = "| phase | " + " | ".join(f"{b} min / med [s]" for b in data) + \
                  f" | {a.ref} spread [%] | " + " | ".join(f"{b} vs {a.ref} [%]" for b in data if b != a.ref) + " |"
            print(hdr)
            print("|" + "---|" * (hdr.count("|") - 1))
            for k in keys:
                cells = []
                for b in data:
                    v = [x[k] for x in data[b] if k in x]
                    cells.append(f"{min(v):.2f} / {med(v):.2f}" if v else "")
                rv = [x[k] for x in ref if k in x]
                spread = 100 * (max(rv) - min(rv)) / med(rv) if rv and med(rv) > 0 else float("nan")
                ch = []
                for b in data:
                    if b == a.ref:
                        continue
                    v = [x[k] for x in data[b] if k in x]
                    ch.append(f"{100 * (med(v) / med(rv) - 1):+.1f}" if v and med(rv) > 0 else "")
                name = {"rt": "RT total", "total": "step"}.get(k, k)
                print(f"| {name} | " + " | ".join(cells) + f" | {spread:.1f} | " + " | ".join(ch) + " |")
            print("\nNode counters per run (median of the repeats, /proc/vmstat deltas):\n")
            # numa_hint_faults_local / numa_hint_faults: the local share of the
            # accesses automatic NUMA balancing sampled (a locality measure
            # without hardware counters)
            print("| binary | " + " | ".join(VM_KEYS) + " | local share of hint faults |")
            print("|" + "---|" * (len(VM_KEYS) + 2))
            for b in data:
                row = []
                for k in VM_KEYS:
                    v = [x["vm"].get(k) for x in data[b] if x.get("vm") and k in x["vm"]]
                    row.append(f"{med(v):.0f}" if v else "")
                fr = [x["vm"]["numa_hint_faults_local"] / x["vm"]["numa_hint_faults"] for x in data[b]
                      if x.get("vm") and x["vm"].get("numa_hint_faults")]
                print(f"| {b} | " + " | ".join(row) + (f" | {med(fr):.3f} |" if fr else " | |"))
            probes = {b: read_mem(f"{cdir}/{b}/r0/t{t}.mem") for b in data}
            if any(probes.values()):
                print("\nProbe run r0, last sample: resident, anonymous huge pages, pages per NUMA node:\n")
                print("| binary | Rss [GB] | AnonHugePages [GB] | N0 pages | N1 pages | N1 share |")
                print("|---|---|---|---|---|---|")
                for b, d in probes.items():
                    if not d:
                        continue
                    n0, n1 = int(d.get("N0", 0)), int(d.get("N1", 0))
                    print(f"| {b} | {int(d.get('Rss', 0)) / 2**20:.1f} | {int(d.get('AnonHugePages', 0)) / 2**20:.1f} "
                          f"| {n0} | {n1} | {n1 / max(n0 + n1, 1):.2f} |")


if __name__ == "__main__":
    main()
