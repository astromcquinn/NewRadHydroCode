#!/usr/bin/env python3
"""Cost and ray statistics of radhydro runs from their logs (docs/rt_moments.md section 8.13).

usage: ray_cost_stats.py RUN_DIR[:label] [...] [--fit] [--tsv FILE]

RUN_DIR is the directory with params.txt, run.log, slurm-*.out and run/Log/ray.log.
Per run, from run.log's last lines: total wall, the RT timers (ray_tracing_1,
ray_tracing_3, radiative_physics, the rest), io, peak RSS, the pool guard's counts;
from slurm-*.out the elapsed time and the executable; from ray.log (one block per RT
substep; rays only): the pool, the live rays (mean over substeps, at the end), the
totals of casts, merges, splits and deletions, the source cells and the rays they
emit per substep against the live rays, and an upper bound on the share of the live
rays within 4 and 8 cells of their source (emitted rays x substeps of travel, before
any split: the rays at r < rmax(nside_init) are at the emission level).

--fit: least squares of the hydro steps' wall time on the step's casts and its RT
substeps (steps that wrote cubes or checkpoints left out), i.e. the cost per cast
and the cost per substep that does not depend on the rays.
Reads logs only; writes nothing but --tsv.
"""
import glob
import os
import re
import sys


def params(d):
    p = {}
    for line in open(os.path.join(d, "params.txt")):
        line = line.split("#")[0]
        k, s, v = line.partition("=")
        if s:
            p[k.strip()] = v.strip()
    return p


def read_runlog(d):
    steps, tot, tim, guard = [], {}, {}, None
    for line in open(os.path.join(d, "run.log"), errors="replace"):
        m = re.match(r"\s*step\s+(\d+)\s+z =\s*([\d.]+)\s+nstep_rt =\s*(\d+)\s+Nsource =\s*(\d+)\s+([\d.]+) s", line)
        if m:
            steps.append([int(m[1]), float(m[2]), int(m[3]), int(m[4]), float(m[5])])
        elif line.lstrip().startswith("radhydro:") and "total" in line:
            tot["total"] = float(re.search(r"total ([\d.]+) s", line)[1])
            for k in ("hydro", "pm", "halos", "rt", "summaries", "io"):
                tot[k] = float(re.search(rf"\b{k} ([\d.]+)", line)[1])
            tot["rss_mb"] = float(re.search(r"peak RSS ([\d.]+) MB", line)[1])
        elif line.lstrip().startswith("RT timers"):
            t = line.split(":", 1)[1].split()
            tim = {t[i]: float(t[i + 1]) for i in range(0, len(t) - 1, 2)}
        elif "ray pool guard" in line:
            m = re.search(r"limited in (\d+) substeps, merging forced in (\d+)", line)
            guard = (int(m[1]), int(m[2]))
    return steps, tot, tim, guard


def read_slurm(d):
    out = {}
    for f in sorted(glob.glob(os.path.join(d, "slurm-*.out"))):
        for line in open(f, errors="replace"):
            if "Elapsed (wall clock)" in line:
                out["elapsed"] = line.split()[-1]
            elif "Maximum resident set size" in line:
                out["maxrss_gb"] = int(line.split()[-1]) / 1e6
            elif " starting " in line and " on " in line:
                out["node"] = line.split(" on ")[1].split(",")[0]
    for line in open(os.path.join(d, "run.log"), errors="replace"):
        if "Command being timed" in line:
            out["exe"] = line.split('"')[1].split()[0]
    return out


def read_raylog(d):
    """Per RT substep: [hydro step, z, live rays, source cells, cast, merge, split, delete]."""
    rows, cur, hstep = [], None, 0
    f = os.path.join(d, "run", "Log", "ray.log")
    if not os.path.exists(f):
        return rows
    for line in open(f, errors="replace"):
        t = line.split()
        if len(t) < 4:
            continue
        if t[0] == "Hydro":
            hstep = int(t[3])
        elif t[0] == "RT" and t[1] == "step":
            cur = [hstep, float(t[4]), 0, 0, 0, 0, 0, 0]
            rows.append(cur)
        elif cur is None:
            continue
        elif t[0] == "Rays" and len(t) == 4:
            cur[2] = int(t[2])
        elif t[0] == "Sources":
            cur[3] = int(t[2])
        elif t[0] in ("Cast", "Merge", "Split", "Delete"):
            cur[{"Cast": 4, "Merge": 5, "Split": 6, "Delete": 7}[t[0]]] = int(t[2])
    return rows


def main():
    runs, fit, tsv = [], False, None
    a = sys.argv[1:]
    while a:
        x = a.pop(0)
        if x == "--fit":
            fit = True
        elif x == "--tsv":
            tsv = a.pop(0)
        else:
            d, _, lab = x.partition(":")
            runs.append((d.rstrip("/"), lab or os.path.basename(d.rstrip("/"))))
    out = []
    for d, lab in runs:
        p = params(d)
        N = int(p["N"])
        f = int(p.get("nray_max_factor", 15))
        linit = int(p.get("ray_lside_init", 2))
        nemit = 12 * 4 ** linit
        rpc = float(p.get("ray_per_cell", 1))
        steps, tot, tim, guard = read_runlog(d)
        sl = read_slurm(d)
        rows = read_raylog(d)
        print(f"== {lab}: {d}")
        print(f"   rt_method {p.get('rt_method', 'rays')}, N = {N}, nray_max_factor = {f}, nside_merge = {p.get('nside_merge', 2)}, "
              f"ray_lside_init = {linit}, ray_per_cell = {rpc:g}, moment_inject = {p.get('moment_inject', '-')}")
        print(f"   executable {sl.get('exe', '?')}, node {sl.get('node', '?')}")
        if not tot:
            print("   not finished (no totals in run.log)")
            continue
        rt = tot["rt"]
        ray_part = tim.get("ray_tracing_1", 0) + tim.get("ray_tracing_3", 0) + tim.get("calc_ray_1", 0)
        chem = tim.get("radiative_physics", 0)
        rest = rt - ray_part - chem
        print(f"   wall {sl.get('elapsed', '?')} (timers' total {tot['total']:.0f} s): rt {rt:.0f}, io {tot['io']:.0f}, pm {tot['pm']:.0f}, "
              f"halos {tot['halos']:.0f}, hydro {tot['hydro']:.0f}, summaries {tot['summaries']:.0f}; peak RSS {tot['rss_mb'] / 1e3:.0f} GB")
        print(f"   RT [s]: substeps {int(tim.get('substeps', 0))}; ray_tracing_1 {tim.get('ray_tracing_1', 0):.0f} ({tim.get('ray_tracing_1', 0) / rt:.1%}), "
              f"ray_tracing_3 {tim.get('ray_tracing_3', 0):.0f} ({tim.get('ray_tracing_3', 0) / rt:.1%}), "
              f"radiative_physics {chem:.0f} ({chem / rt:.1%}), calc_ray_1 {tim.get('calc_ray_1', 0):.0f}, "
              f"calc_rt_1 {tim.get('calc_rt_1', 0):.0f}, sync {tim.get('sync', 0):.0f}, post_rt {tim.get('post_rt', 0):.0f}, prep {tim.get('prep', 0):.0f}; "
              f"rest besides rays and photochemistry {rest:.0f} ({rest / rt:.1%})")
        print(f"   pool guard: limited {guard[0] if guard else '?'}, forced {guard[1] if guard else '?'} substeps")
        rec = dict(label=lab, N=N, f=f, wall=tot["total"], rt=rt, rt1=tim.get("ray_tracing_1", 0), rt3=tim.get("ray_tracing_3", 0),
                   chem=chem, io=tot["io"], rss_gb=tot["rss_mb"] / 1e3, limited=guard[0] if guard else -1, forced=guard[1] if guard else -1,
                   substeps=int(tim.get("substeps", 0)), live_mean=0, live_end=0, casts=0, merges=0, splits=0)
        act = [r for r in rows if r[3] > 0]
        if rows and act and sum(r[4] for r in rows) > 0:
            pool = f * N ** 3
            casts = sum(r[4] for r in rows)
            live_mean = sum(r[2] for r in rows) / len(rows)
            last = rows[-1]
            hw = max(r[2] for r in rows)
            print(f"   pool {pool:.4e}; live rays: mean over the {len(rows)} substeps {live_mean / N**3:.2f} per cell, "
                  f"over the {len(act)} with sources {sum(r[2] for r in act) / len(act) / N**3:.2f}, at the end {last[2] / N**3:.2f} "
                  f"({last[2] / pool:.3f} of the pool), high water {hw / pool:.3f} of the pool")
            print(f"   totals: casts {casts:.4e}, merges {sum(r[5] for r in rows):.4e}, splits {sum(r[6] for r in rows):.4e}, deletions {sum(r[7] for r in rows):.4e}")
            print(f"   ray-proportional timers (ray_tracing_1 + ray_tracing_3 + calc_ray_1) per cast: {ray_part / casts * 1e9:.2f} ns wall")
            print("   z, source cells, rays emitted per substep, live rays, emitted / live, emitted x 4 / live, x 8 / live, splits / emitted, merges / live:")
            for z in (10, 9, 8, 7, 6.5, 6, 5.5, 5.01):
                r = next((r for r in rows if r[1] <= z and r[3] > 0), None)
                if r and r[2] > 0:
                    e = nemit * r[3]
                    print(f"     {z:5.2f} {r[3]:8d} {e:.3e} {r[2]:.3e} {e / r[2]:.3f} {min(4 * e / r[2], 1):.3f} {min(8 * e / r[2], 1):.3f} "
                          f"{r[6] / e:.2f} {r[5] / r[2]:.3f}")
            rec.update(live_mean=live_mean / N ** 3, live_end=last[2] / N ** 3, casts=casts, merges=sum(r[5] for r in rows), splits=sum(r[6] for r in rows))
            if fit:
                import numpy as np
                cs = {}
                for r in rows:
                    cs[r[0]] = cs.get(r[0], 0) + r[4]
                # steps without cubes or checkpoints: the lower envelope; drop the steps well above their neighbours
                A, y = [], []
                for i, s in enumerate(steps):
                    c = cs.get(s[0], 0)
                    if c == 0:
                        continue
                    nb = [steps[j][4] for j in (i - 1, i + 1) if 0 <= j < len(steps)]
                    if s[4] > 1.08 * min(nb):
                        continue
                    A.append([c, s[2], 1.0]); y.append(s[4])
                A, y = np.array(A), np.array(y)
                x, *_ = np.linalg.lstsq(A / A.max(axis=0), y, rcond=None)
                x = x / A.max(axis=0)
                res = y - A @ x
                print(f"   fit over {len(y)} steps: wall = {x[0] * 1e9:.2f} ns x casts + {x[1]:.2f} s x substeps + {x[2]:.0f} s per step (rms residual {res.std():.0f} s)")
        elif fit and steps:
            import numpy as np
            A, y = [], []
            for i, s in enumerate(steps):
                if s[3] == 0:
                    continue
                nb = [steps[j][4] for j in (i - 1, i + 1) if 0 <= j < len(steps)]
                if s[4] > 1.08 * min(nb):
                    continue
                A.append([s[2], s[2] * s[3] / 1e5, 1.0]); y.append(s[4])
            A, y = np.array(A), np.array(y)
            x, *_ = np.linalg.lstsq(A, y, rcond=None)
            print(f"   fit over {len(y)} steps: wall = {x[0]:.2f} s x substeps + {x[1]:.2f} s x substeps x (source cells / 1e5) + {x[2]:.0f} s per step (rms residual {(y - A @ x).std():.0f} s)")
        out.append(rec)
    if tsv and out:
        keys = list(out[0].keys())
        with open(tsv, "w") as fp:
            fp.write("# " + "\t".join(keys) + "\n")
            for r in out:
                fp.write("\t".join(f"{r[k]:.6g}" if isinstance(r[k], float) else str(r[k]) for k in keys) + "\n")


if __name__ == "__main__":
    main()
