#!/usr/bin/env python3
"""Cost against error of the cheap ray configurations (docs/rt_moments.md section 8.13).

usage: ray_cost_table.py CMP.json --group NAME [--runs DIR] [--igm DIR] [--stats STATS.tsv]
                         [--kmax 8] [--targets 0.57,0.79,0.92]

CMP.json is the output of rt_convergence_cmp.py --group NAME=ref:DIR,label:DIR,...
(the first run is the reference). For every other run, at the reference's
snapshots nearest the target x_HII,V and at its last snapshot (after overlap;
pairs matched in x_V, after overlap in z, as rt_convergence_cmp.py makes them):
  P_Gamma / reference at k = 0.3, 0.5, 1, 2, 4, 8 h/Mpc, the largest |ratio - 1|
  and the smallest r(k) over the bins with k <= kmax, the same two numbers for
  x_HII, the ratio of the median Gamma of the ionised cells, and with --igm
  (igm_<label>.json of igm_stats.py) the ratio of the mean free path lambda_e.
With --runs (the directory the json's paths are relative to) the history: z at
which x_HII,V reaches 0.25, 0.5, 0.75, 0.9, 0.99 minus the reference's, from
the stats.txt of every step. With --stats (ray_cost_stats.py --tsv) the cost
columns: wall, RT, the ray timers, peak RSS, live rays per cell, casts, guard.
The last block is one line per run: cost and the worst error of each kind.
"""
import argparse
import glob
import json
import os

import numpy as np

KTAB = (0.3, 0.5, 1.0, 2.0, 4.0, 8.0)


def history(run_dir):
    zs, xs = [], []
    for f in sorted(glob.glob(os.path.join(run_dir, "run", "step_[0-9][0-9][0-9][0-9]", "stats.txt"))):
        d = {}
        for line in open(f):
            k, s, v = line.partition("=")
            if s and k.strip() in ("redshift", "xHII_V"):
                d[k.strip()] = float(v)
        if len(d) == 2:
            zs.append(d["redshift"]); xs.append(d["xHII_V"])
    zs, xs = np.array(zs), np.array(xs)
    i = int(np.argmin(xs)) if len(xs) else 0  # stats before the RT starts carry x = 1
    return zs[i:], xs[i:]


def z_at(zs, xs, x):
    i = np.argmax(xs >= x)
    if xs[i] < x or i == 0:
        return np.nan
    return zs[i - 1] + (zs[i] - zs[i - 1]) * (x - xs[i - 1]) / (xs[i] - xs[i - 1])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cmp")
    ap.add_argument("--group", required=True)
    ap.add_argument("--runs")
    ap.add_argument("--igm")
    ap.add_argument("--stats")
    ap.add_argument("--kmax", type=float, default=8.0)
    ap.add_argument("--targets", default="0.57,0.79,0.92")
    a = ap.parse_args()
    g = json.load(open(a.cmp))["groups"][a.group]
    ref_lab = g["reference"]
    ref = g["runs"][ref_lab]
    labs = [l for l in g["runs"] if l != ref_lab]
    targets = [float(t) for t in a.targets.split(",")]
    cubes = [i for i, s in enumerate(ref) if "P_gamma" in s]
    epochs = [(min(cubes, key=lambda i: abs(ref[i]["xV"] - t)), "x_V = %.2f" % t) for t in targets]
    epochs.append((min(cubes, key=lambda i: ref[i]["z"]), "after overlap"))
    igm = {}
    if a.igm:
        for f in glob.glob(os.path.join(a.igm, "igm_*.json")):
            j = json.load(open(f))
            igm[os.path.basename(f)[4:-5]] = [(s["z"], s["mfp"]["random"]["lambda_e"]) for s in j["snapshots"] if "mfp" in s]

    def lam(lab, z):
        if lab not in igm or not igm[lab]:
            return np.nan
        zz, l = min(igm[lab], key=lambda t: abs(t[0] - z))
        return l if abs(zz - z) < 0.02 else np.nan

    stats = {}
    if a.stats and os.path.exists(a.stats):
        lines = open(a.stats).read().split("\n")
        keys = lines[0].lstrip("# ").split("\t")
        for line in lines[1:]:
            if line.strip():
                v = dict(zip(keys, line.split("\t")))
                stats[v["label"].replace("raycost_N256_", "")] = v
    worst = {l: dict(pg=0, rg=1, px=0, rx=1, med=0, lam=0, dz=0) for l in labs}
    print("# reference %s; ratios to it; k in h/Mpc; max and min over the bins with k <= %g" % (ref_lab, a.kmax))
    for ir, name in epochs:
        r0 = ref[ir]
        k = np.array(r0["k"])
        print("\n## %s: reference z = %.3f, x_V = %.4f, median Gamma(ionised) = %.3e, lambda = %.2f pMpc"
              % (name, r0["z"], r0["xV"], r0["gamma_med_ion"], lam(ref_lab, r0["z"])))
        print("# %-12s %6s %6s | P_Gamma ratio at k = %s | max|dP_G| min r_G | max|dP_x| min r_x | med Gamma  lambda"
              % ("run", "z", "x_V", " ".join("%g" % q for q in KTAB)))
        for lab in labs:
            c = [p for p in g["pairs"] if p["run"] == lab and p["ref_i"] == ir]
            if not c:
                print("  %-12s no snapshot paired with this epoch" % lab)
                continue
            if name == "after overlap":
                p = min(c, key=lambda p: abs(g["runs"][lab][p["i"]]["z"] - r0["z"]))
            else:
                p = min(c, key=lambda p: abs(g["runs"][lab][p["i"]]["xV"] - r0["xV"]))
            s = g["runs"][lab][p["i"]]
            sel = (k >= 0.999 * k[np.array(r0["nmodes"]) > 0][0]) & (k <= a.kmax) & (np.array(r0["nmodes"]) > 0)
            out = {}
            for fld, key in (("P_gamma", "C_gamma"), ("P_x", "C_x")):
                pr, ps, cx = np.array(r0[fld]), np.array(s[fld]), np.array(p[key])
                with np.errstate(divide="ignore", invalid="ignore"):
                    ratio = ps / pr
                    r = cx / np.sqrt(ps * pr)
                out[fld] = (ratio, r)
            ratio, r = out["P_gamma"]
            rx, rrx = out["P_x"]
            tab = " ".join("%5.2f" % ratio[np.argmin(np.abs(k - q))] for q in KTAB)
            med = s["gamma_med_ion"] / r0["gamma_med_ion"]
            lr = lam(lab, s["z"]) / lam(ref_lab, r0["z"])
            dpg, rg = np.nanmax(np.abs(ratio[sel] - 1)), np.nanmin(r[sel])
            dpx, rgx = np.nanmax(np.abs(rx[sel] - 1)), np.nanmin(rrx[sel])
            print("  %-12s %6.3f %6.4f | %s | %7.3f %7.3f | %7.3f %7.3f | %7.3f %7.3f"
                  % (lab, s["z"], s["xV"], tab, dpg, rg, dpx, rgx, med, lr))
            w = worst[lab]
            w["pg"], w["rg"] = max(w["pg"], dpg), min(w["rg"], rg)
            if name != "after overlap":  # P_x of a fully ionised box is noise
                w["px"], w["rx"] = max(w["px"], dpx), min(w["rx"], rgx)
            w["med"] = max(w["med"], abs(med - 1))
            if np.isfinite(lr):
                w["lam"] = max(w["lam"], abs(lr - 1))
    if a.runs:
        xs_t = (0.25, 0.5, 0.75, 0.9, 0.99)
        d0 = os.path.join(a.runs, os.path.dirname(os.path.dirname(ref[0]["dir"])))
        z0, x0 = history(d0)
        print("\n## history: z at which x_HII,V reaches %s; the reference, then each run minus it" % ", ".join("%g" % x for x in xs_t))
        print("  %-12s %s" % (ref_lab, " ".join("%7.3f" % z_at(z0, x0, x) for x in xs_t)))
        for lab in labs:
            d = os.path.join(a.runs, os.path.dirname(os.path.dirname(g["runs"][lab][0]["dir"])))
            z1, x1 = history(d)
            dz = [z_at(z1, x1, x) - z_at(z0, x0, x) for x in xs_t]
            print("  %-12s %s" % (lab, " ".join("%+7.3f" % q for q in dz)))
            worst[lab]["dz"] = float(np.nanmax(np.abs(dz)))
    print("\n## summary: cost and the largest error over the %d epochs (k <= %g)" % (len(epochs), a.kmax))
    print("# %-12s %8s %8s %8s %7s %6s %9s %5s %5s | %8s %7s %8s %7s %8s %8s %7s"
          % ("run", "wall[s]", "RT[s]", "rays[s]", "RSS[GB]", "live", "casts", "lim", "forc",
             "max|dPG|", "min rG", "max|dPx|", "min rx", "|dmedG|", "|dlam|", "max|dz|"))
    for lab in labs:
        w, s = worst[lab], stats.get(lab.replace("old_", "~"), None)
        if s:
            cost = "%8.0f %8.0f %8.0f %7.0f %6.2f %9.3e %5s %5s" % (
                float(s["wall"]), float(s["rt"]), float(s["rt1"]) + float(s["rt3"]), float(s["rss_gb"]),
                float(s["live_mean"]), float(s["casts"]), s["limited"], s["forced"])
        else:
            cost = "%8s %8s %8s %7s %6s %9s %5s %5s" % (("-",) * 8)
        print("  %-12s %s | %8.3f %7.3f %8.3f %7.3f %8.3f %8.3f %7.3f"
              % (lab, cost, w["pg"], w["rg"], w["px"], w["rx"], w["med"], w["lam"], w["dz"]))


if __name__ == "__main__":
    main()
