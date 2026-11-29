#!/usr/bin/env python3
"""Source cells of a moment_inject = 2 run against the rays and the same closure with moment_inject = 1.

usage: moment_inject_src_cells.py STEPS REF:label NEW:label OLD:label [OTHER:label ...]
STEPS: comma-separated step numbers; the directories are run directories (.../run).
The source cells are the cells with Luv > 0 in NEW's step_NNNN/Luv.bin (only NEW wrote Luv; the other
runs' halos are their own, found on nearly the same dark matter). Per step and run: the number of
source cells; Gamma (gammaHI_avg) in them over REF's in the same cells: the median of the cell ratios,
its 16 and 84 % points, the Luv-weighted mean ratio and the ratio of the sums; the neutral fraction of
the source cells: mean, Luv-weighted mean, median, and the fraction of them with fHI > 0.5 and > 0.01.
"""
import os
import sys
import numpy as np


def cube(d, step, name):
    return np.fromfile(os.path.join(d, "step_%04d" % step, name + ".bin"), dtype=np.float32)


def stat(d, step, key):
    for line in open(os.path.join(d, "step_%04d" % step, "stats.txt")):
        k, _, v = line.partition("=")
        if k.strip() == key:
            return float(v)
    return float("nan")


steps = [int(t) for t in sys.argv[1].split(",")]
runs = [(a.rsplit(":", 1)[1], a.rsplit(":", 1)[0]) for a in sys.argv[2:]]
(reflab, refd), (newlab, newd) = runs[0], runs[1]
print("# source cells: Luv > 0 in %s (%s)" % (newlab, newd))
print("# G/G_ref over the source cells: med [16%, 84%], Luv-weighted mean, ratio of sums; fHI of the source cells")
for st in steps:
    L = cube(newd, st, "Luv").astype(np.float64)
    m = L > 0
    w = L[m] / L[m].sum()
    gr = cube(refd, st, "gammaHI_avg")[m].astype(np.float64)
    gall = cube(refd, st, "gammaHI_avg").astype(np.float64).mean()
    print("\n## step %d  z = %.3f  source cells %d (Nsource of stats.txt: %s)  rays: <G>_src/<G>_V = %.2f"
          % (st, stat(newd, st, "redshift"), m.sum(),
             " ".join("%s %d" % (lab, stat(d, st, "Nsource")) for lab, d in runs), gr.mean() / gall))
    print("%-12s %7s %7s %7s %7s %7s | %9s %9s %9s %8s %8s | %7s" % (
        "run", "G med", "16%", "84%", "Lw mean", "sum/sum", "fHI mean", "fHI Lw", "fHI med", "f>0.5", "f>0.01", "xHII_V"))
    for lab, d in runs:
        g = cube(d, st, "gammaHI_avg")[m].astype(np.float64)
        f = cube(d, st, "fHI")[m].astype(np.float64)
        ok = gr > 0
        q = g[ok] / gr[ok]
        p16, p50, p84 = np.percentile(q, [16, 50, 84])
        print("%-12s %7.3f %7.3f %7.3f %7.3f %7.3f | %9.3e %9.3e %9.3e %8.5f %8.5f | %7.4f" % (
            lab, p50, p16, p84, (w[ok] * q).sum() / w[ok].sum(), g.sum() / gr.sum(),
            f.mean(), (w * f).sum(), np.median(f), (f > 0.5).mean(), (f > 0.01).mean(), stat(d, st, "xHII_V")))
