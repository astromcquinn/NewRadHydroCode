#!/usr/bin/env python3
"""The resolved escape fraction of refined runs from the rt_absorb_diag = 1
lines of their run.log (src/amrex/rt_absorb_diag.hpp,
docs/absorbers_closures.md section 8).

usage: escape_fraction.py LABEL=RUNDIR [LABEL=RUNDIR ...] [--ref LABEL]
           [--z 6,5.5,5.2,5.0] [--window 0.1] [--igm-dir DIR] [--out PREFIX]

Per run (every number per hydrogen atom of the box, or a fraction of the
emission):
  * f_esc,res(R) = 1 - (photons absorbed within R base cells of a source,
    R = 0: the source cells themselves) / (photons emitted): cumulative to z
    and over the steps within --window of z;
  * the same absorption in cells of overdensity > 100 and > 1000;
  * the escaping emissivity relative to --ref (the same emission: the ratio
    of f_esc,res), beside the ratios of Gamma (the volume mean over the leaf
    cells with x_HI <= 0.5), of lambda (1 / (sigma <n_HI>) of the leaf cells
    below overdensity 100, a uniform-absorber proxy; igm_stats.py's median
    Gamma and sightline lambda too when --igm-dir holds igm_LABEL.json) and
    x_V;
  * Delta_ss, the overdensity above which most of the volume has
    x_HI > 0.5, against Gamma;
  * the rays: what they lose in cells of overdensity 100-1000 and > 1000 by
    travelled distance; the moments: the absorption-weighted reduced flux
    and its cosine to the direction from the nearest source.

Writes PREFIX.md (the tables), PREFIX.json and PREFIX.png. --self-test
checks the parser and the sums on a synthetic log.
"""
import json
import os
import sys

import numpy as np

KLEV, KDIST, KDEN, KRBIN, KSS = 4, 6, 5, 8, 28
DIST = ["src", "<=1", "<=2", "<=4", "<=8", ">8"]
DEN = ["<10", "10-50", "50-100", "100-1e3", ">1e3"]
RB = ["<1", "1-2", "2-4", "4-8", "8-16", "16-32", "32-64", ">64"]
SS_DELTA = 10 ** ((np.arange(KSS) + 0.5) / 4.0 - 1.0)
SIGMA_HI = 6.3e-18
MPC = 3.0857e24


def read_params(run):
    p = {}
    fn = os.path.join(run, "params.txt")
    if os.path.exists(fn):
        for line in open(fn):
            line = line.split("#")[0]
            if "=" in line:
                k, v = line.split("=", 1)
                p[k.strip()] = v.strip()
    return p


def parse(fn):
    """The rt_absorb lines of a log: the last occurrence of every step."""
    steps = {}
    tag = None
    for line in open(fn, errors="replace"):
        if not line.startswith("rt_absorb "):
            continue
        t = line.split()
        tag, kind, st = t[1], t[2], int(t[3])
        d = steps.setdefault(st, {})
        v = np.array(t[4:], dtype=float)
        if kind == "H":
            d["H"] = v
            d["C"] = np.zeros((KLEV, KDIST, KDEN, 4))
            d["S"] = np.zeros((KLEV, KSS, 4))
            d["emitl"] = np.zeros(KLEV)
            d.pop("R", None)
            d.pop("F", None)
        elif kind == "C":
            lev = int(v[0])
            d["emitl"][lev] = v[2]
            d["C"][lev] = v[3:].reshape(KDIST, KDEN, 4)
        elif kind == "S":
            d["S"][int(v[0])] = v[1:].reshape(KSS, 4)
        elif kind == "R":
            d["R"] = v.reshape(KDEN, 2, KRBIN)
        elif kind == "F":
            d["F"] = v.reshape(KDIST, KDEN, 6)
    ks = sorted(k for k in steps if "H" in steps[k])
    if not ks:
        raise SystemExit(f"no rt_absorb lines in {fn}")
    out = dict(tag=tag, step=np.array(ks), z=np.array([steps[k]["H"][0] for k in ks]),
               emit=np.array([steps[k]["H"][3] for k in ks]), absorbed=np.array([steps[k]["H"][4] for k in ks]),
               inflight=np.array([steps[k]["H"][5] for k in ks]), nsrc=np.array([steps[k]["H"][2] for k in ks]),
               injected=np.array([steps[k]["H"][6] if len(steps[k]["H"]) > 6 else 0.0 for k in ks]),
               lost=np.array([steps[k]["H"][7] if len(steps[k]["H"]) > 7 else 0.0 for k in ks]),
               clamp=np.array([steps[k]["H"][8] if len(steps[k]["H"]) > 8 else 0.0 for k in ks]),
               C=np.array([steps[k]["C"] for k in ks]), S=np.array([steps[k]["S"] for k in ks]))
    if all("R" in steps[k] for k in ks):
        out["R"] = np.array([steps[k]["R"] for k in ks])
    if all("F" in steps[k] for k in ks):
        out["F"] = np.array([steps[k]["F"] for k in ks])
    return out


def derive(d, omega_b_h2=0.02242):
    """Per step: x_V, Gamma of the ionised volume, the lambda proxies, Delta_ss."""
    S = d["S"].sum(axis=1)  # the levels: [step][bin][4]
    vol, vneut, vx, vg = S[..., 0], S[..., 1], S[..., 2], S[..., 3]
    d["xV"] = 1.0 - vx.sum(axis=1) / vol.sum(axis=1)
    ion = (vol - vneut).sum(axis=1)
    d["gamma"] = vg.sum(axis=1) / np.where(ion > 0, ion, 1)
    nH = 0.76 * 1.8785e-29 * omega_b_h2 / 1.6726e-24 * (1 + d["z"]) ** 3
    for name, sel in (("lam", SS_DELTA < 1e9), ("lam100", SS_DELTA < 100)):
        nHI = (vx * SS_DELTA)[:, sel].sum(axis=1) / vol.sum(axis=1) * nH
        d[name] = 1.0 / (SIGMA_HI * np.where(nHI > 0, nHI, np.nan)) / MPC
    # Delta_ss: from the densest populated bin down while most of the volume is neutral
    dss = np.full(len(d["z"]), np.nan)
    for n in range(len(dss)):
        f = np.where(vol[n] > 0, vneut[n] / np.where(vol[n] > 0, vol[n], 1), np.nan)
        pop = np.where(vol[n] > 0)[0]
        if len(pop) == 0 or not (f[pop[-1]] > 0.5):
            continue
        b = pop[-1]
        while b - 1 >= 0 and f[b - 1] > 0.5:
            b -= 1
        if b == 0:
            continue  # neutral at every density: before reionization
        # the crossing between bins b - 1 and b, linear in log Delta
        f0, f1 = f[b - 1], f[b]
        w = (0.5 - f0) / (f1 - f0) if f1 > f0 else 1.0
        dss[n] = 10 ** (np.log10(SS_DELTA[b - 1]) + w * 0.25)
    d["dss"] = dss
    return d


def window(d, z0, w):
    m = np.abs(d["z"] - z0) <= w
    if not m.any():
        m = np.zeros(len(d["z"]), bool)
        m[np.argmin(np.abs(d["z"] - z0))] = True
    return m


def upto(d, z0):
    return d["z"] >= z0 - 1e-9


def fabs(d, m, dmax, den0=0):
    """the photons absorbed in distance classes <= dmax and density classes >= den0, over the steps m, per emitted"""
    a = d["C"][m][:, :, : dmax + 1, den0:, 1].sum()
    return a / d["emit"][m].sum()


def at(d, key, z0):
    return float(np.interp(-z0, -d["z"], d[key]))


def fmt(x, n=3):
    return "–" if x is None or not np.isfinite(x) else f"{x:.{n}f}"


def report(runs, ref, zs, w, igm):
    L = []
    labels = list(runs)
    L.append("**Emission and history** (photons per H atom emitted to z; x_V the volume-weighted ionised fraction of "
             "the leaf cells; in flight per H).\n")
    L.append("| run | " + " | ".join(f"emitted, z = {z:g}" for z in zs) + " | " + " | ".join(f"x_V({z:g})" for z in zs)
             + " | z(x_V = 0.5) | z(0.9) | z(0.99) |")
    L.append("|---" * (4 + 2 * len(zs)) + "|")
    for lb in labels:
        d = runs[lb]
        zx = [float(np.interp(x, d["xV"], d["z"])) if d["xV"].max() >= x else np.nan for x in (0.5, 0.9, 0.99)]
        L.append(f"| {lb} | " + " | ".join(fmt(d["emit"][upto(d, z)].sum()) for z in zs) + " | "
                 + " | ".join(fmt(at(d, "xV", z), 4) for z in zs) + " | " + " | ".join(fmt(x, 2) for x in zx) + " |")
    for mode in ("cumulative to z", f"over the steps within {w:g} of z"):
        L.append(f"\n**The resolved escape fraction, {mode}:** 1 − (absorbed within R base cells of a source)/(emitted); "
                 "R = 0 is the source cells themselves, all = the whole box (1 − absorbed/emitted).\n")
        L.append("| z | run | R = 0 | 1 | 2 | 4 | 8 | all |")
        L.append("|---|---|---|---|---|---|---|---|")
        for z in zs:
            for lb in labels:
                d = runs[lb]
                m = upto(d, z) if mode.startswith("cum") else window(d, z, w)
                L.append(f"| {z:g} | {lb} | " + " | ".join(fmt(1 - fabs(d, m, k)) for k in range(KDIST)) + " |")
        L.append(f"\n**Absorbed in dense gas near the sources, {mode}** (fraction of the emission; source cells of any "
                 "density under R = 0 only when they are that dense).\n")
        L.append("| z | run | Δ > 100: R = 0 | 1 | 2 | 4 | 8 | all | Δ > 1000: R = 0 | 1 | 2 | 4 | 8 | all |")
        L.append("|---" * 14 + "|")
        for z in zs:
            for lb in labels:
                d = runs[lb]
                m = upto(d, z) if mode.startswith("cum") else window(d, z, w)
                L.append(f"| {z:g} | {lb} | " + " | ".join(fmt(fabs(d, m, k, 3), 4) for k in range(KDIST)) + " | "
                         + " | ".join(fmt(fabs(d, m, k, 4), 4) for k in range(KDIST)) + " |")
    if ref in runs:
        r = runs[ref]
        L.append(f"\n**Against {ref}:** the escaping emissivity ε_esc (the same emission, so the ratio of f_esc,res over "
                 f"the steps within {w:g} of z), Γ (volume mean of the cells with x_HI ≤ 0.5), λ (1/(σ⟨n_HI⟩) of the "
                 "leaf cells with Δ < 100; all cells in brackets) and Γ/(ε_esc λ), which is 1 if Γ ∝ ε_esc λ holds "
                 "between the runs." + (" med/los: igm_stats.py's median Γ of the ionised cells × x_V and its sightline λ." if igm else "") + "\n")
        L.append("| z | run | x_V | ε_esc ratio, R = 0 | 1 | 2 | 4 | 8 | Γ ratio | λ ratio | Γ/(ε λ), R = 1 | R = 4 |"
                 + (" Γ med | λ los |" if igm else ""))
        L.append("|---" * (12 + (2 if igm else 0)) + "|")
        for z in zs:
            for lb in labels:
                if lb == ref:
                    continue
                d = runs[lb]
                e = [(1 - fabs(d, window(d, z, w), k)) / (1 - fabs(r, window(r, z, w), k)) for k in range(5)]
                g = at(d, "gamma", z) / at(r, "gamma", z)
                lm = at(d, "lam100", z) / at(r, "lam100", z)
                la = at(d, "lam", z) / at(r, "lam", z)
                row = (f"| {z:g} | {lb} | {fmt(at(d, 'xV', z), 4)} | " + " | ".join(fmt(x) for x in e)
                       + f" | {fmt(g)} | {fmt(lm)} ({fmt(la)}) | {fmt(g / (e[1] * lm))} | {fmt(g / (e[3] * lm))} |")
                if igm:
                    gi = igm_ratio(igm, lb, ref, z)
                    row += f" {fmt(gi[0])} | {fmt(gi[1])} |"
                L.append(row)
    L.append("\n**Self-shielding:** Δ_ss, the overdensity above which most of the leaf-cell volume has x_HI > 0.5 "
             "(0.25 dex bins, interpolated; – if the densest gas is ionised), Γ in 10⁻¹² s⁻¹ and Δ_ss/Γ^(2/3) "
             "(constant for photoionisation equilibrium at a fixed temperature).\n")
    L.append("| z | run | Γ₁₂ | Δ_ss | Δ_ss / Γ₁₂^(2/3) | neutral share of the volume at Δ = 100–1000 | > 1000 |")
    L.append("|---|---|---|---|---|---|---|")
    for z in zs:
        for lb in labels:
            d = runs[lb]
            g12 = at(d, "gamma", z) * 1e12
            n = int(np.argmin(np.abs(d["z"] - z)))
            dss = d["dss"][n]
            S = d["S"][n].sum(axis=0)
            hi = [S[(SS_DELTA >= a) & (SS_DELTA < b), 1].sum() / max(S[(SS_DELTA >= a) & (SS_DELTA < b), 0].sum(), 1e-300)
                  for a, b in ((100, 1000), (1000, 1e9))]
            L.append(f"| {z:g} | {lb} | {fmt(g12)} | {fmt(dss, 0)} | {fmt(dss / g12 ** (2 / 3), 0)} | {fmt(hi[0])} | {fmt(hi[1])} |")
    for lb in labels:
        d = runs[lb]
        if "R" in d:
            L.append(f"\n**{lb}: what the rays lose in dense cells by the ray's travelled distance r** (base cells; "
                     "cumulative to z; the share of the row; 'of emitted' the row's total; 'cells' what the cells of "
                     "that class absorbed, which also holds the thick sources' direct deposits).\n")
            L.append("| z | cells | of emitted | cells' absorbed | " + " | ".join(f"r {b}" for b in RB) + " |")
            L.append("|---" * (4 + KRBIN) + "|")
            for z in zs:
                m = upto(d, z)
                E = d["emit"][m].sum()
                for nm, kd, sc in (("Δ 100–1000, not sources", [3], [0]), ("Δ > 1000, not sources", [4], [0]),
                                   ("source cells", list(range(KDEN)), [1]), ("Δ < 100, not sources", [0, 1, 2], [0])):
                    v = d["R"][m][:, kd][:, :, sc].sum(axis=(0, 1, 2))
                    if nm.startswith("source"):
                        cel = d["C"][m][:, :, 0, :, 1].sum()
                    else:
                        cel = d["C"][m][:, :, 1:][:, :, :, kd, 1].sum()
                    L.append(f"| {z:g} | {nm} | {fmt(v.sum() / E, 4)} | {fmt(cel / E, 4)} | "
                             + " | ".join(fmt(x / max(v.sum(), 1e-300), 3) for x in v) + " |")
        if "F" in d:
            L.append(f"\n**{lb}: the flux where the photons are absorbed** (cumulative to z, weighted by the absorbed "
                     "photons: the reduced flux f = |F|/(ĉE), the cosine between F and the direction from the nearest "
                     "source, the share with cos < 0 and with f > 0.5; by the cell's distance from the nearest source "
                     "in base cells).\n")
            L.append("| z | cells | distance | of emitted | ⟨f⟩ | ⟨cos⟩ | cos < 0 | f > 0.5 |")
            L.append("|---|---|---|---|---|---|---|---|")
            for z in zs:
                m = upto(d, z)
                E = d["emit"][m].sum()
                F = d["F"][m].sum(axis=0)
                for nm, kd in (("Δ 100–1000", [3]), ("Δ > 1000", [4]), ("Δ < 100", [0, 1, 2])):
                    for dn, dd in (("source cell", [0]), ("≤ 1", [1]), ("1–2", [2]), ("2–8", [3, 4]), ("> 8", [5])):
                        q = F[dd][:, kd].sum(axis=(0, 1))
                        if not q[0] > 0:
                            continue
                        L.append(f"| {z:g} | {nm} | {dn} | {fmt(q[0] / E, 4)} | {fmt(q[1] / q[0])} | "
                                 f"{fmt(q[2] / q[3]) if q[3] > 0 else '–'} | {fmt(q[4] / q[3]) if q[3] > 0 else '–'} | "
                                 f"{fmt(q[5] / q[0])} |")
    return "\n".join(L) + "\n"


def load_igm(igm_dir, labels):
    out = {}
    for lb in labels:
        fn = os.path.join(igm_dir, f"igm_{lb}.json")
        if not os.path.exists(fn):
            continue
        snaps = json.load(open(fn))["snapshots"]
        z = np.array([s["z"] for s in snaps])

        def med(s):  # the median of the cells with x_HI < 1e-2, times x_V (docs/moment_amr.md section 6)
            g = s.get("gamma") or {}
            th = g.get("thresholds") or []
            k = min(range(len(th)), key=lambda i: abs(th[i] - 1e-2)) if th else None
            v = g["ion_med"][k] if k is not None and g.get("ion_med") else None
            return np.nan if v is None else v * s["xHII_V"]

        def los(s):
            m = (s.get("mfp") or {}).get("ionized") or {}
            v = m.get("lambda_fit")
            return np.nan if v is None else v

        g = np.array([med(s) for s in snaps], dtype=float)
        lam = np.array([los(s) for s in snaps], dtype=float)
        o = np.argsort(-z)
        out[lb] = dict(z=z[o], gamma=g[o], lam=lam[o])
    return out


def igm_ratio(igm, lb, ref, z):
    if lb not in igm or ref not in igm:
        return (np.nan, np.nan)
    a, b = igm[lb], igm[ref]
    def iv(d, k):
        m = np.isfinite(d[k])
        if m.sum() < 1 or z < d["z"][m].min() - 0.05 or z > d["z"][m].max() + 0.05:
            return np.nan
        return float(np.interp(-z, -d["z"][m], d[k][m]))
    return (iv(a, "gamma") / iv(b, "gamma"), iv(a, "lam") / iv(b, "lam"))


def figure(runs, ref, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 3, figsize=(15, 8.5))
    cols = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    for n, (lb, d) in enumerate(runs.items()):
        c = cols[n % len(cols)]
        E = np.cumsum(d["emit"])
        for k, ls in ((0, ":"), (1, "-"), (3, "--")):
            a = np.cumsum(d["C"][:, :, : k + 1, :, 1].sum(axis=(1, 2, 3)))
            ax[0, 0].plot(d["z"], 1 - a / E, ls, color=c, label=f"{lb}, R = {[0, 1, 2, 4, 8][k]}" if k < 5 else None)
        ax[0, 1].plot(d["z"], d["xV"], color=c, label=lb)
        ax[0, 2].semilogy(d["z"], d["gamma"] * 1e12, color=c, label=lb)
        ax[1, 0].semilogy(d["z"], d["lam100"], color=c, label=lb)
        ax[1, 2].loglog(d["gamma"] * 1e12, d["dss"], ".", ms=3, color=c, label=lb)
        if ref in runs and lb != ref:
            r = runs[ref]
            zz = np.linspace(max(d["z"].min(), r["z"].min()), 7.0, 80)
            def cum(q, k):
                return np.interp(-zz, -q["z"], 1 - np.cumsum(q["C"][:, :, : k + 1, :, 1].sum(axis=(1, 2, 3))) / np.cumsum(q["emit"]))
            ax[1, 1].plot(zz, cum(d, 1) / cum(r, 1), "-", color=c, label=f"{lb}: ε_esc (R = 1, cumulative)")
            ax[1, 1].plot(zz, np.interp(-zz, -d["z"], d["gamma"]) / np.interp(-zz, -r["z"], r["gamma"]), "--", color=c,
                          label=f"{lb}: Γ")
            ax[1, 1].plot(zz, np.interp(-zz, -d["z"], d["lam100"]) / np.interp(-zz, -r["z"], r["lam100"]), ":", color=c,
                          label=f"{lb}: λ")
    g = np.logspace(-2, 1, 20)
    ax[1, 2].loglog(g, 300 * g ** (2 / 3), "k:", lw=0.8, label="∝ Γ^(2/3)")
    for a, (xl, yl) in zip(ax.flat, (("z", "f_esc,res (cumulative)"), ("z", "x_V"), ("z", "Γ_HI [10⁻¹² s⁻¹], ionised volume"),
                                     ("z", "λ = 1/(σ⟨n_HI⟩), Δ < 100 [pMpc]"), ("z", f"ratio to {ref}"),
                                     ("Γ_HI [10⁻¹² s⁻¹]", "Δ_ss"))):
        a.set_xlabel(xl)
        a.set_ylabel(yl)
        a.legend(fontsize=6)
        if xl == "z":
            a.set_xlim(9, 4.9)
    ax[1, 1].set_xlim(7, 4.9)
    ax[1, 1].set_ylim(0.5, 2.5)
    fig.tight_layout()
    fig.savefig(out, dpi=130)


def self_test():
    import tempfile
    rng = np.random.default_rng(1)
    with tempfile.TemporaryDirectory() as t:
        fn = os.path.join(t, "run.log")
        C = rng.random((3, 2, KDIST, KDEN, 4))
        S = rng.random((3, 2, KSS, 4))
        with open(fn, "w") as f:
            for rep in range(2):  # a restart repeats the steps: the last wins
                for n in range(3):
                    f.write(f"rt_absorb rays H {n + 5} {7 - n:.5f} 2 9 {1.0 + n:.8e} {0.5:.8e} {0.1:.8e}\n")
                    for lev in range(2):
                        f.write(f"rt_absorb rays C {n + 5} {lev} 4 {0.5 * (1 + n):.8e} "
                                + " ".join(f"{x:.6e}" for x in (C[n, lev] * (rep + 1)).ravel()) + "\n")
                        f.write(f"rt_absorb rays S {n + 5} {lev} " + " ".join(f"{x:.5e}" for x in S[n, lev].ravel()) + "\n")
                    f.write(f"rt_absorb rays R {n + 5} " + " ".join("1.0" for _ in range(KDEN * 2 * KRBIN)) + "\n")
                f.write("some other line\n")
        d = derive(parse(fn))
        ok = len(d["z"]) == 3 and np.allclose(d["C"][:, :2], 2 * C, rtol=1e-5) and np.allclose(d["emit"], [1, 2, 3])
        m = upto(d, 6.0)
        ok = ok and m.sum() == 2
        want = (2 * C[:2, :, :2, :, 1]).sum() / 3.0
        ok = ok and abs(fabs(d, m, 1) - want) < 1e-5 and "R" in d and d["R"].shape == (3, KDEN, 2, KRBIN)
        ok = ok and np.all((d["xV"] < 1)) and np.isfinite(d["gamma"]).all()
        txt = report({"a": d, "b": d}, "a", [6.0], 0.1, None)
        ok = ok and "| 6 | b |" in txt
    print("escape_fraction self-test:", "PASS" if ok else "FAIL")
    return 0 if ok else 1


def main():
    a = sys.argv[1:]
    if a and a[0] == "--self-test":
        sys.exit(self_test())
    runs, ref, zs, w, igm_dir, out = {}, None, [6.0, 5.5, 5.2, 5.0], 0.1, None, "escape_fraction"
    while a:
        if a[0] == "--ref":
            ref, a = a[1], a[2:]
        elif a[0] == "--z":
            zs, a = [float(x) for x in a[1].split(",")], a[2:]
        elif a[0] == "--window":
            w, a = float(a[1]), a[2:]
        elif a[0] == "--igm-dir":
            igm_dir, a = a[1], a[2:]
        elif a[0] == "--out":
            out, a = a[1], a[2:]
        else:
            lb, path = a[0].split("=", 1)
            fn = path if os.path.isfile(path) else os.path.join(path, "run.log")
            run = os.path.dirname(fn)
            p = read_params(run)
            h = float(p.get("h", 0.6766)) if "h" in p else None
            obh2 = float(p["omega_b"]) * h * h if "omega_b" in p and h else 0.02242
            runs[lb] = derive(parse(fn), obh2)
            a = a[1:]
    if not runs:
        sys.exit(__doc__)
    ref = ref or next(iter(runs))
    igm = load_igm(igm_dir, list(runs)) if igm_dir else None
    txt = report(runs, ref, zs, w, igm)
    open(out + ".md", "w").write(txt)
    print(txt)
    js = {lb: {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in d.items() if k not in ("C", "S", "R", "F")}
          for lb, d in runs.items()}
    for lb, d in runs.items():
        E = np.cumsum(d["emit"])
        js[lb]["fesc_cum"] = {DIST[k]: (1 - np.cumsum(d["C"][:, :, : k + 1, :, 1].sum(axis=(1, 2, 3))) / E).tolist()
                              for k in range(KDIST)}
        js[lb]["absorbed_dist_den"] = d["C"][..., 1].sum(axis=(0, 1)).tolist()
    json.dump(js, open(out + ".json", "w"))
    try:
        figure(runs, ref, out + ".png")
    except Exception as e:  # no matplotlib: the tables stand
        print("figure skipped:", e)


if __name__ == "__main__":
    main()
