#!/usr/bin/env python3
"""Side-by-side table of two or more sets of hydro-suite results
(run_suite.py JSON).

usage: compare_results.py DIR_A SUFFIX_A DIR_B SUFFIX_B [DIR_C SUFFIX_C ...]
  e.g. compare_results.py results _full_unsplit RUNS/results_full_ppm _full_unsplit_ppm \
                          RUNS/results_full_ppm_ep _full_unsplit_ppm_ep
Prints "A / B / C" for the main numbers of every test all sets contain
(docs/hydro_unsplit.md section 11 is this output for plm / ppm / ppm_ep).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hs_common as hc  # noqa: E402


def g(x):
    if isinstance(x, (list, tuple)) and x and all(isinstance(v, (int, float)) for v in x):
        x = sum(x) / len(x)   # e.g. the two shocks of the pancake
    return f"{x:.3g}" if isinstance(x, (int, float)) else "–"


def pair(*xs):
    return " / ".join(g(x) for x in xs)


def P(rs, f):
    """f(result) of every set, joined"""
    return pair(*[f(r) for r in rs])


def main():
    sets = list(zip(sys.argv[1::2], sys.argv[2::2]))

    def load(t):
        fs = [os.path.join(d, t + s + ".json") for d, s in sets]
        return [hc.load_json(f) for f in fs] if all(os.path.exists(f) for f in fs) else None

    def common(S):
        return [n for n in sorted(S[0]["cases"]) if all(n in s["cases"] for s in S)]

    S = load("tubes")
    if S:
        print("tubes: | case | steps | L1 rho | L1 u | L1 p | contact width | shock width | min rho | min p | dE |")
        for n in common(S):
            if "_y_" in n or "_z_" in n:
                continue
            rs = [s["cases"][n] for s in S]
            print(f"| {n} | {P(rs, lambda r: r['nsteps'])} | "
                  + " | ".join(P(rs, lambda r: r["l1"][q]) for q in ("rho", "u", "p"))
                  + f" | {P(rs, lambda r: r.get('contact_width'))} | {P(rs, lambda r: r.get('shock_width'))}"
                  + f" | {P(rs, lambda r: r['min_rho'])} | {P(rs, lambda r: r['min_p'])} | {P(rs, lambda r: r['denergy'])} |")
        print("orders:", {k: tuple(s["orders"][k]["rho"] for s in S) for k in S[0]["orders"]
                          if all(k in s["orders"] for s in S)})
        print("max overshoot rho:", P(S, lambda s: max(c.get("max_rho_over", 0) for c in s["cases"].values())),
              " max spread:", P(S, lambda s: max(c["spread"] for c in s["cases"].values())))
    S = load("galilean")
    if S:
        print("galilean: | case | steps | L1 rho | max diff vs ref | L1 diff vs ref |")
        for n in common(S):
            rs = [s["cases"][n] for s in S]
            print(f"| {n} | {P(rs, lambda r: r['nsteps'])} | {P(rs, lambda r: r['l1']['rho'])} | "
                  f"{P(rs, lambda r: r['diff_vs_ref']['rho'])} | {P(rs, lambda r: r['diff_vs_ref']['rho_l1'])} |")
    S = load("sedov")
    if S:
        print("sedov (last output): | case | steps | R err | aniso rms | axes/diag | peak | L1 rho p v | dE |")
        for n in common(S):
            rs = [s["cases"][n]["outputs"][-1] for s in S]
            print(f"| {n} | {P(rs, lambda r: r['nsteps'])} | {P(rs, lambda r: r['R_err_rel'])} | "
                  f"{P(rs, lambda r: r['aniso_rms'])} | {P(rs, lambda r: r['axes_over_diag'])} | "
                  f"{P(rs, lambda r: r['peak_rho_over_rho2'])} | "
                  + ", ".join(P(rs, lambda r: r["l1"][q]) for q in ("rho", "p", "v"))
                  + f" | {P(rs, lambda r: r['denergy'])} |")
        print("orders:", *[s["orders"] for s in S])
    S = load("sound")
    if S:
        print("sound: | case | steps | speed err | damping/period | k1 err | L1 |")
        for n in sorted(common(S), key=lambda n: S[0]["cases"][n]["N"]):
            rs = [s["cases"][n] for s in S]
            print(f"| {n} | {P(rs, lambda r: r['nsteps'])} | {P(rs, lambda r: r['speed_err'])} | "
                  f"{P(rs, lambda r: r['damping_per_period'])} | {P(rs, lambda r: r['k1_err_end'])} | "
                  f"{P(rs, lambda r: r['l1_end'])} |")
        print("orders:", *[s["orders"] for s in S])
    S = load("pancake")
    if S:
        print("pancake: | case | z | Zel'dovich / reference numbers | shock half-width | T_max | rho_max | K dev max | spread |")
        for n in common(S):
            for rs in zip(*[s["cases"][n]["outputs"] for s in S]):
                def sub(key):
                    ds = [r.get(key) or {} for r in rs]
                    return "; ".join(f"{k} {P(ds, lambda d: d.get(k))}" for k in ds[0]
                                     if isinstance(ds[0][k], (int, float)))
                print(f"| {n} | {rs[0]['z']:g} | {sub('zeldovich')} ;; {sub('ref')} | "
                      f"{P(rs, lambda r: r.get('shock_halfwidth'))} | {P(rs, lambda r: r['T_max'])} | "
                      f"{P(rs, lambda r: r['rho_max'])} | {P(rs, lambda r: r.get('K_dev_max'))} | "
                      f"{P(rs, lambda r: r.get('spread'))} |")
    S = load("cosmobox")
    if S:
        print("cosmobox: | case | z | steps | T_mw | T_vw | T_med | f(T>1e5) | floor frac | delta_max |")
        for n in common(S):
            for rs in zip(*[s["cases"][n]["outputs"] for s in S]):
                print(f"| {n} | {rs[0]['z']:g} | {P(rs, lambda r: r['nsteps'])} | "
                      + " | ".join(P(rs, lambda r: r[q]) for q in
                                   ("T_mw", "T_vw", "T_med", "frac_T_gt_1e5", "frac_T_floor", "delta_max")) + " |")
    S = load("kh")
    if S:
        print("kh: | case | rate / linear rate |")
        for n in common(S):
            print(f"| {n} | {P([s['cases'][n] for s in S], lambda r: r['rate'] / r['rate_linear'])} |")


if __name__ == "__main__":
    main()
