#!/usr/bin/env python3
"""Side-by-side table of two sets of hydro-suite results (run_suite.py JSON).

usage: compare_results.py DIR_A SUFFIX_A DIR_B SUFFIX_B
  e.g. compare_results.py results _full_unsplit RUNS/results_full_ppm _full_unsplit_ppm
Prints "A / B" for the main numbers of every test both sets contain
(docs/hydro_unsplit.md section 11 is this output for plm / ppm).
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hs_common as hc  # noqa: E402


def g(x):
    if isinstance(x, (list, tuple)) and x and all(isinstance(v, (int, float)) for v in x):
        x = sum(x) / len(x)   # e.g. the two shocks of the pancake
    return f"{x:.3g}" if isinstance(x, (int, float)) else "–"


def pair(a, b):
    return f"{g(a)} / {g(b)}"


def main():
    da, sa, db, sb = sys.argv[1:5]

    def load(t):
        fa, fb = os.path.join(da, t + sa + ".json"), os.path.join(db, t + sb + ".json")
        if not (os.path.exists(fa) and os.path.exists(fb)):
            return None, None
        return hc.load_json(fa), hc.load_json(fb)

    A, B = load("tubes")
    if A:
        print("tubes: | case | steps | L1 rho | L1 u | L1 p | contact width | shock width | min rho | min p | dE |")
        for n in sorted(A["cases"]):
            a, b = A["cases"][n], B["cases"].get(n)
            if b is None or "_y_" in n or "_z_" in n:
                continue
            print(f"| {n} | {a['nsteps']} / {b['nsteps']} | " + " | ".join(pair(a["l1"][q], b["l1"][q]) for q in ("rho", "u", "p"))
                  + f" | {pair(a.get('contact_width'), b.get('contact_width'))} | {pair(a.get('shock_width'), b.get('shock_width'))}"
                  + f" | {pair(a['min_rho'], b['min_rho'])} | {pair(a['min_p'], b['min_p'])} | {pair(a['denergy'], b['denergy'])} |")
        print("orders:", {k: (v["rho"], B["orders"][k]["rho"]) for k, v in A["orders"].items() if k in B["orders"]})
        print("max overshoot rho:", pair(max(c.get("max_rho_over", 0) for c in A["cases"].values()),
                                         max(c.get("max_rho_over", 0) for c in B["cases"].values())),
              " max spread:", pair(max(c["spread"] for c in A["cases"].values()), max(c["spread"] for c in B["cases"].values())))
    A, B = load("galilean")
    if A:
        print("galilean: | case | steps | L1 rho | max diff vs ref | L1 diff vs ref |")
        for n in sorted(A["cases"]):
            a, b = A["cases"][n], B["cases"].get(n)
            if b:
                print(f"| {n} | {a['nsteps']} / {b['nsteps']} | {pair(a['l1']['rho'], b['l1']['rho'])} | "
                      f"{pair(a['diff_vs_ref']['rho'], b['diff_vs_ref']['rho'])} | "
                      f"{pair(a['diff_vs_ref']['rho_l1'], b['diff_vs_ref']['rho_l1'])} |")
    A, B = load("sedov")
    if A:
        print("sedov (last output): | case | steps | R err | aniso rms | axes/diag | peak | L1 rho p v | dE |")
        for n in sorted(A["cases"]):
            if n not in B["cases"]:
                continue
            a, b = A["cases"][n]["outputs"][-1], B["cases"][n]["outputs"][-1]
            print(f"| {n} | {a['nsteps']} / {b['nsteps']} | {pair(a['R_err_rel'], b['R_err_rel'])} | {pair(a['aniso_rms'], b['aniso_rms'])} | "
                  f"{pair(a['axes_over_diag'], b['axes_over_diag'])} | {pair(a['peak_rho_over_rho2'], b['peak_rho_over_rho2'])} | "
                  + ", ".join(pair(a["l1"][q], b["l1"][q]) for q in ("rho", "p", "v")) + f" | {pair(a['denergy'], b['denergy'])} |")
        print("orders:", A["orders"], B["orders"])
    A, B = load("sound")
    if A:
        print("sound: | case | steps | speed err | damping/period | k1 err | L1 |")
        for n in sorted(A["cases"], key=lambda n: A["cases"][n]["N"]):
            a, b = A["cases"][n], B["cases"].get(n)
            if b:
                print(f"| {n} | {a['nsteps']} / {b['nsteps']} | {pair(a['speed_err'], b['speed_err'])} | "
                      f"{pair(a['damping_per_period'], b['damping_per_period'])} | {pair(a['k1_err_end'], b['k1_err_end'])} | "
                      f"{pair(a['l1_end'], b['l1_end'])} |")
        print("orders:", A["orders"], B["orders"])
    A, B = load("pancake")
    if A:
        print("pancake: | case | z | Zel'dovich / reference numbers | shock half-width | T_max | rho_max | K dev max | spread |")
        for n in sorted(A["cases"]):
            if n not in B["cases"]:
                continue
            for a, b in zip(A["cases"][n]["outputs"], B["cases"][n]["outputs"]):
                za, zb = a.get("zeldovich") or {}, b.get("zeldovich") or {}
                zs = "; ".join(f"{k} {pair(za[k], zb.get(k))}" for k in za if isinstance(za[k], (int, float)))
                ra, rb = a.get("ref") or {}, b.get("ref") or {}
                rs = "; ".join(f"{k} {pair(ra[k], rb.get(k))}" for k in ra if isinstance(ra[k], (int, float)))
                print(f"| {n} | {a['z']:g} | {zs} ;; {rs} | {pair(a.get('shock_halfwidth'), b.get('shock_halfwidth'))} | "
                      f"{pair(a['T_max'], b['T_max'])} | {pair(a['rho_max'], b['rho_max'])} | "
                      f"{pair(a.get('K_dev_max'), b.get('K_dev_max'))} | {pair(a.get('spread'), b.get('spread'))} |")
    A, B = load("cosmobox")
    if A:
        print("cosmobox: | case | z | steps | T_mw | T_vw | T_med | f(T>1e5) | floor frac | delta_max |")
        for n in sorted(A["cases"]):
            if n not in B["cases"]:
                continue
            for a, b in zip(A["cases"][n]["outputs"], B["cases"][n]["outputs"]):
                print(f"| {n} | {a['z']:g} | {a['nsteps']} / {b['nsteps']} | {pair(a['T_mw'], b['T_mw'])} | {pair(a['T_vw'], b['T_vw'])} | "
                      f"{pair(a['T_med'], b['T_med'])} | {pair(a['frac_T_gt_1e5'], b['frac_T_gt_1e5'])} | "
                      f"{pair(a['frac_T_floor'], b['frac_T_floor'])} | {pair(a['delta_max'], b['delta_max'])} |")
    A, B = load("kh")
    if A:
        print("kh: | case | rate / linear rate |")
        for n in sorted(A["cases"]):
            if n in B["cases"]:
                a, b = A["cases"][n], B["cases"][n]
                print(f"| {n} | {pair(a['rate'] / a['rate_linear'], b['rate'] / b['rate_linear'])} |")


if __name__ == "__main__":
    main()
