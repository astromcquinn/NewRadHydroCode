#!/usr/bin/env python3
"""Light travel per hydro step in RT substeps, x = dl_c / (k dl_rt) * c_reduced,
and what the at-least-one-substep rule of calc_timestep does with it
(docs/rt_substep_carry.md).

    rt_light_per_step.py table   [--omegam 0.27]
    rt_light_per_step.py limits  --box 10 --N 128 --c 0.1 [--k 1] [--z 15 5] ...
    rt_light_per_step.py history docs/data/plane/c1_c26_history.txt --box 0.25
                                 --schedule 0.1,0.99,0.01 [--k 1] [--carry-floor D]
    rt_light_per_step.py steps   RUN/timing.txt --box B --N N [--all] [-v]
                                 (a run's own nstep_rt: the rule can only have acted where it is 1)

The formulas are those of timestep_core (src/cosmology.cpp):

    dl_c  = 2 c / (H0 sqrt(omegam)) (sqrt(a + da) - sqrt(a))   comoving light distance
    dl_rt = box / N                                             RT cell
    x     = dl_c / (k dl_rt) * c_reduced                        light substeps of the step
    want  = x + carry;  nstep_rt = max(nint(want), 1);  carry = want - nstep_rt

`limits` evaluates x for the step limits that can bind (none of them is a
measurement of a run):
  ra_max        da = a ra_max / (1 - ra_max)
  CFL           dt = dx / cmax (2 dt_gas_factor = 1): x = c_reduced c / (k cmax),
                independent of N and of the box
  dt_max_myr    dt = dt_max_myr
  plane_couple_courant C: dt = C dx / c_hot: x = C c_reduced c / (k c_hot)
and the shortest step for which nint(x) >= 1 and x >= 1.

`history` takes the redshift of every step of a run (N z xHII_V ... rows, as
docs/data/plane/c1_c26_history.txt) and replays the carry arithmetic. The
carry at the first row is not known (taken as 0); the redshifts have five
decimals, so x of a step is good to 1e-5 / dz.
"""
import argparse
import math
import sys

C_KMS = 2.99792458e5
MPC_CM = 3.0856775807e24
YR_S = 3.15576e7


def light_cells(a, da, box, N, omegam):
    """dl_c / dl_rt: RT cells of light (at c) in the step [a, a + da]; box in Mpc/h"""
    return 2 * C_KMS / (100 * math.sqrt(omegam)) * (math.sqrt(a + da) - math.sqrt(a)) * N / box


def hubble(a, omegam, h):
    """H(a) in 1/s (flat LCDM, as calc_dt_from_da without radiation)"""
    return 100e5 * h / MPC_CM * math.sqrt(omegam / a ** 3 + 1 - omegam)


def da_of_dt_myr(a, dt_myr, omegam, h):
    return a * hubble(a, omegam, h) * dt_myr * 1e6 * YR_S


def nint(x):
    """Fortran NINT: half away from zero"""
    return int(math.floor(x + 0.5)) if x >= 0 else -int(math.floor(-x + 0.5))


class Carry:
    """The arithmetic of timestep_core, with the optional debt floor rt_carry_debt_max = D"""

    def __init__(self, on=True, debt_max=0.0):
        self.on, self.debt_max, self.carry = on, debt_max, 0.0
        self.n = self.nguard = self.run = self.run_max = 0
        self.req = self.act = 0.0
        self.carry_min = self.carry_max = 0.0
        self.x_min = math.inf

    def step(self, x):
        want = x + (self.carry if self.on else 0.0)
        n0 = nint(want)
        ns = max(n0, 1)
        guard = n0 < 1
        if self.on:
            self.carry = want - ns
            if self.debt_max > 0 and self.carry < -self.debt_max:
                self.carry = -self.debt_max
        self.n += 1
        self.nguard += guard
        self.run = self.run + 1 if guard else 0
        self.run_max = max(self.run_max, self.run)
        self.req += x
        self.act += ns
        self.carry_min = min(self.carry_min, self.carry)
        self.carry_max = max(self.carry_max, self.carry)
        self.x_min = min(self.x_min, x)
        return ns, guard


def schedule_c(sched, x_ion):
    """c_reduced_schedule c0 x1 c1 ...: the stepped rule (apps/radhydro)"""
    c = sched[0]
    for i in range(1, len(sched) - 1, 2):
        if x_ion >= sched[i]:
            c = sched[i + 1]
    return c


def cmd_table(a):
    print(f"# RT cells of light at c per hydro step of da/a = ra_max/(1-ra_max) = 1/9, omegam = {a.omegam}")
    print("# z   Mpc/h   (divide by the cell size box/N; times c_reduced / k for x)")
    for z in (15, 12, 10, 8, 7, 6, 5):
        aa = 1 / (1 + z)
        print(f"{z:4d} {light_cells(aa, aa / 9, 1, 1, a.omegam):8.1f}")


def cmd_limits(a):
    k, c, om, h = a.k, a.c, a.omegam, a.hubble0
    print(f"# box = {a.box} Mpc/h, N = {a.N}, c_reduced = {c}, rt_cells_per_substep = {k}, omegam = {om}")
    print(f"# CFL-limited step: x = c_reduced c / (k cmax) = {c * C_KMS / k:.4g} / cmax[km/s]: "
          f"x < 1 for cmax > {c * C_KMS / k:.4g} km/s, nint(x) < 1 for cmax > {2 * c * C_KMS / k:.4g} km/s")
    if a.couple > 0:
        mu_inv = 2 * 0.76 + 3 * 0.24 / 4
        c_hot = math.sqrt(5.0 / 3 * 1.380649e-16 * a.turnon_temp * mu_inv / 1.6726e-24) / 1e5
        print(f"# plane_couple_courant = {a.couple}: c_hot = {c_hot:.2f} km/s, x = {a.couple * c * C_KMS / (k * c_hot):.3f}")
    hdr = "#    z   x(ra_max)"
    for cm in a.cmax:
        hdr += f"  x(cmax={cm:g})"
    for d in a.dt_max_myr:
        hdr += f"  x(dt={d:g}Myr)"
    hdr += "   dt[Myr] of x=1   dz of x=1   dz of x=0.5"
    print(hdr)
    z = a.z[0]
    while z >= a.z[1] - 1e-9:
        aa = 1 / (1 + z)
        per_c = c / k
        row = f"{z:6.2f} {light_cells(aa, aa * a.ra_max / (1 - a.ra_max), a.box, a.N, om) * per_c:10.2f}"
        for cm in a.cmax:
            row += f" {per_c * C_KMS / cm:13.2f}"
        for d in a.dt_max_myr:
            row += f" {light_cells(aa, da_of_dt_myr(aa, d, om, h), a.box, a.N, om) * per_c:14.3f}"
        # the step with x = 1: dl_c = k dl_rt / c
        sa = math.sqrt(aa) + a.box / a.N * k / c * 100 * math.sqrt(om) / (2 * C_KMS)
        da1 = sa * sa - aa
        dt1 = da1 / (aa * hubble(aa, om, h)) / YR_S / 1e6
        row += f" {dt1:16.4g} {da1 / aa ** 2:12.3g} {0.5 * da1 / aa ** 2:13.3g}"
        print(row)
        z -= a.dz


def replay(zs, xion, box, N, a):
    sched = [float(v) for v in a.schedule.split(",")] if a.schedule else None
    cr = Carry(on=not a.no_carry, debt_max=a.carry_floor)
    rows = []
    for i in range(len(zs) - 1):
        a1, a2 = 1 / (1 + zs[i]), 1 / (1 + zs[i + 1])
        if a2 <= a1:
            continue
        c = schedule_c(sched, xion[i]) if sched else a.c
        x = light_cells(a1, a2 - a1, box, N, a.omegam) * c / a.k
        ns, guard = cr.step(x)
        rows.append((zs[i], zs[i + 1], c, x, ns, guard, cr.carry))
    return cr, rows


def report(tag, cr, rows, verbose):
    if verbose:
        print("#  z1        z2        c_req     x        nstep_rt  c_eff     carry")
        for z1, z2, c, x, ns, guard, carry in rows:
            if verbose > 1 or guard or x < 1:
                print(f"  {z1:8.5f}  {z2:8.5f}  {c:7.4f} {x:9.3f} {ns:8d}  {c * ns / x if x > 0 else 0:8.4f} {carry:9.3f}"
                      f"{'  guard' if guard else ''}")
    below1 = sum(1 for r in rows if r[3] < 1)
    below05 = sum(1 for r in rows if r[3] < 0.5)
    xs = sorted(r[3] for r in rows)
    print(f"{tag}: {cr.n} steps, x min / median / max = {xs[0]:.3f} / {xs[len(xs) // 2]:.2f} / {xs[-1]:.1f}, "
          f"x < 1 in {below1}, x < 0.5 in {below05}; minimum-substep rule acted in {cr.nguard} "
          f"(longest run {cr.run_max}); substeps {cr.act:.0f} for {cr.req:.1f} requested "
          f"(+{cr.act - cr.req:.2f}); carry now {cr.carry:.3f}, min {cr.carry_min:.3f}, max {cr.carry_max:.3f}")


def cmd_history(a):
    runs = {}
    for l in open(a.file):
        if l.startswith("#") or not l.strip():
            continue
        f = l.split()
        runs.setdefault(int(f[0]), []).append((float(f[1]), float(f[2])))
    for N in sorted(runs):
        if a.N and N not in a.N:
            continue
        zs = [r[0] for r in runs[N]]
        cr, rows = replay(zs, [r[1] for r in runs[N]], a.box, N, a)
        report(f"N = {N}", cr, rows, a.verbose)


def cmd_steps(a):
    """timing.txt of a run (radhydro): istep, the redshift at the end of the step, nstep_rt, Nsource, ...

    The run's own nstep_rt answers the question without any model: the
    at-least-one-substep rule can only have acted in a step with nstep_rt = 1.
    With --c (a constant c_reduced) or --schedule the steps are also replayed
    (x from the step's redshifts; the schedule needs --xion-file, else c0).
    """
    rows = []
    for l in open(a.file):
        if l.startswith("#") or not l.strip():
            continue
        f = l.split()
        rows.append((int(f[0]), float(f[1]), int(f[2]), int(f[3])))
    if a.N is None or len(a.N) != 1:
        sys.exit("steps: give the run's --N")
    # the steps with RT: sources (the plane-parallel mode has none: --all)
    rt = [r for r in rows if r[3] > 0 or a.all]
    if not rt:
        sys.exit("no step with sources (plane-parallel runs: --all)")
    ns = sorted(r[2] for r in rt)
    ones = [r for r in rt if r[2] == 1]
    print(f"{a.file}: {len(rt)} steps with RT (z = {rt[0][1]:.3f} to {rt[-1][1]:.3f}), {sum(ns)} substeps; "
          f"nstep_rt min / median / max = {ns[0]} / {ns[len(ns) // 2]} / {ns[-1]}; nstep_rt = 1 in {len(ones)} steps"
          + ("" if ones else ": the at-least-one-substep rule did not act"))
    if ones and a.verbose:
        print("# steps with nstep_rt = 1 (istep z): " + " ".join(f"{r[0]}:{r[1]:.4f}" for r in ones[:200]))
    # x of every step from its redshifts (the first row has no start redshift)
    out = []
    for i in range(1, len(rows)):
        a1, a2 = 1 / (1 + rows[i - 1][1]), 1 / (1 + rows[i][1])
        if a2 > a1 and (rows[i][3] > 0 or a.all):
            xc = light_cells(a1, a2 - a1, a.box, a.N[0], a.omegam) / a.k
            out.append((rows[i][0], rows[i][1], xc, rows[i][2]))
    if out:
        lo = min(out, key=lambda r: r[2] / r[3])
        print(f"# light at c per step: {min(r[2] for r in out):.4g} to {max(r[2] for r in out):.4g} substep lengths; "
              f"the run's c_eff = nstep_rt / that: {min(r[3] / r[2] for r in out):.4g} to {max(r[3] / r[2] for r in out):.4g} c "
              f"(largest at step {lo[0]}, z = {lo[1]:.4f}); x = c_reduced times the first range")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p):
        p.add_argument("--omegam", type=float, default=0.27)
        p.add_argument("--hubble0", type=float, default=0.70)
        p.add_argument("--k", type=int, default=1, help="rt_cells_per_substep")
        p.add_argument("--c", type=float, default=0.1, help="c_reduced")

    p = sub.add_parser("table")
    common(p)
    p.set_defaults(fn=cmd_table)
    p = sub.add_parser("limits")
    common(p)
    p.add_argument("--box", type=float, required=True)
    p.add_argument("--N", type=int, required=True)
    p.add_argument("--z", type=float, nargs=2, default=[15, 5])
    p.add_argument("--dz", type=float, default=1.0)
    p.add_argument("--ra-max", type=float, default=0.1)
    p.add_argument("--cmax", type=float, nargs="*", default=[100, 300, 1000, 3000], help="|v| + c_s in km/s")
    p.add_argument("--dt-max-myr", type=float, nargs="*", default=[])
    p.add_argument("--couple", type=float, default=0.0, help="plane_couple_courant")
    p.add_argument("--turnon-temp", type=float, default=2e4)
    p.set_defaults(fn=cmd_limits)
    for name, fn in (("history", cmd_history), ("steps", cmd_steps)):
        p = sub.add_parser(name)
        common(p)
        p.add_argument("file")
        p.add_argument("--box", type=float, required=True)
        p.add_argument("--N", type=int, nargs="*", default=None)
        p.add_argument("--schedule", default="", help="c_reduced_schedule c0,x1,c1,... (history: by the row's xHII_V)")
        p.add_argument("--no-carry", action="store_true", help="rt_substep_carry = 0")
        p.add_argument("--carry-floor", type=float, default=0.0, help="rt_carry_debt_max (0: none)")
        p.add_argument("--verbose", "-v", action="count", default=0, help="-v: the steps with x < 1; -vv: all")
        p.add_argument("--all", action="store_true", help="steps: count every step, not only those with sources")
        p.set_defaults(fn=fn)
    a = ap.parse_args()
    a.fn(a)


if __name__ == "__main__":
    main()
