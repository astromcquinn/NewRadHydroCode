# The substep carry when a hydro step holds less than one RT substep of light

*2026-12-27. An external audit
reported that with `rt_substep_carry = 1` the radiation moves faster than
`c_reduced` whenever the light of a hydro step is less than one RT substep,
without a warning. This note confirms it, says where it happens in the
production configurations, documents the diagnostics and the debt limit
added, and lays out the options for the transport itself (not changed).*

## 1. Summary

- **Confirmed.** `calc_timestep` gives every hydro step at least one RT
  substep, and a substep moves the radiation `rt_cells_per_substep` = k RT
  cells. A step whose light at ĉ = `c_reduced`·c is x < 1 substeps
  therefore moves the radiation 1/x times too far. With
  `rt_substep_carry = 1` this was silent, and the carry kept the excess as
  a debt without bound.
- **The uniform cosmological production runs are not affected** (§3): they
  have x ≈ 10–650 in every step. That is an estimate from the documented
  step counts and the step limits; the runs' own `timing.txt` on klone
  settles it in one line (§3.4).
- **It happens where the hydro step is capped below a light crossing:**
  the T4 variant `dt_max_myr = 0.1` (x = 0.27–0.43, the radiation at
  2.3–3.7 ĉ after overlap), single steps that land on an output
  (`land_outputs = 1`), `rt_cells_per_substep` > 1 with few cells of light,
  and it would happen in the C1 runs at 0.0025c during hot-cell episodes
  and in the zoom plan's coupling at 0.2 Myr (§3).
- **Added, with the defaults unchanged byte for byte** (§4): the
  light-travel record `RtLightDiag` (requested and effective ĉ per step,
  cumulative distances, interventions, the carry), the warning with
  `rt_substep_carry = 1`, a summary at the end of the run, the per-step
  record `rt_light_diag = 1`, a setup warning in `make_production.py`, and
  `tools/analysis/rt_light_per_step.py`.
- **`rt_carry_debt_max = D`** (default 0 = off) limits the debt to D
  substeps (§5). It does not make the radiation slower while x < 1
  (nothing can, with one substep per step); it removes the later repayment,
  during which the radiation is slower than ĉ.
- **Recommendation** (§6): keep the transport, use the diagnostics, set
  `rt_carry_debt_max = 1.5` where the rule can act, and keep x ≥ 1 by the
  choice of the caps (`rt_substeps_max = 1` is the shortest consistent
  step). A run that needs a coupling interval shorter than a light crossing
  needs a new transport option (fractional distance per substep).

## 2. What the code does

`timestep_core` (`src/cosmology.cpp`):

    x        = dl_c / (k dl_rt) * c_reduced        light substeps of this step
    want     = x + carry                           (rt_substep_carry = 1)
    nstep_rt = max(nint(want), 1)
    carry    = want - nstep_rt

`dl_c` is the comoving light distance of the step and `dl_rt` the RT cell.
Rays move k cells per substep and the moment solvers one cell's worth of
Courant number, so the radiation moves `nstep_rt`·k·`dl_rt` in the step,
whatever ĉ asked for: **ĉ_eff = c · nstep_rt k dl_rt / dl_c** (this is
`rt_path_fraction`).

- x ≥ 1 in every step: `nint` rounds, the carry stays within ±0.5 and the
  total distance is exact to half a substep. This is what the carry was
  written for.
- `nint(want) < 1`: the step takes one substep although less than half is
  due ("the rule acts"), and the carry becomes want − 1 < −0.5.
- x < 1 **persistently**: every step takes one substep, ĉ_eff = ĉ/x, and
  the carry falls by 1 − x per step, without bound.
- When x returns above 1, the debt is repaid: `nstep_rt` stays 1 until the
  carry is back above −0.5, so the radiation is then *slower* than ĉ, at
  ĉ/x, for debt/(x − 1) steps. The total distance is exact again
  afterwards, but the photons that were too fast are not the ones slowed.
- The carry runs from the first step of the run, also before the RT
  starts. A run whose early steps have x < 1 starts its RT with a debt.
  (Not the case in the production runs: their early steps are the long
  `ra_max` steps.)

Without `rt_substep_carry` the same steps take one substep too
(`nstep_rt = 0` is raised to 1) and `calc_timestep` prints a warning in
every such step; there is no debt.

### Reproduction (the audit's case)

`tests/problems/uniform_1src` (N = 32, z = 10, da = 1e-4: 12.2 RT cells of
light per hydro step at c), `--set legacy_rt=0 --set rt_substep_carry=1
--set c_reduced=0.01`:

| | |
|---|---|
| x per step | 0.1224 → 0.1218 |
| `nstep_rt` | 1 in all 10 steps |
| ĉ_eff / c | 0.0817 → 0.0821 (8.19 × the request) |
| distance moved / requested | 1.5625 / 0.1908 Mpc/h |
| carry after 10 steps | −8.78 substeps |
| stderr before this change | empty |

With `rt_substep_carry = 0`: the same substeps and output files, and the
original's warning in each of the 10 steps.

**The requested ĉ is ignored in this regime.** The I-front of
`tests/ifront_rsla_check.py` (uniform gas, one source, N = 32,
`legacy_rt = legacy_physics = 0`, `rt_substep_carry = 1`) over the same
Δa = 3e-3, with the hydro step varied. R is the volume-equivalent front
radius in cells:

| `c_reduced` | da | x | rule acted | ĉ_eff / c | R after Δa = 2e-4 | 1e-3 | 3e-3 | R against the first row |
|---|---|---|---|---|---|---|---|---|
| 0.1 | 2e-4 | 2.4 | 0 of 15 steps | 0.099 | 1.74 | 5.21 | 8.11 | |
| 0.1 | 1e-4 | 1.2 | 0 of 30 | 0.099 | 1.74 | 5.20 | 8.11 | 0 / −0.2 % / 0 |
| 0.1 | 5e-5 | 0.60 | 59 of 60 | 0.165 | 2.70 | 5.55 | 8.42 | +55 % / +7 % / +4 % |
| 0.1 | 2e-5 | 0.24 | 150 of 150 | 0.412 | 3.20 | 5.90 | 8.67 | +83 % / +13 % / +7 % |
| 0.1 | 1e-5 | 0.12 | 300 of 300 | 0.823 | 3.40 | 6.02 | 8.76 | +95 % / +16 % / +8 % |
| 0.03 | 2e-5 | 0.07 | 150 of 150 | 0.412 | 3.20 | 5.90 | 8.67 | the 0.1c, da = 2e-5 row exactly |
| 0.41 | 2e-4 | 9.9 | 0 of 15 | 0.412 | 3.20 | 5.90 | 8.67 | the same again |
| 1 | 2e-4 | 24 | 0 of 15 | 0.999 | 3.43 | 6.04 | 8.77 | |

So a problem with a light-limited front does not converge with the hydro
step once x < 1: the front follows one cell per hydro step.

## 3. Does it matter in the production configurations?

x for the step limits that can bind (`tools/analysis/rt_light_per_step.py
limits`; formulas of `timestep_core`):

| limit | step | x |
|---|---|---|
| `ra_max` (da/a = 1/9) | 156–255 Mpc/h of light at c from z = 15 to 5 | (156…255) · ĉ/c · N / (k · box[Mpc/h]) |
| CFL, dt = Δx / cmax (`cmax_gas` = max(\|v\| + c_s)) | c/cmax cells at c | ĉ c / (k cmax): **independent of N and of the box** |
| `plane_couple_courant` = C | C Δx / c_hot, c_hot = 21.6 km/s | C ĉ c / (k c_hot) = 2080 ĉ/c / k at C = 0.15 |
| `dt_max_myr` | fixed time | ∝ N / box; x = 1 at 0.23 Myr for Δx = 3.9 kpc/h, ĉ = 0.01c, z = 7 |
| `rt_substeps_max` = n | n light crossings of k cells | n |
| `land_outputs = 1` | whatever is left to the output | anything down to 0 (one step per output) |
| PM, dt = 0.5 / √amax on the PM mesh | not derivable from the documents | – |

For the CFL step, x < 1 needs cmax > ĉ c / k: 30 000 km/s at 0.1c,
3 000 km/s at 0.01c (k = 1). The temperature ceiling of 10¹⁰ K is
c_s = 15 300 km/s, so at ĉ ≥ 0.1c a hot cell alone cannot do it; at 0.01c
gas at 4 × 10⁸ K or faster than 3 000 km/s would. The AMReX levels do not
change x: the coarse RT substep is a base-cell crossing, the deep RT
levels sub-cycle inside it (`rt_level_cells_max`), and the hydro of the
levels sub-cycles on its own schedule.

### 3.1 The configurations

"Estimate" = from the limits above and the step and substep totals in the
documents; the per-step logs of these runs are on klone.

| configuration | ĉ, k | x per step | rule acts? | basis |
|---|---|---|---|---|
| `make_production.py` default: 10 Mpc/h, N = 64–192, schedule 0.1 → 0.5c | 0.1c at the start | `ra_max` steps: 100–163 (N = 64), 200–326 (128), 300–490 (192) at 0.1c; CFL steps: 30 000 / cmax[km/s] | no | estimate; `docs/production_run.md` §1: the CFL and PM limits did not bind at N = 64 and 128 |
| the same with `--c-schedule none` (ĉ = 0.01c) | 0.01c | 10–16 (N = 64), 20–33 (128), 30–49 (192); CFL steps: 3 000 / cmax[km/s] | no, unless cmax > 3 000 km/s | measured substeps per step 10–46 in `docs/production_run.md` §1 |
| `docs/production_256.md`: 10 Mpc/h, 256³ | 0.1c | `ra_max` 400–650; mean ≥ 84 (4042 substeps in at most 48 steps), ≈ 135 if the steps before z = 13.1 were `ra_max` steps | no | estimate from the totals |
| `docs/rt_methods_512.md`: 40 Mpc/h, 512³, rays, M1, OTVET | 0.2c | `ra_max` 400–650; mean ≥ 80 (4476–4549 substeps in 52–56 steps) | no | estimate from the totals |
| `docs/rt_suite_512.md`: 40 Mpc/h, 512³, `pm_refine = 4`, schedule | 0.1 → 0.5c | mean ≥ 53 (5293–5385 substeps in 99–100 steps); about 28 at 0.1c if the ≈ 82 RT steps were equal | no | estimate; the PM-limited steps are the unknown |
| `docs/rt_multicell.md` §7: 10 Mpc/h, 64³, k = 1, 2, 4, 8 | 0.1c | (100–163) / k ≥ 12 | no | estimate |
| `docs/rt_multicell.md` §4: the I-front problem, k = 4 | 0.1c | 0.58–0.60 | **yes**, 13–14 of 15 steps, light 1.67 × | documented there; unit test `rt_substep_carry` |
| zoom runs (`docs/zoom_turbulence.md`: 20 Mpc/h, 128³ base, levels 1–5; refined 512³) | not recorded there; 0.1c assumed | as the uniform run of the base grid: `ra_max` steps 100–163 at 0.1c for the 156 kpc/h base cell | no | estimate |
| C1 ladder (`docs/plane_parallel.md`: 0.25 Mpc/h, 64³–512³, schedule 0.1, 0.99, 0.01, `plane_couple_courant = 0.15`, `land_outputs = 1`) | 0.01c after overlap | median 20.9 (19.3 at 256³), 209 at 0.1c; steps landing on an output 0.15–0.85 | in at most **1 step per run**; debt ≤ 0.86 substeps | replay of the stored step redshifts, `docs/data/plane/c1_c26_history.txt` (substep totals within 0.06–1.1 % of the documented ones) |
| C1 at 1024³ with ĉ = 0.0025c after overlap (`CHAT_AFTER`) | 0.0025c | 5.2 on the coupling cap; < 1 in CFL steps with cmax > 750 km/s and in landing steps | **probably** (the doc records substeps per step dropping 5 → 1 in hot-cell steps); not checkable here | estimate. The stored 256³ and 512³ step sequences replayed at 0.0025c: x < 1 in 216 / 62 steps, the rule in 296 / 102 steps, runs of 131 / 101, debt up to 28 / 17 substeps |
| T4 (`docs/plane_parallel.md`; the C1 set-up at 64³): `dt_max_myr = 0.1` | 0.01c after overlap | **0.43 (z = 7) to 0.27 (z = 4)**; 0.86–0.54 at 128³ | **yes, every step after overlap**: the radiation at 0.023–0.037c | formula; a 32³ replica with the same cell size: 298 of 307 steps, ĉ_eff = 0.0227c |
| T4: `dt_max_myr` = 1, 10, 100, base | 0.01c | 4.3–2.7 and more | no (landing steps as C1) | formula |
| T4: `rt_substeps_max = 1` | 0.01c | 1 | ĉ_eff = ĉ; a debt of 1–2 substeps from the landing steps stays (x − 1 = 0 repays nothing) | 32³ replica |
| zoom plan, coupling every ≈ 0.2 Myr at Z3 (`docs/zoom_turbulence.md` §4.4; base-cell crossing 0.46 Myr at 0.1c) | 0.1c | 0.43 | **would**, in every step | estimate from the doc's numbers; not run |

### 3.2 Which stored results could be affected, and how strongly

- **The cosmological runs (256³, 512³, the RT-method comparisons, the
  refined runs): none**, as far as the documents allow to say. Their
  reionization histories depend on ĉ (`docs/production_run.md` §1), so a
  wrong ĉ would matter there, but x is 1–2 orders of magnitude above 1.
- **T4, the `dt_max_myr = 0.1` variant** (`docs/data/plane/t4_N64.txt`,
  and the reference of `t4_turnon_N64.txt`): it ran at 0.023–0.037c after
  overlap instead of 0.01c. The effect is small because the fronts cross
  the 8-cell domains in the first step and the domains are optically thin
  afterwards. Measured on the 32³ replica at z = 6.8:
  - the 0.1-Myr run is identical to 7 digits (T_V 18 681.706 K) to one that
    asks for 0.0232c outright, so "the rule acts" is the same as "ĉ was
    0.023c";
  - raising ĉ after overlap from 0.01c to 0.0232c in the uncapped run
    changes T_V by +0.008 %, T_M by +0.03 % and x_HII,V by 3 × 10⁻⁸;
  - the −0.28 % in T_V of the 0.1-Myr run against the per-substep run comes
    with the 0.1 Myr steps (hydro step and RT substep), not with ĉ: the
    run that asks for 0.0232c has it too, and 0.3 Myr steps at exactly
    0.01c give −0.03 %.
  (The replica: `make_production.py --N 32 --box 0.125 --plane-parallel
  --plane-ndom 4`, Zel'dovich ICs, the default cosmology, z = 7 → 6.8.)
  The T4 conclusions (the coupling interval needed) stand.
- **C1 ladder 64³–512³:** one step per run at most, debt below one
  substep. No effect.
- **C1 at 1024³ (0.0025c):** unknown without the logs; by the above the
  thermal state after overlap is insensitive to ĉ at the 0.01 % level, and
  the documented Γ ripples in hot-cell steps come from the changing
  substep length.
- **`docs/rt_multicell.md` §4:** already marked there ("light 1.67 ×").

### 3.3 Where x < 1 or x < 0.5 occurs, in general

1. A cap on the hydro step shorter than the light crossing of k cells at
   ĉ: `dt_max_myr`; `plane_couple_courant` at low ĉ or large k
   (x = 2080 ĉ/c / k: 0.65 at 0.0025c with k = 8).
2. CFL steps with cmax > ĉ c / k: hot or fast cells at ĉ ≤ 0.01c.
3. Steps shortened to land on an output (`land_outputs = 1`, the step
   before `plane_z_re`): isolated, the debt of one step is at most 1.5
   substeps and is repaid in the next step.
4. `rt_cells_per_substep` = k > 1: x ∝ 1/k.
5. The start of a schedule does not lower x by itself (the production
   schedule starts at its *lowest* speed, 0.1c, where x ≥ 100); a schedule
   that ends low (the plane-parallel 0.1 → 0.01c) lowers x by that factor.
6. Higher resolution does not lower x in CFL-limited steps, and raises it
   in `ra_max` steps. It lowers x for a cap in Myr.
7. Deep AMR levels and `rt_level_cells_max`: no change of x (above).

### 3.4 The check on the real runs

`timing.txt` holds every step's `nstep_rt`. The rule can only have acted
in a step with `nstep_rt = 1`:

    awk '!/^#/ && $4 > 0 && $3 == 1' RUN/timing.txt        # steps with sources and one substep
    tools/analysis/rt_light_per_step.py steps RUN/timing.txt --box 40 --N 512 -v

No output of the first line means the rule never acted in that run. To do
on klone for the 256³ / 512³ runs and the 1024³ C1 runs.

## 4. Diagnostics (output only)

| what | where |
|---|---|
| `TimestepInfo::rt_x`, `rt_want`, `rt_dl_c`, `rt_dl_sub`, `rt_guard`, `rt_debt_cut`, `rt_fixed` | `include/radray/cosmology.hpp`; filled by `timestep_core` |
| `RtLightDiag` (`add`, `warning`, `step_line`, `summary`) | `include/radray/cosmology.hpp`, `src/cosmology.cpp`; one object in `apps/radhydro.cpp` and `apps/rt_driver.cpp` |
| the warning with `rt_substep_carry = 1` | stderr, at the 1st, 10th, 100th, … step in which the rule acts (rank 0 only); without the carry `calc_timestep` warns in every step as before |
| the summary line `rt_light steps … requested_Mpc_h … actual_Mpc_h … actual_over_requested … c_req_mean … c_eff_mean … guard_steps … guard_run_max … x_lt_1_steps … x_min … carry … carry_min … carry_max … debt_cut …` | `radhydro`: always in `timing.txt` (as a `#` line) once a step had RT; on stdout only if the rule acted or `rt_light_diag = 1`. `rt_driver`: stdout, under the same condition |
| `rt_light_diag = 1` (params.txt; default 0) | one `rt_light_step istep c_req c_eff x want nstep_rt guard carry requested_Mpc_h actual_Mpc_h guard_steps carry_min` line per hydro step with RT: `# …` in `timing.txt` (`radhydro`), stdout (`rt_driver`) |
| `make_production.py` | prints a warning when `dt_max_myr` or `plane_couple_courant` leave x < 1 at the slowest speed of the schedule; `--rt-light-diag`, `--rt-carry-debt-max` |
| `tools/analysis/rt_light_per_step.py` | `table`, `limits` (the step limits), `history` (replay of a list of step redshifts), `steps` (a run's `timing.txt`) |

- Distances are comoving Mpc/h: requested = Σ ĉ/c · dl_c, actual =
  Σ nstep_rt k dl_rt. Only steps in which the radiation is transported are
  added (not the steps before the RT starts, not the X-ray-only steps of
  the plane mode).
- "guard" is `nint(want) < 1`; `x_lt_1_steps` counts x < 1. They differ:
  x = 0.6 with no debt rounds to 1 without the rule, and x = 1 with a debt
  of 1 is a guard step that moves the right distance.
- **Not in the checkpoints.** `SimClock` is written raw, so nothing was
  added to it. The sums of a restarted run start at the restart; the carry
  itself is in the clock and continues. `timing.txt` is excluded from every
  byte comparison of the suite and its step lines keep their 12 columns
  (the tools that read it skip `#` lines).
- No key was added to `stats.txt`, and stdout is unchanged for a run in
  which the rule does not act.

## 5. `rt_carry_debt_max` (default 0 = today's arithmetic)

    carry = max(want - nstep_rt, -D)        D = rt_carry_debt_max > 0

- The carry is below −0.5 only after the rule acted, so D ≥ 0.5 (enforced)
  never touches the rounding remainder; with x ≥ 1 throughout the flag
  changes nothing, bit for bit (tested).
- D = 1.5 is the largest debt one isolated short step can leave (carry
  ≥ −0.5 before it, x ≥ 0), so with D = 1.5 single landing steps keep the
  exact total and only a run of short steps is cut.
- While x < 1 the substeps are the same as without the flag (one per
  step). The difference comes afterwards: the steps take their own count
  at once instead of one substep each until the debt is repaid.
- What is cut is recorded (`debt_cut`): Σ nstep_rt = Σ x − carry + debt_cut.
- Needs `rt_substep_carry = 1`. Not in the Fortran harnesses (a C++ flag
  whose default is the original, ground rule 2). Restart: the flag is a
  parameter and the carry is in the clock, so restarts are exact.

Example (`tests/test_rt_substep_carry.cpp`): 30 steps of x = 0.12, then 12
of x = 5–6, ĉ = 0.01c.

| | debt after the short steps | the long steps | total moved / requested |
|---|---|---|---|
| default | 26.4 substeps | the first five take 1 substep each (ĉ_eff ≈ ĉ/5.5), then 2, 5, 6, … | 1.003 |
| `rt_carry_debt_max = 1` | 1 | 5, 6, 5, 6, … from the first | 1.32 (25.4 substeps cut) |

## 6. Options for the transport

Common to all: photons are conserved per substep in every variant (a ray
deposits what it loses), and the emission is L · dt_rt per substep with
Σ dt_rt = dt, so the emission rate is physical. What differs is how far
the radiation moves per unit time, and with it the photon density in
flight (∝ 1/ĉ_eff), the front speed limit and the response time after
overlap.

**(a) Status quo with the diagnostics.**
- Transport, Γ, recombination, emission timing: as today.
- While x < 1: ĉ_eff = ĉ/x. Fewer photons in flight than asked, fronts up
  to 1/x faster (table in §2). `redshift_per_distance = 1` follows the
  distance actually moved (s = min(path fraction, 1)), so the redshifting
  stays consistent with ĉ_eff.
- After x returns above 1: one substep per step until the debt is repaid,
  ĉ_eff < ĉ, and dt_rt is the whole hydro step.
- Cost: none. Now visible (warning, summary).

**(b) A limit on the carry debt** (`rt_carry_debt_max`, implemented, §5).
- Removes the repayment phase. Does not change the steps with x < 1.
- The total distance is ahead of the request by the debt cut (recorded).
- Photon conservation, Γ, emission, redshifting: unchanged per substep.
- Cost: the substeps that would have been skipped (`debt_cut` of them).

**(c) Hydro steps with no RT substep** (transport only once a substep of
light has accumulated; chemistry and cooling every step).
- Speed: exact on average.
- The code has no stored radiation field for the rays: the photoionization
  and heating rates of a cell are the photons deposited in the current
  substep over dt_rt. A step without transport has no rates. Two ways:
  - one RT substep that spans m hydro steps (dt_rt = Σ dt): the emission
    comes in lumps of L Σ dt, the heating reaches the gas once per m hydro
    steps, which defeats a cap chosen to couple them more often (T4, the
    zoom); fine when the steps are short for another reason (a hot cell,
    an output);
  - rates frozen from the last transport substep and applied in the steps
    between: the absorptions of those steps are not taken from any ray, so
    the photon budget has to be settled against the next substep, and Γ
    lags the gas (recombinations between transport substeps see the old
    field).
- Redshifting per hydro step is unaffected. Moment methods: the same two
  choices.
- Cost: fewer RT substeps than today (cheaper), but a new coupling scheme
  to validate (front tests, photon budget, restart state for the frozen
  rates). Not small.

**(d) A fraction of the distance per substep** (the radiation moves x k
cells in a step that holds x < 1 substeps).
- Speed: exact in every step. One RT call per hydro step, so emission,
  Γ and chemistry stay coupled every hydro step, as a short cap wants.
- Moment methods: small. The transport runs `moment_nsub` subcycles of
  Courant number 1/`moment_nsub`; the fraction is a Courant number
  x/`moment_nsub`.
- Rays: the cast moves a ray a whole number of cells (path arrays,
  the share deposit, the crossing speed `len_rt/dtsec_rt` in Γ, the split
  radius clamp, the ghost widths of the levels); the sweep transport of
  the plane mode shifts whole cells. A fractional step needs the
  path-length-weighted deposit (`ray_deposit = exposure` is the starting
  point) and has no meaning for the sweep.
- Photon conservation holds if the deposit is weighted by the path. The
  one-cell look-ahead of the cast (a ray deposits over the cell ahead
  before it moves) would need the same care as in `docs/rt_multicell.md`.
- Cost in run time: as today. Cost in work: kernel changes with their own
  validation; behind a flag.

**(e) Staying out of the regime.**
- A floor on the hydro step at one light crossing of k cells
  (`rt_substeps_max = 1` is that step; a "min" version would lengthen a
  shorter CFL step and let the unsplit and AMReX hydro, which sub-cycle
  under their own CFL limit, take several substeps inside it). The
  coupling is then once per light crossing. It cannot hold against
  `ra_max`, the PM step or an output landing, and it is not available for
  the split (legacy) hydro.
- A lower k for the step (k > 1 only).
- A higher ĉ, chosen openly: ĉ ≥ k dl_rt / dl_c is what the rule enforces
  anyway.
- For the deep RT levels the sub-cycling exists (`rt_level_cells_max`);
  it shortens the fine levels' substeps, not the coarse one.

**Recommendation.** (a) + (b) now: the diagnostics are on in every run,
and `rt_carry_debt_max = 1.5` for configurations in which the rule can act
(plane-parallel runs with `land_outputs`, k > 1, step caps), so that a
spell of short steps is not followed by a spell of slow light. Choose caps
with x ≥ 1 (`make_production.py` now warns); for per-substep coupling use
`rt_substeps_max = 1`, not `dt_max_myr` below the crossing time.
**Decision (user, 2026-12-29):** `rt_carry_debt_max = 1.5` is a production
parameter: `make_production.py` writes it unless `--rt-carry-debt-max 0`.
The code's default stays 0. The uniform cosmological runs should not change
by it (x ≫ 1); the klone check of §3.4 confirms that. If a run needs
a coupling interval shorter than a light crossing at its ĉ (the zoom plan
at Z3 as written), (d) is the consistent fix: first for the moment
methods, where it is a Courant number, then for the rays behind a flag.
(c) is cheaper to run but changes the RT–gas coupling, which is the thing
those runs want to resolve.

## 7. Tests

| test | what |
|---|---|
| `rt_substep_carry` (`tests/test_rt_substep_carry.cpp`) | `TimestepInfo::rt_*` against an independent geometry; the audit's case (10 guard steps, ĉ_eff 0.0817–0.0821c, carry −8.78, the warning at the 1st and 10th); no carry; k = 4 on the I-front steps (1.6–1.75 ×); the default arithmetic bit for bit and a never-binding limit identical to it; the debt and its repayment against `rt_carry_debt_max = 1`; `plane_xray_substeps` steps not counted; the parameters |
| `rt_substep_carry_smoke` (`tests/rt_substep_carry_check.py`) | `rt_driver` on `uniform_1src`: the two warnings, the summary's numbers, the step lines against `stats.txt`, every output file byte-identical with `rt_light_diag = 1` and (where the steps stay short, or x ≫ 1) with `rt_carry_debt_max = 1`, no new output at ĉ = c, refused parameters; `radhydro` on the smoke problem: `timing.txt`'s lines for the 3 RT steps, 12 columns kept, every other file identical with the flag |
