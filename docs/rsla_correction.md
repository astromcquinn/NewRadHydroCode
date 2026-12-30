# Correction rays for the reduced speed of light (`rsla_correction`)

*Prototype, 2026-12-15, branch `claude/laughing-volta-60kt1u`. Off by
default; with the flag off nothing here runs and every result is unchanged.*

A run with `c_reduced < 1` (the reduced speed of light approximation, RSLA)
gets the photoionisation rate right only where the radiation field is steady.
While the field grows, the reduced-c field has to hold c/ĉ times as many
photons in flight as the true field, and the photons that fill this larger
reservoir are missing from the ionisations: fronts lag, and Γ_HI after
overlap is low. `rsla_correction = 1` adds a second population of rays, moving
at the true speed of light, that carries the difference between the true field
and the reduced-c one. The method is that of

> C. Cain, "An exact correction for the reduced speed of light approximation
> in ray-tracing simulations of reionization", preprint dated 13 December
> 2026 (supplied by the user; I have no arXiv number for it).

It is implemented here for the serial/threaded ray tracing (`rt_backend =
serial`, `rt_method = rays`, `legacy_rt = 0`). Summary of the results (§5):

| test | quantity | 0.3c | 0.3c + correction | 0.1c | 0.1c + correction |
|---|---|---|---|---|---|
| one source, uniform gas, 24 Myr | I-front radius vs full c | −2.0 % | 0.0 % | −8.8 % | +0.2 % |
| 16 sources, log-normal density, 30 steps | ionised volume vs full c | −5.9 % | −0.2 % | −24 % | −0.1 % |
| | mean Γ_HI of ionised cells vs full c | −5.4 % | −0.1 % | −20 % | −2.6 % |
| | wall time (full c = 290 s) | 63 s | 93 s | 12 s | 29 s |

## 1. The method

Let u(x, n̂, t) be the radiation field at the true speed of light,

    ∂u/∂t + c n̂·∇u = −c κ u + η,                                   (1)

and u_B the field the code transports at ĉ = `c_reduced` × c,

    ∂u_B/∂t + ĉ n̂·∇u_B = −ĉ κ u_B + η,                             (2)

whose absorption rate per volume is ĉ κ u_B (in a steady state u_B = (c/ĉ) u,
so the rate is right). Write

    u = (ĉ/c) u_B + D.                                               (3)

Inserting (3) in (1) and using (2) to eliminate the transport and absorption
of u_B gives, without approximation,

    ∂D/∂t + c n̂·∇D = −c κ D + (1 − ĉ/c) ∂u_B/∂t,                   (4)

and the true absorption rate is

    c κ u = ĉ κ u_B + c κ D.                                         (5)

So D moves at c, sees the same opacity as u_B, and is emitted in each direction
wherever u_B grows (absorbed, i.e. emitted with negative sign, wherever it
decays). Equations (3)–(5) hold for any κ(x, t) and η(x, t), in particular for
the κ of the simulation that is being corrected.

Two extensions that this code needs, derived here (they are not in the
preprint; the algebra is the same as for (4)):

* **ĉ that changes in time** (`c_reduced_schedule`): the source of (4)
  becomes ∂/∂t[(1 − ĉ/c) u_B]. The code samples (1 − ĉ/c) u_B and
  differences that, so a change of ĉ emits the right correction: when ĉ
  rises the reduced-c reservoir is over-full and a negative burst is cast.
* **Expansion**: with a redshift/dilution operator H R[u] on the right of
  (1), equation (4) is unchanged if the reduced-c field is redshifted *per
  distance travelled*, i.e. by (ĉ/c) H R[u_B] per unit time, and D by
  H R[D]. That is `redshift_per_distance = 1`, the production default. With
  the original per-time redshift of the reduced-c rays, (4) has the extra
  source (1 − ĉ/c) H R[u_B], which is not implemented.

## 2. The implementation

Files: `include/radray/rsla_correction.hpp`, `src/rsla_correction.cpp`; four
hooks in `src/rt_tools.cpp` (`radiative_transfer`, `prep_rt`, `post_rt`,
`summarize_rt`). Nothing else in the RT is changed: the reduced-c rays, the
physics (`photo_cell`) and the grid are used as they are.

Units: a ray of the code carries N photons (per ⟨n_H⟩ per RT cell volume) and
deposits N·dl/k_B in a thin cell it crosses over the length dl (in cells;
k_B = `rt_cells_per_substep`), which is the number of its photons present in
the cell averaged over the substep. `photo_cell` turns a deposit n into the
rate n σ ĉ with ĉ = k_B Δx/Δt. A correction ray with A photons crosses
K = c Δt/Δx = k_B c/ĉ cells per substep; the number present in a cell is
A·dl/K and its rate is (A·dl/K) σ c, which is what `photo_cell` computes from
the deposit A·dl/k_B. **Both populations therefore deposit "photons × dl/k_B"
into the same `rt_grid%ngam`, and the physics is unchanged**; that sum is
equation (5).

One RT substep with `rsla_correction = 1`:

1. `rt_step_1` (unchanged): the reduced-c rays deposit in `rt_grid`.
2. `rsla_step_1`:
   * **Sample.** Per cell and group, W = (1 − ĉ/c) × the photons of the
     reduced-c rays present in the cell: their deposit `ngam`, times
     min(1, 1/(τ k_B)) (in an optically thick cell the deposit is what the
     cell absorbs, not what is present; τ is the cell's optical depth of the
     previous substep, as everywhere in the code). Also sampled: the deposit
     of photons × frequency (per group) and the photon-weighted direction
     `rt_grid%dx` (summed over the groups). 13 numbers per cell.
   * **Emission.** The samples are averaged over intervals of N_s =
     `rsla_nsample` substeps. At the end of an interval, with ΔW the change
     of the interval mean and ΔW_prev the change before it, the emission of
     the next interval is S = ΔW + p (ΔW − ΔW_prev), p = `rsla_extrap`,
     spread evenly over the next N_s substeps, the first of them the
     substep in which the interval ends. A run that starts without
     radiation has W = 0 and ΔW = 0 before the first interval.
   * **Cast.** A cell with emission casts 12 correction rays from its centre
     on the 12 directions n̂_k of HEALPix nside = 1, rotated (`rsla_rotate`),
     with photons N_k = S/12 + n̂_k·M⁻¹ΔF, M = Σ n̂_k n̂_kᵀ (for the pixel
     centres of nside = 1, M = diag(4.22, 4.22, 3.56), computed, not
     assumed isotropic). The weights reproduce the monopole S and the dipole
     ΔF of the source exactly. Flux limiter (`rsla_limiter`): the dipole is
     scaled down until no ray of the cast has the opposite sign to S.
   * **Merge.** All correction rays in a cell (those that arrived and the 12
     new ones) are gathered in the 12 `rsla_nside_merge`² HEALPix direction
     bins and replaced by one ray per bin: signed sums of the photons,
     |photon|-weighted mean position and direction. Positive and negative
     rays cancel here. A ray whose |photons| are below `rsla_fmin` of the
     value at casting (summed over the merged rays) is removed. So a cell
     holds at most 12 (or 48) correction rays.
   * **Deposit.** Every correction ray walks its K-cell path
     (`rsla_walk`, any real K) and deposits in each cell, signed, the
     fraction max(dl/k_B, 1 − exp(−τ dl)), the deposit law of the reduced-c rays (the two populations must be attenuated by the same discrete law; capped so that a cell cannot take more than the ray has; `rsla_deposit = 1` selects the path average of the photons present instead), of the photons that reach the cell; the photons passed
     on are reduced by the absorption estimate 1 − exp(−τ dl) of the lagged
     optical depth. The deposits are summed in 64-bit fixed point
     (order-independent).
   * **Combine.** `rt_grid%ngam` and `%nu` become the sum of both deposits.
     The mean frequency of a group is (sum of photons × frequency)/(sum of
     photons), clamped to the group's band.
3. `rt_step_2` (unchanged): the physics sees the sum and sets the
   transmitted fraction `fgam` of every cell and group.
4. `rsla_step_2`: a cell group whose summed deposit was negative or below
   the photon minimum `ngam_min` did no physics. The original would set
   `fgam = 0` there, i.e. delete the deposit of both populations; instead
   `fgam = max(1 − τ k_B, 0)`, the attenuation by the lagged optical depth,
   so both populations go on as (4) requires. With `rsla_debt = 1` the
   unused (negative) sum is carried to the cell's next substep, so that the
   exposure the physics sees is the sum of the signed deposits over time;
   with 0 it is dropped (the preprint's "kept non-negative in every cell").
5. `rt_step_3` (unchanged): the reduced-c rays lose `deposit × (1 − fgam)`
   and move.
6. `rsla_step_3`: the same for the correction rays (never past zero: a ray
   does not change sign by absorption), which then move K cells.

Once per hydro step (`post_rt`): the correction rays are redshifted by the
full factor (a − da)/a (they move at c). The code's group redshift is not
linear in the photon counts (the slope inside a group is taken from its
neighbour), so the positive and the negative part of a ray are redshifted
separately.

ĉ/c is taken from what the code does, ĉ/c = k_B Δx/(c Δt_rt), not from
`c_reduced` (`nstep_rt` is rounded: `c_reduced = 0.1` is 0.083 in the tests
below).

### Determinism

Results do not depend on the thread count: per-cell and per-ray passes have
independent iterations; the correction rays' deposit is an integer sum; the
merge processes each cell's rays in their order in the array (a counting
sort by cell whose per-cell lists are sorted afterwards), and the array is
rebuilt in cell order every substep. Tested with 1 and 3 threads (identical
bytes).

### Parameters

| key | default | meaning |
|---|---|---|
| `rsla_correction` | 0 | 1 = on |
| `rsla_nsample` | 2 | N_s, substeps per sampling interval |
| `rsla_extrap` | 1 | p, extrapolation of the emission in intervals |
| `rsla_limiter` | 1 | flux limiter of the cast's dipole |
| `rsla_rotate` | 2 | orientation of a cast: 0 fixed, 1 random per cell, 2 random per cell and interval |
| `rsla_debt` | 1 | carry negative cell sums to the next substep (0: drop them) |
| `rsla_deposit` | 0 | deposit law of a correction ray: 0 that of the reduced-c rays, 1 the path average |
| `rsla_nside_merge` | 1 | HEALPix nside of the merge bins (1 or 2) |
| `rsla_fmin` | 1e-3 | a ray is removed below this fraction of its photons at casting |

### Budget line

`summarize_rt` (stdout of the drivers) and `ray.log` get one line per hydro
step, sums over the box since the start in the units of `rt_grid%ngam`:

    RSLA : rays n (max) K chat/c cast |cast| absorbed removed redshifted inflight clipped debt residual flagged W dW

`residual` = cast − absorbed − removed − redshifted − inflight (zero up to
rounding: 1e-7 of `cast` in the tests). `W`, `dW`: the sampled
(1 − ĉ/c) u_B and its last change; cast ≈ W + p·dW is the telescoping sum of
the emission (the preprint's "bounded lead").

### Memory

Per RT cell: 13 floats × 3 (4 with `rsla_extrap` ≠ 0) for the sampling, 10
64-bit integers for the deposit, 10 floats with `rsla_debt`, 9 bytes of
flags and sort indices: 337 bytes with the defaults (the RT grid itself is
176). Per correction ray 68 bytes plus 16 of sort indices, at most 12 per
cell, and a second copy during the merge. At 512³: 45 GB for the cell
arrays and up to 110 GB of rays if every cell held 12 (the tests below end
with 10 per cell). Not optimised.

### Checkpoint and restart

A run with `rsla_correction = 1` writes checkpoint version 14
(`src/checkpoint.cpp`): the layout of version 13 with one block before the
trailer. Runs without the flag write versions 10–13 as before, byte for
byte.

| in the block | |
|---|---|
| flag | 0 when the checkpoint was written before the RT started (nothing follows; `prep_rt` then makes the state as in a fresh run) |
| sampling state | `have_prev`, `have_dprev`, `pending`, the substep within the interval (`nacc`), the rotation key of the interval, the number of closed intervals |
| budget | the cumulative sums of the ` RSLA` line (no timers, so identical runs give identical files) |
| per cell | `wacc`, `wprev`, `dwprev` (with `rsla_extrap` ≠ 0), `pend`: 13 floats each; the carried deficit (with `rsla_debt`): 10 floats |
| rays | the live correction rays in their order, 68 bytes each (the removed ones are not written; the next merge skips them anyway) |

Checkpoints are written at the end of a hydro step, which may be in the
middle of a sampling interval; the per-substep scratch (the fixed-point
deposit, the flags, the sort indices) is not stored. Size: 248 bytes per RT
cell with the defaults plus 68 per live ray, i.e. 4.2 GB plus the rays at
256³ (at most 13.7 GB of them if every cell held 12).

Restart rules (`read_checkpoint`):

* Same flag on both sides: the restarted run is byte-identical to the
  uninterrupted one (fields, and the cumulative ` RSLA` budget line).
* A checkpoint **without** correction rays (versions ≤ 13, or the flag 0)
  continued **with** `rsla_correction = 1`: allowed, with a line on stderr.
  D = 0 at the restart, and the first sampling interval only sets the
  baseline of (1 − ĉ/c) u_B. The absorption rate ĉκu_B + cκD is therefore
  continuous through the switch-on; what is missing is the D that the
  earlier history of u_B would have sourced, which is absorbed or leaves the
  mean free path in about λ_mfp/c. This is the way to switch the correction
  on in an existing run.
* A checkpoint **with** correction rays continued **without** the flag:
  refused (the photons in flight would be dropped, a jump in Γ).
* `rsla_nsample` may change at a restart; `rsla_extrap` and `rsla_debt` may
  be switched (the previous change of the samples, or the carried deficit,
  then starts at zero or is dropped, with a line on stderr); `c_reduced` may
  change (the change of (1 − ĉ/c) u_B is a source like any other, §1).
* At a restart with state, stderr reports the number of correction rays read
  and the position in the sampling interval.

## 3. Differences from the preprint

| | preprint (FlexRT) | here |
|---|---|---|
| sample of u_B | photons of the packets in the cell at the end of a step | the packets' deposit of the substep (path-length weighted, so a packet that clips a corner counts little), corrected in thick cells; interval *means* are differenced |
| flux moment | per frequency bin | summed over the groups (`rt_grid%dx`), shared among them in proportion to \|S\| |
| casting | at the end of the step, deposited during the next | in the substep in which the interval ends |
| negative cell sums | rates and I-front budget kept non-negative | carried to the cell's next substep (`rsla_debt = 1`), or dropped (0) |
| cells without physics | not described | both populations attenuated by the lagged optical depth |
| N_s | max[2, round(1/f)] | `rsla_nsample`, default 2 (f = 1 in this code: one cell per substep) |
| p | 1 | `rsla_extrap`, default 1 |
| block casting | along the merge directions, in blocks | not implemented |
| time-dependent ĉ, expansion | not discussed | §1 |

Why the cells without physics matter: (4) is linear, so wherever D < 0 cancels
part of (ĉ/c) u_B both must continue with the common attenuation. Deleting
both in a cell whose sum is below the photon minimum (what `photo_cell_finish`
does to a faint deposit) removes radiation that the true field still has
further on.

## 4. Tests

`tests/rsla_correction_check.py`:

* `rsla_correction` (label `physics`): the I-front of `ifront_rsla` at 0.1c
  with the correction against the full-c run (within 3 % from step 3 on;
  without the correction it is more than 8 % behind at every step); the
  budget closes to 1e-5 and cast = W + p·dW to 5 %; 1 and 3 threads give
  identical fields.
* `rsla_correction_multi` (labels `physics;long`): 16 sources in the
  log-normal field at 0.3c, 12 steps: ionised volume within 2 % and mean
  Γ_HI of the ionised cells within 3 % of full c; without the correction the
  volume is more than 5 % low.

`tests/restart_check.py` (label `restart`; the script also compares the
cumulative ` RSLA` budget lines of `Log/ray.log`, without their timers):

* `restart_smoke_rsla`: the full loop (smoke problem, 0.3c), restarted from
  the checkpoint of step 14 with correction rays in flight and on substep 3
  of a sampling interval of 5; every file of the restarted run is
  byte-identical to the uninterrupted run.
* `restart_smoke_rsla_n7`: the same with `rsla_nsample = 7`,
  `rsla_extrap = 0`, `rsla_debt = 0` and the recombination radiation.
* `restart_smoke_rsla_prert`: a checkpoint written before the RT starts.

Controls (2026-12-16, by hand): with any one of the restored items left out
(the rays, each sampling array, the carried deficit, `nacc`, `pending`,
`have_dprev`, the rotation key, the budget) `restart_smoke_rsla` fails.
Also by hand: the on-the-fly problem (`tests/problems_full/onthefly`, 32³,
0.3c, `rsla_nsample = 3`, `nray_max_factor = 16`, `zdata1 = 8.5 7.5 6.5`)
restarted from step 24 with 373 117 correction rays in the checkpoint (11
per cell): the next step is byte-identical to the uninterrupted run. Not a
ctest (12 minutes).

With the flag off the fast suite is unchanged (§6).

## 5. Results

`tools/analysis/rsla_correction_fig.py` runs both problems (N = 32, z = 10,
da_sim = 2e-4, `legacy_rt = legacy_physics = 0`) with `c_reduced` = 1, 0.3
and 0.1, the last two with and without the correction, and makes the figure.

![correction rays against full c](figures/rsla_correction.png)

**A. One source in uniform neutral gas** (the problem of
`tests/ifront_rsla_check.py`; 15 hydro steps, 24 Myr; 17 substeps per hydro
step at c, 5 at 0.3c, 2 at 0.1c). I-front radius relative to the full-c run
at the same time:

| step | R(c) [cells] | 0.3c | 0.3c + correction | 0.1c | 0.1c + correction |
|---|---|---|---|---|---|
| 1 | 3.429 | -10.8 % | +1.9 % | -49.1 % | -49.0 % |
| 2 | 4.392 | -7.0 % | +0.2 % | -28.8 % | -19.4 % |
| 3 | 5.058 | -5.5 % | +0.2 % | -23.5 % | -1.1 % |
| 4 | 5.590 | -4.5 % | +0.1 % | -19.6 % | +0.9 % |
| 5 | 6.035 | -3.9 % | +0.0 % | -17.5 % | +0.8 % |
| 8 | 7.092 | -2.9 % | +0.0 % | -13.2 % | +0.5 % |
| 10 | 7.648 | -2.5 % | -0.0 % | -11.2 % | +0.4 % |
| 15 | 8.772 | -2.0 % | -0.0 % | -8.8 % | +0.2 % |

At 0.1c the first two hydro steps are four substeps: the correction is cast
one interval (two substeps) after the reduced-c field changes, and an
impulsive start cannot be extrapolated. After that the front is within 1 %.

**B. 16 sources in a log-normal density field** (`lognormal_16src`, 30
steps, the box 62 % ionised at the end). Relative to the full-c run:
ionised volume | mean Γ_HI of the cells with x_HI < 0.01 in the full-c run |
rms of log10(Γ/Γ_c) over those cells. The last column is a second full-c run
with other ray orientations (`ray_rotate = 3`), the run-to-run noise.

| step | x_HII(c) | 0.3c | 0.3c + correction | 0.1c | 0.1c + correction | c, other orientations |
|---|---|---|---|---|---|---|
| 3 | 0.0125 | -30.9 % \| -9.7 % \| 0.364 | -5.0 % \| -3.1 % \| 0.193 | -73.2 % \| -28.2 % \| 2.333 | -47.6 % \| -7.3 % \| 1.889 | -2.2 % \| -1.5 % \| 0.390 |
| 5 | 0.0433 | -22.0 % \| -5.5 % \| 0.218 | -2.1 % \| -0.0 % \| 0.082 | -67.4 % \| -30.7 % \| 2.051 | -20.5 % \| -11.5 % \| 0.992 | -3.2 % \| -2.1 % \| 0.229 |
| 8 | 0.1067 | -15.2 % \| -4.5 % \| 0.178 | -0.8 % \| +0.4 % \| 0.036 | -54.9 % \| -27.9 % \| 1.570 | -3.9 % \| -5.5 % \| 0.509 | -1.3 % \| -1.1 % \| 0.163 |
| 12 | 0.1977 | -10.5 % \| -4.3 % \| 0.167 | -0.5 % \| +0.7 % \| 0.026 | -42.1 % \| -23.6 % \| 1.302 | +3.3 % \| -3.1 % \| 0.285 | -0.1 % \| -0.6 % \| 0.155 |
| 16 | 0.2898 | -8.8 % \| -3.2 % \| 0.129 | -0.3 % \| +0.3 % \| 0.017 | -34.8 % \| -18.0 % \| 1.071 | +3.0 % \| -2.2 % \| 0.192 | +0.1 % \| -0.7 % \| 0.146 |
| 20 | 0.3861 | -7.7 % \| -4.0 % \| 0.134 | -0.3 % \| +0.0 % \| 0.015 | -31.1 % \| -17.1 % \| 1.004 | +1.7 % \| -2.5 % \| 0.148 | +0.0 % \| -0.0 % \| 0.141 |
| 25 | 0.5019 | -6.4 % \| -3.8 % \| 0.122 | -0.2 % \| +0.1 % \| 0.013 | -26.7 % \| -17.6 % \| 0.885 | +0.8 % \| -2.0 % \| 0.103 | +0.0 % \| -0.0 % \| 0.121 |
| 30 | 0.6152 | -5.9 % \| -5.4 % \| 0.135 | -0.2 % \| -0.1 % \| 0.017 | -24.0 % \| -19.7 % \| 0.852 | -0.1 % \| -2.6 % \| 0.093 | -0.1 % \| -0.2 % \| 0.108 |

* At 0.3c the corrected run reproduces the full-c run: volume within 1 %
  from step 8 and 0.2 % at the end, mean Γ_HI within 0.7 % from step 5, and
  cell by cell to
  0.015 dex, ten times closer than two full-c runs with different ray
  orientations are to each other (0.11–0.15 dex). The correction rays add
  little noise of their own here.
* At 0.1c (two substeps per hydro step, K = 12 cells per substep) the volume
  is within 4 % from step 8 and 0.1 % at the end; the mean Γ_HI of the
  ionised cells stays 2–3 % low (uncorrected: 17–20 %), with 0.09 dex
  scatter cell by cell, the size of the run-to-run noise. At 0.2c (three
  substeps per hydro step) the same run ends with the volume −0.4 % and
  Γ_HI −0.2 % (uncorrected −9.1 % and −8.3 %). The 2–3 % at 0.1c does not
  depend on `rsla_nsample`, `rsla_extrap`, `rsla_debt`, `rsla_deposit` or
  `rsla_nside_merge` (all within 0.3 % of each other); I have not found its
  cause. The likely one is the coarse time step of this test, in which a
  correction ray crosses 12 cells, a third of the box, per substep.
* The flux limiter helps: without it (`rsla_limiter = 0`) Γ_HI at 0.1c is
  5 % low and the volume 1 % high.
* The correction rays' budget at the end of the corrected 0.1c run, in
  photons per mean-density cell summed over the box: cast 3420 net (4493 positive and
  1073 negative), absorbed
  3402, in flight 16, redshifted 1.4, removed 0.7, residual 1e-6; negative
  cell sums being carried 7.5.

Options on problem A at 0.1c (front radius error at steps 3, 5, 10, 15):
N_s = 2, p = 1 (default): −1.1, +0.8, +0.4, +0.2 %; N_s = 2, p = 0: −8.4,
−2.8, −0.9, −0.6 %; N_s = 1, p = 0: −3.5, −1.8, −0.8, −0.6 %; N_s = 1,
p = 1: +1.2, +1.5, +0.7, +0.4 %. Without extrapolation the front lags by a
fraction of an interval; with it there is a small overshoot.

**Cost** (problem B, wall time on the 4 cores of the development container,
indicative only):

| run | time | correction rays at the end |
|---|---|---|
| c | 290 s | |
| 0.3c | 63 s | |
| 0.3c + correction | 93 s | 324 000 (9.9 per cell) |
| 0.1c | 12 s | |
| 0.1c + correction | 29 s | 326 000 (10.0 per cell) |

The correction costs 0.5 (0.3c) to 1.5 (0.1c) times the uncorrected
reduced-c run, and the corrected 0.1c run is 10 times cheaper than full c.
Of the 17 s the correction adds at 0.1c, the deposit pass takes 7 s, the
attenuation pass 5 s and the merge 1.3 s. Each
correction ray crosses K cells twice per substep (deposit, attenuation), so
its cost per substep grows as c/ĉ while the number of substeps falls as ĉ/c.

### 5.1 The 256³ test (December 2026, klone)

**Setup.** The 20 Mpc/h speed-of-light set of `docs/production_run.md` §1
(256³, f_esc = 0.23, case B, abundance-matched sources from
`data/uv_lf/am_params_128_10mpc.txt`, ICs `make_ics.py --kind zeldovich
--seed 7`, the same ICs as October: σ_δ of the DM cells identical). The
October runs (`$RUNS/sol`) had been deleted (2026-11-21), so all reference
runs were redone with the current code (836adab): `rt_backend = serial`,
`legacy_rt = legacy_physics = 0`, `deterministic_parallel = 1`,
`redshift_per_distance = 1` (October: 0), `nray_max_factor = 16`, a constant
`c_reduced`, `ray_rotate = 3`, 192 threads on one `ckpt-g2` node. Only
`c_reduced` and `rsla_correction` differ between the runs. Fields (fHI,
gamma, gammaHI_avg, temp, rhog) at every `zdata1`; the hydro steps put them
at z = 6.82, 6.37, 5.99, 5.49 and 4.90. Run directories in
`/gscratch/astro/mcquinn/radhydro/runs/rsla256/`: `b20_c1`, `b20_c0.1`,
`b20_c0.1_rsla`, `b20_c0.2_rsla` (the 64³ thread check in `t64/`, the
restart reference in `b20_c0.1_rsla_ref`, the analysis in `ana/`, made by
`tools/analysis/rsla256_compare.py`).

**Checks.** `ctest -R "rsla|restart_smoke"` on klone: 36/36 passed. A 64³
problem with the correction gives byte-identical fields, stats and budget
lines with 8 and 192 threads (`compare.py --rtol 0 --atol-frac 0`). The
uncorrected 0.1c run reproduces the October run despite P11 and
`redshift_per_distance`: z(x_V = 0.5) 6.897 (October 6.892), z(x_V = 0.99)
5.722 (5.697), τ 0.05284 (0.05279). The full-c run gives 7.091 and 6.233
(October 7.10 and 6.26). The corrected 0.1c run, stopped after its step-28
checkpoint and resubmitted, printed `read_checkpoint: 59411195 correction
rays, 660 sampling intervals closed, substep 0 of the current one` and is
byte-identical to an uninterrupted run over steps 29–33 (every step file,
24 movie lines, 48 slabs, the ` RSLA` lines). The preemptible partition
interrupted all runs many times; after 2026-12-27 the remaining legs ran
with `restart_every = 1` instead of 4 (results unchanged, only the
checkpoint cadence).

![256³: correction rays against full c](figures/rsla256.png)

**Reionisation history** (table format of `docs/production_run.md` §1):

| run | z(x_V = 0.5) | z(x_V = 0.99) | τ_es |
|---|---|---|---|
| c | 7.091 | 6.233 | 0.05463 |
| 0.1c | 6.897 | 5.722 | 0.05284 |
| 0.1c + correction | 7.065 | 6.207 | 0.05440 |
| 0.2c + correction | 7.079 | 6.223 | 0.05455 |

Ionised volume relative to full c at x_V(c) = 0.05 / 0.1 / 0.25 / 0.5 /
0.75 / 0.89 / 0.97: 0.1c −5.9 / −7.8 / −11.8 / −15.7 / −19.0 / −19.1 /
−17.7 %; 0.1c + correction −2.6 / −2.7 / −2.2 / −2.7 / −2.2 / −2.0 / −1.2 %;
0.2c + correction −1.0 / −0.9 / −0.8 / −1.3 / −0.7 / −0.6 / −0.3 %. The
correction removes 85–98 % of the delay; overlap is 0.026 (0.1c) and 0.010
(0.2c) late in z instead of 0.51.

**Mean Γ_HI of the ionised cells** (`movie/frames.txt`, x_HII > 0.5, the
last RT substep), relative to full c:

| z | 7.1 | 6.9 | 6.7 | 6.5 | 6.3 | 6.1 | 5.9 | 5.7 | 5.5 | 5.3 | 5.1 | 4.95 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0.1c | −5 % | −11 % | −20 % | −38 % | −63 % | −82 % | −88 % | −89 % | −89 % | −88 % | −86 % | −85 % |
| 0.1c + correction | −3 % | −2 % | −8 % | −13 % | −16 % | −15 % | −10 % | −8 % | −4 % | +9 % | +21 % | +31 % |
| 0.2c + correction | −5 % | −3 % | −4 % | −8 % | −10 % | −9 % | −7 % | −7 % | −5 % | +6 % | +17 % | +24 % |

**Cell by cell** (Γ averaged over the hydro step, `gammaHI_avg`, over the
cells with x_HI < 0.01 in the full-c run, same hydro step): mean Γ_HI
relative to full c | rms of log10(Γ/Γ_c) | P_Γ/P_Γ(c) at k < 1, 1–3, 3–10,
> 10 h/Mpc | r(k < 1 h/Mpc):

| z (x_V(c)) | 0.1c | 0.1c + correction | 0.2c + correction |
|---|---|---|---|
| 7.40 (0.37) | −17 % \| 1.05 dex \| 1.3 1.4 1.5 1.5 \| 1.00 | −3.4 % \| 0.24 \| 1.0 1.1 1.1 1.1 \| 1.00 | −1.3 % \| 0.09 \| 1.0 1.0 1.0 1.0 \| 1.00 |
| 6.82 (0.65) | −26 % \| 1.35 \| 1.6 1.8 1.8 1.8 \| 0.99 | −4.8 % \| 0.26 \| 1.1 1.1 1.1 1.1 \| 1.00 | −2.9 % \| 0.11 \| 1.0 1.0 1.1 1.1 \| 1.00 |
| 6.37 (0.94) | −53 % \| 1.52 \| 4.5 4.3 4.3 4.3 \| 0.96 | −15 % \| 0.27 \| 1.2 1.3 1.4 1.4 \| 0.99 | −9.1 % \| 0.13 \| 1.1 1.2 1.2 1.2 \| 1.00 |
| 5.99 (1.00) | −85 % \| 1.11 \| 39 39 41 41 \| 0.93 | −14 % \| 0.067 \| 1.0 1.3 1.4 1.5 \| 0.60 | −8.7 % \| 0.053 \| 0.9 1.1 1.2 1.3 \| 0.94 |
| 5.49 (1.00) | −89 % \| 0.12 \| 86 70 77 77 \| 0.92 | −4.9 % \| 0.072 \| 6.4 1.3 1.3 2.0 \| −0.04 | −5.2 % \| 0.049 \| 0.9 1.0 1.3 2.0 \| 0.14 |
| 4.90 (1.00) | −85 % \| 0.067 \| 32 38 42 41 \| 0.93 | +30 % \| 0.089 \| 5.5 0.8 1.1 2.3 \| −0.13 | +24 % \| 0.066 \| 1.2 0.7 1.2 2.4 \| −0.10 |

(k < 1 h/Mpc holds only a handful of modes in a 20 Mpc/h box.)

**What this shows.**
* **Before and through overlap the correction works at 256³.** The
  ionised volume is within 3 % (0.1c) and 1.3 % (0.2c) throughout, against
  up to −19 % uncorrected; the reionisation redshifts are within 0.03 in z.
  The mean Γ_HI before x_V ≈ 0.7 is within 2–5 %.
* **Around overlap the corrected Γ_HI is 10–16 % low** (0.1c) and
  7–10 % low (0.2c), at x_V(c) between 0.75 and 1 (z = 6.7–5.7). The 32³
  problem B ended at x_V = 0.62 with Γ_HI 2.6 % low; at 256³ at the same
  x_V the deficit is 2–5 %, so the 2–3 % seen at 32³ is there, but it is not
  the largest error: the deficit grows to 15 % as the bubbles merge.
* **After overlap the corrected Γ_HI overshoots, by the same amount at
  0.1c and 0.2c**: it crosses full c at z ≈ 5.4 and is +21/+17 % at
  z = 5.1 and +30/+24 % at z = 4.9. The uncorrected 0.1c run is 85–89 % low
  over the same range. The correction is closer, but **not right after
  overlap.**
* **Noise.** Cell by cell the corrected runs scatter by 0.24–0.27 dex
  (0.1c) and 0.09–0.13 dex (0.2c) before overlap and by 0.05–0.09 dex
  after (uncorrected 0.1c: 1.0–1.5 dex before, 0.07–0.12 dex after, with
  the large mean offset). P_Γ is 2–2.4 times full c at k > 10 h/Mpc after
  overlap in both corrected runs, a white-noise floor from the correction
  rays, and at 0.1c 5–6 times full c at the largest scales with no
  correlation with the full-c field (r ≈ 0). No full-c run with other ray
  orientations was made, so the ray noise of the full-c run itself at
  256³ is not known; these numbers are against a single full-c run.
* **The budget closes** (residual/cast 1e-9 to 1e-10 throughout, nothing
  clipped), but after overlap it is dominated by cancellation:
  |cast|/cast = 100 (0.1c) and 205 (0.2c) at the end, 72 % (0.1c) and 79 %
  (0.2c) of the net cast is still in flight, and the carried negative cell
  sums (`debt`) grow from −1e6 at overlap to −8.1e6 (0.1c) and −1.86e7
  (0.2c) at z = 4.9, larger than all the correction photons ever absorbed
  (8.1e6 and 3.3e6; at 0.2c the cumulative absorption even falls after
  overlap). At 32³ the debt was 0.2 % of the absorption. A negative cell
  sum that is carried and never repaid is exposure the physics never sees,
  so a growing debt biases Γ_HI high; this is my leading candidate for the
  overshoot, not yet tested (for example with `rsla_debt = 0`, which drops
  the negative sums and would bias it further, or a run that applies the
  carried sums).
* The correction rays saturate the pool: 11.4 per cell at the end (cap
  12), 1.9e8 rays.

**Cost** (one 192-core node; compute time summed over the hydro steps,
so the work lost to preemptions is left out):

| run | compute time | RT time | peak RSS |
|---|---|---|---|
| c | 6.95 h | 6.80 h | 31.6 GB |
| 0.1c | 0.85 h | 0.70 h | 31.6 GB |
| 0.1c + correction | 3.06 h | 2.92 h | 75.3 GB |
| 0.2c + correction | 4.13 h | 3.97 h | 75.5 GB |

The corrected 0.1c run costs 3.6 times the uncorrected one and is 2.3
times cheaper than full c; at 0.2c 1.7 times cheaper. At the end of the
0.1c run the correction's own timers were deposit 2568 s, trace 1288 s,
merge 510 s, sample 9 s (of 10 503 s of RT); at 0.2c 898, 504, 376 and
6 s. Memory is 2.4 times the uncorrected run: about 6 GB of cell arrays,
16 GB of rays and a second copy during the merge.

**Not run:** 0.05c with the correction (the plan was to run it only if
the 0.1c and 0.2c runs looked right; after overlap they do not). No
parameter was tuned.

## 6. Limits, and what is not done

* **Prototype.** Tested at 32³ and at 256³ (§5.1: the history within 3 %,
  Γ_HI 10–16 % low around overlap and 20–30 % high by z = 4.9 at both
  0.1c and 0.2c). Earlier note on the noise after overlap in a cosmological
  run (the preprint finds that single-step sampling biases Γ_HI low there;
  my estimate before implementing was σ_D/σ_B ≈ 2 (1 − ĉ/c) √(λ/6Δx)
  N_s^(−3/2), with the prefactor uncertain).
* **Checkpoint:** done 2026-12-16 (§2, "Checkpoint and restart"). Not for
  `rt_backend = amrex`, where the correction is refused anyway.
* **`c_reduced_schedule` is not tested with the correction.** A change of ĉ
  is a source term in the derivation (§1) and the code samples
  (1 − ĉ/c) u_B with the ĉ of each substep, but no test changes ĉ during a
  run: use a constant `c_reduced` for a first production-size run.
* **The 2–3 % low Γ_HI at 0.1c in problem B** is not understood (§5).
* **The post-overlap overshoot at 256³** (§5.1) is not understood; the
  growing carried deficit (`debt`) is the leading candidate.
* **Serial/threaded ray tracing only**: refused with `rt_backend = amrex`
  (so no MPI and no refined levels), `rt_method = m1 | otvet`,
  `plane_parallel = 1` and `legacy_rt = 1`.
* The time resolution is the substep of the reduced-c run. A change of the
  field faster than N_s substeps is corrected late (problem A, first steps).
* Run with `redshift_per_distance = 1` (§1).
* `recomb_rad = 1` runs (problem A: same front), not otherwise tested.
* Memory and the two serial passes of the merge (a prefix sum over the
  cells, the concatenation offsets) are not optimised; the merge needs a
  second copy of the rays.
* The preprint's block casting is not implemented.
