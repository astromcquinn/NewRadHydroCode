# Production reionization run: reduced speed of light, ray pool, restart, cost

This covers the work that prepares the production run (box 10 Mpc/h,
Ngas = Ndm = N, c_reduced = 0.01, nray_max_factor = 16, z ≈ 15 → 5.5, 4
threads): the reduced speed of light, the OpenMP parallelisation
(`docs/parallel.md`), the ray-pool guard, the F1 fix, restarts, movie
frames, and the measured cost that sizes the run. Every change keeps the
legacy validation: with the defaults all Fortran-vs-C++ references are
bit-identical, for any thread count.

New parameters of `apps/radhydro` (params.txt / `--set`), all defaulting to
the original behaviour:

| key | default | meaning |
|---|---|---|
| `c_reduced` | 1 | reduced speed of light ĉ = c_reduced·c (section 1); also `rt_driver` and both Fortran harnesses |
| `deterministic_parallel` | 0 | 1: parallel ray tracing, thread-count independent (`docs/parallel.md`); needs `legacy_rt = 0` |
| `threads` | 0 | OpenMP threads (0: `OMP_NUM_THREADS` / all cores) |
| `rt_substep_carry` | 0 | 1: carry the rounding of `nstep_rt` to the next hydro step, so the total RT substeps equal the light travel at ĉ exactly (`legacy_rt = 0` only); exact only while every hydro step holds at least one substep of light (`docs/rt_substep_carry.md`) |
| `rt_carry_debt_max` | 0 (off) | D ≥ 0.5: the carry's debt is at most D substeps, so steps that had to take one substep for less light are not repaid later by slow light (`docs/rt_substep_carry.md` §5; needs `rt_substep_carry`); also `rt_driver`. The production setting is 1.5, written by `make_production.py` (`--rt-carry-debt-max`; user decision, 2026-12-29) |
| `rt_light_diag` | 0 | 1: the light travel of every hydro step with RT (requested and effective ĉ, cumulative distances, the carry) as `# rt_light_step` lines in `timing.txt`; output only. The summary line `# rt_light …` is always written (`docs/rt_substep_carry.md` §4); also `rt_driver` (stdout) |
| `ray_rotate`, `ray_rotate_seed` | 0, 0 | rotate the HEALPix frame of emitted rays against the grid-aligned deficit B16: 1 fixed, 2 every RT substep, 3 every substep and source (the production setting, written by `make_production.py`; `docs/port_notes.md` B16); also `rt_driver` |
| `redshift_per_distance` | 0 | 1: redshift the radiation (rays and moment RT) per distance travelled instead of per time, fscale^s with s ≈ ĉ/c (section 1, "Redshifting per time or per distance"); only acts with `c_reduced < 1`; independent of `legacy_physics`; also `rt_driver` |
| `cool_suppress_overdensity` | 200 | the gas overdensity above which cooling and SN heating are suppressed (the original's 200); 0 = off, dense gas cools (Stage F, `docs/stage_f.md` §2; `--cool-suppress-overdensity`); also `rt_driver` |
| `pm_refine` | 1 | PM mesh of `pm_refine`·N cells per dimension (gas spread onto it, forces averaged back), for Ndm up to `pm_refine`·N particles; threaded FFTW (`docs/pm_refine.md`); also `pm_driver` and the hydro-suite driver; `make_production.py --pm-refine 2` |
| `fof_dt_myr` | 0 | run the on-the-fly FoF only when ≥ this many Myr have passed since the last one; in between reuse its halos (drifted, sources re-assigned at the current z); 0: every hydro step (`docs/pm_refine.md` §5); `make_production.py --fof-dt-myr` |
| `ra_max` | the original 0.1 | max expansion per hydro step, da/a ≤ ra_max/(1−ra_max) (`legacy_rt = 0` only) |
| `movie_dz`, `movie_z0`, `movie_fields` | 0, first zdata1, `fHI,temp` | movie frames every `movie_dz` in redshift, written from inside the RT substeps (section 4) |
| `movie_slab`, `movie_slab_axes` | 0, `xyz` | t > 0: write only the slabs of t cells through the box centre normal to each axis listed, instead of the full cube (`docs/movies.md`, "Slab frames"); 0: the full cube |
| `restart_every`, `restart_keep_latest` | 0, 1 | complete checkpoint every n hydro steps (section 4); `--restart <file>` resumes; `make_production.py` writes 10 (user decision 2026-10-18) |
| `restart_keep` | 0 | n > 0: numbered checkpoints `checkpoint_NNNN.bin`, of which only the newest n are kept (deleted after each successful write; `reion_production.slurm` resumes from the newest); 0: as `restart_keep_latest` |
| `omegam`, `omegab`, `hubble0`, `sigma8`, `ns` | the original's 0.27, 0.045, 0.70, 0.80, 0.96 (real(4)) | the runtime cosmology (section 10); rounded to real(4), so the original's values written explicitly are the default; checked against the ICs' `ics_info.txt`; also `rt_driver`, `hydro_driver`, `pm_driver`, `make_ics.py`, `make_production.py`, `find_halos`/`am_fit`/`hmf_table --cosmo` |
| `z_init` | 300 (`radhydro`, `pm_driver`), 10 (`rt_driver`, `hydro_driver`) | starting redshift; must match the ICs' `ics_info.txt` (section 10; `ics_check = 0` skips the check); `make_production.py` writes 100 |
| `T_min`, `z_floor` | 0 (off), unset | the preheating floor: at z < `z_floor` the RT cell physics keeps every cell at ≥ `T_min` K, and the hydro floor and the PM clamp are raised to it (section 10, `docs/thermal_history.md` §5); `T_min > 0` needs `z_floor`; also `rt_driver`; `make_production.py --T-min [--z-floor, default 15]` |
| `fields`, `data_files` | all 16, `all` | the `step_NNNN` field files (comma list; `gammaHI` writes only the HI photoionization rate, 1 float per cell, never part of the default list; `gammaHI_avg` the same rate averaged over the hydro step's RT substeps: the serial RT, and the moment RT on `rt_backend = amrex`, `docs/igm_diagnostics.md`) and the snapshot files: `all`, `norays`, `nodm` (`norays` without `DM/xv_dm`: the particles only in the checkpoints; the `make_production.py` default, user decision 2026-10-18), `dm`, or `gas` (only `Gas/u_gas`, enough for `igm_stats.py` without the source-start mean free path) |

`tools/production/make_production.py OUTDIR --N 128` writes the ICs and the
params.txt of the production configuration. **Its recombination case is
B, on the spot, the original** (user decision 2026-10-12: the Stage E MPI
work runs the production configuration on `rt_backend = amrex`, which does
not implement `recomb_rad` yet, and should not wait for it). From
2026-10-11 to 2026-10-12 the default was case A with the recombination
radiation transported (`recomb_case = A`, `recomb_rad = 1`,
`recomb_rad_block = 4`, `recomb_rad_cell_onspot = 1`;
`docs/recomb_radiation.md`, the 40 Mpc/h 512³ RT-method runs of
`docs/rt_methods_512.md`); `--recomb-case A --recomb-rad 1` gives it back.
`recomb_rad` runs only on the serial RT (`rt_backend = serial`).

## 1. Reduced speed of light

### What c_reduced does

`calc_timestep` sets the number of RT substeps per hydro step from the
comoving light travel distance in RT cells,

    nstep_rt = nint(dl_c/dl_rt * cscale),   dl_c = 2c/(H0 √Ωm) (√(a+da) − √a),

and the RT moves every ray by exactly one RT cell per substep
(`ray_cast_3`, ≤ 1 cell of segments). The original hard-wires
`cscale = 1`, so rays travel at c. With `cscale = c_reduced` there are
c_reduced times fewer substeps per hydro step, each `dtsec_rt = dt/nstep_rt`
long, and rays still move one cell per substep: they travel at
ĉ = c_reduced·c. This is the only place where c_reduced enters, in the C++
(`cosmology.cpp`) and in both Fortran harnesses (RT harness PATCHES.md 12,
full harness PATCHES.md section 4).

**nstep_rt ≥ 1.** If the light travel of a hydro step at ĉ is under half
an RT cell, `nint` gives 0 (and `dt_rt = dt/0`). Both codes then use one
substep and print a warning; rays then move one cell per hydro step, faster
than ĉ. Never reached with c_reduced = 1, and not in the production
configuration (below). The CTest `full_vs_fortran_live_smoke_legacy_rt0_c0.0001`
runs the guard in both codes (nstep_rt = 0 in all 15 steps) and they agree
bit for bit.

**Photons dropped in the cells, and the iteration cap (2026-12-29).** A
frequency group with less than `ngam_min` = 10⁻⁶ photons (per ⟨n_H⟩ and RT
cell) deposited in a cell is cleared there, as in the original: these
photons ionise nothing, travel no further, and count as absorbed. Every run
now sums them, and counts the cells whose `photon_conserve` iteration
stopped at its cap of 1000 before the photon limit held:

    # rt_loss substeps 120 capped_cells 0 dropped_per_H 2.54e-07 absorbed_per_H 7.81e-03 dropped_over_absorbed 3.26e-05

- where: the end of `timing.txt` (`radhydro`), stdout (`rt_driver`), and a
  warning on stderr when `capped_cells` > 0;
- units: photons and photoionisations per H atom of the box;
- since the start of the process: a restart begins again at zero;
- not included: rays deleted because all their groups together are below
  `ngam_min` (or at the HEALPix cap), and the moment methods' photons lost in
  the redshift (`ray.log`, "lost");
- diagnostics only: no output field and no key of `stats.txt` changes.

**With `rt_substep_carry = 1`** the same rule applies (`nstep_rt =
max(nint(light + carry), 1)`), and the carry then holds the excess as a
debt. Since 2026-12-27 the run warns when this happens (at the 1st, 10th,
100th, … such step), every run writes the requested against the actual
light travel to `timing.txt`, and `rt_carry_debt_max` limits the debt
(1.5 substeps in the files `make_production.py` writes).
Where it happens (step caps below a light crossing, steps landing on
outputs, `rt_cells_per_substep` > 1; not in the uniform cosmological
production runs, where a hydro step holds 10–650 substeps of light), what
it does to an I-front, and the options: `docs/rt_substep_carry.md`.

### What changes and what does not (photon conservation)

The standard reduced-speed-of-light approximation (RSLA; Gnedin & Abel
2001) keeps the source emission rate and the photoionisation rate in the
optically thin limit, and lets the photon density scale as 1/ĉ. Checked
for every place that involves c or the substep length:

| quantity | where | with c_reduced |
|---|---|---|
| photons emitted per substep | `ray_source`, `photo_source`: L·`dtsec_rt` | ∝ dtsec_rt ∝ 1/ĉ: the emission **rate** per unit time is unchanged; photons per hydro step are identical (the `ifront_rsla` test checks the total to 1e-6) |
| photons in flight, radiation energy density | rays and the cells they cross | a ray travels 1 cell per substep, so photons emitted during a time t fill a sphere of radius ĉt: n_γ ∝ L/(4πr²ĉ) ∝ 1/ĉ, as in the RSLA |
| photoionisation rate Γ | `radiative_physics`: Γ = n_γ,cell σ (len_rt/dtsec_rt) | the photons crossing a cell in one substep ∝ F·A·dtsec_rt, divided by dtsec_rt: Γ = Fσ, **independent of ĉ** in the optically thin limit |
| ionisations per substep, photon limiter | `photo_cell` (`num1`, `nrad`) | both ∝ dtsec_rt: consistent, photons are conserved per substep |
| heating, cooling, chemistry | `photo_cell` with `dtsec_rt` | physical time steps; unchanged rates |
| Thomson optical depth `dtau` | σ_T n_e c dtsec_rt | uses the **true c** and the physical time (it is the CMB τ_es integral, not a ray quantity): unchanged |
| cosmological redshifting of rays | `ray_redshifting` (and `moment_redshift`): factor (a − da)/a per hydro step | depends on the expansion during the hydro step, i.e. on time: unchanged, so per distance travelled the radiation is redshifted c/ĉ times too much; `redshift_per_distance = 1` redshifts per distance instead (below) |
| ray removal | `ngam_min`, `fgam_min` per substep, `nside_max` (path length ≈ 4000–8000 cells) | per-substep fractions and a path length: unchanged; a ray reaches nside_max after a longer time |
| I-front speed | — | limited to ≤ ĉ (below) |

So photons are conserved per substep, the emission rate is physical, Γ is
correct where the medium is optically thin, and the photon density and
energy in rays scale as 1/ĉ: the RSLA. Known RSLA limitations apply: fronts
cannot move faster than ĉ, and after overlap, where the mean free path is
long, the photon field responds to changes with the light-crossing time at
ĉ (Gnedin 2016; Deparis et al. 2019 and Ocvirk et al. 2019 argue for
ĉ ≳ 0.1–0.2c for the timing of reionization).

### Redshifting per time or per distance (`redshift_per_distance`)

A photon's frequency falls as ν ∝ 1/a while it is in flight:
d ln ν = −H dt. For a real photon dt = a dχ/c, so equivalently
d ln ν = −(aH/c) dχ: the redshift is fixed by the comoving distance χ it
has travelled. Both forms agree only when the photon moves at c.

The code redshifts every ray and every moment-RT cell once per hydro step,
in `post_rt`, by fscale = (a − da)/a: **per unit time**. With
c_reduced < 1 a photon covers only ĉ·dt per hydro step, so by the time it
reaches a given distance from its source it has been redshifted c/ĉ times
more than a real photon at that distance. The photons that set Γ_HI after
overlap travel about a mean free path before they are absorbed, so what
matters is the redshift accumulated over that distance. Example: the
15.7 eV group drops below 13.6 eV (Δ ln ν = 0.144) after
0.144·c/H ≈ 70 proper Mpc at z ≈ 5.5. Redshifted per time at ĉ = 0.1c,
this happens after only ≈ 6–7 pMpc, comparable to λ_mfp after overlap; at
the production ĉ = 0.01c it happens after ≈ 0.7 pMpc. Photons are lost
below 13.6 eV, and the rest of the spectrum is softened, so Γ_HI comes out
low for a given emissivity.

`redshift_per_distance = 1` (default 0, the original) redshifts **per
distance travelled** instead:

    fscale_eff = fscale^s,   s = min(nstep_rt·dl_rt / dl_c, 1),

where nstep_rt·dl_rt is the distance the radiation actually moved in the
hydro step (one RT cell per substep, for rays and for the M1/OTVET
transport alike) and dl_c = 2c/(H0 √Ωm)(√(a+da) − √a) the light distance of
the step, both exactly as in `calc_timestep`. Since ln fscale_eff =
s·ln fscale, the redshift per distance travelled is the physical one. In
detail:

* s uses the clock's actual `nstep_rt`: after `nint`, the
  `rt_substep_carry` remainder and the `nstep_rt ≥ 1` guard. So s ≈ ĉ/c but
  not exactly. With `rt_substep_carry = 1` s fluctuates from step to step
  and its distance-weighted mean is ĉ/c exactly, as the substep total is.
* s ≤ 1: a step whose substeps cover more than the light distance (rounding
  up, or the guard) keeps the original per-time factor.
* With c_reduced ≥ 1 the flag does nothing: the radiation moves at c on
  average, so per time already is per distance, and s would differ from 1
  only through the `nint` rounding (by ≤ 0.5/nstep_rt), which the cap would
  turn into a bias.
* dl_c and s are recomputed in `post_rt` from the clock
  (`rt_path_fraction`, `redshift_fscale` in `cosmology.hpp`); nothing is
  stored. The checkpoint format is unchanged, and the flag can be changed
  at a restart, like `c_reduced`.
* It is independent of `legacy_physics`: tying it to `legacy_physics = 0`
  would silently change the running production runs. It is recorded in the
  `rt_driver` log (`z_per_dist`), the `radhydro` summary line (when set)
  and the `ray_dump` json; `make_production.py --redshift-per-distance 1`
  (its default since 2026-10-11, user decision; the code default stays 0)
  writes it.
* Not changed: the emission, Γ in the optically thin limit and everything
  else in the table above. The radiation's redshift **per unit time** is
  now ĉ/c times the physical one; that matters only for photons that stream
  for a sizeable fraction of a Hubble time without being absorbed, which
  the RSLA does not describe correctly anyway (they travel ĉ/c times too
  short a distance).

Tests: `redshift_distance` (unit: s against the `calc_timestep` geometry,
the carry total, the cap, and for one ray and one M1 cell the energy
scaled by exactly fscale^s with the flag and fscale without, photon number
conserved, bit-identical with c_reduced = 1) and `redshift_distance_smoke`
(`rt_driver` with rays and m1: the flag changes the c_reduced = 0.1 results
and is byte-identical at c_reduced = 1). With the default the code path is
the original, so every reference stays bit-identical.

### Validation

* **Fortran vs C++** for c_reduced = 0.1: all five RT problems, legacy
  (`legacy_rt = legacy_physics = 1`) and fixed, bit-identical (stored
  reference `reference/harness/outputs_c0.1_fixed`, CTests `ref_c01_*`);
  c_reduced = 0.0005 (the guard), bit-identical; full loop: smoke with
  c_reduced = 0.1 in both source modes and flag sets, and 1e-4, live
  CTests `full_vs_fortran_live_smoke_*_c*`; also the `-O0 -fcheck=all`
  Fortran builds (clean).
* **I-front test** (`tests/ifront_rsla_check.py`, CTest `ifront_rsla`;
  figure `docs/figures/ifront_rsla.png`): uniform gas at the mean density,
  z = 10, N = 32, one source of 8e28 (code units), 15 hydro steps of
  da = 2e-4, c_reduced = 1 and 0.1, `legacy_rt = legacy_physics = 0`.
  The finite-c front (Shapiro et al. 2006, AJ 131, 1314) is the
  infinite-c front at the retarded time,

      R(t) = R_∞(t − R(t)/ĉ),

  which without recombinations is exactly their R³/3 + (Q/ĉ)R = Qt
  (R → ĉt early, R → R_∞ late). R_∞ is taken from the c = 1 run (itself
  corrected the same way), ĉ = one cell per substep (0.083c here: nstep_rt
  is rounded, 2 instead of 2.4 per step), so there is no free parameter.

  ![I-front](figures/ifront_rsla.png)

  | step | t [Myr] | ĉt [cells] | R (c = 1) | R (c = 0.1) | R_∞(t − R/ĉ) | error |
  |---|---|---|---|---|---|---|
  | 1 | 1.6 | 2.0 | 3.46 | 1.76 | 1.77 | −0.9% |
  | 2 | 3.2 | 4.0 | 4.42 | 3.20 | 2.95 | +8.5% |
  | 3 | 4.9 | 6.0 | 5.08 | 3.95 | 3.77 | +4.8% |
  | 5 | 8.1 | 10.0 | 6.05 | 5.12 | 4.92 | +4.0% |
  | 10 | 16.3 | 19.9 | 7.66 | 6.95 | 6.75 | +2.9% |
  | 15 | 24.4 | 29.8 | 8.78 | 8.15 | 7.99 | +2.0% |

  The front at ĉ = 0.083c is causal (R ≤ ĉt + 1.5 cells, checked for both
  runs), starts on the light cone (R = 1.76 vs ĉt = 2 after two
  substeps), lags the c = 1 front by 49% after one step, 22% after three
  and 7% after fifteen, and follows the retarded-time solution to 2–5%
  (rms 3.8%, pass criteria 12% per step and 6% rms). The small systematic
  excess (front 0.1–0.2 cells ahead) is the cast's one-cell look-ahead: a
  ray deposits its photons over the cell ahead of it before it advances.
  Emitted photons are identical in the two runs.

### The production configuration: light per hydro step

Box 10 Mpc/h, z = 15 → 5.5, ĉ = 0.01c. The light travel per hydro step
does not depend on N in Mpc/h; in RT cells it scales with N:

| N | RT cell [kpc/h] | hydro steps 15 → 5.5 (ra_max) | light per hydro step at 0.01c | RT substeps per hydro step | RT substeps 15 → 5.5 |
|---|---|---|---|---|---|
| 64 | 156 | 9 | 1.6–2.4 Mpc/h | 10–15 | ≈ 105 |
| 128 | 78 | 9 | 1.6–2.4 Mpc/h | 20–30 | ≈ 210 |
| 192 | 52 | 9 | 1.6–2.4 Mpc/h | 30–46 | ≈ 315 |

So the hydro step does not "dominate the light travel" in the sense that
`nstep_rt` would round to 0 or 1: light still crosses 10–46 cells per hydro
step and the guard is never needed. Rays move one cell per substep as
always. Two consequences matter, though:

* **Rounding.** `nint` of 10–15 changes ĉ by up to ±5% from step to step
  at N = 64 (less at larger N). `rt_substep_carry = 1` carries the
  remainder, so the total number of substeps (the light horizon) is exact;
  the production params use it.
* **Light horizon.** At 0.01c light travels ≈ 16 comoving Mpc/h between
  z = 15 and 5.5, 1.6 box lengths; one hydro step moves it 16–24% of the
  box. A source that forms at z = 8 lights up only ≈ 6 Mpc/h by z = 5.5.
  Reionization will be delayed and the post-overlap photon field
  underestimated (see above); the user accepted this.

**ra_max / outputs.** With the original ra_max (da/a = 1/9) there are only
**9 hydro steps** from z = 15 to 5.5 (and ≈ 17 from z = 100 to 15; the
Courant and PM limits did not bind in the N = 64 and 128 runs). A movie
needs far more frames: `movie_dz` writes x_HI and T at any redshift
spacing from inside the RT substeps (one substep = 1/10–1/46 of a hydro
step), independently of the hydro step, so ra_max does not need to change
for the movie. The gas dynamics response to photoheating, however, is
updated only 9 times; if the hydrodynamics of the ionised gas matters, set
`ra_max = 0.02–0.05` (da/a = 2–5%, 20–50 hydro steps; legacy_rt = 0
only): the hydro is cheap (section 5), and with `rt_substep_carry` the
RT substep total is unchanged.

### By ionisation state (`c_reduced_schedule`)

*User decision, 2026-10-17, revised 2026-10-18: the production default.* The light speed is
chosen per hydro step from the box's volume-weighted ionised fraction x:

```
c_reduced_schedule = 0.1 0.25 0.2 0.5 0.3 0.75 0.5
```

means ĉ = 0.1c for x < 0.25, 0.2c for 0.25 ≤ x < 0.5, 0.3c for 0.5 ≤ x < 0.75
and 0.5c for x ≥ 0.75 (until 2026-10-18: 0.1c / 0.2c from 0.3 / 0.4c from 0.8).
The general form is `c0 x1 c1 x2 c2 ...` (spaces or commas, thresholds
increasing in (0, 1]). x is the x_HII,V of the end of the previous hydro
step (the `xHII_V` of its `stats.txt`, the same sum). Before the RT has
written its grid (fHI is still all zero) x counts as 0, so c0 holds until
the first RT step. ĉ therefore changes only at hydro-step boundaries, the
same as a restart with a new `c_reduced`; the rule has no state of its own,
so a restart from a checkpoint reproduces the run byte for byte (test
`restart_smoke_c_schedule`). It overrides `c_reduced`. Each change is
printed (`c_reduced_schedule: c_reduced = …`, also with `--quiet`), and
`stats.txt` carries the step's `c_reduced` while a schedule is set. The
default (no schedule) is the original; a one-speed schedule `C x C` is
`c_reduced = C` byte for byte apart from that line (test `c_schedule`).

**Continuous in x (`c_reduced_schedule_interp = 1`, 2026-10-21; default
0, the steps above).** Each step switch empties the photon reservoir
n_γ ≈ ṅ λ_mfp/ĉ at once: Γ_HI jumps by ĉ_new/ĉ_old (2×, 1.5×, 1.67× for the
production schedule, in the rays and the moment methods alike) and relaxes
over λ/ĉ, a few hydro steps (`docs/rt_suite_512.md`). With the flag ĉ is
piecewise linear in x through the midpoints of the plateaus, (x_k +
x_{k+1})/2 with x_0 = 0 and x_{n+1} = 1, at the value c_k, and constant
below the first and above the last midpoint; for the production schedule
the knots are (0.125, 0.1c), (0.375, 0.2c), (0.625, 0.3c), (0.875, 0.5c),
so ĉ rises by ≈ 0.01c per hydro step around x = 0.5 and the mean of the
step schedule is kept. Still stateless (x of the previous step), so
restarts are exact; each change is printed and `stats.txt` carries the
step's `c_reduced`. `make_production.py --c-schedule-interp 1`. Test:
`c_schedule` (the rule against the previous step's `xHII_V`).

**Across MPI ranks (fixed 2026-12-27).** Only rank 0 sums x (over its
host grid, or over the level's planes streamed to it with `amrex_state = 1`),
and every rank then takes rank 0's value (`update_sched_x` in
`apps/radhydro.cpp`: one broadcast per hydro step, also at the start and
after a restart). Until this fix the broadcast was made only with
`amrex_state = 1`. With the host grids on every rank (`amrex_state = 0`, any
of `rt_backend`, `hydro_backend`, `pm_backend = amrex`) on more than one
rank, the other ranks kept x = 0 and so c0 for the whole run. From the
first switch they held another ĉ than rank 0 and so another `nstep_rt`
(`calc_timestep`), and with `rt_substeps_max` another dt. In the smoke
problem on 2 ranks with `0.3 0.005 0.6 0.01 1` rank 0 took 296 substeps at
step 14 and rank 1 took 148: rank 1 was in the collective calls of the RT's
`post` while rank 0 was still in a substep's, and the run hung there. With
the serial RT on every rank and only the hydro on the level
(`hydro_backend = amrex`) there is no collective call of the RT to hang in:
the same problem on 2 ranks ran to the end with other fields than the
1-rank run (x_HII,V = 0.020542 against 0.020555 at step 15).
`docs/STATUS.md` records such a drift of 1.8 % in x_HII,V after four steps
of a 256³ moment run on several ranks. Not affected: runs on one rank, runs
with `amrex_state = 1`, runs with a constant `c_reduced` or a one-speed
schedule, and any run before its first switch. No flag: a run on several
ranks now equals the run on one rank, which is unchanged. Tests:
`amrex_c_schedule_ranks_state{0,1}_interp{0,1}` (1, 2 and 3 ranks
byte-identical), `amrex_c_schedule_restart_ranks_state{0,1}` (a restart
on 3 ranks from the 1-rank run's checkpoint) and
`amrex_hydro_c_schedule_ranks` (the serial RT with the hydro backend, 1 and
2 ranks).

`RADRAY_RANK_CHECK=1` in the environment (a debug check, off by default)
compares the step over the ranks after every `calc_timestep`: `istep`, the
schedule's x, `c_reduced`, `nstep_rt`, `dt_sim`, `da_sim` and the scale
factor. A disagreement ends the run with an error that gives the rank's
values and their range over the ranks, instead of a hang or a silent
drift. It costs fourteen scalar reductions per hydro step. The tests above
with the RT backend set it.

`make_production.py` writes this schedule by default (`--c-schedule`;
`--c-schedule none --c-reduced C`, or `--c-reduced C` alone, for a constant
speed). `calibrate_fesc.py` and the stored-tolerance AMReX test keep their
constant speeds.

**Why.** The 20 Mpc/h, 256³ speed-of-light runs (`$RUNS/sol/b20_c*`, f_esc =
0.23, case B; histories only) show that ĉ hardly matters before overlap but
sets the end of reionization:

| ĉ/c | 0.05 | 0.1 | 0.2 | 0.3 | 0.5 | 1 |
|---|---|---|---|---|---|---|
| z(x_V = 0.5) | 6.69 | 6.89 | 7.00 | 7.04 | 7.08 | 7.10 |
| z(x_V = 0.99) | 5.31 | 5.70 | 5.96 | 6.06 | 6.16 | 6.26 |

After overlap Γ_HI relaxes to its equilibrium in about λ_mfp/ĉ (≈ 160 Myr
at λ = 10 pMpc and 0.2c, twice that at 0.1c), comparable to the 120 Myr
from z = 5.5 to 5, where the Lyα forest is compared. The schedule spends
the cheap 0.1c where it costs nothing in accuracy (x < 0.25), and the most
light where the fronts sweep the voids and the background builds up.

## 2. Ray pool (F3) and ray memory

The ray pool could overflow (F3): merging is triggered by thresholds on the
photon content, not by the pool size. With `legacy_rt = 0` there is now a
guard (C++ and both Fortran harnesses, RT harness PATCHES.md 13): from the
live count, the number of source cells and a histogram of the rays that may
split this substep, the split threshold is raised (only) if the worst case
— every candidate splits into 4 and every source cell emits 192 rays —
could take the live count above 0.9·Nray_max (the remaining tenth covers
the Fortran-style free buffer, ≤ Nray_max/16); the candidates that may
still split then fit in a third of the remaining budget. If even the
sources do not fit, splitting stops and all but fresh source rays merge.
It is an integer computation on the histogram, deterministic, and inactive
in every stored reference (all `legacy_rt = 0` references, including the
nightly N = 32 ones, are unchanged). The full harness's legacy problem with
nray_max_factor = 1 (which overflowed before) now runs, with the guard
active in 508 of 1669 substeps, and Fortran and C++ agree bit for bit
(nightly CTest `full_vs_fortran_live_legacy_poolguard`). With
`legacy_rt = 1` the original behaviour (error on overflow) is kept.
(A first version capped at 3/4·Nray_max with a quarter of the budget; it
acted in the N = 32, factor-4 nightly references during split bursts that
did not threaten the pool, so it was relaxed to the worst case above.)

`Ray` is now 88 B (int32 links), see `docs/parallel.md` §4.

## 3. F1, restart, nightly tests

* **F1** (write_data_1/2 with one thread wrote only xv_dm): fixed in the
  C++ and in the full harness (`-DHARNESS_FULL_F1`). Both write DM/xv_dm,
  Gas/{u,v,w}_gas and, at data 1, RT/rt_grid and Ray/{ray, ray_index,
  htoc_ray} in the original formats; the live tests compare them (Gas, RT
  byte for byte; Ray as a prefix: the C++ stops at the ray high-water
  mark, the original writes all Nray_max slots). D3D/zreion is not
  written by the C++ (calc_gas_3 is not ported). Only restart files are
  affected.
* **Restart.** The original's data-1 files cannot restart the run
  bit-identically (no free lists, stale thresholds, RT statistics, clock).
  `restart_every = n` writes a complete binary checkpoint
  (`include/radray/checkpoint.hpp`: clock, all RT grid fields and chains,
  gas, grid velocity, rays up to the high-water mark with the pool, the
  thresholds, the RT statistics, particles, output schedule, movie state)
  to `<out>/restart/checkpoint.bin` (or one per step with
  `restart_keep_latest = 0`); `radhydro <problem> <out> --restart
  <checkpoint>` resumes, appending to the logs. CTests `restart_smoke_legacy`
  (restart at step 13 inside the RT phase) and `restart_smoke_det_movie`
  (deterministic_parallel and movie frames): every file written after the
  restart is byte-identical to the uninterrupted run.
* **Nightly tests.** The four ~5-minute `full_ref_{legacy,onthefly}_rt{1,0}`
  and the new `full_vs_fortran_live_legacy_poolguard` carry the label
  `nightly` and are disabled by default. To run them:

      cmake -DRADRAY_NIGHTLY_TESTS=ON build
      ctest --test-dir build -L nightly

### Publication of a checkpoint (2026-12-27)

A checkpoint is the file `checkpoint.bin` (or `checkpoint_NNNN.bin`) and,
in a run with refined levels (`amrex_max_level > 0`), the directory
`<file>.amr` with the levels' gas, the push-down reference and the RT
levels' data (`docs/stage_f.md`). Until 2026-12-27 the file was renamed
into place first and the directory written after it, in place. A job that
ended in between (time limit, node failure, full disk) left the new file
with the previous step's directory, or, for a numbered checkpoint, with no
directory or half of one. Both restarted without a message and gave a
different run: on the two-level test problem a step-13 file with the
step-12 directory, and a step-13 file without a directory (which restarts
with level 0 only), each ran to the end with exit code 0 and fields that
differ from the uninterrupted run from the first step on.

Now (`include/radray/checkpoint.hpp`, "Publication"):

1. the file is written as `<file>.tmp`, flushed, closed and synced to disk
   (`fsync`); a failure at any of these aborts the run, as a failed write
   did before (the flush of the last buffer and the close were not checked);
2. the levels are written into a fresh directory `<file>.amr.tmp`; every
   rank syncs the files in it; rank 0 then writes `<file>.amr.tmp/Commit`,
   which holds the identity of `<file>.tmp` (its size and a hash of its
   first and last 64 KiB: the header with the clock, and the counters) and
   the size of every file in the directory;
3. `<file>.tmp` is renamed to `<file>`. This one rename replaces the
   previous checkpoint by the new one;
4. the previous `<file>.amr` is removed and `<file>.amr.tmp` renamed to it.

A run that ends before step 3 leaves the previous checkpoint untouched,
file and directory. One that ends after it leaves the new file with its
levels in `<file>.amr.tmp`: a restart reads them from there, and the next
checkpoint write of the same name first completes step 4.

At a restart the levels directory is the one whose `Commit` names the
checkpoint file, and every file the record lists must be there with its
size. A `<file>.amr` whose record names another file, with no directory of
this file, stops the restart ("belongs to another checkpoint file"), as
does a directory with a missing or shortened file ("is incomplete"; e.g.
after a scratch purge). A `<file>.amr` without a `Commit` was written
before this change: it is read as before, with a note in the log that its
pairing cannot be verified (so an old pair left by an interrupted write is
still not detected). A checkpoint file without any levels directory still
restarts with level 0 only: that is how a refined run is started from an
unrefined checkpoint, and the new write order no longer produces this state
by itself.

The checkpoint file's format and version numbers are unchanged, and it is
byte for byte what it was. Costs: the `Commit` file (a few hundred bytes);
during a write the new levels directory exists next to the old one (the
file itself already needed twice its size); the `fsync` of the file and of
the levels, which makes the write wait until the data are on disk instead
of in the page cache (not measured on klone; on Lustre and GPFS this is
where a quota or a full disk is reported).

`restart_keep` takes `checkpoint_<step>.bin` with the digits `%04d` gives
(four, five from step 10000) and sorts by the number. Before, only names of
19 characters counted and were sorted as text: from step 10000 on nothing
was removed any more, `checkpoint_abcd.bin` counted as a checkpoint, and an
empty directory of such a name was deleted. With a checkpoint it now also
removes what an interrupted write of that step left (`.tmp`, `.amr.tmp`).
`tools/hyak/reion_production.slurm` picks the newest numbered checkpoint
with `sort -V` (`sort` put `checkpoint_10000.bin` before `checkpoint_9999.bin`).

Tests: `checkpoint_files` (the names, the cleanup, every state of the
publication and the refusals, on stand-in files), `checkpoint_keep_10000`
and `amrex_checkpoint_keep_10000` (a run continued through steps 9998 to
10001 with `restart_keep = 2`), `checkpoint_crash` and
`amrex_checkpoint_crash` (`tests/checkpoint_crash_check.py`: the write of a
checkpoint killed at each point of the list above with
`RADRAY_CKPT_CRASH=<point>[@k]`, an environment variable for these tests
that ends the process at that point of its k-th checkpoint; the run
continued in place is byte-identical to the uninterrupted one, final
checkpoint included; the mismatched, incomplete and pre-change directories).

## 4. Movie frames and checkpoints in the production run

`movie_dz = 0.05` writes frames `movie/frame_NNNNN_{fHI,temp}.bin`
(float32 N³ each) and a line in `movie/frames.txt` (frame, step, substep,
z, ⟨x_HII⟩_V, ⟨x_HII⟩_M) every Δz = 0.05 from z = 15: ≈ 190 frames to
z = 5.5, from inside the RT substeps (frames in steps without RT are written
at the end of the hydro step). Disk: 2·4N³ B per frame: 0.4 GB (N = 64),
3.2 GB (N = 128), 10.8 GB (N = 192) for 190 frames; use
`movie_fields = fHI` or a larger `movie_dz` at N = 192.

`make_production.py` now also writes `rhog` in the frames
(`--movie-fields`, default `fHI,temp,rhog`: 1.5× the disk above) for the
movie tool, `tools/movies/make_movie.py` (`docs/movies.md`). Frames
written before the first RT step carry an uninitialised rt_grid (fHI =
rhog = 0, x_HII,M = nan in frames.txt); the movie tool skips them.

At N ≥ 256 use slab frames (`make_production.py` writes `movie_slab = 1` by default since 2026-10-12; earlier runs used 8): each
frame then holds three 8-cell slabs per field instead of the cube, 25 MB
instead of 512 MB per field at 512³ (`docs/movies.md`, "Slab frames").

## 5. Measured runs, cost and timing table

### Production-configuration runs

Both runs: `tools/production/make_production.py` (box 10 Mpc/h, Ngas = Ndm
= N, Zel'dovich ICs at z = 100, seed 7, FoF ≥ 20 particles, global SFR
model, c_reduced = 0.01, nray_max_factor = 16, legacy_rt = legacy_physics
= 0, deterministic_parallel, rt_substep_carry), `OMP_NUM_THREADS=4`.
**The machine was shared** with another job during all measurements
(load average 3–14; a calibration loop with no memory traffic got only
1.9–2.6× on 4 threads), so the 4-thread wall times below are upper bounds.

* **N = 64**, z = 100 → 4.87, 27 hydro steps, 256 s in total: hydro 27.7 s,
  PM 5.6 s, FoF 2.2 s, summaries 1.9 s, IO 18 s, **RT 183 s** (82
  substeps). The first FoF source forms at z = 8.9 (RT runs from the start
  of that step, z = 10.05). x_HII,V = 0.02, 0.61, 0.99994 at z = 8.9, 7.1,
  5.5. Rays: 2.73M at the end (0.65 Nray_max), pool guard active in 7
  substeps. Peak RSS 400 MB.
* **N = 128**, z = 100 → 5.27, 29 hydro steps, **69 min in total** on
  the shared machine (≈ 2 cores effectively): RT 62 min (190 substeps
  from z = 12.6, 177 of them to z = 5.56; the first FoF source forms at
  z = 11.3), hydro + PM + FoF
  + summaries ≈ 12 s per step, IO 1–2 min. The run stopped once at a full
  disk while writing a checkpoint (section 7) and was restarted from the
  step-23 checkpoint (`--restart`). RT steps 20–29: 29, 68, 323, 447, 455
  (before the restart), 551, 468, 488, 368, 405 s; rays at their ends
  0.26M, 2.1M, 11.1M, 14.5M, 17.1M, 19.2M, 20.7M, 21.3M, 21.8M, 22.0M
  (0.66 Nray_max), x_HII,V = 0.04, 0.21, 0.42, 0.63, 0.83, …, 0.9915 at
  z = 6.2, 0.99993 at z = 5.3. Pool guard active in 12 substeps. RSS 557 MB
  before the rays, **2.76 GB peak**.
* The Courant/PM limit binds at N = 128 below z ≈ 9 (da/a = 0.10, then
  0.06–0.07 near z = 6); at N = 64 every step is the ra_max step.

### Cost per component, one thread

| N (= Ndm) | hydro / step | PM / step | summaries / step | FoF / call | RT per ray per substep | RT per cell per substep | memory without rays |
|---|---|---|---|---|---|---|---|
| 64 | 1.24 s | 0.18 s | 0.06 s | 0.18 s | 1.96 µs (2.8M rays) | 1.7 µs | 0.30 GB |
| 128 | 9.5 s | 1.75 s | 0.49 s | 1.6 s | 1.8–2.2 µs (11–17M rays) | ≈ 1.7 µs | 0.56 GB |
| 192 | 33.1 s | 5.0 s | 1.6 s | — | (same per ray) | (same per cell) | 1.89 GB |

(Memory ≈ 265 B per cell with Ndm = N, plus 88 B per ray slot touched.)
The RT per ray covers `ray_tracing_1`/`3`, `calc_ray_1` and the
redshifting; per cell it is `radiative_physics` (fully ionised gas) and
`calc_rt_1`.

### Timing table (box 10 Mpc/h, Ngas = Ndm = N, nray_max_factor 16, 4 threads)

From `tools/production/timing_table.py`: hydro steps from z = 100 to 5.5
(ra_max steps), RT substeps = light travel at ĉ from the start of the step
in which the first source forms (z = 10.05, 12.64 and ≈ 14.2 for N = 64,
128, 192) to z = 5.5, and per substep (1.7 µs × N³ + 2.0 µs × ⟨N_ray⟩)
with ⟨N_ray⟩ = 0.4 Nray_max (the substep-weighted mean seen in the runs;
the population grows from 0 to 0.5–0.65 Nray_max by z = 5.5). The 4-thread
column assumes the parallel efficiency measured when two cores were free
(section 6): ×3.5 for the RT, ×3 for hydro/PM. Memory: grids + 88 B ×
0.75 Nray_max (the runs peaked at 0.5–0.65; the pool guard caps the
worst case at 0.9: then N = 128 needs 3.2 GB and N = 192 10.8 GB).

| N | c_reduced | RT substeps | t (4 threads) | t (1 thread) | peak memory |
|---|---|---|---|---|---|
| **64** | **0.01** | 68 | **1 min** | 5 min | 0.3 GB |
| 64 | 0.03 | 203 | 4 min | 14 min | 0.3 GB |
| 64 | 0.1 | 675 | 12 min | 43 min | 0.3 GB |
| **128** | **0.01** | 179 | **28 min** | 1.6 h | 2.8 GB |
| 128 | 0.03 | 538 | 1.3 h | 4.6 h | 2.8 GB |
| 128 | 0.1 | 1794 | 4.4 h | 15 h | 2.8 GB |
| **192** | **0.01** | 301 | **2.6 h** | 8.9 h | 9.3 GB |
| 192 | 0.03 | 902 | 7.4 h | 26 h | 9.3 GB |
| 192 | 0.1 | 3007 | 25 h | 86 h | 9.3 GB |

The hydro part (27–30 steps) is 2 min (N = 128) to 7 min (N = 192) of
these. Checks against the runs: N = 64 predicts 68 substeps to z = 5.5
(the run did 67) and 4 min of RT on one thread; N = 128 predicts 179
substeps to z = 5.5 (the run did 177 to z = 5.56) and 1.6 h on one
thread; the complete N = 128 run took 69 min on about two free cores,
consistent with the 28-min projection for four. The uncertainty is mostly
the ray population (±30%) and the source model: with the global SFR
model the box is ionised by z ≈ 6.5 (N = 64) and the ray count saturates;
an abundance-matched model with fainter, more numerous sources will change
⟨N_ray⟩.

Not included: checkpoints (`restart_every = 1`: N = 128 ≈ 2 GB per write,
N = 192 ≈ 6–9 GB, 10–60 s each on this disk) and movie frames (section 4).

## 6. Speedups

### On an idle Hyak node (2026-10-08; full tables in `docs/cluster.md` §6)

One hydro step restarted from a production checkpoint on a whole `cpu-g2`
node (AMD EPYC 9654, 2 × 96 cores), `OMP_PLACES=cores OMP_PROC_BIND=close`,
`tools/hyak/scaling_test.slurm`. **All outputs byte-identical** for 1, 8, 24,
48, 96 and 192 threads at both sizes.

| component | 128³, 96 thr | 128³, 192 thr | 256³, 96 thr | 256³, 192 thr |
|---|---|---|---|---|
| ray_tracing_1 | 52.8 | 57.3 | 78.3 | 116 |
| ray_tracing_3 | 53.0 | 57.7 | 78.8 | 114 |
| calc_ray_1 (histogram) | 50.0 | 19.5 | 67.7 | 92.0 |
| radiative_physics | 34.8 | 44.8 | 34.1 | 39.6 |
| post_rt (redshifting, PDFs) | 81.2 | 141 | 74.4 | 131 |
| hydro | 35.7 | 37.8 | 49.0 | 79.8 |
| PM (serial FFTW) | 11.0 | 10.1 | 12.6 | 11.7 |
| summaries | 3.9 | 4.3 | 4.2 | 4.2 |
| FoF + sources | 6.0 | 5.6 | 7.4 | 7.3 |
| **RT total** | **50.3** | **53.7** | **67.8** | **94.1** |
| step (with its output) | 39.2 | 39.4 | 45.7 | 52.2 |
| step time [s] (1 thread: 406 s at 128³, 2507 s at 256³) | 10.4 | 10.3 | 54.8 | 48.0 |

(128³: step 25, z = 7.30 → 6.70, 19 substeps, 17–19M rays; 256³: step 31,
z = 8.09 → 7.82, 15 substeps, 136–140M rays.) The colour-swept ray tracing
flattens at 128³ between 96 and 192 threads (512 domains per colour) and keeps
scaling at 256³ (4096 per colour), as expected. Per thread, one ray-substep
(`ray_tracing_1` + `ray_tracing_3` + `calc_ray_1` + `post_rt`) costs
1.0–1.05 µs on one Genoa core, and `radiative_physics` 1.05–1.2 µs per cell per substep,
against 2.0 and 1.7 µs on the old VM. The 4-thread entries below are therefore superseded.

### On the shared 4-core VM (first thread)

Measured by restarting the same checkpoint for one hydro step with 1, 2 and
4 threads (`tools/production/speedup.sh`) and from the first steps of the
runs (`speedup_hydro.sh`). The outputs of the 1-, 2- and 4-thread runs are
**byte-identical** (N = 64 step 28 and N = 128 step 23, all files). The
machine was shared: when the 2-thread runs were made about two cores were
free (calibration loop 1.9–2.3× on 2 threads), and during the 4-thread runs
fewer than that (load average up to 14).

| component | N = 64, 2 threads | N = 128, 2 threads | N = 64, 4 threads (shared) | N = 128, 4 threads (shared) |
|---|---|---|---|---|
| ray_tracing_1 | 1.88 | (RT phases not timed separately) | 1.86 | |
| ray_tracing_3 | 2.00 | | 1.94 | |
| radiative_physics | 1.65 | | 1.59 | |
| calc_ray_1 (histogram) | 1.63 | | 1.53 | |
| post_rt (redshifting, PDFs) | 1.85 | | 1.90 | |
| hydro | 1.65 | 1.63 | 1.34 | 2.0 |
| PM | 1.57 | 2.3 | 1.0 | 2.2 |
| summaries | 1.29 | 1.8 | 0.89 | 0.84 |
| FoF | 1.36 | 1.6 | 0.80 | 1.7 |
| RT total (one hydro step) | 1.90 | 1.90 | 1.85 | 1.24 |

The ray tracing scales almost perfectly on the cores that were available
(1.9–2.0 on two), which is what the colour scheme should do: 64 (N = 64)
to 512 (N = 128) independent domains per colour and two barriers per
colour. Hydro, PM and `radiative_physics` reach 1.6–1.7 on two threads
(memory-bound sweeps; batched ordered replay). On four free cores we
expect ≈ 3.5 for the RT and ≈ 3 for hydro/PM (the projection used in the
timing table); the 4-thread numbers above are limited by the other job.
The idle-node measurement on Hyak is at the top of this section.

## 7. Recommendations for the production run

**Update after the Hyak runs (2026-10-08; `docs/cluster.md` §7–8).** The
cost estimates below were made for 4 cores of a shared VM. On one klone node:

| run | measured |
|---|---|
| 128³, 0.01c | 3 min 08 s (32 threads, shared node), 3.5 GB |
| 128³, 0.1c | 16 min (48 threads, shared node), 3.2 GB |
| 256³, 0.01c | 26 min (96 threads, shared node; 8 min of it checkpoints), 23 GB |
| 256³, 0.1c, movie | **1 h 32 min (whole node, 192 threads)**, 27 GB, 25 GB of frames |

So:
1. Resolution is no longer the constraint: **256³** is cheap on one node.
   192³ is not needed as an intermediate step.
2. **c_reduced = 0.01 is strongly biased:** against 0.1c it delays
   reionization by Δz ≈ 2–2.5 (z(50%) = 8.5–9.0 against 10.4; z(99%) = 6.2–6.5
   against 8.8) and lowers τ_es by 20% (same ICs at each N; the 128³ and 256³ ICs
   are different realisations, so they are not a resolution test). Use **0.1c** as the baseline, and test its convergence with a
   0.3c or 1c run at 128³ (hours).
3. Run on a whole node with 192 threads at 256³; 96 threads at 128³.
4. At 256³ the checkpoints are 12–17 GB: `restart_every` ≥ 2 (4 for short
   runs) and `restart_keep_latest = 1`. `data_files = norays` and the short
   `fields` list (as in `make_production.py`) still apply.

The items below are the original recommendations, kept for reference; 1–3
are superseded by the table above.

1. **N = 128, c_reduced = 0.01** is the run to do first: about half an
   hour on 4 idle cores (it took 69 min on this shared machine), 2.8 GB
   of memory (measured peak RSS 2.76 GB). It resolves halos of ≈ 7e8 Msun/h (20 particles), 4.5× better
   than N = 64.
2. **N = 192, c_reduced = 0.01** fits (8–9 GB at the ray populations seen,
   10.8 GB at the pool guard's cap; 1.9 GB without rays) and takes ≈ 2.5–3 h on 4 idle cores, but
   only if the disk can hold the checkpoints: one checkpoint is 6–9 GB
   and the atomic rewrite needs twice that. Use `restart_every = 2–3` and
   check the free disk space (this sandbox has ≈ 40 GB in total, shared;
   the N = 128 run stopped at a full disk).
3. **c_reduced.** At 0.01 light crosses 16 Mpc/h between z = 15 and 5.5
   and 1.6–2.4 Mpc/h per hydro step; reionization will be late and
   light-limited. 0.03 costs 3× (N = 128: 1.3 h) and 0.1 costs 10×
   (N = 128: 4.4 h; N = 192: ≈ 1 day), both affordable at N = 128.
   Consider an N = 128, c_reduced = 0.1 run as the reference for how much
   0.01 changes x_HII(z).
4. **Outputs.** Keep ra_max (9 hydro steps from z = 15 to 5.5) for the
   cost, and use `movie_dz` for the movie (0.05 → ≈ 190 frames of x_HI and
   T; 3.2 GB at N = 128, 10.8 GB at N = 192: use `movie_fields = fHI` or
   `movie_dz = 0.1` at N = 192). If the gas response to photoheating
   matters, `ra_max = 0.03` (≈ 30 steps from z = 15) adds only minutes of
   hydro. Use `data_files = norays` and a short `fields` list (the
   production params do): with the F1 fix every data-1 output otherwise
   writes all rays (1.4 GB at N = 128).
5. Always use `rt_substep_carry = 1` and `deterministic_parallel = 1`
   (the production params do): the first makes the light travel exact, the
   second is the only way the ray tracing runs on more than one core, and
   it makes the run reproducible and restartable bit for bit.

## 8. Source calibration: f_esc to τ_es (production-run thread, 2026-10-09)

*Folded in from the production-run thread's `docs/reionization_production.md`
when PR #7 was merged. The sources are `sfr_model = abundance`
(`docs/abundance_matching.md`), the mass function check is
`docs/hmf_validation.md`, the movie tool is `docs/movies.md` and the Hyak
runs are `docs/cluster.md`.*

**Read with section 7:** every calibration run below used **c_reduced =
0.01 at 128³**, before the Hyak runs showed that 0.01c delays reionization by
Δz ≈ 2–2.5 and lowers τ_es by 20 % against 0.1c. The calibrated f_esc is
therefore biased high, as the bias list below already anticipated, and
**must be redone at 0.1c** (and at 256³) before the production run.

**Also (2026-10-28):** `legacy_physics = 0` now includes P11
(`photon_consume_dense`, `docs/port_notes.md` §5b): photoionisations in
cells denser than 50× the mean, i.e. the source cells, consume their
photons. Every calibration here was made without it; P11 lowers the
effective escape fraction, so the recalibration must use it.

The configuration of the calibration runs:

| Setting | Value |
|---|---|
| Box | 10 Mpc/h |
| Resolution | Ngas = Ndm = 128 |
| c_reduced | 0.01 (superseded, see above) |
| nray_max_factor | 16 |
| Flags | `legacy_rt = legacy_physics = 0`, `deterministic_parallel`, `rt_substep_carry` |
| Sources | on-the-fly FoF (≥ 20 particles), `sfr_model = abundance`, log ξ_ion = 25.38, one f_esc |
| Sub-grid sources | none |


`tools/production/calibrate_fesc.py` runs the production configuration for
a list of f_esc values, sharing one set of ICs. Each run computes the
reionization history and τ_es (`tools/analysis/reion.py`) from the movie
log. The script then interpolates, in log f_esc, the value that gives the
Planck τ.

**How τ_es is computed:**
* σ_T c n_e integrated over dt, with n_e from the mass-weighted x_HII
  (this includes clumping);
* He I ionized along with H, and He II ionized below z = 3, which is
  assumed (HeII reionization is not in the run);
* full ionization assumed below the last frame;
* the simulation cosmology.

As a check, instantaneous reionization at z = 6 gives 0.039.

**Planck 2018:** τ = 0.054 ± 0.007 (Planck Collaboration VI 2020).

**Resolution.** At N = 64, only halos of 20 particles or more emit, i.e.
above 8×10⁹ M☉. Then even f_esc = 1 reaches only x_HII = 0.88 by
z = 4.9, with τ = 0.040. So the calibration is done **at the production
resolution, N = 128**, where each run takes 13–16 min on 4 threads.

```
build/am_fit --lf data/uv_lf/lf_params.txt --out runs/am
python3 tools/production/calibrate_fesc.py runs/cal128 --N 128 \
    --am-params runs/am/am_params.txt --fesc 0.2 0.4 0.5 0.8
python3 tools/analysis/plot_calibration.py runs/cal128
```

Results with the draft L_UV(M) fit (Tinker HMF, Donnan+24 at z ≥ 9,
Bouwens+21 at z ≈ 6–8, unconfirmed):

| f_esc | τ_es | z(x_V = 0.1) | z(x_V = 0.5) | z(x_V = 0.99) | x_HII,M at the end (z ≈ 5.3) | wall time, 4 threads |
|---|---|---|---|---|---|---|
| 0.2 | 0.0464 | 8.11 | 6.09 | — | 0.781 | 13 min |
| 0.4 | 0.0521 | 8.79 | 6.81 | — | 0.963 | 15 min |
| **0.5** | **0.0540** | 9.05 | 7.01 | — | 0.985 | 15 min |
| 0.8 | 0.0578 | 9.46 | 7.40 | 5.67 | 0.9995 | 16 min |

**τ_es constrains f_esc only weakly here.** A factor of 4 in f_esc moves
τ from 0.046 to 0.058, most of the Planck 1σ band (0.047–0.061). The end
of reionization is the sharper constraint: only f_esc ≳ 0.8 completes it
(x_V = 0.99) by z ≈ 5.7. A Lyα-forest end point (z ≈ 5.3–6) would select
f_esc ≈ 0.6–0.8 within the Planck band.

![calibration](figures/fesc_calibration_128.png)

**The calibrated value is f_esc = 0.50** (f_esc ξ_ion = 10^25.08). The
interpolation gives 0.4997, and the run at 0.5 gives τ = 0.0540. The
midpoint is z = 7.0. The box is 98.5% ionized by mass at z ≈ 5.3, but not
completely; that is a late end, partly reflecting the biases below.

### After switching to the simulated mass function (2026-10-09)

With L(M) matched to the simulated FoF halos (`docs/abundance_matching.md`
§3b), the box's bright halos are fainter than with Tinker.

| f_esc | τ_es | z(x_V = 0.1) | z(x_V = 0.5) | x_HII,M at the end (z ≈ 5.3) |
|---|---|---|---|---|
| **0.5** | **0.0511** | 8.78 | 6.65 | 0.912 |

With **all LFs from the papers** (`docs/abundance_matching.md` §3c),
f_esc = 0.5 gives τ_es = 0.0516, x_V = 0.5 at z = 6.72, and x_M = 0.967
at z ≈ 5.3.

**The production run starts with f_esc = 0.5** (user decision). Its τ is
within the Planck 1σ range, 0.3σ below the central value. The box is not
fully ionized by z ≈ 5.3, so the end of reionization is late. Raising
f_esc toward 0.7–0.8 would centre τ and end reionization earlier.

### Biases of this calibration (to be read with the number)

* **Reduced speed of light, 0.01c.** Light crosses only about 16 Mpc/h
  between z = 15 and 5.5, and 1.6–2.4 Mpc/h per hydro step.
  * I-fronts cannot move faster than ĉ, so ionized regions grow late and
    overlap is delayed.
  * After overlap the photon field responds on the light-crossing time
    at ĉ.
  * Both delay reionization at fixed f_esc and lower τ_es, so the
    calibrated f_esc is **biased high**.
  * Deparis et al. 2019 and Ocvirk et al. 2019 recommend ĉ ≳ 0.1–0.2c for
    the timing of reionization. A 0.1c run at N = 128 takes about 4.4 h on
    4 cores (`docs/production_run.md` §5) and would measure this bias.
* **No sub-grid sources.** Halos below 20 particles (1.0×10⁹ M☉ at
  N = 128) do not emit at all. The FoF mass function is also 2–4× below
  ST/Tinker at 20–60 particles (`docs/hmf_validation.md`).
  * The faint galaxies, which by the extrapolated LF carry much of the
    ionizing emissivity, are missing.
  * The resolved halos must compensate, which again biases f_esc
    **high**.
  * It also makes the sources more biased and the ionized regions larger
    and fewer than with the full population.
* **Late first halos.** The first FoF halo forms at z ≈ 11.3
  (Zel'dovich ICs at z = 100; none at z = 12.6, where ST predicts a few
  dozen). Early τ is lost, biasing f_esc high.
* **The box LF vs the observed LF.** L(M) is matched to the analytic
  Tinker HMF, but the FoF halos lie 1.3–2.2× above Tinker at
  ≳ 5×10⁹ M☉. So the box's own UV LF is 1.3–2× above the observed LF
  brighter than M_UV ≈ −16, and below it at the faint end
  (`tools/analysis/box_lf.py`, `figures/box_lf_128.png`). This biases f_esc
  **low**.
* **Small box.** 10 Mpc/h has large sample variance in the halo
  abundance at z ≳ 8.
* **τ_es convention.** τ assumes full ionization below the last frame
  (z ≈ 5.3) and He II reionization at z = 3. Each is uncertain by about
  ±0.001.

So f_esc ≈ 0.5 is an **effective** parameter of this setup. It absorbs
the speed of light, the resolution and the source model, and should not
be compared with physical escape fractions without these caveats.

### Commands with abundance-matched sources

On klone (`docs/cluster.md` §2–5 for the environment, build and job
submission):

```
source tools/hyak/env.sh
R=/gscratch/astro/$USER/radhydro/runs
# 1. sources: the fitted L_UV(M, z) for 128^3 / 10 Mpc/h is committed as
#    data/uv_lf/am_params_128_10mpc.txt; to refit (seconds):
#    build/am_fit --lf data/uv_lf/lf_params.txt --hmf st \
#        --sim-hmf data/hmf/fof_128_10mpc.txt --out $R/am
# 2. the production problem (ICs + params.txt)
N=256
python3 tools/production/make_production.py $R/reion$N --N $N --c-reduced 0.1 \
    --am-params data/uv_lf/am_params_128_10mpc.txt --f-esc 0.5 --xi-ion 25.38 \
    --movie-dz 0.025 --movie-fields fHI,temp,rhog --restart-every 4
# 3. run on a whole node (resubmit the same command after any interruption)
sbatch --exclusive -c 192 --mem=256G --time=1-00:00:00 \
       --export=ALL,PROB=$R/reion$N,THREADS=192 tools/hyak/reion_production.slurm
# 4. results: $R/reion$N/run/reion.txt (x_HII(z), tau_es), run/stills/,
#    run/movie/reion.mp4 (written by the job when the run finishes)
```

For N = 256, first refit the simulated mass function from a no-source 256³
run (`docs/hmf_validation.md`; minutes on a node), refit L(M) with it, then
recalibrate f_esc at the production c_reduced:

```
python3 tools/production/calibrate_fesc.py $R/cal$N --N $N \
    --am-params $R/am/am_params.txt --fesc 0.2 0.35 0.5
```

`calibrate_fesc.py` writes one problem directory per f_esc value sharing the
ICs; run them as jobs with `reion_production.slurm` (about 16 min each at
128³ and 0.1c on a shared node, about 1.5 h at 256³ on a whole node).

### Recalibration at 0.1c with the unsplit hydro (production-256 thread, 2026-10-10)

Four 128³ runs on klone (`/gscratch/astro/mcquinn/radhydro/runs/cal128`,
jobs 41705711–14, 96 threads each on shared nodes, **9–10 min and 4.9 GB
each**), with the settings of the production run except N:
`c_reduced = 0.1`, `ray_rotate = 3`, `hydro_scheme = unsplit`,
`sfr_model = abundance` with the 128³ L(M)
(`data/uv_lf/am_params_128_10mpc.txt`, §3c), log ξ_ion = 25.38, the ICs of
`reion128` (seed 7), lean outputs (`data_files = dm`,
`fields_at_data1 = 0`).

```
tools/production/calibrate_fesc.py $RUNS/cal128 --N 128 --am-params data/uv_lf/am_params_128_10mpc.txt \
    --fesc 0.2 0.35 0.5 0.8 --threads 96 --extra c_reduced=0.1 data_files=dm fields_at_data1=0 hydro_scheme=unsplit
```

| f_esc | τ_es | z(x_V = 0.1) | z(x_V = 0.5) | z(x_V = 0.99) | x_HII,M at the end (z = 5.27) |
|---|---|---|---|---|---|
| 0.2 | 0.0499 | 8.23 | 6.69 | 5.57 | 0.9986 |
| **0.28** | **0.0541** | 8.66 | 7.14 | 6.05 | 0.9999 |
| 0.35 | 0.0568 | 8.87 | 7.39 | 6.35 | 1.0000 |
| 0.5 | 0.0609 | 9.46 | 7.82 | 6.78 | 1.0000 |
| 0.8 | 0.0662 | 10.03 | 8.35 | 7.28 | 1.0000 |

![calibration at 0.1c](figures/fesc_calibration_128_c01.png)

* **The interpolation in log f_esc gives f_esc = 0.28** for τ_es = 0.054
  (f_esc ξ_ion = 10^24.83); the run at 0.28 (made afterwards as the 0.1c
  reference of the c-convergence check, §9) gives τ_es = 0.0541. That is 1.8× below the 0.01c value of 0.5,
  as the 0.01c bias predicted (§7: 0.01c lowers τ_es by 20 %).
* At 0.1c the box finishes reionizing: with f_esc = 0.28 the midpoint is
  z = 7.14 and x_V = 0.99 at z = 6.05, against
  z = 6.7 and "not by z = 5.3" at 0.01c and f_esc = 0.5. The end of
  reionization now falls in the Lyα-forest range without pushing τ_es
  above Planck.
* τ_es remains a weak constraint: f_esc = 0.2–0.8 spans 0.050–0.066,
  i.e. the Planck 1σ band and 1.7σ above it.
* **Used for the production run: f_esc = 0.28** with the 256³ L(M)
  (`data/uv_lf/am_params_256_10mpc.txt`, `docs/hmf_validation.md`). The
  256³ run itself is the check of τ_es at the production resolution
  (`docs/production_256.md`); the 256³ L(M) is matched to the same
  observed LFs, so the box's emissivity is the same by construction down
  to the 256³ resolution limit, which adds the 10⁸–10⁹ M☉ halos that the
  128³ box does not resolve.

## 9. Speed-of-light convergence at 128³ (production-256 thread, 2026-10-10)

Three 128³ runs with the sources of the 0.1c calibration at f_esc = 0.28
(§8, the same ICs, L(M), `ray_rotate = 3`, `hydro_scheme = unsplit`) and
`c_reduced` = 0.1, 0.3 and 1.0 (`$RUNS/cal128/fesc_0.28`,
`$RUNS/cal128_c03/fesc_0.28`, `$RUNS/cal128_c10/fesc_0.28`; jobs 41706018–20,
96 threads on shared nodes). `tools/analysis/reion_history.py`:

| c_reduced | RT substeps | wall (96 threads) | z(10%) | z(50%) | z(90%) | z(99%) | z(99.9%) | τ_es |
|---|---|---|---|---|---|---|---|---|
| 0.1 | 1 834 | 9 min | 8.66 | 7.14 | 6.39 | 6.05 | 5.92 | 0.0541 |
| 0.3 | 5 509 | 28 min | 8.71 | 7.25 | 6.58 | 6.32 | 6.23 | 0.0551 |
| 1.0 | 18 361 | 1 h 28 min | 8.72 | 7.29 | 6.66 | 6.46 | 6.40 | 0.0555 |

| c_reduced | x_HII,V at z = 9 | 8 | 7.5 | 7 | 6.5 | 6 |
|---|---|---|---|---|---|---|
| 0.1 | 0.065 | 0.195 | 0.341 | 0.577 | 0.850 | 0.995 |
| 0.3 | 0.066 | 0.214 | 0.372 | 0.643 | 0.937 | 1.000 |
| 1.0 | 0.068 | 0.221 | 0.383 | 0.671 | 0.979 | 1.000 |

![c convergence at 128³](figures/cconv_128_fesc0.28.png)

* **0.1c is close to converged, and the residual is in the end of
  reionization.** Against full c, 0.1c delays the midpoint by Δz = 0.15,
  x_V = 0.99 by Δz = 0.41 and x_V = 0.999 by Δz = 0.48, and lowers τ_es by
  2.5 %; 0.3c halves each of these (Δz = 0.04, 0.14, 0.17; τ_es 0.7 % low).
  Compare 0.01c, which delayed the midpoint by Δz ≈ 2 (`docs/cluster.md`
  §7). The 0.1c bias on the end of reionization, 0.4 in z, is the size of
  the f_esc step between round values (§8: Δz(99 %) = 0.48 between 0.2 and
  0.28), so **f_esc tuned at 0.1c to end reionization at z = 5.5 would end
  it at z ≈ 5.9 at full c**. If that matters, tune at 0.3c (3× the cost)
  or correct the target by Δz ≈ 0.4.
* The early history (z ≥ 8, x_V ≤ 0.2) is converged to 0.01 in x_V at
  0.1c: the I-fronts of isolated bubbles are source-limited, not
  light-travel-limited, at this emissivity.
* The last 1 % is where ĉ matters most: the fronts crossing the
  remaining neutral voids move at ĉ, so x_V goes from 0.99 to 0.999 over
  Δz = 0.13 at 0.1c, 0.09 at 0.3c and 0.06 at full c.
* Cost scales with the substep count: 3.0× from 0.1c to 0.3c and 9.8×
  to full c, so full c at 256³ would take about 15 h on a whole node, as
  `docs/cluster.md` §8 projected.

## 10. Runtime cosmology, z_init and the preheating floor (2026-10-22)

The zoom programme (`docs/zoom_turbulence.md` §4.1 item 5 and §4.5; user
decisions of 2026-10-22: Planck cosmology, z_init a parameter, a
preheating floor later) needs the cosmology at run time and a temperature
floor. Both are new parameters whose defaults keep the original bit for
bit; neither has a Fortran mirror (new flags, user decision 2026-10-08),
and neither is tied to `legacy_physics`.

### The cosmology as params.txt keys

`omegam`, `omegab`, `hubble0`, `sigma8`, `ns` (`Config::cosmo`,
`include/radray/cosmo_params.hpp`). The defaults are the original's
real(4) literals of `cosmo_parameters.f90` (`0.27` stored as
`float(0.27)`). **Every value given is rounded to real(4)** (strtof, as
gfortran rounds the original's literals), so `omegam = 0.27` written
explicitly is the default, bit for bit, and float precision (10⁻⁷) is far
below any cosmological uncertainty. The derived parameters follow the
original's definitions: `omegal = 1 − omegam` (flat, `omegar` not
subtracted), `omegar = 4.48E-7·(1+0.69)·Tcmb0⁴/hubble0²` and the
decoupling factor `x = 1E3·(omegab·hubble0²)^0.4` of `calc_sim_var`; for the
original's inputs the code keeps gfortran's folded constants, and the unit
test shows that the runtime formulas reproduce them exactly on glibc.
`wde = −1`, `Tcmb0`, `XHy`, `YHe` and the atomic rate tables (functions of
T only) stay the original's constants.

Where the cosmology enters, all through `cfg.cosmo`:

| what | where |
|---|---|
| H(a), the grid units (x, ρ, t, v, energy, temperature), ⟨n_H⟩, ⟨n_He⟩, Ω_b/Ω_m, the particle mass, the matter-temperature floor `temp_min` | `calc_sim_var` (`src/cosmology.cpp`); the RT rates see the cosmology only through these units |
| the clock: `init_variables`, `calc_dt_from_da`, `calc_da_from_dt` | `src/cosmology.cpp` (they now take the cosmology) |
| the RT substep count `nstep_rt` (dl_c/dl_rt), `rt_path_fraction` | `calc_timestep`, `redshift_fscale` |
| the dark-matter particle mass (1 − Ω_b/Ω_m), the gas fraction of the power spectra | `PMConfig::cosmo` (`src/pm.cpp`, `src/amrex/pm_level.cpp`) |
| `summarize_gas`'s Ω_b/Ω_m, the sources' comoving volume | `src/hydro.cpp`, `src/rt_tools.cpp` |
| the halo units (h, particle mass, virial radii), the source model's H(z), cosmic time and baryon fraction | `HaloUnits::cosmo`, `make_halo_units`, `particle_mass_msun`, `global_sfr_density`, `cosmic_time_yr` |
| the analytic mass functions (σ8, n_s) | `MassFunctionCosmology::from(cosmo)`; `am_fit`, `hmf_table` and `find_halos` take `--cosmo key=value` |
| the ICs | `tools/ics/make_ics.py --omegam … --ns` (`pmcosmo.set_cosmology`); `make_production.py` passes them on and writes them to params.txt |

**z_init** was already a key of every driver (`radhydro` and `pm_driver`
default to the original's 300, `rt_driver` and `hydro_driver` to 10,
`make_production.py` writes 100). New: `make_ics.py` records its cosmology
next to its `z_init` in `ics_info.txt`, and `radhydro` and `pm_driver`
refuse to start when that file's `z_init` or cosmology differ from the
run's (ICs without the cosmology lines count as the original's);
`ics_check = 0` skips the check. The checkpoint does not record the
cosmology: restart with the same params.txt.

A Planck set, **written from memory** (Planck 2018 VI, Table 2, last
column, TT,TE,EE+lowE+lensing+BAO; Ω_b from Ω_b h² = 0.02242): check it
against the paper before a production run.

```
omegam  = 0.3111
omegab  = 0.04897
hubble0 = 0.6766
sigma8  = 0.8102
ns      = 0.9665
```

```
python3 tools/production/make_production.py $R/planck256 --N 256 --box 20 \
    --omegam 0.3111 --omegab 0.04897 --hubble0 0.6766 --sigma8 0.8102 --ns 0.9665
```

What a Planck run must redo, because it was fitted in the original
cosmology: the abundance-matched L_UV(M, z) (`data/uv_lf/am_params_*`;
`am_fit --cosmo …`), the FoF mass-function fits (`data/hmf`) and the
f_esc calibration to τ_es (section 8). The ICs' P(k) is still the
Eisenstein & Hu no-wiggle shape for all matter with the gas following the
dark matter; separate baryon and dark-matter transfer functions come with
the MUSIC converter (`docs/zoom_turbulence.md` §4.1).

### The preheating floor

`T_min` (K, default 0 = off) and `z_floor`: at redshifts z < `z_floor` the
RT cell physics keeps the gas at T ≥ `T_min` (C26 used 100 K and 1000 K
below z = 15; `docs/plane_parallel.md`). `calc_sim_var` sets
`Units::temp_floor = max(temp_min, T_min)` when the floor is active, else
`temp_min`, and the floor acts in two places of the RT cell kernel
(`include/radray/kernels/rt_cell.hpp`), so the serial rays, the moment
RT and the AMReX backends all have it:

* `photo_gas_cell` clamps at `temp_floor` where the original clamps at
  `temp_min`, before and after the heating and cooling;
* the cells the original skips (neutral, fHI ≥ 0.99, and without photons:
  no heating or cooling at all) get `floor_gas_cell`, which only raises
  their thermal energy (u(5) and the dual-energy field) to `temp_floor`.
  This is the case that matters for preheating, which acts before the
  I-fronts arrive.

The hydro floor `Thydro_min` and the PM step's clamp `Tgas_min` are
raised to the floor too (since 2026-10-29, `docs/thermal_history.md` §5:
the floor then also holds in the hydro steps the RT does not run in, as in
the plane-parallel mode before `plane_z_re`, where it is the stand-in for
X-ray pre-heating between z = 15 and the turn-on); the `temp_min` of the
outputs is unchanged. In the RT the floor is applied once per substep, and
the grid-unit energy cools adiabatically (T ∝ a⁻²) over the substep's
clock update, so the temperature written after a substep can sit below
`T_min` by at most 2 da/(a nstep_rt) (0.035 % in the cooling test below);
in the hydro it is applied at the start of each half step. `T_min > 0`
without `z_floor` is an error; `make_production.py --T-min` writes
`z_floor = 15` unless given (a plain switch-on at z = 15, user decision
2026-10-29). User decision 2026-10-22: the first zoom runs are unheated.

### Tests (`docs/production_run.md` §10; label `cosmology`)

| test | what |
|---|---|
| `cosmology_runtime` (`tests/test_cosmology_runtime.cpp`) | the defaults are the original's literals and folded constants; explicit original values parse to the defaults; a Planck cosmology changes exactly the cosmology-dependent units of `calc_sim_var` (each against an independent closed form) and leaves the rest bit-identical; the clock, `nstep_rt`, the halo units, the particle mass and the cosmic time against independent integrals; `temp_floor`, `floor_gas_cell` and `photo_gas_cell`'s clamp |
| `cosmology_default_identity`, `_fixes` | `radhydro` on `problems_full/smoke`: the original's values written explicitly with `T_min = 0` (legacy flags), and with a floor at z < 5 that the run never reaches (`legacy_rt = legacy_physics = 0`, unsplit), are byte-identical to the default |
| `cosmology_ics` | `make_ics.py` with the original's values written explicitly gives byte-identical ICs; Planck ICs differ, are recorded in `ics_info.txt` and keep the seed's phases |
| `cosmology_planck_rt` | `rt_driver` on `uniform_1src`, default against Planck: the redshift schedule is the same to round-off (the clock is advanced per RT substep, whose count depends on the cosmology), and `nstep_rt`, the year, ⟨n_H⟩, the RT cell volume and `temp_min` of every step match independent closed forms of each cosmology |
| `cosmology_planck_full` | `radhydro` with Planck ICs is refused without the keys and with another z_init, runs with them; the first step's redshifts are the original's (da = a·ra_max/(1−ra_max)) and the year at z_init is Planck's |
| `cosmology_floor_cooling` | a cooling test with `rt_driver`: 16³ cells of overdensity 0.3–100, T = 100 K–30 000 K and 40 % neutral, no sources, z = 10 → 7.1. `T_min = 0` and a floor below the run's redshifts are byte-identical to the default; with `T_min = 1000` every cell stays at ≥ 1000 K (to the adiabatic factor), the 402 cells that cool through 1000 K without the floor stop there, the 673 cold neutral cells (which without the floor only expand adiabatically) sit at 1000 K, and the 1 824 cells that stay warmer are byte-identical; the same with `rt_method = m1` |
| `cosmology_floor_amrex`, `cosmology_planck_full_amrex` (AMReX builds) | the floored cooling test on `rt_backend = amrex` (2 ranks) byte-identical to the serial RT (`legacy_rt = 0`); the Planck full loop of `cosmology_planck_full` on the three AMReX backends |

All stored references and live Fortran comparisons pass unchanged with
the defaults.


## 11. Parameter checks and the record of the effective parameters (2026-12-27)

An audit showed that `rt_driver ... --set legacy_phyics=0 --set
c_reduced=0.3extra` ran: the misspelled key was ignored without a word and
the number was read as 0.3 (`radhydro` printed "ignoring parameter" and
went on; `restart_every=2.9` was read as 2). All four drivers
(`radhydro`, `rt_driver`, `hydro_driver`, `pm_driver`) now behave as
follows. No default and no result changes: a run whose parameters were
valid before reads the same values.

**Unknown keys.**

* `--set key=value` with a key that no parser of that driver knows is an
  error (exit code 1, nothing is written): `--set: unknown parameter
  'legacy_phyics' (did you mean legacy_physics?)`. Each driver knows its
  own keys and those of the parameter groups it parses
  (`set_*_param`); a key of another driver is unknown (`nsteps` to
  `radhydro`, `legacy_physics` to `hydro_driver`). `hydro_driver` already
  refused unknown `--set` keys; `pm_driver` also refuses unknown
  command-line arguments now, as the others do.
* An unknown key in `params.txt` is a warning, one line on stderr from
  the IO rank that lists them all, and the run goes on: a params file
  shared between drivers, or one written for a later version, keeps
  working. `--strict-params` makes it an error. (No `params.txt` in the
  repository or written by `tools/` has such a key; the choice keeps
  files outside the repository working. The Fortran harness ignores
  unknown keys silently.)
* No script in `tests/` or `tools/` passed a `--set` key to a driver that
  ignored it, so there is no per-driver list of tolerated foreign keys.
  One group is accepted without effect, as before: `pm_driver` parses the
  RT backend's keys for `amrex_max_grid_size` and does not use the others.

**Numbers** (`include/radray/params.hpp`: `param_int`, `param_double`).
The value must be one number and nothing else:

| input | before | now |
|---|---|---|
| `c_reduced=0.3extra`, `T_max=1e7K`, `f_esc=0.1.2` | 0.3, 1e7, 0.1 | error |
| `N=16.9`, `restart_every=2.9` | 16, 2 | error ("not an integer") |
| `nsteps=1e1`, `N=32d0`, `moment_nsub=4.0` | 1, 32, 4 | error (an integer has no exponent or fraction) |
| `movie_dz=` (empty) | error with the message `stod` | error naming the key |
| `c_reduced=nan`, `=inf`, `omegam=nan` | accepted or caught by a range check | error |
| `--nsteps 1x` | 1 (`atoi`) | error |
| `c_reduced=3d-1`, `3D-1`, `3.D-1`, `+3.0E-1` | 0.3 | 0.3 |
| `pm_mlmg_tol=1d-6`, `unsplit_cfl=4d-1` via `--set` | **1 and 4** (the `d` ended the number) | 1e-6 and 0.4 |

Fortran exponents were accepted for some keys only (the RT driver's own
keys, `radhydro`'s reals parsed with `to_double`, the halo and cosmology
keys); every real accepts them now. No key accepts NaN or an infinity.
`fof_min_npart` still takes `20`, `2e1` or `2d1` (it was parsed as a
real) but not `20.5`. The list values (`zdata1`, `zdata2`,
`c_reduced_schedule`, `am_norm_z`, `am_norm_dl`, `xray_st`,
`amrex_refine_box`) are checked entry by entry. Not changed: the files
`zdata1.txt`/`zdata2.txt`, `sources.txt` and the ICs' `ics_info.txt` are
read as before.

**Range checks** were added only where a value is certainly wrong:
`N`, `Ngas` < 1, `box` <= 0 (in `radhydro`; `rt_driver` had it),
`z_init` <= -1, `nsteps` < 0, `nray_max_factor` < 0. The existing
checks stay.

**The record.** Every driver writes the parameters in effect before the
first step, from the IO rank: `radhydro` to
`<out>/Log/params_effective.txt`, the others to
`<out>/params_effective.txt`. A new file; no other output changes.

    # radhydro: the effective parameters of this invocation
    # problem: runs/reion128
    N = 128  # params.txt
    c_reduced = 0.3  # --set
    hydro_scheme = unsplit  # params.txt
    moment_nsub = 4  # default
    photon_conserve = 1  # derived: follows legacy_physics
    zdata1 = 12 10 8 6  # derived: <problem>/zdata1.txt
    ...
    # derived quantities (not parameters)
    derived.Nray_max = 33554432
    derived.ranks = 1
    derived.threads = 32

* One `key = value` line for every key the driver knows (222 for
  `radhydro`), with the value in effect and its origin after `#`:
  `default`, `params.txt`, `--set` (`--nsteps` for that option), or
  `derived: ...` for a value that follows another key and was not given
  (`Ndm`, `photon_conserve`, `photon_consume_dense`, `thermal_floor`,
  `ra_max`, `dual_e_self` with `thermal_init = recfast`, `movie_z0`,
  `diag_z0`, the `zdata` lists read from the problem's files). Reals are
  written in the shortest form that reads back exactly.
* The lines are valid `params.txt` lines (keys with an empty value apart);
  the `derived.*` entries at the end are not parameters: the ray pool
  size, the PM mesh, the directory of the ICs, the checkpoint a restart
  read, the MPI ranks and the OpenMP threads, and the build:
  `derived.git_commit` (`-dirty` when tracked files differed from the
  commit, `unknown` without git; looked up at every build,
  `cmake/build_info.cmake`), `derived.compiler`, `derived.build_type`,
  `derived.cxx_flags`.
* `radhydro` writes it into `Log/` with the other per-invocation records:
  a restart rewrites it (its `run_steps`, ranks and threads may differ,
  and `derived.restart_from` names the checkpoint), and
  `tests/restart_check.py`, which compares every file of a restarted run
  with the uninterrupted one except `Log/`, is not affected.
* **The initial conditions** (2026-12-29): a new `radhydro` run writes the
  XXH64 checksum of every `*.init*` and `ics_*.txt` file of its ICs to
  `Log/ics_xxh64.txt`, in the format of `xxhsum` (`cd ICS; xxhsum -c
  RUN/Log/ics_xxh64.txt`). A restart reads no ICs and leaves the file alone.
  The files are read once more, by the IO rank; `ics_checksum = 0` skips it.
  Not timed on klone: the cost is one sequential read of the files (about
  47 GB at 1024³ with 1024³ particles).
* The record differs between two invocations whose results are identical
  (a key given with `--set` or left at its default, another thread or
  rank count), like `timing.txt` and the logs. The tests that compare
  every file of two output directories therefore skip it: it is in the
  `SKIP` list of those scripts (`tests/*_check.py`), and a new test of
  that kind has to skip it too.
* The same list is the driver's list of known keys (the "did you mean"
  suggestions). A key added to a parser must be added to the matching
  `record_*_params` function (`src/params.cpp`, `src/io.cpp`,
  `apps/*.cpp`); the test `params_strict` fails otherwise.

### Tests (label `params`)

| test | what |
|---|---|
| `params_parse` (`tests/test_params.cpp`) | `param_int`/`param_double` on valid and malformed input; `set_param` recognised or not, and nothing set by a refused value; every default of the record is accepted by its key and gives the default record again; the unknown-key message; `read_params` origins and unknown keys; the record file |
| `run_record_unit`, `run_record`, `amrex_run_record` (`tests/test_run_record.cpp`, `tests/run_record_check.py`) | the build in the record; the checksums against an independent implementation, a changed bit, a restart; the `rt_loss` counters (section 1) at 1 and 4 threads and on 1 and 2 ranks; `make_production.py --rt-method` above the ray-link limit |
| `params_strict` (`tests/params_check.py`) | each driver: a misspelled `--set` key and malformed numbers exit with an error naming the key, before the output directory is created; `rt_driver` with `c_reduced` = `0.3`, `3d-1`, `3.D-1`, `+3.0E-1` writes the same `stats.txt`; an unknown `params.txt` key warns once and is refused with `--strict-params`; `params_effective.txt` holds exactly the keys found in the parsers' sources, with the expected values and origins |

## 12. Output files that cannot be written (2026-12-27)

A second audit found that a run which had lost output files still ended
with exit code 0: a failed binary field printed one line in the middle of
the log, and a failed `stats.txt` (and every other text file) printed
nothing. Reproduced with the drivers before this change, with links to
`/dev/full` (every write fails with "No space left on device") in place of
the files:

    rt_driver tests/problems/uniform_1src OUT --nsteps 1    # OUT/step_0001/{fHI.bin,stats.txt} -> /dev/full
      exit 0; one line for fHI.bin; nothing for stats.txt
    radhydro tests/problems_full/smoke OUT --quiet --set run_steps=2 --set fields_every=1
                                                            # OUT/step_0001/stats.txt, OUT/timing.txt -> /dev/full
      exit 0; nothing on stderr

The policy is unchanged: a diagnostic output (snapshot, field, movie
frame, statistics, log) that cannot be written is reported and counted and
the run goes on, because the state in memory is intact and a later
checkpoint may still succeed; a failed checkpoint write ends the run
(section 3). What is new is that every writer is checked and that the loss
cannot be overlooked.

### What a run does (all four drivers)

| | |
|---|---|
| each failed write | one line on stderr at once: `radray: output error: writing PATH failed (disk full or quota exceeded?); the output is lost, the run continues (N failed writes so far)` |
| `OUTDIR/OUTPUT_FAILURES.txt` | the lost files, one path per line (a `#` header line first), each path once, in the order of the first failure. Created at the first failure only and appended at each one, so it exists also when the run dies later. A new run removes an old one; a `radhydro --restart` keeps it, so that it lists the lost outputs of all the legs of a run. If it cannot be written either (the disk is full), it is tried again at every later failure and at the end, and the paths are then printed on stderr |
| end of the run | `DRIVER: OUTPUT LOST: M output files could not be written (N failed writes); exit code 3. The files are listed in OUTDIR/OUTPUT_FAILURES.txt` on stderr |
| exit code | **3** when the run finished but outputs were lost, in this invocation or (restart) in an earlier leg whose list is in `OUTPUT_FAILURES.txt`. 0 is a run with all its outputs; 1 an error that ended the run; 2 a usage error. With MPI every rank returns the same code (the largest count of any rank) |
| `--strict-output` | the first failed output write ends the run: the line above, the path in `OUTPUT_FAILURES.txt`, then `error: writing PATH failed (--strict-output)` and exit code 1 (`MPI_Abort` with several ranks). Off by default |

The checks cover the open, every write, the flush and the close
(`finish_output`, `include/radray/io.hpp`): a small text file such as
`stats.txt` fits in the stream's buffer, so that a full disk shows only at
the close. Checked: the step directories' fields, `stats.txt` and
`rt_stats.txt`; the `Gas/`, `DM/`, `RT/`, `Ray/` snapshot files,
`DM/stars.*` and `sink.txt`; `Pk/pk.*`; `Diag/ek.*` and `Diag/tdelta.*`;
the movie frames, slabs, `movie/slab.txt` and `movie/frames.txt`;
`levels_slice.*`, `zoom*.txt` and the zoom slices; the tensor dump;
`plane_spectrum.txt`; the catalogues of `write_catalogs`; the ray dumps;
`params_effective.txt`; `hydro_driver`'s `domain_gas.txt` and
`gas_summary.txt`; and the logs that stay open (`Log/ray.log`,
`Log/hydro.log`, `Log/xray.txt`, `timing.txt`, `movie/frames.txt`,
`rt_driver`'s `ray.log`), which are flushed and checked at the end of each
step: a log is reported once per step in which a line was lost, and its
later lines are written again when the disk has room.

Differences from before, all in the default mode:

* A file or a step directory that cannot be **opened or created** during
  the run was an error that ended the run (`cannot write ...`, exit 1). On
  a full disk the open fails as easily as the write, so it is now treated
  like one: reported, counted, exit code 3 at the end. The output
  directory itself and its `Log/`, `Pk/`, `DM/`, `movie/` are still made
  at the start, and a failure there still ends the run at once.
* **No file that looks complete is left**: an output that failed is
  removed (regular files only: never a device or a link), so a missing
  file, not a truncated or empty one, marks the loss. A file that could
  not even be opened was not touched: one of that name from an earlier
  run stays as it was (and is in the list). Not done for the
  logs, which keep the lines written before and after the gap, and not
  for the checkpoints, which have their own atomic write (section 3).
  The files are not written under a temporary name and renamed: a reader
  that looks while a file is being written still sees a partial file.
* The message of a failed write starts with `radray: output error:`
  (it was `radhydro: error: writing ... the file is incomplete`).

### The production job

`tools/hyak/reion_production.slurm` marks a run `DONE` on exit code 0
only. On exit code 3, or on exit code 0 with a non-empty
`OUTPUT_FAILURES.txt`, it writes `$RUN/DONE_OUTPUT_LOST` instead, prints
the list into the job's log, skips the post-processing and exits with 3;
later submissions exit at once with the same message until
`DONE_OUTPUT_LOST` is removed. (The scripts that loop over runs,
`tools/hyak/rt_multicell.slurm` and the `set -e` ones, already stop on any
non-zero code.) To recover the lost files of a finished run, restart from
the checkpoint before the first lost output with the old
`OUTPUT_FAILURES.txt` moved away; the restart is bit-identical.

For a run where a lost snapshot makes the rest worthless, add
`--strict-output` (`EXTRA="--strict-output"` in the job): the run stops
at the first lost file and can be resubmitted from its last checkpoint
once there is room.

### Tests (label `io`)

| test | what |
|---|---|
| `output_write` (`tests/test_output_write.cpp`) | the mechanism: a good write is not counted; a file under a regular file (open fails) and a directory that cannot be made; a regular file cut short by the file size limit, binary and text, is removed; a file that could not be opened is reported and left as it was; `/dev/full` for a binary field, through a link (kept), and for small text whose `fprintf`/`<<` succeed and whose flush fails; a log that stays open; the list in the failure file after each failure; the summary's count; a later leg without failures still returns 3; strict mode throws |
| `output_lost` (`tests/output_fail_check.py`) | `rt_driver` and `radhydro` with links to `/dev/full` in place of fields, `stats.txt`, `rt_stats.txt`, `timing.txt`, `Log/hydro.log`, `ray.log`, and a regular file in place of a step directory: exit code 3, each lost path on stderr and in `OUTPUT_FAILURES.txt` (exactly those), every other file byte-identical to the run without failures; without failures exit 0 and no list; `--strict-output` exits 1 at the first failure and writes nothing after it; a new run in the same directory starts the list afresh |
