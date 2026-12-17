# Zoom-in runs: reionization-driven turbulence (and later magnetic fields) in one region of a cosmological box

*Plan written 2026-10-22 from the user's request and Cain, McQuinn,
Scannapieco, D'Aloisio & Trac 2026 (PRD 113, 023050, "C26"; the user
uploaded the PDF). Nothing here is implemented yet. The decisions the plan
needs from the user are collected in §9; the request itself is recorded in
`docs/PLAN.md`, "Zoom-in turbulence programme".*

## 0. Summary

C26 resolved kpc-scale turbulence in the post-reionization IGM with
uniform 1024³ and 2048³ boxes of 0.25 h⁻¹ Mpc, ionized by plane-parallel
fronts at a chosen z_re. The goal now is the same physics inside a real
reionization simulation: one region of a 40 (or 20) h⁻¹ Mpc box, refined
to ≥ 1024³ cells at ≤ 0.3–0.6 kpc/h, that an I-front from the box's own
sources sweeps through, with the ICs seeded at the region's resolution and
re-usable for repeated, deeper zooms. Later: magnetic fields.

What the code already has (Stages D–F): an AMReX hierarchy for gas, RT
and (through a uniform mesh) gravity, validated to two refinement levels,
running 512³ over 5 klone nodes; a fixed refinement region per level
(`amrex_refine_box`); nested-phase ICs (`--phases-from-ndm`); particles
with a mass component (the star sink); checkpoints and restarts.

What a zoom needs on top, in order of size:

| Work package | What | Size |
|---|---|---|
| WP0 C26 reproduction | the uniform small boxes of C26 in this code: the plane-parallel RT-domain mode (`docs/plane_parallel.md`), the 0.25 h⁻¹ Mpc resolution ladder, E(k) and the turbulence diagnostics; the code-to-code check and the first science (user request 2026-10-22) | 3–4 weeks, in parallel with WP1–WP5 |
| WP1 zoom ICs | hierarchical white noise, nested displacement fields, multi-mass particles, per-level gas files, separate baryon/DM transfer functions, runtime cosmology | 2–3 weeks |
| WP2 static zoom levels | levels tagged by particle mass class (they follow the Lagrangian region), per-level IC read, multi-mass DM in the PM container and the FoF | 1–2 weeks |
| WP3 gravity on the hierarchy (Stage G) | multigrid Poisson per level with particles on their levels; the uniform mesh cannot reach 0.3 kpc/h in a 40 Mpc/h box | 3–4 weeks |
| WP4 RT into the zoom | raise the HEALPix cap (nside 8192 today) so rays can split into 0.3 kpc/h cells 10 Mpc/h from their source; measure; a plane-parallel "beam" boundary only if needed; the coarse-substep rule at 8 levels | 1–3 weeks |
| WP5 physics knobs | preheating floor T_min(z), z_init, Planck cosmology | 1 week |
| WP6 diagnostics | finest-level cube of the region, E(k), eddy turnover, ionization-time field, region selection | 1 week |
| WP7 production and cost | the ladder Z1 → Z3 on klone, scaling data, the proposal | continuous |
| WP8 MHD | kinematic induction with constrained transport first, full MHD second, AMR coupling, seeds | 6–10 weeks, after Z2 |

Rough cost of the target run (1024³ at 0.3 kpc/h, §7): about 10⁵
core-hours and under 1 TB, i.e. days on the group's 1000 klone cores. The
suite the proposal should ask for (several regions, preheating variants,
MHD, one 2048³ convergence run) is a few 10⁶ core-hours.

## 1. What C26 established, and what the zoom adds

C26 (§II–III, Appendix A): a modified RadHydro, plane-parallel rays cast
from the faces of cubic RT domains, 0.25 h⁻¹ Mpc, 1024³ gas, RT and DM
(Δx = 244 pc/h, 2048³ for convergence), from z = 300 with separate CAMB
transfer functions, hydro + gravity to z_re ≈ 7, then I-fronts with
Γ_HI = 3 × 10⁻¹³ s⁻¹ and J_ν ∝ ν⁻¹·⁵ in five bins, reduced c after the
fronts cross, to z = 4. Findings that set the requirements:

* Turbulence appears only for Δx ≲ 0.5 kpc/h (their Fig. 3 bottom, Appendix
  A: Re_num ≈ 2 Δx_turb/Δx_cell must reach ≈ 50 on the driving scale
  Δx_turb ≈ 10 kpc/h × (Δt/100 Myr)). Eq. (A4): the maximum cell size for
  any turbulence before pressure smoothing finishes is ≈ 1.2 kpc/h.
* The driving is the expansion of filaments and minihalos after impulsive
  heating; E(k) follows k⁻⁵ᐟ³ from ≈ 200 Myr after z_re, between the
  sound-crossing scale and the numerical dissipation scale.
* Preheating suppresses it: T_min = 100 K leaves patchy turbulence around
  the massive filaments, T_min = 1000 K removes it (eq. A6).
* The box size is converged at 0.25 vs 0.5 h⁻¹ Mpc; the fronts are
  plane-parallel and instantaneous for the whole box at z_re.

What a zoom in a full reionization run adds, and the proposal's science
case: the front's real arrival time, direction, speed and spectrum
(hardening, the ĉ-limited phase), the large-scale environment of the
region (its density, the bulk flow, the nearby filaments; C26's tiny
boxes are void-like), the self-consistent relaxation during an extended
reionization rather than a flash, and a volume-filling answer by zooming
on several regions chosen from the base run's ionization history. For
magnetic fields it adds the one thing a uniform box cannot: the Biermann
battery at the front itself, with the front's true geometry.

## 2. What exists (inventory, with the gaps that matter)

| Need | Exists | Gap |
|---|---|---|
| Refined gas levels | F1/F2: `amrex_max_level`, tagging on overdensity, sub-cycled hydro with refluxing, `cool_suppress_overdensity`, the sink | levels are density-tagged; a fixed region only through `amrex_refine_box` (one box per level, tests) |
| RT across levels | F3: the coarse substep (`rt_cells_per_substep` = 2^l), split on entry, ghost rule `conserve`, validated with one and two levels (8 sources) | never run beyond two levels; HEALPix `lside_max = 13` (nside 8192, `constants.hpp`): a ray cannot resolve cells smaller than r/8192 (1.2 kpc/h at r = 10 Mpc/h); two levels are rank-dependent at 1e-10 |
| Gravity with refinement | F4: `pm_gas_levels = 1`, every level kicked from the uniform `pm_refine` mesh (2048³ at 512³ gas) | force resolution is the mesh's everywhere: 20 kpc/h at best; Stage G (multigrid on the hierarchy) not started |
| Particles | `pm_level.cpp` container with a type and a mass component (stars), int64 fixed-point deposit, load balancing with the boxes | dark matter is single-mass (`mass` from `N_dm_m_c`), one `Ndm` per run, the FoF counts particles |
| ICs | `tools/ics/make_ics.py`: Zel'dovich at z = 100, one EH no-wiggle P(k), `--phases-from-ndm` (the coarse modes of a smaller run reused) | one uniform grid; one transfer function; the hierarchy only up to the whole-box Ndm; the cosmology is compile-time (`constants.hpp`, the original's Ω_m = 0.27, σ₈ = 0.80) |
| Plane-parallel RT, T_min floor, DC modes | specified in `docs/plane_parallel.md` | not implemented |
| Outputs | `fields_levels = 1` (a plane at the finest resolution), snapshots of the level-0 composite, movies | no cube of a region at the finest level |
| Production | 512³ + 2 levels on 5 nodes (`amr512_runs.sh`), checkpoints every 10 steps (~240 GB), `fesc512_b2.5_uniform` done (13.4 h), `fesc512_b2.5_amr` resumed after the crash fix | the AMR cost probe and the refined run's timing are not in the docs yet |

## 3. The zoom ladder

Base: the production configuration of the f_esc thread, 40 h⁻¹ Mpc, 512³
gas (Δx₀ = 78.1 kpc/h), 1024³ particles, the ĉ schedule, f_esc(z), the
sink. (A 20 h⁻¹ Mpc base saves one level; the 40 h⁻¹ Mpc box keeps the
calibrated sources and a more representative front geometry. User's
call, §9.) Refinement ratio 2; cell sizes and the region that holds 1024³
cells at each level:

| level l | Δx_l [kpc/h] | 1024³ region [Mpc/h] | particle mass, 1 per cell [M☉/h] | role |
|---|---|---|---|---|
| 0 | 78.1 | — | 4.5 × 10⁶ (the 1024³ base particles) | the box |
| 2 | 19.5 | 20 | 5.6 × 10⁵ | buffer |
| 4 | 4.88 | 5.0 | 8.7 × 10³ | **Z1**: 512³ over 2.5 Mpc/h, the machinery test |
| 6 | 1.22 | 1.25 | 136 | **Z2**: 1024³ over 1.25 Mpc/h; C26's "minimum for any turbulence" (eq. A4) |
| 7 | 0.610 | 0.625 | 17 | (optional rung) |
| 8 | 0.305 | 0.3125 | 2.1 | **Z3**: 1024³ over 0.31 Mpc/h; C26's fiducial class (244 pc/h, 1.2 M☉/h) |
| 9 | 0.153 | 0.156 | 0.27 | **Z4**: 2048³ over 0.31 Mpc/h, convergence (C26's 122 pc/h), proposal scale |

"Repeatedly zoom in" is this ladder: every rung is nested in the previous
one and shares every coarser mode of the ICs (WP1), so Z1, Z2 and Z3 are
the same region at increasing resolution, and a deeper rung (Z4, or a
sub-region of Z3 at level 10) is added without regenerating anything above
it. The intermediate levels are thin shells (a pad of 4–8 of their own
cells around the next finer region, §4.2), so the cell count is dominated
by the finest level: Z3 holds about 1.1 × 10⁹ refined cells plus the 1.3 ×
10⁸ base cells, and about 1.2 × 10⁹ particles.

Region selection (WP6): from the base run, by the ionization-time field
(the redshift at which each base cell passed x_HII = 0.5, a new cheap
output) and the density: a mean-density IGM patch far from the massive
halos, ionized at a chosen time by a front from a known direction; later
a void and a filament-crossing patch for the volume-filling question.
**User (2026-10-22): the regions are chosen on both axes, density and
ionization time** (early and late in the base run's history), since the
relaxation and the front's speed and spectrum differ between them.
The region is Lagrangian: its particles at z_re are traced back to the
ICs (the checkpoints hold the particles with their ids), and the zoom's
particle set is their Lagrangian bounding box plus a pad for the
differential displacement (a few 100 kpc/h at z = 4–6; the bulk flow is
followed by the levels, §4.2).

## 3b. WP0: the uniform small boxes of C26 first (user request 2026-10-22)

Before (and alongside) the zooms, reproduce C26's set-up in this code:
0.25 h⁻¹ Mpc uniform boxes, plane-parallel fronts from the faces of RT
domains at z_re, the resolution ladder of their Fig. 3 (bottom), and the
turbulence they found. It needs none of the zoom machinery, only:

* **The plane-parallel RT-domain mode** of `docs/plane_parallel.md`
  (specified from DM20 and C26, not built): rays from chosen faces of
  cubic RT domains, one per face cell per substep, no splitting or
  merging, deleted at the domain's far face; J_ν ∝ ν⁻¹·⁵ in five
  equal-photon bins; the amplitude set by Γ_HI in the source cells
  (C26: 3 × 10⁻¹³ s⁻¹); turn-on at z_re; ĉ reduced after the fronts have
  crossed. On the uniform grid, serial and backend. The open questions
  of that document (cooling in dense gas, one or both faces per domain,
  the Supplemental §C 2 procedure) go to the user; C26's text says the
  fronts come from the domain boundaries and the gas before z_re evolves
  with hydro and gravity only.
* **ICs:** MUSIC in uniform mode (no zoom): 0.25 h⁻¹ Mpc, 64³ to 1024³,
  z_init = 300, separate CAMB baryon and dark-matter transfer functions,
  Planck cosmology, 1LPT: the WP1 converter's uniform case, and the WP5
  runtime cosmology.
* **Physics:** cooling on everywhere (no sink, no 200× suppression: the
  `cool_suppress_overdensity = 0` flag exists), Compton heating (in the
  original), the T_min floor of WP5 for the preheated variants later.
* **Diagnostics:** WP6's E(k), N_τ, PDFs and slices, applied here first.

Rungs, each against C26's published curves (their Figs. 1–3):

| Rung | Runs | Where | Checks |
|---|---|---|---|
| C1 | 0.25 h⁻¹ Mpc at 64³, 128³, 256³, 512³ (Δx = 3.9 → 0.49 kpc/h), z_re = 7, no preheating | one klone node each (hours to a day) | the onset of turbulence with resolution (their Fig. 3 bottom: no k⁻⁵ᐟ³ range above 0.5 kpc/h, one at 0.47), the temperature maps, the sound-crossing bump and its drift |
| C2 | 1024³ (Δx = 0.24 kpc/h), z_re = 7; then T_min = 100 K and 1000 K | the backends on 2–5 nodes (≈ the cost of Z3's finest level, §7) | their fiducial run: E(k) at z = 7.2 … 4, the k⁻⁵ᐟ³ range, N_τ ≈ 1 at z = 4, the suppression by preheating (their Fig. 2) |
| C3 (optional) | 2048³, flash-ionized as in their convergence run | proposal scale | convergence of the dissipation scale |

What it buys: a direct code-to-code check against the modified RadHydro
of C26 (this code is a port of the same original), the diagnostics and
the coupling-interval test (T4, §4.4) in exactly the setting where the
answer is known, a reference for the zooms (a Z3 region in a C26-like
environment should reproduce C2's statistics), and the first science
(preheating and z_re variants) at a cost klone carries alone. C2 is also
the first item of the ACCESS supplement's plan (§8), with Z2 and Z3
following.

Thread prompt: "Read CLAUDE.md, docs/PLAN.md, docs/STATUS.md,
docs/zoom_turbulence.md §3b and docs/plane_parallel.md. Implement the
plane-parallel RT-domain mode behind parameters (defaults unchanged, the
bitwise suite untouched) with the tests listed in docs/plane_parallel.md,
then the C1 ladder on klone and the E(k) comparison with C26 Fig. 3."

## 4. Design

### 4.1 WP1: zoom initial conditions

**Route (user decision 2026-10-22): MUSIC (Hahn & Abel 2011)
generates, a converter in `tools/ics` writes the code's files.** MUSIC already does the hard parts: hierarchical white
noise with a seed per level (the ladder property for free), the nested
displacement solves with padding, CAMB transfer functions with separate
baryon and dark-matter fields, 1LPT (the user's choice) or 2LPT, and
years of zoom validation; rewriting that in numpy would cost two weeks
and reintroduce the failure modes it solved. The user installs MUSIC on
klone (cloud sessions cannot fetch it). The converter maps MUSIC's generic
per-level output (grids of density and velocity per level, particles per
level) onto the code's conventions below; `make_ics.py` keeps a small
built-in zoom (the steps below, 1–2 levels) for the fast-suite problems,
which cannot depend on MUSIC. To check when MUSIC is set up: how it sets
the gas velocity with separate transfer functions, and that its growth
rates match the code's runtime Planck cosmology (item 5).

The steps, whichever tool produces them:

1. **Hierarchical white noise.** Level 0: the base run's draws (the
   `--seed 7 --phases-from-ndm 512` stream of the production ICs, so the
   zoom's box is the base run's box exactly). Level l + 1 over its region:
   draw unit white noise on the 2× grid, subtract each block's mean of 8
   and add the parent's value scaled by 1/√8, so that every block average
   reproduces the parent's noise and the small-scale modes are new. The
   draws of each level are keyed by (seed, level, region origin), so a
   deeper rung later reuses every existing level's draws unchanged.
   (Hahn & Abel's refinement rule; check the coefficient against the paper
   before relying on it.)
2. **Nested displacement and density fields.** Per level: the long modes
   come from the parent's fields interpolated onto the level's grid (band
   limited at the parent's Nyquist), the short modes from an FFT of the
   level's noise on its padded region with the parent's band removed.
   Validate: a zoom that covers the whole box at level 1 must reproduce
   the uniform 2N run's ICs (as `--phases-from-ndm` is validated today, to
   float round-off); the density power spectrum inside the region matches
   the input P(k) to the level's Nyquist; the displacement is continuous
   across the region's boundary; a 2-level nest matches the equivalent
   1-level nest at 4× (the ladder property).
3. **Particles per level:** one particle per cell of the finest level
   covering each Lagrangian cell (mass 8⁻ˡ of a base-cell particle, or
   8⁻ˡ⁻¹ with 2× particles as the base run has), written as one `xv_dm`
   stream per mass class with the class's mass in a header file; ids
   encode the class.
4. **Gas per level:** `u_gas.init.L<l>` on the level's region grid
   (density, momentum, kinetic energy as now), read at the first regrid
   (WP2).
5. **Transfer functions and cosmology.** Separate baryon and dark-matter
   transfer functions from a CAMB table supplied by the user (the cloud
   cannot fetch them; `docs/plane_parallel.md`), 1LPT (user decision),
   z_init a parameter (C26 used 300; the gas Jeans-scale structure of a
   cold IGM starts earlier than our z = 100). Planck parameters (user
   decision) need the cosmology
   to become a runtime parameter set in the code (`constants.hpp` holds
   the original's float literals as `constexpr`; the defaults stay the
   original for the bitwise tests, `omegam`, `omegab`, `hubble0`, `sigma8`,
   `ns` as `params.txt` keys): a small but wide change (cosmology.hpp, the
   rates' units, the halo units, the IC tool).

Sizes: a level-8 region of 1024³ with a 128-cell pad is 1280³ complex
arrays, about 35 GB per field in double; the generator runs on one klone
node in an hour, like the 1024³ ICs today (293 GB, 10 min).

**Status (2026-10-23, thread D, branch `zoom-ics`):** built as
`tools/ics/music_convert.py` (MUSIC's generic HDF5 → `xv_dm.init`,
`u_gas.init`, `u_gas.init.L<l>`, `xv_dm.L<l>`, `ics_levels.txt`) and
`tools/ics/music_ladder.py` (the ladder's configurations), with T0, the
ladder check and a fast-suite zoom (`tools/ics/music/README.md`; decisions
in `docs/PLAN.md`). Two corrections to the text above: MUSIC2 constrains a
level's noise to its parent by Fourier splicing over the level's patch,
not by the block-mean rule of step 1, so the ladder property needs every
rung to put each shared level on the same grid (the generator does); and
the fast suite uses a committed MUSIC zoom (895 KB) instead of a built-in
nest in `make_ics.py`. The amplitude and velocities follow the code's
growth (step 5): with CAMB's velocity columns the CDM moves at 0.92× the
code's growing mode at z = 300 and the gas lags (0.74× at k = 50 h/Mpc,
0.06× at 2500), CAMB's physics rather than the code's single-fluid growth.

### 4.2 WP2: static zoom levels

* **Tagging by particle mass class** instead of fixed boxes: a level-l
  cell is tagged when it holds a particle of class > l (the Enzo and
  RAMSES "must-refine particles" rule). The levels then follow the
  Lagrangian region through its bulk flow, the pad of each level is the
  particles' own spread, and a coarse particle inside the finest region
  is the standard contamination diagnostic (count and report it every
  step). **Each level is the bounding box of its tags** (plus the
  nesting buffer; user decision 2026-10-31, `docs/PLAN.md`): one
  rectangle per level, so the level solve's multigrid coarsens to a few
  cells and no irregular level arises, at the price of the cells between
  the region and its box. `amrex_refine_box` stays for the tests; density tagging stays
  available in addition (off by default inside the zoom: the finest level
  must be uniform for the turbulence measurement, as in C26).
* **Proper nesting:** `amrex_n_error_buf` and AMReX's `n_proper` give the
  shells; the IC pad (§4.1) must exceed the buffer of every level.
* **Per-level ICs:** at the first regrid the new levels are filled from
  `u_gas.init.L<l>` where the file covers them and from the parent
  elsewhere (today: always from the parent).
* **Multi-mass dark matter:** the container's mass component (today 1
  for DM, the stars' mass otherwise) carries the class mass; the deposit
  already weights by mass; `summarize_dm`, the host mirror, the
  checkpoint (version bump) and the FoF (mass-weighted, with the
  minimum halo mass a mass, not a count) follow. The serial PM
  (`src/pm.cpp`) is left single-mass: zooms run on the backends only.
* **Sources:** the halo finder sees halos of a few 10⁴ M☉ in the zoom;
  the source model keeps its global mass floor (`tvir_min`, the
  abundance-matching range), so the zoom adds no sources below the base
  run's floor. Sources inside the region that the base run already has
  must be the same objects (check the catalogue across the ladder).

**Status (2026-12-10, branch `zoom-levels`): implemented behind
`zoom_levels = 1`** (default 0; nothing changes without it). What a zoom
run does, and the parameters:

* `zoom_levels = 1` reads the zoom set of §4.1 from the `ics` directory
  (`ics_levels.txt`, `xv_dm.L<l>`, `u_gas.init.L<l>`; reader in
  `src/zoom_levels.cpp`). It needs `pm_backend = amrex`, `amrex_state = 1`,
  `pm_refine = 1` and `Ndm = N`, and is refused otherwise; the serial PM
  stays single-mass.
* **Multi-mass dark matter.** The particles are the base particles not
  under level 1, then class 1, 2, …; the class follows from the particle
  index (`ParticleClasses`), and the container's mass component carries
  the class weight (8⁻ˡ; 0 in a single-mass run, whose arithmetic is
  unchanged). The deposits of the PM, the momentum check and the level
  solve weight by it. The host mirror and the snapshots hold all the
  particles in that order; `summarize_dm` averages over particles (not
  mass-weighted); the P(k) outputs are skipped. The checkpoint is version
  11 with the class table when there are classes, and version 10 byte for
  byte otherwise.
* **Tags** (`zoom_tag = 1`, the default in a zoom): before every hydro
  call the PM finds, per level and axis, the shortest periodic arc that
  holds every cell with a particle of a finer class, and the hydro tags
  that box; `amrex_n_error_buf` and AMReX's nesting add the shells. The
  density criterion is off unless `zoom_density_tag = 1`;
  `amrex_refine_box` still acts.
* **Density levels inside the zoom (`zoom_density_level`, 2026-12-13,
  branch `zoom-amr-cost`).** With `zoom_density_tag = 1` the density
  criterion acts only on the levels ≥ `zoom_density_level` (default 0:
  every level, the behaviour without the key). For density-only levels
  inside a zoom, set `amrex_max_level` above the finest zoom class and
  `zoom_density_level` to that class. The threshold is still
  `amrex_refine_mass` × 8^l relative to the base cell. A value > 0 also
  confines the density tags to the zoom. On level l they are cut to the
  tag box of level min(l, fz) refined to level l, where fz is the finest
  level with a tag box. That box loses `amrex_blocking_factor` + 2
  `amrex_n_error_buf` cells of the finest zoom level on every face.
  Without the margin, a dense cell near the face of the finest zoom level
  grows that level and its parents at every regrid, through AMReX's
  proper nesting. Test: section 3d of `tests/zoom_levels_check.py`.
  Several zoom regions (`zoom-multi`) have no single tag box, so a run
  with several regions and `zoom_density_level > 0` is refused at
  start-up. The cost of these levels is in §7, "Density levels inside
  the zoom".
* **The trimmed box and the periodic boundary (user decisions
  2026-12-10).** `zoom_tag_trim` (default 0.01): each level's box may
  leave out that fraction of its tagging particles along each axis, half
  at each end, so the box holds 99 % of them per axis and a few stray
  particles do not stretch the level; the box still follows the region's
  bulk flow. The trimmed boxes are cut to their parent's, and 0 gives the
  box of every particle. On a level N cells wide with no strays the trim
  takes about 0.005 N cells off each face (5 at 1024; 0.001 gives half a
  cell). T2 with the default: level 2 stays at 80³ = 512 000 cells and
  level 1 at 48³ from z = 100 to 5 (743 424 cells and the whole box along
  two axes without the trim), 99.82 % of the finest class inside at the
  end, the comparison with the uniform run unchanged (0.078 fine cells
  rms in the inner half, gas mass 0.9985, 21 of 21 halos). A tag box
  that crosses the periodic boundary (after the trim) stops the run: a
  level cannot wrap, and the two rectangles it would need are not tested
  with the level solve; shift the box at IC time so that the region lies
  in its interior. `amrex_zoom_levels` checks both (one stray particle;
  the classes moved by half the box).
* **The levels' gas** (`zoom_gas_ics = 1`): a run from initial conditions
  makes all its levels at the first regrid, sets their cells from
  `u_gas.init.L<l>` where the file covers them (the parent's interpolation
  elsewhere), and averages the levels down onto their parents.
* **Contamination**, every step, in `step_NNNN/zoom.txt` and one log line:
  per class the particles inside the finest level, their total, and those
  inside the bounding box of the finest class; with every field output
  also one plane of the gas levels at the finest resolution
  (`zoom_gas_slice.bin`), restricted to the refined region (the bounding
  box of level 1 in the plane, so its size follows the region and not the
  box) and by default through the middle of the finest level.
* **FoF**: two particles are friends within b times the spacing of the
  finer of their classes (`fof_partition_classes`); centre, velocity, mass
  and the SO profile are mass-weighted; a halo needs `fof_min_npart`
  members and a mass of `fof_min_mass` (M☉), which defaults in a zoom to
  `fof_min_npart` base particle masses. `find_halos --zoom ICSDIR
  [--min-mass M]` does the same on a snapshot.
* **Sources: checked, no change needed.** The source model acts on the
  catalogue's masses (`tvir_min`, `m_min`, the abundance-matching range)
  and never on particle counts, and with the default floor above the
  zoom's catalogue holds no halo lighter than the base run's lightest, so
  the zoom adds no source below the base run's floor. Whether the sources
  in the region are the same objects as the base run's is for the ladder
  (not tested here: T2 has no sources).

Tests: `amrex_zoom_levels`, `amrex_zoom_levels_ranks` (1, 2, 3 ranks byte
for byte), `amrex_zoom_levels_restart` (bit-identical) in the fast suite
on the committed MUSIC zoom; T2 as the nightly `amrex_zoom_t2`
(`tests/zoom_t2_check.py`), numbers in `docs/STATUS.md`. Two findings for
the runs: (i) the levels are the bounding box of the *displaced*
particles, so the finest level always holds particles of the next class
in its outer cells (the box is larger than the Lagrangian region, and the
blocking factor rounds it up), and the box grows as stray fine particles
leave: in T2 (10 Mpc/h, z = 100 to 5) level 2 grew from
80³ to 96 × 88 × 88 cells for a 64³ region, and level 1 from 48³ to
64 × 56 × 64, the whole box along two axes, because a few particles of
class 1 travelled 3 to 4 base cells; a box that ignores the strays (the
cells with fewer than a few such particles, or a percentile box) would
keep the levels at their initial size and is not implemented; the pad of §4.1 has to cover that, and "coarse
particles inside the finest level" is not zero even for clean initial
conditions (the count inside the region of interest is the one to
watch). (ii) A region across the periodic boundary gives two rectangles
per level, since the domain is not shifted. The design choices that were
not the user's are listed in `docs/PLAN.md` ("Static zoom levels, WP2").

#### Several disjoint regions per level (design, 2026-12-13, branch `zoom-multi`)

The target geometry (user, 2026-12-11): a 20 Mpc/h base, one ~5 Mpc/h
region refined to about level 4, and inside it 2–4 separate deep
sub-regions of 0.5–1.25 Mpc/h at levels 6–7, uniform at the finest level.
Until now a zoom had one region per level. The design, piece by piece; the
choices that are not the user's go to `docs/PLAN.md` ("Several zoom
regions") as unconfirmed.

* **The patch tree.** A zoom set may hold several *patches* per level: each
  a rectangle of that level with one parent patch on the level above (the
  base is patch 0). A deep sub-region is a chain of patches; the shared
  ~5 Mpc/h region is one patch per level. Patches of one level must not
  overlap (two sub-regions that overlap are one region).
* **File format, backward compatible.** `ics_levels.txt` keeps its
  `[level l]` blocks (patch 0 of level l); further patches of the level
  follow as `[level l patch q]` blocks, with `parent = p` (the parent's
  patch index on level l − 1; default 0). A level with one patch keeps the
  file names `xv_dm.L<l>`, `u_gas.init.L<l>`; with several, each patch has
  `xv_dm.L<l>.p<q>` and `u_gas.init.L<l>.p<q>`. The mass class stays the
  level: class l is the patches of level l in patch order, so
  `ParticleClasses` (first index and weight per class), the FoF, the
  deposits and the kicks do not change. A table of patches (first particle,
  level, parent) is added to `ParticleClasses` and to the checkpoint
  (version 13) **only when some level has several patches**; an existing set
  has none, and every existing run is byte-identical by construction (the
  old code paths run).
* **ICs: one MUSIC run per sub-region on shared grids, merged by
  superposition.** MUSIC builds one nested box per level, each coarser grid
  derived from the finest (halve, pad, round; `mesh.hh`), and constrains a
  level's noise to its parent over the level's whole grid, so the noise of a
  level depends on its grid (§4.1). Per-region runs therefore share their
  outer levels only if those levels have *the same grids* in every run, which
  MUSIC cannot be told. Route: a small patch to MUSIC (`ref_level_grid[l]`:
  the grid of a coarser level given explicitly, refused if it does not
  contain the grid MUSIC derives from the finer one), kept in
  `tools/ics/music/` and built into our own copy (the user's install is not
  touched). The generator writes run 0 (the shared region alone, levels to
  L_s) and one run per sub-region (its chain from L_s + 1 to its levelmax,
  the shared levels forced to run 0's grids), all with the same seeds and
  `no_shift`. The shared levels' noise is then identical in every run; their
  δ fields differ only under each run's deep region (MUSIC's restriction of
  the finer level), and their displacements and velocities by the
  long-range Poisson response to that restriction. The converter merges the
  raw MUSIC fields (float64, before the code's units): on the shared levels
  F = F_0 + Σ_R (F_R − F_0), which is the joint hierarchy's field to linear
  order (exact for δ; MUSIC's fields are linear in the density); the deep
  patches are copied from their runs unchanged, so each equals the
  single-region IC of its sub-region bit for bit. The neglected cross term
  (region B's far-field response on region A's fine patch) is measured and
  reported. Rejected: one MUSIC run over the bounding box of all sub-regions
  (a 5 Mpc/h level 7 is 16 384³ cells); writing our own nested generator
  (§4.1 steps 1–2; weeks); MUSIC's `region = multibox`, which only marks
  particles inside one bounding hierarchy.
* **Tagging per region, from the patch tree.** For each level l the tags
  are one box per patch of level l + 1: the trimmed shortest periodic arcs
  (as today, `zoom_tag_trim` per region) of the particles of that patch and
  its descendants (classes > l), cut to the parent region's box. Using the
  IC patches rather than connected components of a 3-D occupancy keeps the
  attribution exact when regions approach, and a stray particle cannot
  bridge two regions. **Merging rule (explicit):** two boxes of a level are
  replaced by their bounding box when, after growing each by
  `amrex_n_error_buf` and rounding out to `amrex_blocking_factor / 2` cells
  of the tagged level (what AmrMesh does to the tags before clustering them),
  they overlap, or the bounding box is at least `amrex_grid_eff` covered
  (AMReX's own clustering criterion: so the code's regions and AMReX's
  grids agree); repeated to a fixed point. Boxes that only touch (a face,
  an edge or a corner) without passing the efficiency test stay two boxes
  (user decision 2026-12-13: two regions drifting into contact at a corner
  would otherwise become one bounding box several times their volume on the
  finest level); radhydro says so once per pair (`zoom: the regions of
  patches p and q touch on level l`). Such a pair is one connected,
  non-rectangular component for the level solve, which then coarsens less
  but stays correct. The regions are meant to be placed far enough apart
  that this does not happen (user, 2026-12-13).
  Contamination is reported per finest region (leaf patch).
* **Gravity: one level solve per connected region.** The level solve has
  Dirichlet data from the parent on the level's boundary, so the connected
  components of a level (boxes grown by one cell, periodic images
  included) are independent problems: solving them one at a time is the
  same problem as solving them together, and each component that fills its
  bounding box agglomerates and coarsens to a width of 2 as a one-region
  level does (`docs/stage_g.md` §1, §5.1), where the joint level is coarsened
  only log2(bf) − 1 times and leaves a bottom grid of the regions' size.
  Behind `pm_level_regions` (−1 by default: on for a zoom set with several
  patches, off otherwise; 0 or 1 to force). A level with one component takes
  the old path byte for byte. Padding to the bounding box (16 384³ for two
  level-7 regions 5 Mpc/h apart) is rejected.
* **Hydro and RT** work on any BoxArray; the deep RT's per-region nesting
  check and the restart fix come from PR #59. The zoom gas slice (user
  design, 2026-12-13): with several regions and the default plane, per
  leaf region k (a connected region of a level with no finer level inside,
  so regions of different depths each get one) one plane through its
  middle, written on every level l from the leaf's own down to the base as
  `zoom_gas_slice.r<k>.L<l>.bin`: the bounding box of the level-l region
  holding the leaf, at level l's resolution, the finer regions in it
  binned to that resolution (the levels' conservative average-down:
  volume-averaged density, momenta and energies, so velocities and
  temperatures derived from them are mass-weighted); the base slice is the
  whole plane. The last component marks the finest level under each cell.
  For the target geometry (512³ base, a 5 Mpc/h region to level 4, 1 Mpc/h
  regions to level 7) one leaf's stack is about 0.3 GB at level 7, 0.08 GB
  at 6, 0.02 GB at 5, 0.12 GB for the shared region at level 4 and less
  below, against 7.5 GB for the shared region at level 7 resolution (the
  first build's window, which also overflows 2^31 values above ~5.3 Mpc/h).
  One region keeps today's single file; `zoom_slice_stack = 1` gives it
  the stack too. (Open
  PR #58's movie plane has the same default and the same problem: noted
  there, not fixed here.)
* **Tests.** Python unit tests of the merge and of the multi-patch reader
  data; `zoom_from_uniform.py` with several regions (numpy only) for a fast
  two-region radhydro test (classes, tags, contamination, restart, ranks);
  the MUSIC check (label `music`, with the patched binary); a 64³ two-region
  run with RT on klone: restart and thread-count identity, the level solve's
  convergence with and without `pm_level_regions`.

**Status (2026-12-13, branch `zoom-multi`, not merged).** Built and tested
except the MUSIC route:

* *Done:* the patch tree in `ics_levels.txt` and `ParticleClasses`
  (checkpoint version 13 only with patches); the level ICs from every patch's
  gas file; the tags per IC patch with the merging rule
  (`zoom::region_tag_boxes`, `merge_region_boxes`, AMReX-free, in
  `src/zoom_levels.cpp`; the occupancy per patch in `pm_level.cpp`); the
  periodic-boundary refusal per region box; `pm_level_regions`
  (`src/amrex/box_components.hpp`: components by union-find over boxes grown
  by one, periodic images included); `zoom.txt` lines `patch`, `rtags l k`,
  `region l k` (the hierarchy's connected regions) and `leaf q` (per finest
  region: the base, coarser and own classes inside its region and its tag
  box); per leaf region the nested slices of one plane
  (`zoom_gas_slice.r<k>.L<l>.bin`, `zoom_gas_slice.r<k>.txt`: each level's
  region at its own resolution, the finer ones binned; as first built the
  window was the level-1 region at the finest resolution, replaced on the
  user's design); the timers line lists each region's cells, multigrid
  depth and bottom width.
* *ICs for tests:* `tools/ics/zoom_from_uniform.py --region A --region B
  [@L]` cuts several regions from a uniform fine field: each region's chain
  by MUSIC's halve-pad-round rule, grids of a level that overlap or touch
  merged into one patch (so close regions share their coarser levels). One
  region writes the files of before byte for byte.
* *Tests:* `zoom_regions_unit` (C++: arcs and trim, the merging rule
  including transitivity and the efficiency criterion, the tag boxes of two
  regions under a shared level 1 and the cut to the parent, the multi-patch
  reader and its refusals); `amrex_zoom_regions` (base 32³ from a 128³
  Zel'dovich field, two regions at level 2 under one shared level-1 patch:
  each level-2 patch and the base files byte-identical to the region cut
  alone; the classes' mass exactly 32³; two tag boxes on level 1, two
  separate level-2 regions of 32³ each, no base particle inside either; a
  slice per region; the level solve per region against one solve over the
  level: gas density equal to 2.4e-7, level 2 converging in 8 instead of 12
  V-cycles to a residual of 7.7e-12 instead of 2.4e-11); from its problem 1,
  2 and 3 ranks, 1, 2 and 4 threads byte-identical and a bit-identical
  restart (`amrex_zoom_regions_ranks|threads|restart`).
* *Not done:* the MUSIC route above (the `ref_level_grid` patch, the
  per-region runs and the superposition merge in `music_convert.py`, the
  cross-term measurement). Until it exists, a multi-region production set
  cannot be generated: `zoom_from_uniform.py` needs the uniform field at
  the finest level. Nor the 64³ RT run beyond the 32³ test.

### 4.3 WP3: gravity on the hierarchy (Stage G)

The uniform `pm_refine` mesh stops at 2048³ (20 kpc/h in 40 Mpc/h); the
zoom needs the force at 0.3 kpc/h. The route in `docs/ROADMAP.md` §6:

* Level 0 keeps the FFT (periodic, bitwise today).
* Level l ≥ 1: particles live on the finest level covering them (AMReX's
  `AmrParticleContainer` redistribution by level), CIC deposit on the
  level, plus the gas of the level; solve lap φ_l = (2a/3) δ_l with the
  Dirichlet boundary from φ_{l−1} interpolated (the level solve of Enzo
  and RAMSES) using AMReX's `MLMG` with `MLPoisson` (cell-centred); the
  force by the 4-point gradient as the PM does; the kick per level on
  its own cells (the F4 structure stays). Nyx's composite multigrid
  solve is the alternative; the level solve is simpler to validate
  bitwise across ranks and matches the sub-cycled hydro.
* Determinism: the multigrid residual norm is a reduction; use AMReX's
  fixed-iteration mode or a deterministic reduction so the result is
  rank-independent (the project's rule 5).
* Validation: the Ewald single-particle test of `docs/pm_refine.md` on a
  level; the refined-everywhere run against the uniform 2N run (the
  `pm_gas_levels` equivalence test, now with the level solve); a small
  zoom (32³ base, 2 levels) against the uniform 128³ run: halo masses
  and positions inside the region, gas density profiles; momentum
  conservation.
* **Done (Stage G, `docs/stage_g.md`), with one gap (user decision
  2026-10-29):** the level solve kicks every level once per base step;
  the fine levels need gravity on their own, finer timescale. Next in
  WP3: the PM sub-cycled per level (each level solves and kicks at its
  own step, as its hydro sub-cycles), before Z2.
* **Gap closed 2026-10-31 (`pm_level_subcycle = 1`, `docs/stage_g.md`
  §6):** every refined level kick–drift–kicks in each of its hydro
  substeps, solving at its own times with the parent's potential
  interpolated in time; particles change level at the end of the parent's
  substep; level 0 keeps one kick per base step. An orbit inside level 2
  conserves energy 77× better; a collapsing halo's profile matches the
  uniform fine run to 0.8 % (8.8 % with one kick per base step); T1's
  inner-region error halves. Cost at Z1/Z2 to be measured (the klone
  128³ profile first). Phase 2, each level's substep count from its own
  CFL limit instead of always 2 (at Z3 ~100× fewer finest substeps when
  the base step is short), needs no change on the gravity side and waits
  for the user.

### 4.4 WP4: the RT into the zoom

* **The HEALPix cap.** `lside_max = 13` (nside 8192, int32 pixel indices
  from the original's ray type). A ray from a source at r must have
  nside ≳ r/Δx to deposit at the cell scale: at r = 10 Mpc/h that is
  3 × 10⁴ for Δx = 0.3 kpc/h (level 8) and 8 × 10³ for 1.2 kpc/h (level
  6). Z2 sits at the cap, Z3 beyond it. First step: `lside_max` 16–17 with
  64-bit pixel indices in the ray structs (both encodings), the NESTED
  routines checked at that depth (`healpix_hd.hpp` ports HEALPix 3.11,
  which handles int64), the merge bins untouched. The split-on-entry
  rule then carries the validated F3 machinery into every level.
* **Count and cost.** The number of rays needed to cover the region at
  the fine cell scale is (L/Δx)² per occupied direction, about 10⁶ ×
  (number of bright directions) ≈ 10⁸–10⁹ in flight at Z3 for as long as
  the region is being ionized, at 140 B (or less with `rstruct`) and 2 µs
  per ray-substep: 10²–10³ core-s per substep, tens of GB. Measured at
  Z1 and Z2 before Z3. After overlap the merge criterion thins them.
  **User (2026-10-29): about 10 rays per fine cell** (the per-level ray
  budget `nray_max_factor` × cells, as the 512³ runs held ~11 per base
  cell): the cost is then the upper estimate, every fine cell crossed by
  ~10 rays per substep at ~0.25 µs per cell crossed.
* **If that is too many: beams at the zoom boundary.** Rays entering a
  chosen level are binned per face cell and direction and re-emitted as
  non-splitting parallel rays, which is exactly C26's RT-domain scheme
  with the incident flux supplied by the coarse rays instead of a fixed
  Γ_HI (photon conserving by construction; the geometric 1/r² dilution
  across the region, 5–20 %, is then approximated per beam from its
  origin distance). This is a new flag and a new validation against the
  splitting rays on Z1; build it only if the measurement asks for it.
* **The coarse-substep rule at 8 levels.** Rays cross 2⁸ = 256 fine
  cells per base substep. The Stage F decision (one coarse substep, no
  transport sub-cycling) was taken for two levels and dense gas; in the
  zoom the front's passage is the measurement. C26's fronts crossed
  their domains at full c and the paper's Appendix A ties the turbulence
  to the heating impulse, not to the front's internal structure, so a
  front smeared over a fraction of a base cell per substep may be
  acceptable, but it must be shown: run the uniform plane-parallel
  problem at `rt_cells_per_substep` = 16, 64, 256 (the infrastructure of
  `docs/rt_multicell.md`) and compare the front's temperature and
  ionization profiles and the post-front E(k) at the level of C26's
  Fig. 3. If it fails, the options are a larger ĉ while the region is
  crossed (the schedule by ionization state exists; a zoom-aware
  trigger is a few lines) or transport sub-cycling inside the zoom
  levels only, which reverses the Stage F decision there (§9).
* **Spectrum:** the base run's 5 Pop II groups carry over.
* **Speed of light (user, 2026-10-22): a slow ĉ such as 0.1c is
  acceptable, under the condition that light crosses the smallest
  subregion more slowly than sound crosses one of its cells,
  L/ĉ > Δx/c_s, so that the gas can respond while the front sweeps the
  region.** With L/Δx = 1024 on every 1024³ rung and c_s = 20 km/s in
  the heated gas, that is ĉ ≲ 1024 c_s ≈ 0.07c: 0.1c misses it by 1.5×,
  0.05c meets it with margin, and a 2048³ rung (Z4) allows 0.14c. The
  ĉ schedule by ionization state can carry a zoom-aware entry (a lower
  ĉ while the region is being crossed), and a lower ĉ is cheaper (the
  substep count scales with ĉ).
* **The RT–hydro coupling interval is the real constraint, and today it
  is the hydro step.** The RT runs all its substeps inside one hydro
  step and the hydro of every level follows; the base step is set by
  `ra_max` (da/a ≤ 0.1) and the base-cell signal, 50–100 Myr at z ≈ 6–8
  (the 512³ runs take ~55 steps from z = 100 to 5.5), in which light at
  0.1c travels 16–24 Mpc/h and a front 1–3 Mpc/h: the whole zoom region
  is ionized and heated within one step and relaxes only in the next.
  C26's uniform boxes couple every cell-crossing of light. So the
  condition above only buys something together with a short coupling
  interval while the front is in the zoom. Two cheap parameters, both
  default-off: a cap on the hydro step in Myr (`dt_max_myr`, next to
  `ra_max`), and a cap in RT substeps per hydro step, down to one
  (hydro step = the light crossing of a base cell at ĉ: 0.46 Myr at
  0.1c and z = 7, about 17 finest-level CFL steps at Z3, 200 hydro
  steps during a 100-Myr passage). Coupling at the finest CFL step
  itself would need RT substeps shorter than a base-cell crossing (rays
  crossing ~15 fine cells), i.e. transport sub-cycling in the zoom, the
  Stage F question again. The T4 test decides how short the coupling
  must be: the uniform plane-parallel problem with the heating applied
  in one lump per 100, 10, 1 and 0.1 Myr against the per-substep
  coupling, compared on the post-front E(k) and the filament expansion.
  The base-level overheads per hydro step (FoF by time already, the
  summaries, `post_rt`) multiply with the step count and are to be
  measured at Z1.

**Status 2026-12-10: the cap is a parameter (branch `zoom-healpix`; the
first step above).** `ray_lside_max` = 13 (default, the original) to 17
(nside 131072). The 64-bit pixel index is packed into the two int32 words
the ray record already has (nside in the low 20 bits of the first, the
index's bits above 2³² over them), so the record stays 80 bytes and with
the default cap every stored word, checkpoint, `Ray/` file and MPI buffer
is the original bit for bit (the fast suite, the live Fortran comparisons
included, passes unchanged). `healpix_hd.hpp` has the 64-bit NESTED
routines next to the original 32-bit ones (which nside ≤ 8192 still
uses): the round trips, the parent/child relations and the children's
directions against the pixel size are tested at levels 14–17 and against
healpy (`healpix_deep`, `healpix_vs_healpy`). Checkpoints take version 12
only when the cap is raised, ray dumps an 8-byte `ipix` only then.
`ray_encoding = rstruct` and the `ray_quant_*` research encodings
refuse a cap above 13. The merge bins (`nside_merge` ≤ 4, 192 cones) do
not involve the cap; a merged ray takes the level of its distance, now up
to the cap. The design choices are in `docs/PLAN.md` (open for the user).

*What the cap is.* A ray that reaches nside = 2^cap is deleted (the
original's rule, kept): the cap is a horizon at r_max(2^(cap−1)) cells of
the level the ray is on, 4003 cells at 13, and on level l that is
4003/2^l base cells from the source. Beyond it the photons are lost, not
under-resolved. At 17 the horizon is 6.4 × 10⁴ cells of the level: 20
Mpc/h at Δx = 0.3 kpc/h (level 8, Z3) and 80 Mpc/h at 1.2 kpc/h (level 6,
Z2); at 16 half of that.

*Measured (the tests `ray_cap`, `amrex_ray_cap`, `amrex_ray_cap_full`; a
source in a periodic 8³ box that it ionises at once, so that the photons
circle the box, `nside_merge = 1`).* After 9776 cells of travel the
original cap has deleted 34 % of the photons ever emitted (in flight 0.67
of the cap-17 run's; 19 % after 7336 cells, 2.7 % after 4894), with
`ray_lside_max = 17` the deficit stays below 0.9 % (the faint-ray cuts),
with rays at nside 16384 and pixel indices beyond 2³¹; the first step
(2448 cells) is byte-identical between the caps. The cap-17 run is
byte-identical on 1, 2 and 3 ranks and 1 and 2 threads on the AMReX
backend (RT only and in the full loop, checkpoints included) and through
a restart from a checkpoint that holds rays above nside 8192, on another
rank count; a run with the default cap refuses that checkpoint. Rays per
cell: 25 (12 cones per cell from `nside_merge = 1`, the pool at 64 per
cell).

*Two refined levels: the cap-13 puzzle, explained (2026-12-11, branch
`zoom-rt-deep`).* The nightly `amrex_ray_cap_full_amr` puts two levels
around the source of a 16³ box (level 1 over 8³ base cells, level 2 over
the source's cell). If a ray's r were its distance in the cells of its
level, the original cap would delete it 4003/2^l base cells from its
source. Measured after 7000 base cells of travel: the original cap has
deleted only 1.5 % of the photons in flight (0.985 of the cap-17 run's),
and with `ray_lside_max = 17` no ray above nside 8192 is on any level at
a step's end (rays per cell at the step ends: 31 base, 6.7 level 1, 1.8
level 2). The cause, measured with temporary counters at each step's end
(cap 17, step 8): **r is the split radius, not the distance.**
- The base level merges 7.7 million rays a step (none merge on the
  levels; level 1 has 3.6 million splits and 11.5 million splits on
  entry). Each merge sets r from the merged rays' photon-weighted radius
  and the nside from that r (`merge_finish`).
- Rays entering a level carry that r times 2 and are split on entry from
  it.
- So the photon-weighted mean r is 590 (base), 1030 (level 1) and 1890
  (level 2) level cells, the largest 5900, 7600 and 3400, after 7000 base
  cells of travel.
- Beyond the original cap's r_max(4096) = 4003 at a step's end: 0.004 %
  (base), 0.08 % (level 1) and 0 (level 2) of the photons. The rays in
  between are what the original cap deletes: 1.5 % in all.

Nothing is wrong. Merge and split are the original's rules, and the cap
binds on the levels only as far as merging lets r grow. The test now
checks the explanation: cap 13's loss between 0.5 % and 5 %, and every
level at nside 8192 with none above (`tests/ray_cap_full_check.py`
`--amr`). For the zoom runs this means the cap is not the limit of the
deep levels; the transport was (below). The identities hold too: 1, 2
and 3 ranks, 1 and 2 threads, the restart on another rank count.

*Cost at the default cap* (`lognormal_16src`, RT only, one thread, the
best of 5, before → after): the two ray-tracing passes 1.103 → 1.092 s
(serial, legacy), 1.018 → 1.025 s (serial, `legacy_rt = 0`), 1.872 →
1.876 s (AMReX backend); all RT timers 1.620 → 1.593, 1.564 → 1.565,
2.849 → 2.847 s: no change within the run-to-run scatter (1–3 %). Bytes
per ray unchanged (80 in the pool and the particles, 88 in the legacy
`Ray` record). Peak memory: 26.1 MB serial before and after; AMReX
211.1–211.3 MB before, 211.1 MB in one and 212.5–212.8 MB in four of the
five runs after (+0.7 %, not from the rays, whose count and size are the
same; not traced).

*T3, in part (2026-12-10/11).* `tools/hyak/rt_amr_ifront8.slurm` with
`LEVELS=3` (level 3 over 4..11 × 8..15 × 8..15 around source 1, 64³ cells
of the 256³ grid; `ray_lside_max = 14` for the census, which changes
nothing here: the deepest nside is 1024): 10 steps to x_HII,V = 0.68 in
287 s on 8 ranks × 2 threads. The uniform 256³ reference reached step 6
of 10 in 1.7 h on the same cores before the allocation ended. On the
common steps 3–6 (x_HII,V to 0.22) `ifront_multi.py --check` passes:
against 256³ the refined run is off by 4.8–5.4 % in x_HII,V where the
uniform 32³ run is off by 5.4–6.2 %, the photons in flight by 7–12 % (the
same as the base run), the front radii by at most 0.11 base cells (the
base run: 0.11), no jump; source 1, inside the levels, has R = 4.148,
4.859, 5.455, 6.038 against 4.122, 4.832, 5.410, 5.990 at 256³ and 4.170,
4.921, 5.520, 6.099 at 32³. Steps 7–10, where the fronts overlap, are not
compared: that needs the 256³ run to its end (a few hours on 32 cores).
*Rays per cell in that run* (step ends; the last step, and the mean over
the steps in parentheses): base 9.7 (3.5), level 1 13.4 (5.1), level 2
8.1 (2.7), level 3 3.3 (1.0), 2.0 million rays in all, most cells still
neutral. So the user's budget of ~10 rays per fine cell is not exceeded
on three levels while the fronts are inside them; the number for an
ionised deep region is not measured. Two limits of the RT
levels as built would stop Z2 and Z3 before the cap does: a level moves
its rays 2^l cells per coarse substep, its ghost region is that plus one
cell on every box (ten float and thirteen 64-bit components), and the
kernels' path arrays hold 16 cells per substep, so level 5 and above with
`rt_cells_per_substep = 1` is now refused with a message (before, there
was no check). Six to eight levels need the transport sub-cycled inside
the zoom levels or the beams above.

#### Deep levels: `rt_level_cells_max` (2026-12-11, branch `zoom-rt-deep`)

**The limit, with line references.** File:line references are to
`zoom-healpix` 8c2efda2.
- The coarse substep is a base-cell light crossing at ĉ times
  k = `rt_cells_per_substep`: `nstep_rt = nint(dl_c / (k dl_rt) ĉ)`
  (`src/cosmology.cpp:379-381`). ĉ changes only how many substeps there
  are, never the cells per substep, so the depth limit does not depend on
  ĉ.
- Every level takes every coarse substep. Level l's rays move
  `cells = k << l` of its cells (`rt_level.cpp:313`, `P.cells` at :601,
  the physics' crossing speed at :1318). The clock is `s.clk.dtsec_rt`
  for all levels (:1317, :1330).
- The kernels' path arrays hold `kNsegMax = 3·16 + 1` segments
  (`ray_kernels.hpp:188`, `kMaxCellsPerSubstep = 16`). A level above 16
  cells is refused (`rt_level.cpp` just after :313).
- Ghost width `ng = max(amrex_ghosts, cells + 1)` (:324-326). It carries
  ten float components of tau and fgam, thirteen int64 deposit components
  and `in_patch`. Splits clamp r to [rmin, rmin + cells]
  (`ray_kernels.hpp:455`).
- **Coarse–fine coupling each substep:**
  - `fill_ghost_tf` (:2445): the parent's tau/2 and fgam into the ghost
    cells outside the level.
  - `exchange_deposits` (:2516): deposits in the ghost cells outside the
    level go to the parent with the `amrex_ghost_rule` weights. The
    parent's deposits in covered cells are copied to the 8 children.
  - `fill_covered_fgam` (:2477): the children's mean fgam onto the
    parent's covered cells.
  - Migration (:2417): a leaving ray goes up rescaled by 0.5
    (`rescaled`, :408, :1587), placed by `place_rays` (:2359), which walks
    up the levels. A ray going down goes through `collect_down` (:429) and
    `split_on_entry` (:2392).
- The ray pool is per level: `nray_max = Nray_max · level cells / Nrt³`
  (:991), with the thresholds from `calc_ngam_ray` / `pool_guard`
  (:995, :1008).
- **For the target** (k = 1): level 4 moves 16 cells and is the deepest
  allowed, with a ghost of 17 cells. Level 5 (Z2) needs 32 cells and
  level 7 (Z3) 128; both are refused. With k = 2 the deepest allowed is
  level 3.
- Reproduced: `rt_deep_levels_check.py` runs six levels without the flag,
  and they are refused with the message.

**Two hazards of today's transport, found on the way.**
- *Nesting margin.* A level's ghost region (cells + 1 of its cells)
  should lie inside its parent's grids. Where it does not, the tau there
  is zero and the deposits there are lost. Hence the margin should be at
  least ceil((cells + 1)/2) parent cells. Today's transport at level 4
  needs 9; the zoom pads are 4–8.
  - The deep test's geometry (margins of 4 parent cells) shows it:
    without the flag, level 4's centre stops ionising. In a window
    of 1/2 base cell at the centre, x_HII is 0.43, 0.58, 0.65 at steps
    5–7. With the flag at K = 2 or 4 it is 0.41/0.50, 0.97/0.98, 0.99.
    Two levels without the flag: 0.41, 0.73, 0.99.
  - With the flag on, `check_nesting` now warns at every regrid where the
    margin is short. A refusal is the alternative, to confirm.
- *The cascade.* Deposits that a ray of level l−2 makes in cells covered
  by level l are not passed down to level l (`exchange_deposits` runs
  finest first). This only happens when a coarse ray overshoots a nesting
  margin, so the same margin rule covers it.

**Options for the deep levels.** Each is judged on boundaries, photon
conservation, determinism, restart, ghosts/MPI, cost and the coupling to
hydro and gravity.
- *(b) More cells per substep, with photon_conserve.* Level 7 at k = 1
  would move 128 cells per substep.
  - Ghosts and margins: a 129-cell ghost around every box (27–127 times
    the box's own memory at 16–32³ grids), and a nesting margin of
    ≥ 65 parent cells.
  - Kernel arrays: 3·128+1 segments.
  - Accuracy: τ lags by 128 cells. rt_multicell found errors once
    v_front > ĉ/k, and k ≥ 4 already fails light-limited fronts at
    0.1c (`docs/rt_multicell.md`); photon_conserve keeps the totals but
    not where the photons go.
  - Not viable.
- *(a) Sub-cycling.* A level of 2^l·k cells per coarse substep takes
  2^l·k/K substeps of K cells each.
  - Boundaries, ghosts and margins: K-cell substeps give a ghost of
    K + 1 cells and a margin of ceil((K+1)/2) parent cells.
  - Accuracy: τ lags by K cells, as on a uniform grid at k = K.
  - Cost: every substep repeats the fixed per-cell work (tau, ghost
    fills, physics, sort). The ray crossings per coarse substep are the
    same as in (b).
- *(c) The mix.* Sub-cycle only the levels whose cells exceed K; the
  levels with 2^l·k ≤ K keep today's transport bit for bit.
  - Cost of the fixed work relative to (b): about 0.63/K (K = 2: +32 %,
    K = 4: +16 %, K = 16: +4 %, estimated from the per-cell and per-ray
    timers).
  - Measured: K = 2 is +11 % (4 levels, `deep`) and +57 % (2 levels,
    `if8`, where level 2 holds most of the work).
  - **Chosen**, with K = `rt_level_cells_max`.

**What is built** (`src/amrex/rt_level.cpp`, `Hierarchy::substep_sub`
and the functions after `check_nesting`).
- `rt_level_cells_max` = 0 (default) keeps today's transport and its
  refusal. Otherwise K is a power of 2 up to 16. It is for rays only, K ≥
  `rt_cells_per_substep`, and not with the plane-parallel mode.
- Level l with `k << l` > K gets `nsub = (k << l)/K` substeps of K cells
  and dtsec_rt/nsub each.
- Levels with equal nsub form a group that runs as today's substep does
  (tau, cast, exchange, physics, advance, migrate). Each deeper group runs
  its nsub ratio (always 2) of substeps inside its parent group's
  substep, after the parent's casts and before its physics:
  - The parent's deposits in covered cells are shared exactly among the
    child substeps (int64; child j gets floor(v(j+1)/r) − floor(vj/r)),
    then to the 8 children.
  - The child's deposits outside it are summed over its substeps and
    applied to the parent once, with the same weights as today.
  - The parent's covered fgam is the mean of its children's over the
    substeps.
  - Rays that leave a sub-cycled level are parked until the parent's
    migration. They lag by at most (r−1)/r of a parent substep, i.e.
    ≤ K/2 parent cells. A catch-up cast is the alternative, not built.
    Rays that enter it come at the parent's migration.
  - No parked ray survives a coarse substep (checked; it throws), so
    checkpoints and restarts are those of today.
- Per-step statistics: counts are summed over a level's substeps. The
  live-ray count is the last substep's. The rates (Γ and the cell counts)
  are averaged over the substeps.
- With all levels in one group (K ≥ the deepest level's cells) the
  sequence is today's, operation by operation. Measured: K = 16 and
  K = 4 on two levels are byte-identical to K = 0.
- Hydro and gravity sub-cycle on their own schedule. The RT runs between
  the coarse hydro steps as today. Only the RT substeps of the deep
  levels are finer, so the coupling is unchanged.
- `amrex_refine_box_fine = 1` (hydro levels, for tests): the l-th box of
  `amrex_refine_box` is in level-(l−1) cells (up to 16 boxes) instead of
  base cells. This is how the deep test nests six levels in a 16³ box.

**Validation** (klone, 2026-12-11, logs in
`radhydro/runs/zoom_rtdeep/logs`):
- *Defaults.* See STATUS for the ctest counts. Before/after, the
  8-source N = 32 problem with two levels (`ifront8.sh`, 6 steps) is
  byte-identical to the pre-branch binary in every step file. K = 16 and
  K = 4 are identical to K = 0.
- *Two levels, K = 1 and 2 against today's transport*
  (`ifront_multi.py --check`, base U32): both pass.
  - The front radii are within 0.016 (K = 2) and 0.023 (K = 1) base cells
    of K = 0; the base run is 0.061 away.
  - x_HII,V is within 0.25 % and 0.40 % (base run: 0.74 %).
  - The photons in flight are within 2.8 % and 3.0 % (base run: 0.6 %).
    The sub-cycled levels hold 50 % more rays.
  - Three levels, K = 2 against K = 0: fronts within 0.019 and x_HII,V
    within 0.28 % (base run: 0.065 and 0.76 %). The photons in flight are
    2.6–3.6 % above K = 0's, which fails the check's 3 % at step 3.
    Explained below: that is K = 0's own error.
- *The photons in flight* (2026-12-12; `RADRAY_RT_BUDGET`, logs in
  `radhydro/runs/zoom_rtdeep/bud`). **The sub-cycled runs carry more
  photons in flight because fewer cells per substep absorb less, not
  because of a conservation error.** K = 0 is the outlier: its deep
  levels cross 4–8 cells per substep.
  - *The budget closes in every run.* `RADRAY_RT_BUDGET = 1` prints each
    level's budget per RT step: what the rays lose in cast_3 over all
    substeps, the leaf cells' deposits and absorption (deposit (1 − fgam)),
    and the photons in flight. On the 2- and 3-level 8-source problem
    (K = 0, 4, 2, 1), what the rays lose equals what the cells absorb to
    ≤ 7e-5 per step. The exception is the first RT step, whose 0.3 % are
    the thick sources' direct deposits, which no ray carries.
  - *No photons are created or lost in transfers.* The photons entering
    the rays (in flight at the end − at the start + lost) are the same
    with and without the sub-cycling to ≤ 1.1e-6 per step. That bounds
    any creation or loss in the parking, the deposit sharing, the
    migrations and the merges to ≈ 0.006 photons per step, against the
    ≈ 5 photons per step (2 %) of the difference in flight.
  - *Where it sits.* It is on the refined levels only. At the last step
    (3 levels), level 3 has 12.0 (K = 0), 14.0 (K = 4) and 14.7 (K = 2);
    level 1 has 14.2, 14.3 and 15.9; the base level 177.3 in all three.
    K = 2 absorbs 0.04 % fewer photons per step (6253.7 against 6256.0)
    and keeps them in flight.
  - *The same effect on a uniform grid, larger.* `rt_cells_per_substep` =
    1, 2, 4, 8 on the whole grid (step 6):

    | | k = 1 | k = 2 | k = 4 | k = 8 |
    |---|---|---|---|---|
    | U32, photons in flight | 229.3 | 210.3 (−8 %) | 176.9 (−23 %) | 154.3 (−33 %) |
    | U32, x_HII,V | 0.2317 | 0.2360 | 0.2353 | 0.2746 |
    | U64, photons in flight | 1912 | 1840 (−4 %) | 1689 (−12 %) | |
    | U64, x_HII,V | 0.2252 | 0.2265 | 0.2320 | |

    Halving the cells per substep raises the photons in flight by 4–19 %
    while x_HII,V moves by about 1 % at k ≤ 4. This is the lagged-τ
    effect of `docs/rt_multicell.md`: a ray crossing k cells on τ from
    the substep's start deposits into cells that the same substep
    ionises.
  - *Which is nearer the k = 1 limit.* Compared with K = 1 (every level
    at one cell per substep), photons in flight, worst step:

    | Levels | K = 0 | K = 4 | K = 2 |
    |---|---|---|---|
    | 2 | 2.9 % | (= K = 0) | 0.50 % |
    | 3 | 3.3 % | 1.8 % | 0.19 % |

    x_HII,V for 3 levels: 0.40 % (K = 0), 0.31 % (K = 4), 0.12 % (K = 2).
    Front radii: 0.023, 0.022 and 0.010 base cells.
    The order K = 0 → 4 → 2 → 1 is monotonic. **K = 2 is 10–17 times
    nearer the k = 1 limit than today's transport.**
  - *The check.* The right reference for a sub-cycled run is K = 1, not
    K = 0. `ifront_multi.py --check L3_K1 U32 L3_K2` passes with the
    default tolerances: photons in flight within 0.19 %, x_HII,V within
    0.12 %, fronts within 0.010 base cells, against the uniform 32³ run's
    3.9 %, 0.97 % and 0.087. Against K = 0, the expected gap in photons
    in flight is K = 0's own error, 2.8–3.3 % on 3 levels. Comparisons
    against K = 0 therefore need `--gtol 0.05`, which is that error plus
    a 50 % margin, measured, not a loosening.
  - *Test.* `amrex_rt_budget` (`tests/rt_budget_check.py`): 2 levels,
    K = 0 and 2, 5 steps, about 80 s on 2 threads. It checks that what
    the rays lose the cells absorb (≤ 2e-4 per step), and that the
    photons entering the rays are the same with and without the
    sub-cycling (≤ 1e-5 per step).
- *Deep* (`deep.sh`; the 16³ box, one source at base (2.5, 8.5, 8.5),
  levels to 6 around (8.5, 8.5, 8.5)):
  - The photons in flight and x_HII,V agree to 0.1 % between L4 K = 0,
    L4 K = 2, L5 K = 4 and L6 K = 2. In the deep window
    (7.75–9.25 base cells), x_HII at step 5 is 0.356, 0.354 and 0.354 for
    L4, L5 and L6 at K = 2.
  - The deepest level ionises (L6: 0.45 at step 5).
  - Rays per deep cell are far below the ~10 budget here: the pool does
    not bind with one weak source.
- *Identities* (K = 2; 1, 2 and 3 ranks, 1 and 2 threads, a restart on
  2 ranks): byte-identical in every file, checkpoints included.
  - `amrex_rt_deep_levels`: 5 levels, 4 steps, 49 files.
  - `amrex_rt_deep_levels6` (nightly): 6 levels, 7 steps to
    x_HII,V = 0.31, 91 files.
  - The first run found the averaged rates divided per rank before the
    rank sum (checkpoint statistics differed by 3 in 6108 between 1 and
    2 ranks). They are now summed over the ranks first.

**Cost.**
- Measured (4 threads, L6 K = 2, 3 RT steps = 292 coarse substeps):
  level 6 (32³ cells, 32 substeps per coarse substep) spends 98 s wall in
  its RT timers. That is 1.3 core-µs per cell-substep with almost no rays
  in it: the fixed cost of sub-cycling.
- The ray cost does not depend on the scheme: crossings per coarse
  substep = cells × rays per cell × 2^l·k. The 0.2–0.7 core-µs per
  crossing is from the cap and puzzle timers.
- **Z2** (k = 1, K = 2): the 5 Mpc/h region at level 3 (1024³ cells) and
  a 1.25 Mpc/h region at level 5 (1024³ cells).
  - At 10 rays per cell: 4.3e11 crossings per coarse substep, 24–84
    core-h.
  - Plus the fixed cost: 1.07e9 × (16 + 4) cell-substeps × 1.3 µs,
    about 8 core-h.
- **Z3** (level 7, 1024³ cells).
  - 1.4e12 crossings, 80–260 core-h per coarse substep.
  - Plus the fixed cost: 1.07e9 × 64 × 1.3 µs = 25 core-h.
- A coarse substep is 0.23 Myr at z = 7 and 0.1c (Δx₀ = 39 kpc/h), so
  z = 12 → 5 is about 3500 coarse substeps.
- That puts the deep levels at 1e5–1e6 core-h for the full history.
  These are extrapolations from a 32³ level on 4 threads.
- The budget, not the transport, is then the limit. Running the deep RT
  over a short window, or with fewer rays per fine cell, had to be
  decided before Z2.
- **Decided 2026-12-17** (`docs/PLAN.md`, "The deep zooms' RT cost"): a
  window, not fewer rays. A deep zoom ends 300 Myr after its region is
  half ionized, runs at a constant ĉ = 0.1c instead of the production
  schedule, and keeps about 10 rays per fine cell. The first Z2 region is
  one ionized while the box has x_HII,V < 0.25. Z2's deep-level RT has
  2 × 10⁵ core-h and a stop rule at 150 core-h per coarse substep
  (estimate 0.5–1.3 × 10⁵, or 1.8 × 10⁵ at 1 core-µs per crossing). Z3
  (0.2–0.6 × 10⁶ core-h with the same window) waits for Z2's measurement.

**Several disjoint boxes at one level** (tested 2026-12-12, test
`amrex_rt_disjoint_levels`, `tests/rt_disjoint_levels_check.py`). The
user's target geometry is several separate deep sub-regions inside one
~5 Mpc/h intermediate region, ionised at different times.
- *The test geometry.* `amrex_refine_box_fine` takes chains of boxes
  separated by `;` (test key; up to 4 chains of equal length, 24 boxes in
  all; one chain is byte-identical to before). Base 24³ cells of
  125 kpc/h. One shared level-1 region. Under it, chains A, B, C reach
  level 5 (and 6), 16³ cells per level per chain, margins of 4 parent
  cells. A gap of 2 level-1 cells separates A's and B's level-2 grids.
  Sources: one at A's centre; one at base (0.5, 6.5, 6.5), outside every
  refined level, whose rays cross A, the gap and then B along x.
- *AMReX joins nearby sub-regions.* At `amrex_grid_eff` 0.7 (the
  default) or 0.9, the clustering merges A's and B's level-1 tags into one
  level-2 box, because that box is 91 % tagged. The test uses 0.95.
  Production sub-regions closer than about their own size end up as one
  region at that level unless `amrex_grid_eff` is raised.
- *It runs, and is deterministic.* Five levels at K = 2 and K = 4, and six
  levels at K = 2. Each level ≥ 2 has one connected region per chain
  (`RADRAY_RT_GRIDS=1` prints every level's grids and ranks after each
  rebuild). On 3 ranks the three chains' finest grids sit on ranks 0, 1
  and 2. Every output is byte-identical (49 files, checkpoints included)
  on 1, 2 and 3 ranks and on 1 and 2 threads. A restart from step 3
  reproduces the uninterrupted run's files.
- *A restart bug of the sub-cycling, found here and fixed (any number of
  boxes).* With K ≥ 4, or with a margin thinner than K parent cells, a ray
  entering a finer group can already lie inside a still finer level. It
  crossed more than the margin in one substep, e.g. around a source inside
  the deep levels. `migrate_group` stopped it on the first finer level, so
  it waited a substep there. At the next step's `sync` it went down and
  was split on entry. A restart places the rays by position, so it skipped
  that split: the restarted step differed at 1e-8 (photons in flight;
  test: chain A alone, K = 4, source at its centre). Now the rays continue
  down through the finer groups, which are synchronised with the parent at
  that moment, as the plain migration does. The restart is then
  byte-identical. Only `rt_level_cells_max > 0` runs whose rays cross a
  margin in one substep change; the default is unchanged.
- *The nesting check is per region.* `check_nesting` groups a level's
  grids into connected regions. When more than one region exists, it names
  only the short one, with its cells. Test: K = 4 (3 parent cells needed),
  with B's deepest box moved 2 cells. It warns once, for level 5's
  region 2 of 2 (B: cells 396,200,200..411,215,215), and not for A. One
  region prints the old message unchanged.
- *Physics: each sub-region against the same sub-region alone.* The runs
  were ABC, AB, A, B and C, with the same two sources and 12 steps (RT from
  step 3). The comparison is x_HII on the plane z = 6.5 base, over each
  chain's level-5 and level-2 footprints (`runs/zoom_rtdisj/analyse.py`).
  - **The ray pool couples the regions.** It holds whenever the pool binds
    (this problem's `nray_max_factor = 16`). The faint-ray threshold
    `ngam_ray`, split/merge and the pool guard come from one photon
    histogram per level, with `Nray_max` ∝ the level's cells. Disjoint
    regions of a level therefore share one budget: a bright region (A,
    with its source) sets the threshold for a faint one.
    - A's level-5 x_HII is 0.9925 with B present and 0.9848 alone, at the
      first RT step.
    - B's level-5 x_HII at the last step is 0.964 in ABC and 0.778 in AB:
      C, which has no source, changes B by 20 %. Per cell, fHI differs by
      up to 0.8–0.99 at the front.
    - With `nray_max_factor = 256` (pool not binding), the coupling is
      gone. A agrees across ABC, AB and A alone, and B across ABC and AB,
      to |ΔfHI| ≤ 3e-6 (not bit for bit: the gas levels differ at
      round-off, vrms_gas 1e-23).
    - This is the base level's behaviour too: one pool for the whole box.
      Whether a level's disjoint regions should get pools of their own is
      a **decision for the user (open)**. Per-region pools would need a
      histogram and kernel parameters per region, behind a flag.
  - **Upstream resolution.** With the pool not binding, a region still
    differs from the same region alone through the regions upstream along
    the light path. With A refined (AB), B's level-5 front arrives about
    one step earlier than with A at level 1 (B alone): x_HII 0.54 vs
    0.0004, then 0.967 vs 0.543. Once the front has passed they agree to
    0.5 % (0.994 vs 0.995). Over B's level-2 footprint, AB reaches 0.958
    and B alone 0.803 at the last step; C in ABC reaches 0.850 against
    0.719 alone. This is the coarser transport across the unrefined
    upstream region, not the disjoint machinery. A region downstream of
    nothing (A) is unchanged.
  - (The physics runs used the binary from before the restart fix below.
    With K = 2 and margins of 4 parent cells, no ray should cross a margin
    in one substep, so the fix should not change them. Not rerun.)
  - **The photon budget closes as in the single-box case**
    (`RADRAY_RT_BUDGET`): |loss − absray|/loss per step after the first is
    1.8e-4 to 4.3e-4 for ABC, AB, A and C, and 4.9e-4 to 7.2e-4 for B
    alone. The budget includes the parked rays that leave A and cross the
    gap (two level-1 cells: one level-1 substep) into B.
- *Single-box assumptions found (2026-12-12 audit):*
  - RT path:
    - the per-level ray pool (above; open);
    - `check_nesting` (fixed: per region);
    - `restore_levels` compares only the bounding box of the
      checkpoint's fgam with the level's. This is a weaker check with
      disjoint regions, but correct. The moment levels do the same.
    - The rest is generic over BoxArrays: covered masks, ghost fills,
      `place_rays`, the sub-cycling groups, `slice_of_levels`, the
      statistics (sums over the level).
  - Outside the RT (reported, not changed):
    - The zoom gas slice (`amrex_hydro_gas_slice`) is windowed to the
      bounding box of level 1. Its default plane runs through the middle
      of the finest level's bounding box, which can miss every finest
      region when there are several.
    - `zoom.txt`'s `grid` lines and `amrex_hydro_level_boxes` give one
      bounding box per level (the cell count is right).
    - The hydro checkpoint check of `Level_0_prev` compares bounding boxes
      (level 0: harmless).
    - The PM level solve checks the nesting per grid (generic). A level
      that does not fill its bounding box is not agglomerated, so the
      multigrid is shallower: cost, not correctness.
    - The sink is per cell (generic).
  - **The static zoom levels cannot make disjoint deep boxes.**
    `zoom_boxes` (`pm_level.cpp`) projects the tagging particles onto one
    occupancy line per axis and takes the shortest periodic arc. Each
    level is one rectangle: the user's decision of 2026-10-31. Disjoint
    sub-regions would need:
    - 3-D occupancy per level, split into connected components, one box
      each;
    - a list of boxes per level in `tag()`, as the chains above;
    - zoom ICs with several high-resolution Lagrangian regions. Our MUSIC
      converter writes one nested region per level; whether MUSIC can
      make several has not been checked here.
    That is not small; not done.

### 4.5 WP5: physics knobs

*Done 2026-10-22: the runtime cosmology, z_init and the floor
(`docs/production_run.md` §10).*

* **Preheating floor** T_min from z_floor (C26: 100 K and 1000 K for
  z < 15; `docs/plane_parallel.md`), applied in the RT cell physics; the
  default 0 keeps every reference. **User decision 2026-10-22: the first
  runs are unheated; preheating is added later.**
  A physical alternative to the floor now exists: the uniform X-ray
  background of `xray_heating = 1`, from the source model's SFR
  (`docs/xray_heating.md`, 2026-10-26); its one-zone IGM reaches 100 K and
  1000 K at z ≈ 10 for log L_X/SFR ≈ 40.5 and 41.5.
* **Runtime cosmology and z_init** (§4.1 item 5).
* Cooling stays on in the dense gas (the Stage F decision) with the sink
  above a few thousand × mean; C26 had no sink and no star formation in
  its tiny boxes, so the sink threshold inside the zoom is a choice to
  record (the minihalos that drive the turbulence are far below it).

### 4.6 WP6: diagnostics and region selection

* **Ionization-time field** z_ion per base cell (first x_HII > 0.5),
  written with the snapshots and used to pick regions.
* **Finest-level cube** of the zoom region (`fields_cube`: density,
  temperature, velocity, x_HI, Γ, later B) in float at the snapshots,
  4 GB per field at 1024³.
* **Analysis** (`tools/analysis/zoom_turbulence.py`): E(k) per component
  (C26 eq. B2), the turnover time and N_τ (B1), the k⁻⁵ᐟ³ range, the
  density and temperature PDFs, the sound-crossing bump, the resolution
  ladder overlay (C26 Fig. 3), the Reynolds number estimate (B3), and
  for MHD the magnetic energy spectrum and the growth rate.
* **Contamination and coverage:** coarse particles in the finest region,
  the fraction of the Lagrangian region still inside the finest level.

### 4.7 WP7: production, cost and the proposal

See §7 and §8.

### 4.8 WP8: magnetic fields (after Z2 validates)

Staged so that the first science result (the kinematic growth rate) comes
from the smallest change:

1. **Kinematic induction.** Face-centred B on each level (three face
   MultiFabs), constrained transport with the upwind edge EMFs of
   Gardiner & Stone 2005/2008 computed from the hydro's face states and
   HLLC velocities; no back-reaction. ∇·B = 0 to round-off on each level.
   This measures the dynamo's kinematic growth from a seed, which is the
   quantity C26 §IV argues about, with no change to the gas dynamics
   (and bitwise identical gas when the field is off).
2. **Full MHD.** HLLD (Miyoshi & Kusano 2005) in `hydro_mh.hpp`'s
   predictor–corrector (the MUSCL-Hancock + CT scheme of Fromang,
   Hennebelle & Teyssier 2006 is the closest published form), the
   magnetic pressure and tension in the update, the dual-energy rule
   extended with the magnetic energy (a seed of 10⁻²⁰ G is 10⁻²² of the
   thermal energy: B must stay a separate variable, in double, and never
   be recovered from the total energy).
3. **AMR coupling.** Divergence-free prolongation at coarse-fine faces
   (Balsara 2001; Tóth & Roe 2002), restriction by face averaging, and
   EMF refluxing along the coarse-fine edges (AMReX's `FluxRegister` is
   for cell fluxes; the edge register is written by hand as Castro does).
   Validate with the Orszag–Tang vortex and a circularly polarized Alfvén
   wave on the hydro suite, refined and unrefined.
4. **Seeds and the cosmological form.** A uniform comoving seed B₀
   (∝ a⁻²) set at the ICs; the Biermann battery ∝ ∇p_e × ∇n_e as a source
   term evaluated from the RT's electron density and temperature in the
   front (new physics only this code can do self-consistently); the
   induction equation in the code's comoving variables to be derived and
   documented (the original has no MHD; nothing to keep bitwise).
   **User (2026-10-22): the Biermann battery and one more non-ideal MHD
   term at the I-fronts are wanted; which term, and the details, are
   deferred until the hydrodynamic zooms exist.**
5. **Not planned:** explicit resistivity beyond that; the effective
   magnetic Reynolds number is set by the grid and reported from the
   resolution ladder, as C26 does for the kinetic cascade.

Cost: HLLD + CT roughly 1.5–2× the hydro; three extra face fields and
the EMFs about +50 % memory on the fine levels.

## 5. Validation ladder

Every work package gets tests in the fast suite at tiny sizes and one
klone run at the next size up, in the repo's existing style
(`docs/stage_f.md` §3):

| Rung | Problem | Reference |
|---|---|---|
| T0 | zoom ICs over the whole box at level 1 (WP1) | the uniform 2N ICs, float round-off |
| T1 | 32³ base, 2 zoom levels over the central eighth, gravity only (WP2, WP3) | uniform 128³: halo masses, positions, density PDF in the region |
| T2 | the same with hydro and the sink | uniform 128³ gas fields in the region |
| T3 | 8 sources (`uniform_8src`) with a 3-level zoom; rays split to level 3 (WP4) | uniform 256³: x_HII,V, photons in flight, front radii (the F3 metrics) |
| C1, C2 | C26's uniform 0.25 h⁻¹ Mpc boxes with the plane-parallel mode (§3b) | C26's published E(k), maps and preheating dependence |
| T4 | plane-parallel front on the uniform grid at `rt_cells_per_substep` 16–256 (in the C1 setting) | k = 1: front profiles, post-front E(k) |
| T5 | 128³ base, 10 Mpc/h, Z1-like zoom (4 levels) on 2 nodes | the uniform 512³ run of the same box (hours on 5 nodes): everything inside the region |
| Z1 | 512³ base, level 4 over 2.5 Mpc/h | the base run's level-0 composite outside the region; cost and ray counts |
| Z2 | level 6, 1024³ over 1.25 Mpc/h | C26's convergence sequence (their Fig. 3 bottom); first science |
| Z3 | level 8, 1024³ over 0.31 Mpc/h | C26's fiducial; the proposal's benchmark |

Determinism: every rung byte-identical across rank counts, through a
restart, and with `amrex_max_level = 0` bitwise the Stage E level; the
two-level 1e-10 rank dependence noted in `docs/STATUS.md` is to be found
before the ladder goes beyond two levels.

## 6. Order and threads

```
WP0 C26 boxes: plane-parallel mode ── C1 ── C2 ── (T4 in this setting)   [parallel track, from now]
WP1 ICs ──────────┐
WP3 gravity ──────┼── T1/T2 ── WP2 levels ── T3 (WP4 cap) ── T5 ── Z1 ── Z2 ── Z3
WP5 knobs ────────┘                 │
WP6 diagnostics ────────────────────┘ (needed from Z1 on)
WP4 substep test T4 ── any time (uniform grid)
WP8 MHD ── after Z2 (kinematic first), on the hydro suite, then Z2-MHD
Proposal ── after Z1's cost and scaling numbers (§8), in parallel with Z2
```

WP0, WP3 and WP5 are independent and start now, as parallel threads
(worktrees, one branch and PR each); WP1 starts once MUSIC and the CAMB
tables are on klone; T4 belongs to the WP0 thread, since it needs the
plane-parallel front. The memory work (below, thread E) follows WP3
because both touch the PM level. Opening prompts, ready to paste
(revised 2026-10-22 after the decisions of §9):

**A. WP0, the plane-parallel RT-domain mode and the C1 ladder (branch
`plane-parallel`).** "Read CLAUDE.md, docs/PLAN.md, docs/STATUS.md,
docs/zoom_turbulence.md (§3b and §4.4) and docs/plane_parallel.md.
Implement the plane-parallel RT-domain mode behind parameters, defaults
unchanged and the bitwise suite untouched: rays launched from chosen
faces of cubic RT domains, one per face cell per substep, no splitting or
merging, deleted at the domain's far face; J_ν ∝ ν^-1.5 in five
equal-photon bins; the amplitude set by Γ_HI in the source cells; turn-on
at z_re; on the uniform grid, serial RT and the AMReX backend. Before
building the domain geometry, ask the user the open questions of
docs/plane_parallel.md (one or both faces per domain, cooling in dense
gas, the Supplemental §C 2 procedure). Add the tests listed there
(uniform-gas front against the analytic position and speed, slab
attenuation, photon conservation, the Γ normalisation, domains). Then
the T4 test of §4.4: two default-off caps, the hydro step in Myr and the
RT substeps per hydro step, and the uniform front with the heating
coupled per 100, 10, 1 and 0.1 Myr against per-substep coupling, compared
on the front profiles and the post-front E(k). Finally the C1 ladder on
klone (0.25 h⁻¹ Mpc at 64³ to 512³, z_re = 7, ICs from the existing
generator until WP1 lands) against C26 Fig. 3. Record decisions in
PLAN.md and results in STATUS.md."

**B. WP3, gravity on the hierarchy (branch `stage-g-multigrid`).** "Read
CLAUDE.md, docs/PLAN.md, docs/STATUS.md, docs/zoom_turbulence.md §4.3,
docs/stage_f.md §4 and docs/stage_e_pm.md. Stage G: particles on the
finest level covering them, the CIC deposit per level, and the level
Poisson solve lap φ_l = (2a/3) δ_l with AMReX MLMG (MLPoisson) and
Dirichlet boundaries from the parent's potential, the 4-point gradient
and the per-level kick; level 0 keeps the FFT, bitwise. Behind a flag
(`pm_level_solve`, default off), with `pm_gas_levels` kept as the
comparison. Deterministic across rank counts (fixed iteration counts or
a deterministic reduction). Tests: the Ewald single-particle force on a
refined level, the refined-everywhere run against the uniform 2N run
(the `pm_gas_levels` equivalence test with the level solve), momentum
conservation, rank independence and restart; then T1 of §5 (32³ base,
two levels over the central eighth, gravity only, against uniform 128³:
halo masses and positions, the density PDF in the region). Profile the
solve at 128³ with two levels on klone."

**C. WP5, runtime cosmology and the physics knobs (branch
`runtime-cosmology`).** "Read CLAUDE.md, docs/PLAN.md, docs/STATUS.md,
docs/zoom_turbulence.md §4.5 and §4.1 item 5. Make the cosmology a
runtime parameter set (omegam, omegab, hubble0, sigma8, ns as params.txt
keys) with the original's float literals as the defaults, so every
stored reference and Fortran comparison stays bitwise; thread it through
cosmology.hpp, the rate and halo units and tools/ics (the IC tool reads
the same keys). Add z_init as a parameter and a temperature floor
T_min from a redshift z_floor (C26: 100 K and 1000 K for z < 15) in the
RT cell physics, default off. Tests: the defaults bitwise (the fast
suite), a Planck run differing only where it should, the floor's
identity at 0 and its effect on a cooling test. Document in
docs/production_run.md."

**D. WP1, zoom ICs with MUSIC (branch `zoom-ics`; after MUSIC and the
CAMB tables are on klone).** "Read CLAUDE.md, docs/PLAN.md,
docs/STATUS.md, docs/zoom_turbulence.md §4.1 and §4.2, and
docs/pm_refine.md §2. Write the converter from MUSIC's generic per-level
output to the code's files: one particle stream per mass class with its
mass, `u_gas.init.L<l>` per level on the level's region grid, the base
files as today; with the Planck cosmology and 1LPT; a MUSIC
configuration generator for the ladder (seed per level, the region from
a Lagrangian bounding box plus pad). Tests: T0 (a MUSIC run with no zoom
converted and run against the existing generator's ICs at the same seed
statistics: P(k) and the growth), the ladder property (a level-l region
regenerated with a deeper rung keeps every coarser mode), and a tiny
2-level zoom problem for the fast suite built with the in-repo
generator's 1–2-level nest (§4.1 steps 1–2) so the suite does not depend
on MUSIC."

**E. Memory for the ACCESS nodes (branch `rank-memory`; after B
merges).** "Read CLAUDE.md, docs/STATUS.md ('Known limits'),
docs/stage_e_state.md and docs/stage_f.md §4 (the refined run's 39 GB
per rank and 245 GB on rank 0). Cut the redundant per-rank host state
and rank 0's mirror: the halo finder and the sources distributed (or run
on a gathered subset by mass class), the outputs and checkpoints written
from the levels without a full rank-0 mirror, and the IC read scattered.
Target: under 4 GB per core at 512³ with two levels and at 1024³
particles, rank 0 no larger than the others by more than the catalogue.
Bitwise outputs and checkpoints against the current code; measure on
klone at 512³."

The user's own items alongside: MUSIC and the CAMB transfer-function
tables on klone (for D); deleting the stale branch
`claude/kind-wozniak-4fiw74`; the open questions of thread A when it
asks.

## 7. Cost estimates (to be replaced by measurements at Z1 and Z2)

Per-cell and per-ray costs from `docs/production_run.md` §5 and
`docs/stage_d.md` §4.4; the finest level dominates.

| Item | Z2 (level 6) | Z3 (level 8) | Z4 (level 9, 2048³) |
|---|---|---|---|
| finest-level cells | 1.1 × 10⁹ | 1.1 × 10⁹ | 8.6 × 10⁹ |
| finest-level hydro steps, z_init → 4 (CFL at 1–30 km/s) | ≈ 2.5 × 10⁴ | ≈ 10⁵ | ≈ 2 × 10⁵ |
| hydro, at ≈ 3 µs per cell-update incl. AMR overhead | 2 × 10⁴ core-h | 8 × 10⁴ core-h | 1.4 × 10⁶ core-h |
| RT cell physics, ≈ 8000 base substeps × 1.7 µs per cell | 4 × 10³ | 5 × 10³ | 4 × 10⁴ |
| rays, 10⁸–10⁹ in flight while the region is crossed | ≤ 5 × 10³ | ≤ 5 × 10³ | ≤ 4 × 10⁴ |
| **total** | **≈ 3 × 10⁴ core-h** | **≈ 10⁵ core-h** | **≈ 1.5 × 10⁶ core-h** |
| memory (cells × ≈ 0.5 kB, particles × 64 B, rays) | 0.7 TB | 0.7 TB | 5 TB |
| checkpoint | ≈ 0.4 TB | ≈ 0.4 TB | ≈ 3 TB |
| on the owned 992 klone cores | ≈ 1.5 days | ≈ 5 days | not on klone |

MHD multiplies the hydro line by 1.5–2. The large uncertainties are the
AMR overhead with 8 levels of FillPatch and refluxing (never profiled;
the Sedov two-level run paid 60× for 8× the cells and 2× the substeps,
part of which is the whole-box refinement), the step count (the cold
pre-reionization gas with 10–30 km/s flows), and the ray population. The
ladder exists to pin these before the proposal is written.

**A first measurement of the AMR overhead** (2026-10-22: `fesc512_b2.5_amr`
against its unrefined control `fesc512_b2.5_uniform`, `docs/stage_f.md`
§4; 40 Mpc/h, 512³ base grid + 2 levels above 8 ρ̄ and 64 ρ̄, 1024³ particles
on the 2048³ mesh, 5 klone cpu-g2 nodes, 120 ranks × 8 threads, z = 90 → 5):

| | uniform 512³ | + 2 levels | ratio |
|---|---|---|---|
| refined cells at z = 5 (level 1 / level 2, lower bounds from the density thresholds) | – | ≥ 6.4 M / ≥ 2.0 M (≈ 6 % of the 134 M base cells) | |
| step time z = 90 → 5 (the per-step timers; without checkpoints) | 4.3 h | 11.3 h | 2.6 (3–4 per step after z = 6) |
| of which RT | 2.15 h | 7.96 h | 3.7 |
| of which hydro | 0.03 h | 1.15 h | 46 |
| rays in flight at z = 5 | 1.5 × 10⁹ | 4.4 × 10⁹ | 2.9 |
| hydro cell-substeps (the kernel's counter, all levels; sub-cycling 1482 substeps in 248 calls, up to 56 in one, against 1 per call) | 1.5 × 10¹⁰ | 4.9 × 10¹⁰ | 3.4 |
| hydro core-seconds per counted cell-substep | 6 µs | 78 µs | 13 |
| memory, typical rank (peak RSS, min over ranks) | 17 GB | 39 GB | 2.3 |
| one checkpoint (`restart_every = 1`, 4 × 10⁹ rays) | 290 s | 760 s | 2.6 |
| core-hours, step time / job wall-clock | 4 100 / 12 900 | 10 900 / 36 000 | 2.6 / 2.8 |

(The refined run's wall-clock includes two crashes, a 9.5 h hang before
the abort-on-error fix and the checkpoint of every step.) Two lessons for
the estimates above. (i) The hydro's AMR overhead is per box, not per cell:
with the refined cells scattered over the halos, FillPatch (2150 s),
refluxing (1010 s) and the CFL reduction (660 s) are 95 % of the 4020 s of
hydro, and a counted cell-substep costs 13× the uniform run's, far from
the 3 µs line, which came from the whole-box Sedov test. The zoom's one region
is the favourable case (few large boxes), so the truth lies between; Z1
measures it. (ii) The sources sit in the refined gas, so most rays are
born at the finest level and split there: 6 % more cells cost 2.9× the
rays and 3.7× the RT. The "rays" line above assumes 10⁸–10⁹ in flight;
with the zoom region holding the sources of interest, size the ray pool
from the finest level's cell count, not the base grid's, and expect the RT
to dominate the hydro until the refined cell count is large.

**Density levels inside the zoom** (2026-12-17, runs
`radhydro/runs/zoom_amr_cost/{A,B,C}`, analysis `figs/cost.py`,
`figs/cost.txt`, figures `figs/cost.png` and `figs/<run>_slices.png`).

Setup common to all three runs:
- box: 20 Mpc/h, 128³ base, Ndm = 128;
- static zoom levels 1–3 on a 2.5 Mpc/h region, so level 3 is 1024³
  effective with 19.5 kpc/h cells;
- RT: rays, `rt_backend = amrex`, `rt_level_cells_max = 2`;
- run from z = 270 to z ≈ 6, on ckpt-g2 with 8 ranks × 4 threads.

The three runs:
- **A:** the zoom levels only.
- **B:** adds level 4 where ρ > 8 ρ̄ on level 3 (`zoom_density_level = 3`,
  `amrex_refine_mass = 1/64`).
- **C:** adds level 5 where ρ > 64 ρ̄ on level 4, giving 4.9 kpc/h cells.

| | A | B | C |
|---|---|---|---|
| refined cells at z ≈ 6.1–6.4 (L1+L2+L3 / L4 / L5) | 4.64 M / – / – | 4.64 M / 1.60 M / – | 4.64 M / 1.73 M / 0.61 M |
| density-level cells / level-3 cells | 0 | 0.43 | 0.64 |
| cumulative wall time to z = 6.4 (ratio to A) | 1.73 h | 2.59 h (1.50) | 3.50 h (2.03) |
| RT time to z = 6.4, ratio to A | 1 | 1.52 | 2.03 |
| hydro time to z = 6.4, ratio to A | 1 | 1.26 | 2.05 |
| RT, hydro share of the whole run | 96.6 %, 3.1 % | 97.1 %, 2.7 % | 95.5 %, 4.1 % |
| rays in flight, last step | 5.3 × 10⁷ | 6.5 × 10⁷ | 6.8 × 10⁷ |
| RT wall time per ray per RT substep, last 3 steps | 248 ns | 336 ns | 446 ns |
| peak RSS, largest rank (last job segment) | 6.7 GB | 14.3 GB | 13.9 GB |
| whole run, core-hours (32 cores), to z | 111, 5.62 | 165, 5.69 | 171, 5.92 |

The ratio to A holds within ±10 % from z = 12 down to z = 6.4: B costs
1.4–1.5× A and C costs 1.8–2.0× A. Three findings:

- **The RT pays, not the hydro.** The ray count grows only 21–27 %. The
  cost per ray and substep grows 1.35× (B) and 1.8× (C): a ray in a
  refined cell takes more segments and more splits per substep. The
  hydro grows with the cell count (2.05× in C for 1.5× the refined
  cells), but it stays under 5 % of the total.
- **The zoom-scale turbulence does not change.** The rms vorticity in the
  slice plane, block-averaged to level-3 cells in all three runs, agrees
  within 10 % at matched redshift (B and C up to 10 % higher before
  overlap). Example values, in units of 10⁻⁵ code: 5.2 / 5.6 / 5.7 at
  z = 9.34 and 17 / 16 / 16 at z ≈ 5.6–5.9. In all three it grows 3×
  from z = 9.3 to z ≈ 5.7, most of it after the I-front passes.
- **The clumping changes only in dense gas.** Over the reduced zoom cube
  at z ≈ 5.6–5.9 (A / B / C):
  - all gas: C_ρ = 9.1 / 12.9 / 13.4;
  - below 100 ρ̄: C_ρ = 4.2 / 4.7 / 4.4 and the recombination clumping
    C_R = 3.0 / 3.3 / 3.1.
  The extra levels resolve the halos, not the IGM. Reionization of the
  zoom ends slightly later with more levels: x_HII,V = 0.081 / 0.072 /
  0.071 at z = 9.34.

Caveats:
- Each run is a single realisation, and the step redshifts drift apart
  after z ≈ 7.5, so C's final epoch is z = 5.92, not 5.6.
- The ckpt-g2 jobs were pre-empted and restarted on different nodes, so
  per-step times carry node-to-node scatter.
- The vorticity comes from one plane, not the volume.

For the turbulence programme: one density level costs 1.5× and two cost
2×, with no gain in the level-3 vorticity. Leave them off unless the
dense gas itself is the target (clumping in halos, sinks).

## 8. The allocation proposal

klone builds and validates the machinery (T0–T5, Z1, Z2 and probably one
Z3); the proposal asks for the suite that klone cannot hold at once:
several regions × preheating (none, 100 K, 1000 K) × MHD seeds, and Z4.

Venue: **NSF ACCESS**, through the group's existing Accelerate project
PHY250179 ("High-resolution cosmological simulations of intergalactic
gas", the same NASA grant as this work; it holds the 3 million credits of
the Accelerate ceiling and ends in late 2026). What the ACCESS portal
offers for it (checked by the user, 2026-10-22), and the route (user
decision):

1. **A supplement of 1.5 million credits, now.** The project is eligible
   for it; it is a short justification on a rolling review. It funds the
   near-term plan in full: the C26 reproduction (C2 and its variants,
   §3b), Z2 and the first Z3 (≈ 10⁵ core-hours each, §7), with margin for
   the measurements that the next request needs. Draft:
   `docs/access_supplement/access_supplement_2026.tex` (Overleaf-ready, with figure placeholders).
2. **An extension** of the project's end date, up to six months past the
   grant's end, when the end date approaches, so the credits are not lost
   while the plane-parallel mode and the zoom machinery are built.
3. **A renewal** (available from 30 days before the end date) as the next
   Accelerate, up to the 3 million ceiling, for the suite: several regions
   × preheating (none, 100 K, 1000 K), the MHD runs, written with the Z2
   and Z3 results.
4. **Maximize** (semi-annual committee review, scaling data on the target
   machine) only if the suite plus Z4 outgrows the Accelerate ceiling.

A Discover request is not needed: it would be a second project on the
same grant for less than the supplement. The policy point behind this:
ACCESS allows a PI several projects but ties them to merit-reviewed
supporting grants (one project per grant, or related work combined), so
everything under the NASA grant lives in PHY250179. NASA HEC remains a
fallback. A GPU request only makes sense once the AMReX backends run on
GPUs (Stage D §5: prepared, not built), where the H200 was 5× a
`cpu-g2` node on the RT; the hydro at the finest level is the part that
would gain most.

Skeleton, with the numbers each section needs:

1. **Science justification.** C26's result and its open questions (§1):
   volume filling, the preheating dependence, the front's real geometry,
   the B-field growth with a self-consistent battery. The ladder as the
   convergence argument.
2. **Code and readiness.** The faithful port validated bit for bit; MPI
   through AMReX, 512³ on 5 nodes with the measured scaling
   (`docs/stage_e_state.md`, `docs/stage_d.md` §4.4); AMR to two levels
   validated; Z1/Z2 results and timings; restarts and checkpoint
   cadence; the determinism guarantee.
3. **Computational plan.** The table of runs (Z3 × regions × variants, Z4,
   the MHD set), core-hours per run from the measured Z1/Z2 cost scaled
   as §7, storage (checkpoints, snapshots, the finest-level cubes) and
   the data retention plan.
4. **Scaling.** Strong scaling of a Z2 step on 1–5 klone nodes (the
   finest level's boxes over the ranks, the FillPatch share), the memory
   per node, and weak scaling Z1 → Z2 → Z3; a benchmark on the target
   machine if the venue requires it (its test allocation).
5. **Timeline and personnel**, data management, the publication plan.

Before writing: Z1 and Z2 done with their timings and scaling runs
(`tools/hyak/amrex_scaling.slurm` pattern), the Z3 cost extrapolated,
and the venue's deadline. A realistic date is after WP1–WP6 and Z2,
about three months of threads from now.

## 9. Decisions (user, 2026-10-22)

1. **Base box:** 40 h⁻¹ Mpc / 512³, the calibrated production
   configuration; 8 levels to 0.3 kpc/h.
2. **Rungs:** Z1 → Z2 → Z3 → Z4 as in §3.
3. **Regions:** one mean-density IGM patch first, then a void and a
   filament-crossing patch, and on the second axis regions ionized
   early and late; selection as in §3.
4. **ICs:** MUSIC + a converter (confirmed); 1LPT; Planck cosmology,
   which needs runtime cosmology in the code.
5. **RT:** raise the HEALPix cap first and measure the ray counts;
   beams only if needed. Whether the coarse-substep rule may be relaxed
   inside the zoom waits for the T4 test.
6. **Preheating:** none in the first runs; added later.
7. **MHD:** later; the Biermann battery and one more non-ideal term at
   the I-fronts are wanted (§4.8).
8. **Proposal:** a 1.5 million-credit supplement to the existing
   Accelerate project PHY250179 now, its extension, then its renewal for
   the suite; Maximize only beyond that (§8; revised 2026-10-22 from
   "Discover, then Accelerate").
10. **C26 reproduction first (user, 2026-10-22):** the uniform small
   boxes with the plane-parallel mode as WP0 (§3b), a parallel track
   from now, and the first content of the supplement's plan.
9. **Speed of light:** a slow ĉ (0.1c) is fine provided light crosses
   the smallest subregion more slowly than sound crosses a cell (§4.4:
   ĉ ≲ 0.07c on a 1024³ rung at 20 km/s).

Still open: the sink threshold inside the zoom (§4.5) and the non-ideal
MHD term (7). **The T4 test (2026-10-27, `docs/plane_parallel.md`
"Results", `docs/STATUS.md`): a coupling interval of 1 Myr reproduces the
per-substep coupling to a few per cent in E(k) at 64³ (Δx = 3.9 kpc/h,
about 1/30 of the cell's sound-crossing time); 10 Myr does not during
the first 100 Myr. `dt_max_myr` (and `rt_substeps_max`) exist; the
zoom's value scales with the finest cell (~0.2 Myr at 0.3 kpc/h).**
