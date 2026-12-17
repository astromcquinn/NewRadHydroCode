# NewRadHydroCode — development plan

Goal: a cosmological radiative-transfer code in C++ whose RT is based on the
adaptive ray-tracing algorithm in `reference/Radhydro` (Trac & Cen 2007;
Trac, Cen & Loeb 2008), then MPI + GPU parallel, then compact ray encodings
and adaptive calculations.

## Reference algorithm (summary)

* RT grid of `Nrt^3` cells; gas state comes from the Eulerian grid.
* Each hydro step is subdivided into `nstep_rt` RT substeps so that rays move
  ~1 RT cell per substep (finite speed of light, `calc_timestep`).
* Rays carry `Nfreq=5` photon groups (`ngam`, effective frequency `nu`),
  position `x`, unit direction `dx`, radius from (effective) origin `r`,
  distance-to-next-split `dr`, HEALPix `nside`/`ipix` (NESTED scheme).
* Per RT substep (`rt_tools.f90: radiative_transfer`):
  1. `rt_step_1`: recompute cell optical depths; build the photon-count PDF of
     rays (`ngam_ray` thresholds); `ray_tracing_1` over every cell: sources emit
     `12*nside_init^2` rays (or deposit locally when optically thick); each ray
     is cast (`ray_cast_1`), split 1->4 (`ray_cast_split`, when `dr<0` and the
     ray is bright), removed, or binned into one of 48 `nside=2` cones and
     merged with the other rays in that cone and cell (`ray_cast_merge`).
     Casting deposits photons onto the RT grid along up to 3 segments.
  2. `rt_step_2`: `radiative_physics` — photoionisation/heating/chemistry per
     cell, which sets the transmitted fraction `fgam`.
  3. `rt_step_3`: `ray_tracing_3` — advance rays one cell, attenuate by `fgam`,
     delete faint rays, relink the per-cell ray chains.
* `post_rt`/`ray_redshifting` handle cosmological redshifting of rays.

## Phases

1. **Faithful port + validation (now).**
   * `reference/harness/`: build the original Fortran RT with gfortran as an
     RT-only driver (no hydro/PM; fixed gas field + source list), single thread.
   * `src/`, `include/radray/`: serial C++17 port of the RT module
     (ray tracing, RT physics/rates, cosmology/units needed by RT).
   * `tests/problems/`: shared test problems; `tools/compare/`: comparison.
   * Acceptance: C++ agrees with the Fortran harness on every test problem
     (see `docs/validation_spec.md`).
2. **Parallelism.** Kokkos for CPU/GPU portability; MPI domain decomposition
   with ray exchange across rank boundaries; replace linked-list chains with
   sort-by-cell arrays (GPU friendly).
3. **Ray encoding & adaptivity.** Compact ray representation (HEALPix
   hierarchy index + quantised offsets + packed photon groups), error-driven
   split/merge criteria, adaptive RT substepping.
4. **Coupling** to hydro/gravity (port or couple to an external code).

## Phase 1b (decided 2026-10-08)

* **RT fixes behind a flag.** `legacy_rt = 1` reproduces the original
  bit-for-bit, in both the Fortran harness and the C++ code. `legacy_rt = 0`
  turns on these bookkeeping fixes (see `docs/port_notes.md` §5, §5a):
  * B1: freed rays are zeroed, so they no longer count toward the thresholds;
  * B2: `ngam_ray` is recomputed every substep, with no stale values;
  * B3: `rt_grid%dx` is reset every substep;
  * B4: `tau` is updated in all cells;
  * B8: casts and advances may use up to 4 segments.

  The Fortran harness and the C++ code must agree bit-for-bit in both modes.
  The B12 physics oddities are untouched for now, pending a decision. B5–B7 are
  fixed unconditionally, since they are memory-safety bugs. B9, the int32
  overflow that only matters for N ≥ 323, is fixed only when `legacy_rt = 0`,
  so legacy mode stays exactly the original.
* **N-body + hydro port.** `pm_tools.f90` (PM gravity for dark matter and gas),
  `fft_tools.f90` and `hydro_tools.f90` (with `-DMF`, as the original
  Makefile sets). Both the Fortran harness and the C++ code use FFTW3
  single precision in place of MKL DFTI, so they can match bit-for-bit.
  Each part gets its own Fortran reference driver and its own validation
  problems, and then the full `radhydro` loop is integrated (Phase 1c).
* **Physics fixes behind a flag** (decided 2026-10-08). `legacy_physics = 1`
  keeps the original physics. `legacy_physics = 0` fixes:
  * the case-B recombination cooling coefficients, which currently use the
    case-A formulas;
  * the missing HeI collisional-excitation cooling;
  * the unset `coef_cool(15)`.

  Recombination radiation stays off for now. Both Fortran and C++ get the
  flag. This is scheduled after the `legacy_rt` work, because both touch the
  RT rate code. **Done** (`docs/port_notes.md` §5b, harness patch 9). The
  flag also fixes three more errors found in the rate code: the HeIII
  case B coefficient typo, collisional-ionisation cooling using kT
  instead of the ionisation potential, and the missing HeII dielectronic
  recombination. `coef_cool(15)` is now the dielectronic recombination
  cooling. The recommended configuration is `legacy_rt = 0`,
  `legacy_physics = 0`.
* **On-the-fly halo finder** (decided 2026-10-08): FoF on the DM particles, a
  source model reconstructed from Trac & Cen 2007 and Trac, Cen & Loeb 2008,
  and a reader for the original catalog format to keep legacy mode working.

## Phase 1d (requested 2026-10-08, after 1c and the physics fixes)

1. **Validate the halo mass function** from full runs against Sheth–Tormen
   (and Tinker et al.), as a gate before any science run.
2. **Hydro test suite:** Sod, Sedov–Taylor blast, Zel'dovich pancake with
   gas (Bryan et al. 1995), and a Santa Barbara-like cluster or
   adiabatic cosmological box if feasible. Compare against analytic
   solutions and the literature.
3. **Abundance-matched sources:** calibrate the halo UV luminosity
   (L_UV–M_halo) so that the simulated UV luminosity functions match the
   observed high-z LFs (z ≈ 6–10 HST, e.g. Bouwens et al. 2021; z > 10
   JWST). Ionising emissivity follows from L_UV through ξ_ion·f_esc;
   f_esc is calibrated to τ_es (Planck) and the end of reionisation.
4. **Movie of a full reionisation run:** the largest run this machine can do
   efficiently (4 cores, 15 GB RAM, no GPU). This first needs OpenMP in the
   hot loops and a ray-memory budget (`nray_max_factor`). The size gets
   decided from measured timings.

## Phase 1c (done 2026-10-08): the full radhydro loop

* One FFT layer, one `calc_timestep`, one `summarize_gas`, one set of gas
  domains, in C++ and in the Fortran harnesses (`reference/harness_common`).
* `apps/radhydro`: the complete `radhydro.f90` loop with run-time N, Ndm,
  box, zdata, source mode (legacy catalogs or on-the-fly FoF), `legacy_rt`,
  `legacy_physics`, `nray_max_factor`.
* `reference/harness_full`: gfortran build of the original program; the
  on-the-fly mode calls the C++ halo finder through a C interface.
* Bit-identical Fortran vs C++ on all validation cases
  (`tests/problems_full`), both source modes, both flag settings.
* Cost: RT dominates (rays × light-crossing substeps); see
  `docs/full_run.md` §5 for the measured cost model and the extrapolation
  that sizes the production run.

### Production-run decisions (2026-10-08)

* **Box:** 10 Mpc/h for the first reionisation movie run (changed from
  20 Mpc/h on 2026-10-08).
  * RT validation problems so far use 5 Mpc/h.
  * Full-loop tests and the demo use 4 Mpc/h.
* **Reduced speed of light:** `c_reduced` parameter, mapped onto the
  original's `cscale`.
  * Use 0.01c. The user accepts that light is too slow for now: at 0.01c it
    covers only about 15–20 comoving Mpc/h between z = 12 and 6, so overlap
    and the post-overlap background will be biased.
* **Ray buffer:** `nray_max_factor = 16`, giving about 5–10 live rays per
  cell (live rays saturate at 0.3–0.6 × Nray_max).
* **Resolution:** Ngas = Ndm.
  * 128³ is the default.
  * 192³ fits in memory if the timings allow.
* **Sources:** abundance-match the resolved halos to the observed UV
  luminosity functions. No sub-grid sources for unresolved galaxies for now
  (user decision, 2026-10-08). Only halos above the resolution limit emit,
  about 7×10⁸ M☉/h for 128³ particles in 10 Mpc/h.

### Abundance-matched sources (decided 2026-10-08; docs/abundance_matching.md)

* **Model:** a new `sfr_model = abundance`. The existing models stay.
* **LFs:** use recent JWST LFs in preference to Bouwens+21. At z ≥ 9 that
  is Donnan et al. 2024; the user will supply z ≈ 6–8 papers.
* **Shape:** the shape of L_UV(M_halo) is fitted at z ≤ 9, with the faint
  end extrapolated when matching (down to M_UV = −12).
* **High z:** at z > 9.5 only the normalisation is fitted, to the luminous
  galaxies observed.
* **Beyond the data:** L(M) is held fixed above the highest LF redshift.
* **Mass function:** match to the simulated FoF mass function (decided
  2026-10-09; this replaces Tinker), so the box's LF matches the
  observations.
* **f_esc:** start the production run with f_esc = 0.5 (2026-10-09).
  Superseded 2026-10-10: **f_esc = 0.28**, the 128³ calibration at 0.1c
  with the unsplit hydro (`docs/production_run.md` §8); the 256³
  production run uses it with the 256³ L(M)
  (`data/uv_lf/am_params_256_10mpc.txt`).
* **Dust:** no correction.
* **ξ_ion:** a JWST-era value, log ξ_ion = 25.38, with a single f_esc
  calibrated to τ_es.

### Long-term decisions (2026-10-08; details in docs/ROADMAP.md)

* Follow the stage order in `docs/ROADMAP.md` §7. MPI comes after the
  framework spike. Single-node OpenMP runs on Hyak cover testing until then.
* **Cluster:** UW Hyak `klone`, about 15 group nodes, high memory, no queue
  time limits. GPU count still unknown.
* **Dense gas under AMR:** keep cold dense gas by default; the
  star-formation sink is an optional flag (revised 2026-10-08). Whether
  cooling stays on in dense gas is still open.
* **Plane-parallel RT mode** (rays cast from box faces): requested, see
  `docs/ROADMAP.md`.
* **RT accuracy target:** a few percent in astrophysical outputs. Ray-level
  precision is set empirically against acceptance metrics.

## Phase 1d progress: production readiness (2026-10-08)

Done (`docs/production_run.md`, `docs/parallel.md`): reduced speed of light
`c_reduced` (C++ and both Fortran harnesses, bit-identical, I-front test);
OpenMP in RT, hydro, PM, FoF and summaries, bit-identical for any thread
count; `deterministic_parallel` ray tracing (thread-count independent);
ray-pool guard for F3 (`legacy_rt = 0`, both codes); 88-byte rays; F1 fix;
bit-identical restart; movie frames independent of the hydro step;
nightly test label; measured cost and timing table for the production run.


## Fortran harness scope (decided 2026-10-08)

* The Fortran harnesses only have to reproduce the **original** code, so the
  C++ can be compared with it at the default settings.
* New C++ options that change results (fixes, research instruments such as
  the `ray_quant_*` lossy-precision options of the ray-compression study)
  go behind a flag whose default is the original behaviour. They need **no**
  mirrored implementation in Fortran. The already mirrored `legacy_rt` and
  `legacy_physics` stay as they are.

## Hydro solver thread (2026-10-09): the unsplit scheme behind `hydro_scheme`

Decided with the hydro-suite finding that the original moving-frame TVD
scheme spuriously heats cold supersonic gas (`docs/hydro_tests.md` §6, §7,
§9); details and results in `docs/hydro_unsplit.md`.

* **`hydro_scheme = legacy | unsplit`** (default `legacy`, which stays
  bit-identical to the Fortran in every test). `unsplit` is the unsplit
  MUSCL-Hancock + HLLC solver of the framework spike
  (`include/radray/kernels/hydro_mh.hpp`, header-only and
  framework-independent so the AMReX thread compiles the same file), with
  the **dual-energy formulation** of Bryan et al. 1995: a separately
  advected internal-energy field (`GasGrid::e`), updated with the −p∇·v
  work from the Riemann solver's interface velocities, and the η₁/η₂
  selection (`dual_eta1`, `dual_eta2`; `dual_energy = 0` turns it off).
  The entropy-conserving variant (Ryu et al. 1993) was not built: the
  dual-energy version passed the tests.
* **Loop placement:** the six sweeps around `particle_mesh` become one
  sub-cycled unsplit step over `dt_sim/2`, the PM kick, and a second one;
  same call sites, same `calc_timestep` (so the same `nstep_rt`). The PM
  kick of the gas acts on the conserved lab-frame variables with the
  thermal energy unchanged (`pm::particle_mesh_unsplit`).
* **RT coupling rule:** the RT's `photo_cell` takes the thermal energy from
  the internal-energy field when it exists and writes its heating/cooling
  back to both `u(5)` and the field (the physics coupling point). A second,
  diagnostic RT edit reads the field for the RT grid temperature
  (`average_gas`/`gas_state_from_avg`), as does `summarize_gas`, because
  the float `u` cannot hold a cold supersonic cell's thermal energy; both
  are no-ops (same arithmetic) with the legacy scheme. **Approved by the
  user (2026-10-09).**
* **Constants:** η₁ = 10⁻³ and η₂ = 0.1 confirmed against the Enzo method
  paper (Bryan et al. 2014, §4.1.1, eqs. 44–45) and the total-energy reset
  against the Nyx paper (Almgren et al. 2013, §3.2), both supplied by the
  user on 2026-10-09 (Bryan et al. 1995 itself is not accessible to the
  user either), and their exact forms tested on the suite problems
  (`docs/hydro_unsplit.md` §2). Deliberate deviations, measured there: the
  η₁ test and the η₂ maximum use the ±2 neighbourhood along all axes
  (Enzo: cell-local η₁, ±1 along the sweep for η₂), and the work term uses
  the time-centred pressure (Enzo: old time). All are parameters.
* **Validation:** the hydro suite with `--scheme unsplit` and its own
  tolerances, the restart and thread-count tests, and one coupled 64³ run
  per scheme. No Fortran harness copy (new physics beyond the original
  needs none, see the Fortran harness scope above).

## Framework and ACCESS decisions (2026-10-10)

* **AMReX is the framework for Stages D–G** (approved by the user after the
  Hyak CPU and GPU benchmarks, `docs/framework_decision.md`). The migration
  plan is §6 of that document.
* **No NSF ACCESS proposal for now.** The 128³ RT benchmark put one H200
  at 5.0–5.9 `cpu-g2` nodes and one A100 at 3.3–3.8
  (`docs/framework_decision.md` §4.4). GPU portability stays a requirement
  (`docs/ROADMAP.md`, NSF ACCESS); the question can be reopened with the
  AMReX CUDA numbers of Stage D.

## Merge thread (2026-10-09): no decisions

The survey (PR #16) and the merges of `hyak-setup` (PR #17), `movies`
(PR #12) and `production-run` (PR #7) into `main` followed the survey's
plan in `docs/STATUS.md`. **No decisions were taken in this thread.** The
open ones are listed in `docs/STATUS.md` ("Decisions needed from the
user"): AMReX for Stage D, the production `c_reduced` (0.1 recommended)
and N (256), `hydro_scheme` for production, the stored-RT-reference
policy on klone, and deleting the merged branches.

## Moment RT thread (2026-10-10)

* **Request (user):** "implement OTVET and M1 closure methods for the RT as
  an alternative compared to the ray tracing".
* **Done as:** a new runtime option `rt_method = rays | m1 | otvet`
  (default `rays`, bit-identical to the original), following ground rule 3
  (new behaviour behind a flag whose default is the original). No Fortran
  mirror, per the 2026-10-08 decision. The physics coupling
  (`radiative_physics`) is shared with the rays, unchanged.
* **Choices made in this thread** (open to revision; `docs/rt_moments.md`):
  - one explicit two-moment GLF solver for both closures, as in RAMSES-RT;
  - OTVET in the time-dependent form, not the implicit diffusion form of
    Petkova & Springel 2009;
  - first order in space and time;
  - `moment_nsub = 4` (C = 1/4; 1/3 decouples odd and even cells);
  - the OTVET source-cell self-weight 1/(0.5 cell)²;
  - `auto` switching between the direct sum and the FFT for the tensor.

## Stage D thread (2026-10-10): the ray-tracing RT on AMReX

* **Request (user):** Stage D of the roadmap on branch `stage-d-amrex`:
  one physics implementation (`include/radray/kernels/`), the AMReX RT
  level as a library component behind `rt_backend = amrex` (`legacy_rt = 0`
  only, AMReX optional), the R-struct encoding behind `ray_encoding`,
  the `amrex` test label, timings, and the CUDA target last and optional.
  Report: `docs/stage_d.md`.
* **Choices made in this thread** (open to revision):
  - `radray::Ray` is `rrk::RayP` plus the chain links; the links moved to
    the end of the struct, so the checkpoint format is version 5 and
    versions ≤ 4 are converted on reading.
  - The kernels take pointer views (`rrk::CellRef`) of the RT cell, so
    the serial SoA grid and the backend's AoS cell share one function; the
    rt_stat sums are returned per gas cell (`PhotoStats`) and added by
    the host in its own order, which keeps the serial sums bit-identical.
  - Stage D's MPI model: the hydro, PM, halo finder and sources run
    redundantly on every rank on the full serial state; only the RT is
    distributed, and the level's fields are gathered on rank 0 and
    broadcast once per hydro step (plus before a movie frame). Stage E
    distributes the rest.
  - The RT statistics (the τ_es history among them) are summed in 128-bit
    fixed point and reduced as 32-bit limbs, so they are rank- and
    thread-independent like the fields.
  - `spike/serial rt_serial` (now built against the library kernels, with
    the pool guard) is the bitwise reference of the backend; the spike's
    AMReX and Parthenon prototypes are frozen and no longer compile.
  - R-struct: 28 B of ray data (7 int32 components), the photon shape as
    5 × 8-bit log fractions at 1/16 octave with deterministic dithering,
    the direction offset only for merged rays (on-centre flag), r at 1/8
    cell with dr dropped, nu at 8 bits per band.
  - Round-off tests against the serial port use rtol 1e-3 on the fields
    (single I-front cells amplify the summation-order round-off to 1e-4)
    with the source-cell `dx` excepted, and exact integer ray statistics.
  - `recomb_rad`, the ray dumps and `ray_quant` stay serial-only for now.
* **Not done here:** the GPU build (no nvcc ≥ 12.2 in the cloud
  container; the CUDA target, device rate tables and the `ckpt` scripts
  are in place), the klone 256³ timing (`tools/hyak/amrex_scaling.slurm`,
  the user runs it), `ray_rotate` (its branch is not on the remote).


## Stage E2 thread (2026-10-12): the PM gravity on AMReX

* **Request (user):** Stage E2 on branch `stage-e-pm`: the PM gravity on
  AMReX behind `pm_backend = amrex` (default `serial`, bit-for-bit): the
  dark matter in an AMReX `ParticleContainer` (single-precision build,
  AMReX 26.10 as Stage D), the CIC deposit onto a MultiFab of the PM mesh
  (`pm_refine`: a BoxArray of its own), the gas density from the host
  grid, the Poisson solve with `amrex::FFT`, the force interpolation, the
  DM kick and the gas kick returned to the host (`calc_kick` and
  `calc_kick_unsplit`); the level copies the host state in at the start of
  the PM step and gathers the results back (the hydro and the RT still
  hold the full state on every rank); `src/amrex/pm_level.cpp` with a stub;
  minimal, additive edits to the shared files; the hydro files untouched
  (the E1 thread's). Validation under the label `amrex_pm`; timings at
  128³ and 256³; `docs/stage_e_pm.md`.
* **Choices made in this thread** (open to revision; `docs/stage_e_pm.md`):
  - the two drifts of `particle_mesh` stay on the host (per-particle
    arithmetic, identical on every rank), so the particles never move while
    on the level and no `Redistribute` is needed; the level holds no state
    between steps, so checkpoints and restarts are unchanged;
  - the gather back is a bitwise-OR MPI all-reduce of disjoint pieces
    (exact; a sum would turn −0.0 into +0.0);
  - the CIC deposit is int64 fixed point at 2⁻³⁸ (range 3.4e7 per mesh
    cell), the kick statistics 128-bit at 2⁻⁵⁶;
  - **`amrex_pm_fft = pencil` is the default**: per-line 1-D FFTW
    transforms on slab layouts, rank- and thread-independent by
    construction; `amrex_pm_fft = amrex` (`amrex::FFT::R2C`) is available
    and was bitwise rank/thread-independent in every test here, but its
    determinism rests on FFTW's planner choices for `plan_many` transforms,
    which is not guaranteed;
  - the PM kernels (CIC, force stencil, Green's function) moved into
    `include/radray/kernels/pm_kernels.hpp`, called by the serial code
    (byte-identical) and the level, as Stage D did for the RT.

## B16 fix thread (2026-10-10): `ray_rotate`

* **The user asked for the per-substep random rotation** of the source
  ray frame (after the question of its cost). It is behind the new flag
  `ray_rotate` (default 0 = the original). It is not tied to `legacy_rt`:
  the original stays the default, and the Fortran harnesses need no mirror
  (the 2026-10-08 rule for new flags).
* Implementation choice: rotate at emission only, and keep `ipix` in the
  grid frame (the pixel containing the rotated direction). This avoids a
  per-ray frame id and any re-indexing of live rays.
* **Production uses `ray_rotate = 3`** (user decision 2026-10-10), written
  by `make_production.py`. The user's caveat: the single-source tests
  exaggerate the effect for a full cosmological run, where many
  overlapping sources fill each other's coverage gaps, so the 3–10 %
  single-thread ray-tracing cost buys less there than the uniform tests
  suggest.

## Production-256 thread (2026-10-10)

* Settings from the thread brief: 256³, 10 Mpc/h, `c_reduced = 0.1`,
  `nray_max_factor = 16`, `legacy_rt = legacy_physics = 0`,
  `deterministic_parallel`, `rt_substep_carry`, `ray_rotate = 3`,
  `sfr_model = abundance`, log ξ_ion = 25.38, f_esc calibrated to
  τ_es = 0.054.
* **`hydro_scheme = unsplit`** for the production run and the 0.1c
  calibration runs. The brief left the choice open (`unsplit`, which fixes
  the cold-gas overheating, or `legacy`, which every earlier 256³ run
  used); the thread took the documented recommendation of
  `docs/hydro_unsplit.md` §10 and `docs/STATUS.md`. `ra_max` was left at
  the original 0.1: the time-step sensitivity of the cold gas only
  appears at z ≲ 2 (`docs/hydro_unsplit.md` §6). `make_production.py
  --hydro-scheme` writes the line.
* **f_esc = 0.28** (interpolated at 0.1c; `docs/production_run.md` §8).
* **User decision (2026-10-10, during the thread): f_esc should ideally
  make reionization end at z = 5.5**, with τ_es as the check against
  Planck. At 128³ and 0.1c that is f_esc ≈ 0.19–0.20 (x_V = 0.99 at
  z = 5.57 and τ_es = 0.050 for 0.2, 0.6σ below Planck). The 256³ run at
  0.28 is kept as the 256³ calibration point; the final production run
  uses the f_esc that puts the 256³ end of reionization at z = 5.5.
* **User (same day): use round numbers for f_esc (0.3, 0.2, …) from now
  on, and do not try to match the Planck τ_es**; the end of reionization
  is the only calibration target, τ_es is just reported. The 256³ box at
  f_esc = 0.28 reionizes much earlier than the 128³ one (x_V = 0.80
  against 0.58 at z = 7: the resolved 10⁸–10⁹ M☉ halos), so the
  production candidates are 256³ runs at f_esc = 0.2 and 0.1; the one
  ending nearest z = 5.5 is the production run (0.15 if neither is).
* **Result: the production run is f_esc = 0.2** (`docs/production_256.md`):
  x_V = 0.99 at z = 5.74 and 0.999 at z = 5.60, τ_es = 0.057; f_esc = 0.1
  does not finish by z = 5.4, and 0.15 reaches only x_V = 0.87 at z = 5.5.
* The 256³ run at that f_esc is made in the production configuration
  (movie every Δz = 0.025, checkpoint every 4 steps), so it is both the
  256³ τ_es check of the brief's step 4 and the production run of step 5
  if τ_es comes out at Planck; otherwise it is the calibration point for
  a corrected f_esc and a second run.
## Emissivity calibration thread (2026-10-10): 40 Mpc/h, 512³

* **Production runs end at z = 5** (Lyα forest comparison); the
  `make_production.py` default since 2026-10-10.
* **Calibrate the sources on bigger boxes against the observed IGM at
  z = 5–6**, not on the source models from the literature ("I don't think
  they are based on much"). Box: **40 Mpc/h, 512³** (m_p = 5.1e7 M☉, the
  same mass and cell resolution as the 10 Mpc/h 128³ box, so the 128³
  FoF-corrected abundance matching `data/uv_lf/am_params_128_10mpc.txt`
  applies).
* **Data** (papers supplied by the user; `data/igm/igm_z5_6.txt` on branch
  `fesc-z`): Becker+21 (λ_mfp, ṅ), Zhu+23 (λ_mfp), Bosman+22 (⟨F_Lyα⟩) and
  Gaikwad+23 **Γ_HI only**: the user is skeptical of Gaikwad's mean free path
  inferences (and so of their ṅ), not of their Γ.
* **Speed of light:** c_reduced = 0.2 is acceptable, but it must stay at
  that value through the end of reionization (z ≈ 5.5) before it is
  changed (raised for z = 5.5 → 5). Which reduced c is optimal is worth
  measuring. **Revised the same day: the first 512³ run uses
  c_reduced = 0.1 to z = 6.5, then 0.3 through overlap and on to z = 5**.
  The user first suggested returning to 0.1c after overlap. Then two effects
  of a low ĉ after overlap were pointed out: the slow relaxation of Γ
  (λ/ĉ ≈ 100–300 Myr) and redshifting per unit time, i.e. c/ĉ too much per
  distance (`ray_redshifting`). The user agreed to stay at 0.3c, and to a new
  flag that redshifts per distance travelled (default off).
* **IGM diagnostics** (`tools/analysis/igm_stats.py`, `docs/igm_diagnostics.md`):
  f_esc is calibrated on ⟨F⟩, Γ_HI and ṅ. λ_mfp is a check only: it comes out
  too long at fixed Γ in these boxes (unresolved absorbers, box ≲ λ).
* **f_esc:** with the bigger box err on the side of a smaller escape
  fraction, perhaps 0.1; the first 512³ run uses f_esc = 0.1 (constant).
* **Calibrate on ṅ_ion (2026-10-11).** With f_esc = 0.23 the 40 Mpc/h 512³
  run matches the Becker+21 / Gaikwad+Zhu ṅ, ends reionization at z ≈ 5.6
  and gives τ_es = 0.052. But Γ_HI is ~3× and ⟨F_Lyα⟩ ~4× the data, and
  λ_mfp is far too long. The user: the Lyα forest measures will be missed
  until AMR resolves the sinks that set the mean free path, and ṅ is the
  most important constraint. No sub-grid absorber model for now.
* **Speed-of-light study (2026-10-11):** judge c_reduced on x_H alone (the
  x_HII history and maps against 1c), in a bigger box than 10 Mpc/h. The
  goal is the c that is acceptable as a function of x_H. Runs: 20 Mpc/h
  256³ at c = 0.05–1, plus a 10 Mpc/h 128³ box check (`runs/sol/`).
* **Movies always (2026-10-11):** every run saves frequent movie frames,
  even when full snapshots are rare; slab-only frames to keep the disk
  manageable (branch `movie-slab`).
* **PM refinement** (`pm_refine = 2`, a PM mesh and particles 2× the gas
  grid, for halo mass resolution) goes to a separate thread started by the
  user, on Hyak.

## Production defaults, moment RT, stored references on klone (2026-10-11/12)

* **Production runs use `hydro_scheme = unsplit`** (user decision,
  confirming the choice the production-256 thread made from the
  recommendation of `docs/hydro_unsplit.md` §10). `make_production.py`
  writes `hydro_scheme = unsplit` by default (`--hydro-scheme legacy` for
  the original). The code default stays `legacy`, which is what the
  bit-for-bit validation against the Fortran uses (ground rule 2).
* **Production runs use `redshift_per_distance = 1`** (user decision): the
  radiation is redshifted per distance travelled, not per time
  (`docs/production_run.md` §1). With ĉ < c, per time redshifts the photons
  that set Γ_HI c/ĉ times too much over their path to absorption (10× at
  0.1c, 3.3× at 0.3c), which matters after overlap, when λ_mfp is large.
  `make_production.py` writes `redshift_per_distance = 1` by default
  (`--redshift-per-distance 0` for the original). The code default stays 0
  (the original, ground rule 3); the flag is not tied to `legacy_physics`.
* Expected effect: a higher Γ_HI and ⟨F_Lyα⟩ after overlap at fixed f_esc;
  the ṅ_ion calibration (and so f_esc) is unchanged. Runs already started
  keep the setting they started with unless changed at a restart (the flag
  is not in the checkpoint).
* **M1 and OTVET are only for comparison** with the ray tracing (user
  decision): no second-order moment transport, and no moment hand-over in
  transparent regions (ROADMAP §4.5) for now.
* **OTVET stays as implemented (2026-10-12):** the explicit, time-dependent
  two-moment system with the optically thin Eddington tensor (minimum-image
  1/r² sum over the source cells), solved with the same GLF scheme as M1.
  No need to follow a specific published formulation.
* **Stored RT references on klone (2026-10-12): skip them there.** The 10
  tests that differ on klone's libm (last-place double sums, threshold
  rays; `docs/cluster.md` §3) carry the label `platform_ref`;
  `tools/hyak/build_hyak.sh` leaves it out. They are not deleted, not
  regenerated and not given a tolerance: CI (the platform the references
  were made on) keeps running them bit for bit.

## RT multicell thread (2026-10-11): rays crossing k cells per substep

* **Request (user):** test a coarse RT substep for the RT on AMR (Stage F)
  instead of sub-cycling fine levels in time: on the uniform grid, rays
  travel k RT cells per substep with a k times longer substep at the same
  ĉ. Branch `rt-multicell`; report `docs/rt_multicell.md`.
* **The flag:** `rt_cells_per_substep = k` (default 1 = the original,
  byte-identical; `params.txt` and `--set`; `radhydro` and `rt_driver`;
  in the log, the summary line and the checkpoint, version 6). `nstep_rt`
  counts the light crossings of k cells (carry and ≥ 1 guard on that
  count), `ray_segment` covers k cells in up to 3k+1 segments, in the shared
  kernels (`RTP::cells`), so the serial code and the AMReX backend agree.
* **Restrictions:** `legacy_rt = 0` only; `rt_method = rays` only (the
  moment solvers refuse k > 1); 1 ≤ k ≤ 16; light must cross at least k
  cells per hydro step (otherwise the ≥ 1 guard makes it faster than ĉ).
  `deterministic_parallel` domains d ≥ 2k+2. The AMReX backend supports
  k > 1: its ghost layers and local `Redistribute` grow to k+1 (round-off
  tests at k = 2, 4).
* **Generalisations k forced (this thread's choices, in the k > 1 scheme,
  no extra flag):** the photo-ionisation rate uses the crossing speed
  k·len_rt/dtsec_rt (without it Γ in ionised gas is k times low); the split
  radius clamp is [rmin, rmin+k]; for k > 4 sources emit at the nside whose
  split radius covers the first path (`rrk::emit_nside`), since a ray splits
  only once per substep; `redshift_per_distance` uses the k-cell distance.
* **Two new options found necessary (defaults = the original):**
  `photon_conserve = 1`, the B17 fix (`photo_cell`'s photon limit iterated to
  convergence; the original lets photon-starved front cells ionise without
  the photons, by an amount that grows as k²), and `ray_deposit = exposure`
  (a ray's photons are kept for the cells further along its path unless
  absorbed; the share deposit lets them jump past I-fronts by up to k − 1
  cells). Neither is tied to `legacy_physics`/`legacy_rt` (no Fortran
  mirror, per the 2026-10-08 rule).
* **Defaults stay the original;** the recommended set for k > 1 is
  `photon_conserve = 1` with `ray_deposit = exposure` (it passes the I-front
  and production tests where the share deposit does not, `docs/rt_multicell.md`
  §4, §7).
* **Finding:** the transport over k cells is accurate; the error is the k
  times longer substep (v_front > ĉ/k fails first: light-limited fronts at
  0.1c for k ≥ 4, dense gas at k = 8). On the uniform grid k > 1 is
  equivalent to fewer substeps and is not offered as a speed option.
* **Recommendation for the AMR RT (proposed in `docs/rt_multicell.md` §9;
  the user decides):** a mixture. Use the coarse substep with 2^l cells per
  substep on level l (with the exposure deposit, `photon_conserve` and
  per-level angular resolution). Add photo-chemistry sub-cycling in fine
  cells, and time sub-cycling of the transport only in patches where a
  front outruns the substep (flagged from cells deposited as thick that
  transmit most of their deposit).
## RT-methods 512³ thread (2026-10-11/12): Γ_HI from rays, M1 and OTVET

* **Request (user):** three 40 Mpc/h, 512³ runs differing only in
  `rt_method`, at one constant `c_reduced = 0.2`, f_esc = 0.23,
  `redshift_per_distance = 1`, small output (slab movie frames every
  Δz = 0.025, snapshots at z = 7–5), whole-box Γ_HI statistics in
  `frames.txt`, Γ tools, and the comparison of Γ_HI after overlap
  (`docs/rt_methods_512.md`).
* **User decisions during the thread:**
  - **store only the HI photoionization rate** (new field `gammaHI`, one
    float per cell, instead of the 3-component `gamma`);
  - **case A with transported recombination radiation for all three
    methods, and make it the default** — done as the `make_production.py`
    default (`recomb_case = A`, `recomb_rad = 1`, `recomb_rad_block = 4`);
    the C++ default stays the original (ground rule 3);
    `--recomb-case B --recomb-rad 0` gives case B;
  - **one more run with case B, no recombination radiation** (taken with
    the rays, the reference);
  - **the 3D power spectrum of Γ after overlap** (analytic work predicts a
    difference between the moment methods and the rays): extra Γ cubes at
    every hydro step after z ≈ 5.4 from bit-identical continuations, and
    `tools/analysis/gamma_power.py`.
* **Choices made in this thread** (open to revision): the RT starts at the
  first `zdata1`, so the snapshot list starts at z = 15 (first sources at
  z ≈ 13); `data_files = gas` (only `Gas/u_gas` at the snapshots, enough for
  `igm_stats.py` without the source-start λ_mfp) to save disk;
  `restart_keep = n` for "the last two checkpoints"; the ICs of
  `reion512_40mpc_f0.1` reused (identical parameters).
* **Block-emission clumps (2026-10-12).** The rays' block emission of
  recombination radiation made spurious self-shielded clumps with case A +
  RR (`docs/rt_methods_512.md` §6c). Fixed behind `recomb_rad_cell_onspot = τ`
  (C++ default 0; `make_production.py` default 1). **User: do not rerun the
  512³ case A + RR ray run**; its post-overlap residual HI, ρ_HI/x_HII power
  and λ_mfp stay flagged as affected in the document.

## Refined PM mesh (2026-10-11): `pm_refine`

* **Goal: resolve halos of 1.3×10⁸ M☉ in the 40 Mpc/h, 512³ runs**, i.e.
  20 particles of 6.4×10⁶ M☉: Ndm = 1024 under the 512³ gas grid.
* **`pm_refine = 2`** gives a PM mesh of 2·Ngas with Ndm = 2·Ngas
  particles; **the default 1 stays byte-identical**. The gas density is
  spread onto the fine mesh and the accelerations are averaged back,
  mirroring each other (adjoint), in both `calc_kick` and
  `calc_kick_unsplit`. **Threaded FFTW.** `make_ics.py` and the checkpoint
  must handle Ndm > Ngas.
* **Validation asked for:** a single-particle force test, momentum
  conservation, a Zel'dovich test, and the halo mass function at
  40 Mpc/h with 1024³ DM against the 10 Mpc/h 256³ catalogs
  (`runs/hmf256`, the same particle mass and PM mesh spacing).
* Thread choices (not user decisions; `docs/pm_refine.md`): the gas
  spread is piecewise constant (each gas cell's mass evenly over its r³
  mesh cells), the transpose of the force average; the 1024³ ICs keep the
  large-scale modes of the 512³ production ICs (`--phases-from-ndm 512`,
  seed 7); the validation run uses the production hydro (`unsplit`); FFT
  threads are capped at 32 (faster, results identical).
* **FoF less often than every step** (user, 2026-10-11, after the cost
  of FoF on 10⁹ particles: 32 s per hydro step). Implemented as
  `fof_dt_myr` (default 0 = every hydro step; `docs/pm_refine.md` §5).
  (Superseded the same day: FoF stays every hydro step, below.)
* The pm_refine = 2 abundance matching uses a FoF correction fitted to
  the 40 Mpc/h 1024³ catalogs (the documented rule: refit at each
  resolution); `data/uv_lf/am_params_1024_40mpc_r2.txt`. (Superseded the
  same day by the Sheth–Tormen refit, below.)
* **FoF every hydro step** (user, 2026-10-11, revising the above): the
  hydro steps are 20–30 Myr apart until overlap, so `fof_dt_myr` would
  save only minutes; production keeps the default 0 (every hydro step).
  The option stays.
* **Abundance matching to an analytic mass function** (user, 2026-10-11,
  replacing the 2026-10-09 decision to match to the box's own FoF mass
  function): "calibrate to it so that the calibration doesn't change
  depending on the box". Plain ST fits the 40 Mpc/h FoF halos badly
  (FoF/ST 1.1–1.9 above 500 particles), so the user chose ST with its
  coefficients refit to the well-resolved FoF halos (option 2):
  A = 0.3458, a = 0.6164, p = 0.3, `data/uv_lf/am_params_st_fof.txt`
  (`docs/pm_refine.md` §6). f_esc has to be recalibrated with it.

## Stage E prerequisites on klone (2026-10-12)

* **What's next (assessment for the user):** Stage E of `docs/ROADMAP.md`
  §7, MPI for hydro, PM, halos/sources and I/O on AMReX (the RT is
  already distributed by Stage D), then Stage F, AMR. Prerequisites: the
  klone 256³ timing of the Stage D backend (`tools/hyak/amrex_scaling.slurm`,
  never run), the multi-node hydro slowdown of `docs/framework_decision.md`
  §3.3, and a production configuration the backend accepts.
* **User decision: case B is the production default again**
  (`make_production.py --recomb-case B --recomb-rad 0` are the defaults),
  so that the production configuration runs on `rt_backend = amrex` and
  Stage E does not wait for `recomb_rad` on the backend. Case A with
  transported recombination radiation stays available with
  `--recomb-case A --recomb-rad 1` (its `recomb_rad_block` and
  `recomb_rad_cell_onspot` defaults are unchanged).
* The Hyak scripts' module loading was broken under `set -u` (Lmod reads
  unset variables); `radray_module_load` in `tools/hyak/env.sh` fixes it.
* Done on klone the same day (`docs/stage_d.md` §4.4, `docs/STATUS.md`):
  the backend built and `ctest -L amrex` green; 256³ on one node and
  512³ on 2 and 4 nodes timed against the serial code, fields to
  round-off. Choices made without the user: `reion256_c01` has no
  checkpoint, so the 256³ timing uses `reion256_f0.2`; the 512³ run is
  the case B checkpoint `reion512_40mpc_f0.23`; 512³ at 24 ranks × 8
  threads per node runs out of memory (the redundant serial state is
  about 100 GB per rank), so the field broadcast and the restart scatter
  were made piecewise (bitwise identical results) and the 512³ layout is
  12 ranks × 16 threads per node, on 2 nodes or more. The next backend
  optimisation target is the deposit `SumBoundary` (25 % of the RT at
  512³); Stage E removes the redundant state.
* Later the same day (klone, after the Stage E1 merge): the build of
  `5c0c974` passes `ctest -L amrex` 81/81 and the fast suite 125/125;
  256³ re-timed on 1, 2 and 4 nodes (RT 156.8 / 100.2 / 76.8 s against
  the serial 144.4 s), the 512³ 2- and 4-node results of the morning
  kept (the RT level is unchanged). The multi-node hydro slowdown
  measured (`docs/stage_e_hydro.md` §5): it is the UCX rendezvous path
  of the klone OpenMPI, not the ghost volume. Choices made without the
  user: `tools/hyak/env.sh` exports `UCX_RNDV_THRESH=8m
  UCX_ZCOPY_THRESH=inf` for every AMReX job (`radray_ucx_eager`,
  `RADRAY_UCX_RNDV_THRESH` to change it, `RADRAY_UCX_EAGER=0` to turn
  off: eager for everything fixed the hydro but slowed the 512³ RT by
  8 %, eager below 8 MB fixes the hydro and speeds the RT up by 10–15 %); the production box size stays 32³;
  the ob1/TCP path (as fast, but a bus error at exit) was not pursued;
  512³ on one node with 8 fat ranks was not tried.

## Stage E4 (2026-10-13): load balancing

* Done after PR #34 (Stage E3) was merged; branch `stage-e-balance`.
* **Choices made in this thread** (open to revision; `docs/stage_e_state.md` §5):
  - The cost is cells + 10 × live rays per box (the measured ratio of a
    ray-substep to a cell-substep at 512³); `amrex_balance_ray_weight`.
  - The space-filling curve mapping by default (locality for the
    exchanges), knapsack as an option; a remap only when the efficiency
    gains 0.05 (`amrex_balance_min_gain`; negative remaps every step,
    which the tests use).
  - The mapping is rebuilt once per RT step before the step, on the ray
    counts at that moment; not inside the step, and the hydro and PM
    work is not weighed.
  - The checkpoint's ray order became canonical (box order, cell, bytes)
    so that a rebalanced run's checkpoints equal the fixed mapping's; the
    on-disk format is unchanged.
  - Production runs on the backend: `make_production.py --backend amrex`
    puts the backend configuration into `params.txt` (so every restart
    runs it), and `reion_production.slurm` launches MPI ranks when it
    sees `rt_backend = amrex` there; the layout is the job's `--ntasks`
    × `--cpus-per-task` (24 × 8 per node by the examples). Validated at
    128³ against the serial code and through a time-limit kill and
    resubmission (`docs/stage_e_state.md` §6).
  - One 256³ run on 4 nodes hung inside the RT step with identical data
    up to the hang and did not reproduce (five further runs of the case
    on other nodes, all bitwise identical); the backend now writes every
    rank's call stack on SIGTERM (`Backtrace.<rank>`, resolved by
    `tools/hyak/backtrace_lines.py`) so that the next hang can be read,
    and the job scripts run in the run directory. Not pursued further
    without a second occurrence.

## Stage E2 on klone (2026-10-13): the PM backend's validation and scaling

* **Request (user):** on branch `stage-e-pm-klone`, build `main` with
  AMReX 26.10 + FFT and run the `amrex_pm`, `amrex`, `amrex_state`, `pm`
  labels and the fast suite; the 64³ production-configuration comparison
  of the three backends with `amrex_state = 1` against the serial code
  (`docs/stage_e_pm.md` §3), as a nightly test if it fits; the PM backend
  at `pm_refine = 2` (`hmf512_40mpc_r2` restarted for 3 steps) on 1, 2, 4
  cpu-g2 nodes against the serial code, both FFTs, box sizes 32 and 64,
  bitwise across all of them; if the amrex FFT ever differs, say so and
  keep `pencil` the default. Nothing may change results; the serial PM
  stays byte-identical.
* **Choices made in this thread** (open to revision; `docs/stage_e_pm.md`
  §3.1, §4.1):
  - The 64³ comparison is the nightly test `amrex_state_full64_vs_serial`
    (95 s), compared as `amrex_full64_vs_serial` does for the RT, with
    tolerances set from the klone measurement (histories and τ_es 1e-3,
    per-cell fHI rms 0.15, T 1e-2, ρ 5e-4). The 5e-2 per-cell fHI
    difference is the rays' Γ noise reshuffled by the PM's round-off
    (fHI difference = Γ difference, correlation −0.9998), not an error.
  - `--set step_timers=1` prints the backends' cumulative phase timers
    after every step (output only); the PM level got a separate `drift`
    timer.
  - `pm::init_pm(..., host_arrays)`: with `amrex_state = 1` only the I/O
    rank allocates the host PM arrays and runs the host initial FFT
    (memory only; the 1024³ runs went OOM without it).
  - The amrex FFT's planner reset is guarded by
    `fftwf_planner_nthreads() > 1` (klone's AMReX never initialises
    FFTW's threads; the unguarded reset crashed at exit). Results
    unchanged.
  - The scaling script compares each FFT against its own 1-node
    reference; `pencil` stays the default (the amrex FFT was also bitwise
    across nodes and boxes, but is slower on klone and has no guarantee
    by construction).
  - No new user decisions. Open for the user: the FoF and P(k) on rank 0
    make the full step 3× slower than the serial code at this size
    (§4.1); a distributed halo finder (E3's open item) or a less
    frequent FoF is the remedy.


## Stage E3 (2026-10-13): the state on the levels

* **Request (user):** merge the branches, understand the hydro threshold
  oddity, try the 8 × 24 layout, then continue through the E stages.
* Done: PR #32 (Stage E1 and the klone runs) and PR #33 (Stage E2,
  opened from this thread since E3 needs both) merged into `main`; the
  threshold oddity is the gather's 16–32 MB broadcast blocks going eager
  above 16 MB (`docs/stage_e_hydro.md` §5), 8 MB stays; 8 × 24 fits one
  node at 512³ but is 1.26× slower than the serial code.
* **Choices made in this thread** (open to revision; `docs/stage_e_state.md`):
  - `amrex_state = 1` is a switch on top of the three backends (default
    0); the host grids become rank 0's mirror rather than disappearing,
    so that every file format and every statistic stays bitwise the
    host-state run's, which is the test (`ctest -L amrex_state`).
  - The halo finder stays serial on rank 0's particle mirror (gathered
    by id in chunks); a distributed FoF is left for later.
  - The per-step statistics gather the gas (40 B per cell) and five RT
    fields (20 B per cell) to rank 0 every step; the on-level 128-bit
    alternative is deferred until round-off there is accepted.
  - P(k) stays the host code on rank 0's mirror.
  - The checkpoint format is unchanged (version 7); the ray gather is
    chunked.
  - One decomposition: `amrex_hydro_max_grid_size` 0 (= `amrex_max_grid_size`),
    `amrex_pm_max_grid_size` 0 (= `pm_refine` × that).

## Stage E1 (2026-10-12): the unsplit hydro on AMReX

* **Request (user):** start Stage E with the hydro (E1) in this thread;
  E2 (PM on AMReX) in a parallel thread with the brief given in the
  session; the Hyak thread builds the backend and runs the Stage D
  scaling job.
* **Choices made in this thread** (open to revision; `docs/stage_e_hydro.md`):
  - `hydro_backend = serial | amrex` is a switch independent of
    `rt_backend`; `amrex` needs `hydro_scheme = unsplit` (the legacy
    split scheme never goes on the backend).
  - The level is bitwise identical to the serial unsplit step, not merely
    round-off close: the serial step is stencil-local with exact
    reductions, so the test is `compare.py --rtol 0 --atol-frac 0`.
  - The face and update code moved into the kernel header
    (`hydro_mh.hpp`) rather than being duplicated.
  - Stage E1 keeps the full host state on every rank (copy in per box,
    `MPI_Allgatherv` out), like Stage D's RT; the state moves onto the
    level for good when E2–E4 are in.
  - Flux temporaries are per box (never communicated); `Q` is computed on
    the grown box rather than exchanged.
  - `amrex_hydro_max_grid_size` defaults to 32 (the spike's 16³ boxes are
    the suspect of the multi-node slowdown; §5 of the doc).
## M1 neutral source cells (2026-10-12, branch `m1-clumps`)

* **User asked** whether M1's many neutral absorbers after overlap are
  surprising, and asked for a check (512³ snapshots, then a 128³ test with
  the source map written).
* **Found:** an injection-order artifact, not the closure. The moment RT
  injected a substep's source and recombination photons before the
  transport, so most left the source cell before `photo_cell` absorbed
  anything; bright, dense source cells stayed neutral
  (`docs/rt_moments.md` §5a).
* **Choices made in this thread** (open to revision): `moment_inject = 1`
  (inject after the transport) behind a flag, C++ default 0 (ground
  rule 3); `make_production.py --moment-inject` default 1, as for
  `recomb_rad_cell_onspot`; `fields = ...,Luv` writes the source
  luminosity per cell (only when listed). The 512³ M1 and OTVET runs are
  not rerun; `docs/rt_methods_512.md` flags the affected results.

## OTVET-closure thread (2026-10-12): a better Eddington tensor for `rt_method = otvet`

* **Request (user):** branch `otvet-closure`; improve OTVET's Eddington tensor,
  whose post-overlap P_Γ is 2–9× the rays' at k ≲ 6 h/Mpc (r ≥ 0.95), with a Γ
  floor at 0.62⟨Γ⟩ and low peaks (`docs/rt_methods_512.md`), while keeping its
  good pre-overlap morphology. An attenuated kernel exp(−r/λ_mfp) is **the
  baseline to beat**, not the answer. Steps: (1) ground truth — a ray-tracer
  diagnostic of the true second-moment tensor per cell, compared on 256³ runs
  with OTVET's h and M1; (2) brainstorm candidate closures with reasoning,
  cost and memory, **show the list and ranking to the user before
  implementing**; (3) implement the best two or three behind flags, measure
  against the rays' tensor, then full runs (`gamma_power.py`,
  `reion_power.py`, `rt_methods_runs.py`). Report: `docs/otvet_closure.md`.
* **Choices made in this thread** (open to revision):
  - the diagnostic is `tensor_dump = 1` (radhydro only, serial RT backend):
    on the zdata1 snapshot steps the Γ_HI-weighted moments S0, S1, S2 of the
    radiation, summed over the substeps (also over the odd substeps alone, for
    the ray noise), with the thin OTVET tensor of the step's sources and the
    source list. For the moment methods the same moments of their own N, F
    and closure D N. Off by default (byte-identical, a null pointer);
  - the ground-truth runs are new 256³ runs (`$RUNS/otvcl256{,_m1,_otvet}`)
    at **20 Mpc/h**, the 512³ run's cell size (78 kpc/h), mass resolution and
    configuration (case A + RR with `recomb_rad_cell_onspot = 1`, ĉ = 0.2,
    f_esc = 0.23, `redshift_per_distance`, unsplit), snapshots and tensor
    dumps at z = 15, 10, 9, 8.5, …, 5. The existing 256³ runs (10 Mpc/h,
    0.1c) kept only their final checkpoints, so any 256³ ground truth needed
    reruns;
  - fixed on the way (no flag: it only enables a restart that used to
    throw): a checkpoint written before the RT starts holds empty
    recombination buffers, and restarting it with `recomb_rad = 1` failed.
  - a priori choices for the cone (numpy prototypes against the rays'
    tensor, `docs/otvet_closure.md` §3):
    - nside 4 rather than 2: it fixes the cone's small-scale force;
    - receivers 4× coarser: as good as 2×, at ⅛ of the cost;
    - near field r_c = 8 cells and τ cap 1 per cell;
    - an extra cutoff exp(−s/λ_x), with λ_x from the photon budget
      (ΣN_dir = ΣN, applied per distance bin);
    - blended with the split's small scales at σ = 4 cells;
  - status: the ranking (1 cone + budget + blend, 2 split, 3 screened kernel)
    and the implementation order (split → screen → cone) were presented to
    the user on 2026-10-12. No solver change before their go-ahead.
* **User decision (2026-10-12):** implement all three closures (split,
  screened kernel, cone with the budget cutoff and the blend), then run them
  at 512³ like the existing rays, OTVET and M1 runs. The user's remark that
  the split alone does not capture the mean free path after overlap led to
  making the split a modifier on any direct tensor (thin or screened), with
  the cone's blend carrying it for the cone.
* **Implementation choices (this thread):**
  - flags `otvet_closure = thin | screen | cone`, `otvet_split`,
    `otvet_screen_lambda`, `otvet_cone_{nside,coarse,rc,taucap,smax,budget,blend}`
    (`otvet_closure.hpp`); the defaults run the original code path
    unchanged;
  - the split is applied per group and per GLF subcycle with the cell's
    current N_g. The blend's split uses the Γ-weighted N at the start of
    the hydro step, since the Gaussian cannot be redone every subcycle;
  - the split with the cone is refused; the blend replaces it;
  - λ (screen) and λ_x (cone) come from the solution's own Γ-weighted
    photons at the start of each hydro step. The cone keeps its light per
    half-octave distance bin, so the budget needs no second march and no
    state across steps (restart-safe);
  - the screened and cone tensors are isotropic below a noise floor
    (10⁻⁶ of the summed luminosity, normalised, the single-precision FFT's
    floor), and their eigenvalues are clamped to ≥ 0;
  - 512³ runs without `tensor_dump` (14 GB per snapshot); the 256³ runs
    keep it for the a posteriori tensor comparison.
* **User decisions (2026-10-13):** merge PR #35 (done, `fd9d425`); speed up
  the tensor FFTs (branch `otvet-fft-speed`: cached kernel spectra and
  component-parallel transforms, byte-identical); movies of the 512³ runs
  and the after-overlap P_Γ figure as for OTVET and M1 (`docs/otvet_closure.md`
  §7, `$RUNS/otvet_closure_512/compare.mp4`).

## Moments-on-AMReX thread (2026-10-13): the moment RT across nodes

* **Request (user):** branch `moments-amrex` (worktree from `main` after
  PR #36): run the moment RT (`rt_method = m1 | otvet`, with `otvet_split`
  and `otvet_closure = screen | cone`) across nodes on the AMReX backend.
  Design first and **show the plan before implementing**; then implement
  behind a flag (serial defaults byte-identical); validate bitwise against
  the serial moment RT on 1, 2 and 4 nodes for M1, thin, split, screen and
  cone, with every sum in the serial order, plus amrex/thread/restart
  tests; time 512³ on 1/2/4 nodes per part with peak memory per rank;
  then a 1024³, 40 Mpc/h cone run (defaults) on four nodes with movie
  slices, compared with the 512³ cone (`gamma_power.py`,
  `reion_power.py`, `rt_methods_runs.py`, `igm_stats.py`). Check
  `hyakalloc` before taking four nodes.
* **Proposed** (`docs/stage_e_moments.md`):
  z-slab decomposition (`amrex_slab = 1`) shared by every level; a
  separate `MomentLevel` reusing the `rrk::` cell kernels; the OTVET
  FFTs on component ranks with the serial FFTW plans (no grid gather);
  `amrex_moment_stats = exact | fixed` for the photochemistry statistics;
  sparse per-rank sources as a prerequisite for 1024³.
* **User decisions (2026-10-13):**
  - the z-slab decomposition (`amrex_slab = 1`): yes;
  - `amrex_moment_stats = exact` by default, `fixed` for production: yes;
  - the 1024³ run on the preemptible `ckpt-g2` partition;
  - `recomb_rad = 1` must work with moments on AMReX eventually: phase 3b.
  - Asked how much faster a distributed FFT would be. Measured
    (`docs/stage_e_moments.md` §4.1): the serial 3-D FFTW plan with
    FFTW's threads is bitwise the single-threaded plan at 256³, 512³ and
    1024³ (8 and 32 threads), and 31× faster at 1024³ on 32 threads
    (0.70 s against 21.8 s). A distributed pencil FFT would be no faster
    at 4 nodes (its transposes) and is not bitwise. Proposed: threaded
    plans on the component ranks, with a once-per-run bitwise guard.
* **User decisions (2026-10-14):** follow every recommendation:
  - threaded serial 3-D FFTW plans on the component ranks, with the
    once-per-run bitwise guard (threaded against single-threaded forward
    transform; stop on a mismatch) and a ctest at small sizes; no
    distributed FFT;
  - the base: Stage E4 (PR #37) had already merged into `main`, so
    `moments-amrex` was rebased onto `origin/main` (`b243df9`);
  - `amrex_balance = 1` with moments is refused for now.
* **Found 2026-10-14:** the 512³ cone run (`reion512_rays_otvet_cone`) used
  `recomb_case = A`, `recomb_rad = 1` (block 4) and `rt_substep_carry = 1`.
  A like-for-like 1024³ comparison therefore needs `recomb_rad = 1` with
  moments on the level (phase 3b), done before phase 5;
  `rt_substep_carry` is a clock setting, the same on every backend.

## Stage F decisions (2026-10-14): AMR for gas and RT

Taken by the user after Stage E closed (PR #37), on the questions listed
in `docs/STATUS.md` and `docs/rt_multicell.md` §9.

* **Rays across refinement levels: one coarse substep.** No time
  sub-cycling of the transport (neither pure nor the §9 mixture's
  patch-wise sub-cycling): in a level-l patch rays cross 2^l fine cells
  per coarse substep (`rt_cells_per_substep` = 2^l locally), with the
  exposure deposit (`ray_deposit = exposure`), `photon_conserve` and the
  angular resolution set per level (emission/entry nside resolving the
  fine cells, splitting continuing into fine levels). The user's reason:
  the I-fronts move much slower than light in the refined (dense) gas,
  except around quasars, which are not modelled; the uniform-grid study
  passed every target at one level (k = 2) and failed only light-limited
  fronts at 0.1c with two levels (k = 4, `docs/rt_multicell.md` §7–8).
  Per-cell photo-chemistry sub-cycling (no rays) stays available as a
  later option for dense cells with short time-scales.
* **B17 is part of `legacy_physics = 0`.** `photon_conserve` (the
  converged photon limit of `photo_cell`) defaults to `!legacy_physics`;
  an explicit 0 or 1 overrides in either mode. Mirrored in the Fortran
  harnesses (RT harness PATCHES.md 14) so that the C++ stays
  byte-identical to them in every combination of the mirrored flags
  (CLAUDE.md rule 2); the stored `legacy_physics = 0` references were
  regenerated on the CI platform (`.github/workflows/regen_references.yml`).
  Production (`make_production.py`, `legacy_physics = 0`) therefore gets
  it without a flag; `--photon-conserve 0` turns it off. The exposure
  deposit stays a separate flag.
* **Cooling in dense gas: on, with an aggressive star-formation sink.**
  The original's suppression above 200× the mean density (cooling ×
  (200/x)², SN heating × (200/x)^1.5, `rt_cell.hpp`) becomes a parameter
  with the original as its default (`cool_suppress_overdensity = 200`;
  0 = no suppression), and a sink converts gas above an overdensity
  threshold to collisionless star particles (`sf_overdensity`, default 0
  = off; "a few thousand for most runs", so the production default will
  be of that order and set when the sink exists; the efficiency per
  free-fall time is a second parameter). Dense gas keeps cooling and gets
  cold, as the user wants for self-shielded minihalos, and the sink keeps
  the hydro time step and the cooling update sane in collapsed gas. The
  cooling update itself (first order, positive, monotone;
  `docs/port_notes.md` §5b) is kept; sub-cycling it in cells with y ≫ 1
  is a follow-up if the tests show it is needed.
* **The rest is the implementer's choice** (user: "you decide"): hydro
  sub-cycling in time with AMReX `FluxRegister` refluxing; RT deposits per
  level with a coarse/fine rule at the boundary; validation on the Iliev
  tests with refinement and against uniform runs at the matched finest
  resolution, and bitwise against the uniform backend with refinement off.
* **Order (agreed):** (1) gas AMR with refinement off, bitwise identical
  to Stage E; (2) refined hydro on the hydro test suite, with the cooling
  flag and the sink; (3) the RT coarse substep across levels.

## Gravity on the refined levels (2026-10-15)

* **User:** do the cheaper intermediate step before multigrid gravity:
  feed the refined gas levels to the uniform PM mesh and kick every level
  from the mesh, with `pm_refine = 4` as the target (512³ gas, two
  levels, the 2048³ mesh).
* **Implementer's choices:** the parameter `pm_gas_levels`, default 1
  (the level-0 coupling of F1 was documented as interim, and refinement
  has no original behaviour to keep; without refinement the flag does
  nothing, so every existing result is unchanged), 0 for comparison;
  `pm_refine` a power of 2 with it; the particle count apart from the
  mesh (`make_production.py --ndm`), so `pm_refine = 4` runs can use
  1024³ particles rather than 2048³ (whose FoF and P(k) on rank 0 would
  not fit). Multigrid Poisson on the hierarchy stays Stage G.

## Checkpoint cadence (2026-10-18)

* **Decision (user):** future production runs checkpoint every 10 hydro
  steps (`make_production.py --restart-every`, default now 10; it was 1).
  A 512³ refined run's checkpoint is ~240 GB and took ~9 min per write, more
  than the step itself (`fesc512_b2.5_amr`). Runs already set up keep the
  value in their `params.txt`.

## No particle snapshots (2026-10-18)

* **Decision (user):** the dark-matter particles are never needed except for
  restarts, so production snapshots no longer write them. New `data_files =
  nodm` (`norays` without `DM/xv_dm`: the gas files `u, v, w, e` and
  `RT/rt_grid` are kept; the particles stay in the checkpoints), the
  default of `make_production.py` and `amr512_runs.sh`. Saves ~3 GB per
  snapshot at 512³ particles, ~26 GB at 1024³. `w_gas` (ρ_HI, ρ_HeI,
  ρ_HeII, ρ_Z) is also what a refined run's mean free path should use: the
  composite's ρ_HI is the correct mean, unlike rhog × fHI.

## f_esc evolution thread (2026-10-14): a falling escape fraction

* **Request (user):** lower the late-time emissivity with
  f_esc(z) = f6 ((1+z)/7)^β (`f_esc`, `f_esc_beta`, `f_esc_z0 = 6`,
  `f_esc_max`; no code change) so that Γ_HI and the Lyα forest come closer
  to the data. Undershoot ε on purpose and let reionization end later
  (z ≈ 5.3–5.5). Calibrate at 256³ on the box, ICs and parameters of the
  256³ rays run with only the sources changed; then one 512³ rays run to
  z = 5 with the parameters of `reion512_rays`; report how much of λ_mfp's
  excess ε alone removes. Options beyond ε (resolution, a subgrid
  Lyman-limit opacity) are to be discussed before anything is implemented.
  Report: `docs/fesc_evolution.md`.
* **256³ base: `otvcl256`** (20 Mpc/h, the 512³ cell size, case A + RR with
  `recomb_rad_cell_onspot = 1`, f_esc = 0.23). It is the β = 0 point; the
  grid runs differ from it only in the source lines (`tensor_dump`, an
  output-only diagnostic, dropped). Script `tools/hyak/fesc_runs.sh`.
* **Grid (thread choice): f6 set so that z50 stays near 7**, from a one-zone
  Q(z) model fitted to `otvcl256` (C ≈ 4.3): β = 3, 5, 7 as asked
  (f6 = 0.12, 0.075, 0.045) plus β = 2 (f6 = 0.15), added at once because
  the model predicted that β ≥ 4 does not finish by z = 5 at z50 = 7. The
  model underestimates the early photons' efficiency: z50 came out 7.16,
  7.27, 7.63, 8.04. β = 5 and 7 were not rerun at a lower f6: they already
  do not finish reionizing by z = 5 (x_V = 0.98, 0.77), and a lower f6 only
  delays them further.
* **User decision (2026-10-14): the 512³ run uses
  `recomb_rad_cell_onspot = 1`** (the block-emission clump fix, as in the
  256³ base and the production default), although `reion512_rays` was run
  without it; the comparison with `reion512_rays` therefore includes that
  fix (Γ −2 %, history unchanged at 128³; λ_mfp possibly longer).
* **512³ choice (thread): β = 2.5, f6 = 0.135**, between the β = 2 and 3
  points of the grid: A ≈ 1 (the forest) and Γ ≈ Gaikwad+23 by log
  interpolation, and z99 ≈ 5.7 at 256³, i.e. ≈ 5.5 at 512³ (that box ends
  0.18 later at fixed f_esc). A 256³ run at the same values checks the
  interpolation. Snapshots at the closure runs' list
  (15 7 6.5 6.25 6 5.75 5.5 5.25 5); otherwise `reion512_rays`.

## Reduced speed of light by ionisation state (2026-10-17)

* **User decision: production runs use ĉ = 0.1c for x_HII,V < 0.3, 0.2c
  for 0.3 ≤ x < 0.8 and 0.4c for x ≥ 0.8.** Motivation: the runs of
  different threads had used different constant speeds (0.1c, 0.2c,
  0.1c → 0.3c), and the end of reionization and the post-overlap Γ_HI
  depend on ĉ (`docs/production_run.md` §1).
* Implemented as `c_reduced_schedule` (apps/radhydro; the C++ default is no
  schedule, the original) and the `make_production.py` default
  (`--c-schedule`). Choices of the implementing thread: x is the
  volume-weighted x_HII of the box at the end of the previous hydro step;
  x = 0 until the RT has written its grid; no hysteresis (stateless, so
  restarts are exact without a checkpoint change).

## Reduced speed of light, revised schedule (2026-10-18)

* **User decision: ĉ = 0.1c for x_HII,V < 0.25, 0.2c to 0.5, 0.3c to 0.75,
  0.5c above** (`c_reduced_schedule = 0.1 0.25 0.2 0.5 0.3 0.75 0.5`, the
  `make_production.py` default; replaces 0.1c / 0.2c from 0.3 / 0.4c from
  0.8). Evidence discussed: the 20 Mpc/h 256³ constant-ĉ runs (`runs/sol`)
  delay x_HII,V = 0.99 by Δz = 0.09 (0.5c), 0.19 (0.3c), 0.30 (0.2c),
  0.56 (0.1c) against 1c, about half of the old schedule's delay coming
  from the 0.1c phase; and the post-overlap Γ_HI of the fesc512 pair
  (0.1c) at a third of the local-equilibrium value σ ṅ λ, the background's
  relaxation λ/ĉ (200–300 Myr at 0.1c) being longer than the time over
  which λ_mfp doubles (~70 Myr at z = 5.5–5.2): an intermediate step and a
  higher maximum. The RT substeps per hydro step scale with ĉ (the late
  phase at 0.5c costs ~5× the RT time of 0.1c).

## Unified RT-methods suite (2026-10-17): one ĉ, 512³, one f_esc, AMR, and FLD

*Assessment requested by the user on 2026-10-17 (session
`sleepy-feynman`); no code changed. The tables and estimates come from
`docs/rt_methods_512.md`, `docs/otvet_closure.md` §7,
`docs/production_run.md` §8–9, `docs/stage_e_state.md`, `docs/stage_f.md`,
`docs/fesc_evolution.md` and the PRs open on 2026-10-17 (#42–#44; by
2026-10-18 #42, #44, #45 and #46 were merged into `main`, #43 open).*

* **Goal (user):** every RT method run with the same, motivated reduced
  speed of light, at 512³, with the same f_esc, ideally with AMR; and a
  flux-limited-diffusion method added to the comparison.
* **Where each set stands today:**

  | | rays, serial | rays, AMReX backend | M1 / OTVET / cone |
  |---|---|---|---|
  | MPI | no | yes (Stage E) | no |
  | AMR | no | yes (Stage F3) | no: `rt_backend = amrex` refuses `rt_method ≠ rays`; the serial solvers are single-level |
  | case A + recombination radiation | yes | no: the backend refuses `recomb_rad` (the emission kernel exists, the block and on-the-spot logic do not) | yes |
  | 512³ runs so far | 0.2c, f_esc = 0.23, case A + RR (`reion512_rays`) | 0.1c, f_esc(z) β = 2.5, case B (`fesc512_b2.5_{amr,uniform}`, PR #43) | 0.2c, f_esc = 0.23, case A + RR |

* **The gaps, in order of size:**
  1. **The moment methods are serial-only.** Porting the explicit solver
     to the AMReX level hierarchy is the largest piece of new work
     (weeks): the 7-point stencil maps onto the ghost exchange; the OTVET
     tensors need the global FFT the PM backend already has on AMReX, the
     cone also its near-field march; on a level-l grid the explicit
     transport needs 2^l × `moment_nsub` subcycles per coarse substep
     (time sub-cycling, declined for rays in the Stage F decision but
     cheap for a stencil) and refluxing of the moment fluxes.
  2. **The backend has no recombination radiation**, while case A + RR
     is the production default the method comparison used. Either port
     `recomb_rad` to the backend or run the whole suite as case B.
  3. **The existing ĉ study covers the history, not the post-overlap Γ**
     (the ĉ itself is decided below: a three-stage schedule). Measured: at 128³ in the 10 Mpc/h box with constant f_esc, 0.1c
     delays the end of reionization by Δz = 0.4 and the midpoint by 0.15
     against full c, 0.3c halves both, τ_es 2.5 % and 0.7 % low
     (`docs/production_run.md` §9, runs `$RUNS/cal128{,_c03,_c10}`);
     0.01c delays it by Δz ≈ 2 (`docs/cluster.md` §7). Not measured: Γ_HI,
     its PDF and P_Γ after overlap against full c, in a box with the 512³
     mean free path (the lag scales with λ_mfp, 5× longer at 40 Mpc/h
     than the data), with the f_esc(z) sources. *Correction (2026-10-18):*
     the 20 Mpc/h 256³ constant-ĉ study (`runs/sol`) was run by another
     thread after all; it delays x_V = 0.99 against 1c by Δz = 0.09
     (0.5c), 0.19 (0.3c), 0.30 (0.2c) and 0.56 (0.1c), and it set the
     revised schedule below (recorded on branch `c-schedule`, PR #46).
     Two physical limits: before overlap the fronts crossing the
     last voids approach ĉ (the Δz lag above); after overlap Γ relaxes on
     λ_mfp/ĉ, the regime of the Γ-fluctuation comparison:

     | ĉ | λ_mfp/ĉ at z = 5.4 (λ = 23 pMpc) |
     |---|---|
     | 1c | 75 Myr |
     | 0.4c | 190 Myr |
     | 0.2c | 375 Myr |
     | 0.1c | 750 Myr, about the age of the universe then |

     Cost is linear in ĉ for every method (one substep is one cell of
     light travel). Rough 512³ costs at full c, scaled from the 0.2c
     runs: rays on 5 backend nodes ≈ 10 h in case B; M1 or OTVET on one
     node ≈ 22 h (143–146 GB). A constant ĉ of 0.5–1 is therefore
     affordable. A higher ĉ also shrinks the AMR failure mode of
     light-limited fronts at two levels (`docs/rt_multicell.md` §7–8).
  4. **f_esc.** Constant 0.23 overshoots Γ by 2.5× and λ_mfp by 5× at
     z ≈ 5.5; the falling law f_esc(z) = 0.135 ((1+z)/7)^2.5 lands on the
     Γ and forest data at 256³ and, confirmed at 512³ (PR #45, merged:
     Γ 0.97–1.00× and ⟨F⟩ 1.1× the data at z = 5.1–5.4, z99 = 5.51,
     τ_es = 0.056), is the law for the suite. It was calibrated at a
     constant 0.2c with 512³ particles, so it needs a check in the suite's
     configuration (the schedule, 1024³ particles). Whatever the law, it
     must be held fixed
     across methods: a per-method forest calibration would move f_esc by
     ≈ 30 % through ⟨F⟩ (`docs/rt_methods_512.md` §7) and defeat the
     comparison.
  5. **AMR readiness.** Two refined levels are not rank-independent
     (1e-10, `fields-levels`); gravity on refined levels is at the PM-mesh
     resolution only (Stage G); the flux-register and FillPatch overheads
     are unprofiled; the 512³ cost probe has no usable checkpoint; PR #43
     is open. The first refined 512³ run is also the test of whether
     refinement shortens λ_mfp, the physics reason for AMR here (the
     user's reading on 2026-10-18: AMR works but changes the results
     little).
* **Decision (user, 2026-10-17): the default reduced speed of light is a
  schedule on the ionized fraction,** given by the user to another
  thread, which implemented it as `c_reduced_schedule` (branch
  `c-schedule`, PR #46; the C++ default stays the constant). **Revised by
  the user on 2026-10-18** on the `runs/sol` study (above), now the
  `make_production.py` default:

  | x_HII,V | ĉ (2026-10-17) | ĉ (revised 2026-10-18) |
  |---|---|---|
  | < 0.25 | 0.1c | 0.1c |
  | 0.25 – 0.3 | 0.1c | 0.2c |
  | 0.3 – 0.5 | 0.2c | 0.2c |
  | 0.5 – 0.75 | 0.2c | 0.3c |
  | 0.75 – 0.8 | 0.2c | 0.5c |
  | > 0.8 | 0.4c | 0.5c |

  It follows the 128³ measurements: at 0.1c the history is converged to
  0.01 in x_V up to x_V ≈ 0.2 and the midpoint lags by Δz = 0.15, which
  0.2c halves; the last fronts and the post-overlap Γ are where ĉ
  matters, and 0.4c sits between 0.3c (end lag Δz = 0.14) and 1c. The
  schedule applies to every RT method (the moment solvers read the same
  ĉ), so it is the "same motivated ĉ" of the suite. Cost: the revised
  schedule is about 1.2× a constant 0.2c run (a rough ∫ ĉ (1+z) dt count;
  the 0.5c phase after x_V = 0.75 dominates), so the 512³ costs of
  `docs/rt_methods_512.md` §3 scale by about that. As built (PR #46): ĉ
  of each hydro step from the box's x_HII,V at the end of the previous
  step, stateless (so restarts are exact without a checkpoint change), no
  hysteresis, rank 0 broadcasts x on the backends; tests `c_schedule`,
  `restart_smoke_c_schedule` and the backend pair. The (f6, β) of the
  f_esc law were calibrated at a constant 0.2c and need a check with the
  schedule (PR #46's STATUS). Thread A below checks the schedule against
  full c.
* **FLD is not an isotropic Eddington tensor in the two-moment sense.**
  It drops the flux equation: F = −ĉ λ(R) ∇N/κ with a limiter keeping
  |F| ≤ ĉN (Levermore & Pomraning 1981, from memory: λ(R) = (2+R)/(6+3R+R²),
  R = |∇N|/(κN); the paper is needed to confirm the coefficients,
  CLAUDE.md's network rule). The pressure is isotropic in the diffusion
  limit and the Eddington factor rises to 1 in free streaming, but the
  defining feature is that the flux is slaved to ∇N: no shadows, no beams
  (Wu et al. 2021 lump OTVET and FLD on this point,
  `docs/otvet_closure_literature.md`). Two things can be built:
  - **P1**: χ = 1/3 in the M1 pressure of the existing GLF solver, a few
    lines and a new `rt_method` value. The telegraph approximation,
    signal speed ĉ/√3, no beams. Not FLD; must not be labelled FLD.
  - **FLD proper**: a new implicit solver per group (explicit diffusion is
    unstable where κ → 0 with a smooth gradient, since D = ĉ/(3κ)
    diverges). The 7-point system is SPD: PCG with OpenMP on the periodic
    grid; AMReX MLMG on the backend, where FLD has no Courant limit and so
    needs no sub-cycling on fine levels. Coupling reuses the moment path
    (deposit N, absorption through `fgam`, 5 groups with the cell's
    HI/HeI/HeII opacities, `redshift_spectrum`). Tests: the Iliev I-front,
    a shadow test, photon conservation. One to two weeks in the serial
    code, plus the backend port.
  Recommendation: build FLD proper; P1 optional as a cheap extra point.
* **Proposed order:**
  1. ~~Merge PRs #42, #44–#46; finish the 512³ f_esc(z) run; land the ĉ
     schedule~~ done 2026-10-18 (PR #43, AMR gravity, is not needed for
     the uniform suite); check the schedule against full c on the
     post-overlap Γ (thread A below: two runs). Decide the f_esc law and
     case B against case A + RR.
  2. Add FLD (and optionally P1) to the serial moment framework (thread B).
     Run the uniform 512³ suite of all methods at the shared ĉ, f_esc and
     recombination treatment, one node per run; every analysis tool
     (`gamma_power.py`, `reion_power.py`, `igm_stats.py`,
     `rt_methods_runs.py`, the movies) exists. This gives the consistent
     comparison within weeks, without AMR.
  3. Port the moment solvers and FLD to the AMReX hierarchy and
     `recomb_rad` to the backend (thread C), then repeat with two levels.
* **The uniform 512³ rerun of every RT method (user, 2026-10-18):** the
  schedule, the f_esc(z) law, a uniform grid with `pm_refine = 4` and
  1024³ particles, no dark matter in the outputs (`data_files = nodm`,
  PR #43), the previous outputs overwritten; a short paper on the moment
  methods against the rays and the improved closures. The AMR run is
  working but changes the results little, so the suite stays uniform.
  **Decisions (user, 2026-10-18):** (1) the luminosities stay those of
  the 512³ calibration, `data/uv_lf/am_params_128_10mpc.txt` (the L(M)
  fitted so that the FoF halos of the 128³, 10 Mpc/h box, the same cell
  and particle mass as 512³ in 40 Mpc/h, reproduce the observed UV LFs;
  with 1024³ particles the halo counts shift a little, which the base run's
  check absorbs — *wrong, found at the launch on 2026-10-19: the 20-particle
  floor is then 1.3×10⁸ M☉ and the source luminosity density at z = 11–13
  is 20–60× the calibration's; the box ionised by z ≈ 9; see
  docs/STATUS.md, "STOPPED 2026-10-19", and the open decision below*; the Sheth–Tormen table `am_params_st_fof.txt` would have
  changed the emissivity by about 0.04 dex); (2) cooling suppression 200
  and no sink; a sink on the serial path is wanted later; (3) overwrite
  the old run names; (7) no dark matter in the outputs, only in the
  checkpoints (`data_files = gas`); **the recombination treatment (user,
  2026-10-18): case B without recombination radiation is the default of
  the suite** (the base rays and every moment method), **plus one ray run
  with case A + transported recombination radiation** and
  `recomb_rad_cell_onspot = 1` (`reion512_rays_caseA`); the case-B
  configuration is also `make_production.py`'s default. Note for the
  base run's check: the f_esc law was calibrated with case A + RR, and
  case B gives about 10 % less Γ after overlap and a slightly later end
  (`docs/rt_methods_512.md` §4). Disk (user question, 2026-10-18): per
  run the suite needs about what the 2026-10-11 set needed (a case-B ray
  run ≈ 390 GB while running with two checkpoints kept against ≈ 410 GB
  then; the additions are the averaged Γ frames, three more snapshots and
  the 1024³ particles in the checkpoints, 23 GB each); the checkpoints
  dominate, so the script keeps one (`RESTART_KEEP=1`, the writes are
  atomic), which brings the set to ≈ 1.3 TB while running and 0.75 TB
  kept; (4) the substep-averaged Γ_HI, built
  the same day as `gammaHI_avg` (below); (5) the launch script
  `tools/hyak/rt_suite512.sh` (below); (6) the 2048³-mesh probe runs in a
  thread of the user's on klone.
  **Built 2026-10-18 (branch `claude/sleepy-feynman-dx6ic2`):**
  `gammaHI_avg` in `fields` and `movie_fields` (`Simulation::gamma_avg`,
  `gamma_avg_*` in `rt.hpp`; the sum of Γ_HI × dt over the hydro step's
  substeps in double, after each substep's physics; the step average in
  the snapshots, the running average in frames; serial RT only, the
  backend refuses it; `movie_every_substep = 1` for the tests;
  `gamma_power.py --field`, `rt_methods_runs.py --gamma-field`; tests
  `gamma_avg_rays`, `gamma_avg_m1`: the mean of the per-substep frames,
  thread independence, output only), and `tools/hyak/rt_suite512.sh`
  (phases `probe`, `base`, `siblings`, `post`; `OVERWRITE=1` removes the
  old directories; the disk estimate in its header: ≈ 450 GB per ray run
  and 205 GB per moment run while running, ≈ 105 GB each kept, the set
  ≈ 1.9 TB running and 0.75 TB kept, the old set's checkpoints ≈ 1 TB
  freed).
  **The f_esc level (user question, 2026-10-19: raise the emissivity by
  10–20 % before launching, towards the data?)** The thread's reading:
  not blindly, because the suite's configuration already moves away from
  the calibration in that direction. At the same (f6, β): the schedule
  ends reionization ≈ 0.2 earlier than the constant 0.2c of the
  calibration (`runs/sol`: z99 later than 1c by 0.30 at 0.2c, 0.09 at
  0.5c) and lets Γ relax faster after overlap, so Γ at z = 5.4 rises;
  case B instead of case A + RR lowers Γ by ≈ 10 %; the 1024³ particles
  with the 128-box luminosities add a few per cent of ṅ. Net: Γ up,
  the end earlier, at the calibration's f6. A further +10–20 % in f6 moves
  Γ and ⟨F⟩ further above the data (at 256³, f6 0.135 → 0.15 raised Γ at
  z = 5.4 by 25 % and z99 by 0.07) and λ with them; it moves towards the
  data only on ṅ_ion (0.4–0.7 dex below Becker+21), which this
  resolution cannot match together with Γ (`docs/fesc_evolution.md` §5).
  So the plan: **measure, then choose f6**, with `rt_suite512.sh
  precheck`: the suite's exact configuration at 256³ in 20 Mpc/h (the
  same cell size and particle mass, `pm_refine = 2` with 512³ particles)
  at f6 = 0.12, 0.135 and 0.15, one node and ≈ 3 h each in parallel, then
  `precheck-post` (igm_diag + fesc_summary: z99, Γ, ⟨F⟩, λ against the
  data per f6); pick the f6 whose z99 lands at 5.3–5.5 and Γ nearest
  Gaikwad at z = 5.1–5.4, allowing for the 40 Mpc/h box ending ≈ 0.2
  later than 20 Mpc/h at fixed f_esc; then the 512³ base with `F6=<that>`.
  **User decision (2026-10-19): no bump; f6 = 0.135, β = 2.5 stay.** The
  pre-check phase remains in the script but is not part of the launch;
  the base run's numbers at z = 5.4 are reported, not used to recalibrate.
  The launch thread's prompt is "Thread D" below.
  Pre-launch checklist from the assessment of 2026-10-18:
  1. PR #43 is *not* a prerequisite (correction, 2026-10-18): the suite
     is uniform, and `pm_refine = 4` with 1024³ particles is the
     uniform-grid PM mesh of `docs/pm_refine.md`, on `main` since
     2026-10-12 (the code needs only that Ndm divides the 2048³ mesh).
     #43 adds AMR-only gravity plus two script conveniences, `--ndm` and
     `data_files = nodm`. On `main` alone: `make_production.py --pm-refine
     4 --no-ics ...`, then `Ndm = 1024` in params.txt and `ics` linked to
     the existing 1024³ ICs (`$RUNS/hmf512_40mpc_r2/ics`: 512³ gas,
     1024³ particles, 40 Mpc/h, seed 7); `--data-files gas` already omits
     the dark matter, as the first 512³ comparison did;
     `--restart-every 10` is an existing option;
  2. everything runs on the serial path (the moment methods exist only
     there), one node per run, so every run gets case A + RR; raise the
     `--mem` of `rt_methods_runs.sh` and `otvet_closure_runs.sh`;
  3. `pm_refine = 4` with 1024³ particles has never run serially at 512³:
     the host PM arrays at the 2048³ mesh are ≈ 275 GB (mesh force 103,
     int64 hash table 69, density and the P(k) buffer 68, particles and
     links 35) on top of the RT's 150–250 GB, within a 1.5 TB node; a
     two-step test from the existing 1024³ ICs first;
  4. the f_esc law was calibrated at a constant 0.2c with 512³ particles:
     the faster late ĉ raises Γ, the Sheth–Tormen L(M) with 1024³
     particles lowered it (the other thread's uniform run ended at
     z = 5.27 with Γ at half the data, also at 0.1c, case B and with the
     sink); so run the ray base first, check z99 and Γ at z = 5.4, adjust
     f6 if needed, then the siblings from its params.txt;
  5. ~~no star-formation sink on the serial path~~ decided: cooling
     suppression 200, no sink (the sink needs the AMReX hydro backend; a
     serial-path sink is a later item);
  6. ~~Γ for P_Γ without the rays' single-substep noise~~ done: the field
     `gammaHI_avg`, in the suite's `fields` and `movie_fields`;
  7. ~~new run names rather than overwriting~~ the user chose to overwrite
     (the figures of `docs/rt_methods_512.md` and `docs/otvet_closure.md`
     stay in the repository; their snapshots go); `rt_suite512.sh
     OVERWRITE=1` removes the old directories, checkpoints included;
  8. FLD can join later as a sibling of the same base.
  Rough costs at the revised schedule (≈ 1.2× the 0.2c runs): rays
  A + RR 17 h, rays B 10 h, M1 5 h, each OTVET variant 5–6 h; about 60
  node-hours.
* **Open (2026-10-19, from the launch): the halo-mass floor with 1024³
  particles.** The suite's first launch ionised the box by z ≈ 9 because
  `fof_min_npart = 20` with 1024³ particles admits 1.3×10⁸ M☉ halos,
  8× below the floor of the L(M) calibration, and the fitted L(M)
  (L ∝ M^1.19 at low mass, plus the high-z boost) makes them 20–60× the
  calibration's emissivity at z = 11–13 (`docs/STATUS.md`). Choices:
  (i) `m_min = 1.02e9` M☉ (the calibration's 20 × 5.1×10⁷ M☉; or
  `fof_min_npart = 160`), the literal "512³-calibrated luminosities",
  needing a `make_production.py` option and one line in
  `rt_suite512.sh`; (ii) refit L(M) on the 1024³ FoF mass function; (iii)
  512³ particles (`pm_refine` with Ndm = 512). **Decided (user,
  2026-10-19): (ii) in the form of the Sheth–Tormen refit table
  `am_params_st_fof.txt` already used by `fesc512_b2.5_{uniform,amr}`
  (the 2026-10-11 calibration decision), with f6 = 0.135 and β = 2.5
  kept and no precheck; the base first, checked against those two runs'
  early x_V(z), then the siblings.** **2026-10-19 (afternoon, user): f6 tuned
  so that reionization ends at z = 5.5**: the precheck grid gave
  f6 = 0.11 (z99 = 5.59 at 40 Mpc/h, τ = 0.059). **2026-10-21 (user): the
  ĉ schedule made continuous in x_HII,V** (`c_reduced_schedule_interp = 1`,
  linear between the plateau midpoints) after the Γ_HI jumps of ×1.5–2 at
  each step switch were traced to the photon reservoir ṅ λ/ĉ; **the whole
  suite rerun with it, overwriting the step-schedule runs**, base first. **Done 2026-10-22:** the seven runs and the report
  `docs/rt_suite_512.md` (histories method-independent to 0.1 in z; M1 the
  outlier in morphology and P_Γ; the attenuated tensors remove OTVET's
  after-overlap excess, the cone the best match to the rays; Γ within 10 %
  of Gaikwad at z ≥ 5.5 for all methods, λ_mfp 3.5–5× the data). Open
  from it: a lower β rather than f6 to end later at fixed Γ(5.4); the
  λ_mfp excess; the AMR repeat and FLD (threads B, C). The first launch's runs were
  cancelled and the names reused. The halo floor (i) remains the
  alternative if the base's history does not match. **2026-10-19 (afternoon,
  user): tune f6 so that reionization ends at z = 5.5** (the base at
  f6 = 0.135 was heading for z99 ≈ 6.1; the runs stopped again). Measured
  with `rt_suite512.sh precheck` at f6 = 0.06, 0.08, 0.1, 0.135 (256³,
  20 Mpc/h, the suite's configuration): z99 = 6.21 at 0.135, 5.36 at
  0.1, unfinished below (`docs/STATUS.md`); **f6 = 0.11, β = 2.5** for the
  suite, launched 2026-10-19 20:52.
* **Decisions open for the user:** (a) ~~ĉ~~ decided 2026-10-17: the
  schedule above; (b) ~~case B~~ decided 2026-10-18: case B for the suite,
  one ray run with case A + RR; (c) ~~the
  f_esc law~~ β = 2.5, f6 = 0.135 with the 512³-calibrated luminosities,
  checked on the base run first; (d) ~~the uniform-grid suite first~~ yes
  (2026-10-18); open: (e) FLD proper alone, or P1 as well; (f) the paper
  for the FLD limiter. Superseded text follows for the record: (b) case B for the whole
  suite, or port recombination radiation to the backend first; (c) the
  f_esc law once the 512³ run reports; (d) whether the uniform-grid suite
  (step 2) is worth running before the moment methods have AMR; (e) FLD
  proper alone, or P1 as well; (f) the paper for the FLD limiter.

### Thread A: the ĉ schedule against full c (Hyak)

A check of the decided schedule, an extension of `docs/production_run.md`
§9 to the post-overlap Γ. It needs the schedule in the code (the other
thread's work merged into `main`) and two runs.

> Read CLAUDE.md, docs/PLAN.md ("Unified RT-methods suite": the ĉ
> schedule decision), docs/STATUS.md, docs/production_run.md §9 (the
> 128³ convergence set: 0.1c lags the end of reionization by Δz = 0.4,
> 0.3c by 0.14) and docs/cluster.md §7. You are on UW Hyak klone
> (docs/cluster.md: `source tools/hyak/env.sh`,
> `RUNS=/gscratch/astro/$USER/radhydro/runs`). Branch `c-schedule-check`
> off `main`; commit often and push. Stop and report if `main` does not
> yet have `c_reduced_schedule` (PR #46; the production default 0.1c
> below x_HII,V = 0.25, 0.2c to 0.5, 0.3c to 0.75, 0.5c after).
>
> Goal: what the 128³ set did not measure, i.e. the history and Γ_HI
> after overlap with the schedule against full c, in a box with the 512³
> mean free path. Base: the 20 Mpc/h, 256³, 0.2c ray run with the
> f_esc(z) = 0.135 ((1+z)/7)^2.5 sources of the `fesc-evolution` grid
> (the β = 2.5 run of `tools/hyak/fesc_runs.sh`; the 512³ cell size,
> production flags, case A + RR with `recomb_rad_cell_onspot = 1`), or
> `otvcl256` (constant f_esc = 0.23) if docs/PLAN.md says the f_esc(z)
> law was dropped. Make two siblings that differ only in the speed of
> light: the schedule, and constant `c_reduced = 1` (same ICs, slab movie
> frames with the Γ columns, snapshots at z = 15 7 6.5 6.25 6 5.75 5.5
> 5.25 5, `restart_keep = 2`), one whole cpu-g2 node each, about 3 and
> 14 h (the base took 2.7 h at 0.2c). The base itself is the constant
> 0.2c point.
>
> Measure the schedule and the 0.2c base against 1c: z at x_V = 0.1,
> 0.5, 0.9, 0.99, 0.999 and τ_es (`reion_history.py`); ⟨Γ⟩, its PDF in
> ionised cells and P_Γ with r(k) at every snapshot after z = 6
> (`rt_methods_runs.py`, `gamma_power.py`); λ_mfp and ⟨F⟩
> (`igm_stats.py`, `tools/hyak/igm_diag.slurm`); and the lag time
> λ_mfp/ĉ against the run's own λ_mfp(z). Deliverable: a new §10 of
> docs/production_run.md (or docs/speed_of_light.md if it outgrows a
> section) with the tables and figures, and a verdict: the schedule
> passes if x_V(z) is within 0.01 of 1c, Δz(99 %) ≤ 0.1, and ⟨Γ⟩ within
> 5 % and P_Γ within 10 % of 1c at k ≤ 2 h/Mpc after overlap; if it
> fails, say which stage is responsible and propose the smallest change
> of its value or threshold, with the cost it adds. Also confirm the
> restart through a stage switch is bit-identical. Update docs/STATUS.md
> and record the result in docs/PLAN.md.

### Thread B: flux-limited diffusion in the serial RT (cloud)

> Read CLAUDE.md, docs/PLAN.md ("Unified RT-methods suite", "Moment RT
> thread", "OTVET-closure thread"), docs/STATUS.md, docs/rt_moments.md,
> docs/otvet_closure.md §5, then src/rt_moments.cpp and
> include/radray/rt_moments.hpp. Branch `rt-fld` off `main`; commit often
> and push; one PR.
>
> Add `rt_method = fld`: flux-limited diffusion per frequency group in the
> serial RT, beside M1 and OTVET, sharing their injection, deposit
> (`ngam`, `nu`, `dx`), `fgam` absorption, redshifting, tensor dump,
> checkpoint and photon budget. Physics: F = −ĉ λ(R) ∇N/κ with the
> Levermore–Pomraning limiter λ(R) = (2+R)/(6+3R+R²), R = |∇N|/(κ N),
> where κ_g is the cell's absorption coefficient of group g from its HI,
> HeI and HeII densities and the group cross sections (the same κ
> `photo_cell` uses, `rrk::photoion_sigma`). The user supplies the paper
> for the limiter: confirm the coefficients against it before relying on
> them, and flag them until then. Solve N^{n+1} implicitly per RT substep
> (the explicit form is unstable where κ → 0): a 7-point SPD system on
> the periodic grid, PCG with a Jacobi preconditioner, OpenMP with
> fixed-order reductions so the result is thread-independent, λ(R) lagged
> from N^n, a tolerance parameter. Put the absorption either inside the
> solve or in the `fgam` scaling the moments use: choose one, document
> why, and conserve photons to float precision in the `ray.log` budget
> line. Deposit N as the moments do; store F = −D ∇N for the `dx` deposit,
> the flux diagnostics and the tensor dump (D from the LP Eddington factor
> f = λ + λ²R², so the tensor tools can compare it). Optional and cheap:
> `rt_method = p1`, the two-moment solver with χ = 1/3, labelled P1 and
> never FLD.
>
> Tests (label `moments`): photon conservation; the Iliev test 1 I-front
> against the finite-c solution as `ifront_rsla_m1`; a shadow test showing
> FLD casts none (documented behaviour, not a failure); thread
> independence for 1, 2 and 4 threads; a bit-identical restart; and the
> whole fast suite unchanged, every existing method byte-identical. Then
> `tools/analysis/rt_methods.py` at 32³ with FLD (and P1) added, and
> docs/rt_fld.md: the method, the solver, the cost per substep against M1
> at 128³, the caveats. Leave the AMReX port for thread C but write down
> what it needs (MLMG on the hierarchy; no Courant limit on fine levels).
> Update docs/STATUS.md and docs/PLAN.md.

### Thread D: launch the uniform 512³ suite on klone (2026-10-19)

> Read CLAUDE.md, docs/PLAN.md ("Unified RT-methods suite": the decisions
> of 2026-10-18/19 and the pre-launch checklist), docs/STATUS.md,
> docs/cluster.md and the header of tools/hyak/rt_suite512.sh. You are on
> UW Hyak klone (`source tools/hyak/env.sh`,
> `RUNS=/gscratch/astro/$USER/radhydro/runs`). Branch `rt-suite-512` off
> `claude/sleepy-feynman-dx6ic2` (it holds `gammaHI_avg` and the launch
> script and contains `main` as of 2026-10-19; if that branch's PR has
> merged, branch off `main`). Commit often and push; one PR at the end.
>
> Goal: the uniform 512³ rerun of every RT method for the paper on the
> moment methods against the rays: 40 Mpc/h, 512³ gas, 1024³ particles on
> the 2048³ PM mesh, the ĉ schedule, f_esc(z) = 0.135 ((1+z)/7)^2.5 with
> the 512³-calibrated luminosities (no bump: user decision 2026-10-19),
> case B for the base and the moment methods plus one ray run with case A
> + recombination radiation, cooling suppression 200, no sink, no dark
> matter in the outputs, `gammaHI_avg` in the snapshots and frames. All
> runs serial, one whole cpu-g2 node each. The old runs of the same names
> are overwritten (user decision). Everything is in
> `tools/hyak/rt_suite512.sh`; do not change its defaults except as below.
>
> 1. **Build** the branch on a compute node (`tools/hyak/build_hyak.sh`),
>    then `ctest -R "gamma_avg|c_schedule|movie_slab"` there.
> 2. **Disk.** `du -sh $RUNS/reion512_rays*` and `df -h /gscratch/astro`;
>    record the sizes in docs/STATUS.md. The script removes the old
>    directories itself with `OVERWRITE=1`.
> 3. **Probe:** `tools/hyak/rt_suite512.sh probe` (3 steps of the base in
>    `$BASE/probe`, one node, about an hour). From its output record the
>    peak resident memory (the `/usr/bin/time -v` line) and the PM time
>    per step (`timing.txt`); the estimate is ≈ 275 GB of PM host arrays
>    and a few per cent of the RT step. Stop and report if the memory
>    exceeds 700 GB or the PM step exceeds 10 min.
> 4. **Base:** `OVERWRITE=1 tools/hyak/rt_suite512.sh base` (about 10 h).
>    `reion_production.slurm` resumes from the checkpoint by itself and
>    writes `DONE`; resubmit if a job dies. When it is done, run
>    `tools/analysis/reion_history.py` and `igm_stats.py` (or
>    `tools/hyak/igm_diag.slurm`) on it and report z at x_V = 0.5, 0.9,
>    0.99, τ_es, and Γ_HI, ⟨F⟩ and λ_mfp at z = 5.9, 5.4 and 5.1 against
>    `data/igm/igm_z5_6.txt`, next to the `fesc512_b2.5` values of
>    docs/fesc_evolution.md §4. Report only: f6 is not retuned.
> 5. **Siblings:** `OVERWRITE=1 tools/hyak/rt_suite512.sh siblings` (the
>    case A + RR rays ≈ 17 h, M1 and the four OTVET variants ≈ 5–6 h
>    each; they run in parallel on the remaining nodes). Then
>    `tools/hyak/rt_suite512.sh post` with `--dependency=afterany` on
>    their jobs, or by hand when they are done.
> 6. **Report** in a new `docs/rt_suite_512.md` (the configuration table,
>    costs, the histories, Γ_HI with `gammaHI_avg`: `gamma_power.py
>    --field gammaHI_avg` and `rt_methods_runs.py --gamma-field
>    gammaHI_avg`, the IGM table, the movie), as docs/rt_methods_512.md
>    did for the first set; keep that document and docs/otvet_closure.md
>    as they are (their figures are in the repository). Note anything that
>    differs from the first set in the methods' ordering. Update
>    docs/STATUS.md and docs/PLAN.md.
>
> Do not run the pre-check phases, the AMReX backends or AMR. If a run
> crashes, fix the cause on the branch, rebuild, and resume it from its
> checkpoint; a bit-identical resume needs the same parameters.

### Thread C (after A and B): the moment methods and FLD on the AMReX hierarchy

Outline only; to be written when A and B are done. Scope: `rt_method =
m1 | otvet | fld` with `rt_backend = amrex` on one level (bitwise against
the serial solvers for the explicit methods, round-off for FLD's PCG
against MLMG), then on the refined levels: 2^l × `moment_nsub` subcycles
per coarse substep for the explicit transport with refluxing of the
moment fluxes, MLMG for FLD, the OTVET tensors on the fine cells (the thin
and screened kernels by the backend's FFT; the cone's near-field march to
be designed); `recomb_rad` on the backend (block emission and
`recomb_rad_cell_onspot`); then the 512³ suite with two levels.

## Rays at the refinement boundaries (2026-10-20/21)

* **Decisions (user):** `amrex_split_on_entry = 1` (rays split on arrival
  in a finer level, no radius clamp) and `amrex_ghost_rule = conserve` (a
  fine ray's deposit outside its level goes to the parent with weight
  1/(1 + √fgam): the parent absorbs what the ray loses) are the defaults.
  Evidence: `docs/stage_f.md` §3, "Rays at the level faces".

## Stage G thread (2026-10-22): gravity on the hierarchy (`pm_level_solve`)

* **Request (user):** WP3 of `docs/zoom_turbulence.md` §4.3: particles on
  the finest level covering them, the CIC deposit per level, the level
  Poisson solve with AMReX MLMG (MLPoisson) and Dirichlet boundaries from
  the parent's potential, the 4-point gradient and the per-level kick;
  level 0 keeps the FFT, bitwise. Behind a flag (`pm_level_solve`, default
  off) with `pm_gas_levels` kept as the comparison; deterministic across
  rank counts. Tests: the Ewald single-particle force on a refined level,
  the refined-everywhere run against the uniform 2N run, momentum
  conservation, rank independence and restart; then T1 of §5. Profile the
  solve at 128³ with two levels on klone.
* **Implementer's choices** (`docs/stage_g.md`): one particle container
  with the hierarchy's levels (AMReX's Redistribute by level, the AMReX
  position at the finest level's resolution); deposits in density units
  with per-level fixed-point bits; the [1, 3, 3, 1]/8 restriction (the
  parent CIC's spectrum; the plain mean of the children made the coarse
  source NGP-like and gave 5–8 % far-field force errors); the fine CIC
  mass that falls outside a level lumped into the adjacent parent cells;
  MLMG with a fixed number of V-cycles, the smoother as the bottom solver
  and a multigrid depth fixed by the blocking factor (no dot products:
  bitwise layout-independent), `setEnforceSingularSolvable(false)`;
  tri-quadratic interpolation of the parent's potential into a level's
  ghost cells; the kicked momenta averaged down as in `pm_gas_levels`.
  More particles than base-mesh cells allowed (the T1 test: 128³
  particles on a 32³ base). AMReX built with its linear solvers
  (`amrex-26.10-mlmg` on klone).
* **klone profile:** submitted by the user (2026-10-24), results in
  `docs/stage_g.md` §5.1; it led to `pm_mlmg_bottom_sweeps` (default 64,
  an implementer's choice: AMReX's 8 bottom sweeps stalled a level whose
  width has an odd factor).
* **Decision (user, 2026-10-23): no composite (two-way) solve**, at
  least for now and probably not at all: the level solve is what Enzo and
  RAMSES use; its cost is the momentum change across level boundaries
  (5e-4 of the summed gas |Δp| per step with a region) and a self-force
  of 4e-6 of the force at one cell near a boundary (`docs/stage_g.md`
  §1.1, §3), to be revisited only if the zoom runs show the region's
  boundary doing something unphysical.
* **Decisions (user, 2026-10-29), from the zoom cost discussion:**
  - **About 10 rays per fine cell** in the zoom levels: the per-level ray
    budget stays at `nray_max_factor` × the level's cells (production 15;
    the 512³ run held ~11 per base cell). The Z3 RT estimate is therefore
    its upper case, ~2.5 × 10⁵ core-hours (`docs/zoom_turbulence.md` §4.4,
    §7); the beams at the zoom boundary remain the fallback if the
    measured cost at Z1/Z2 demands it.
  - **The fine levels need gravity on a finer timescale than the base
    step.** Today (Stage G) every level is kicked once per base step;
    sub-cycling the PM per level (a level solve and kick at each level's
    own step, Enzo/RAMSES style) is a new work item for WP3 before Z2.
    Cost: up to about the hydro's again at the finest level (~3 × 10⁴
    core-hours at Z3 if solved at every finest-level step).
* **Follow-up built (2026-10-31, branch `stage-g-subcycle`):**
  `pm_level_subcycle` (`docs/stage_g.md` §6). Implementer's choices for
  review (§6.7): kick–drift–kick per refined substep (Strang with the
  hydro, one solve per substep); level 0 solved by FFT after each of its
  hydro substeps for level 1's boundary values (4 FFTs per base step; its
  kick still once); the parent's closing solve with its children's mass
  predicted by a virtual drift, no corrector; level-0 particles enter the
  hierarchy only at the hydro calls' starts; orphans up to 2 cells.
* **Decisions (user, 2026-11-02), on `pm_level_subcycle`'s open choices
  (`docs/stage_g.md` §6.7):**
  - **Level 0's 4 FFTs per base step are accepted:** level 0 is solved
    after each of its hydro substeps (and at each hydro call's start) for
    level 1's time-interpolated boundary values; its kick stays once per
    base step. (The alternative, level 0's potential held constant over
    each half step, is not built.)
  - **No corrector solve for now; revisit at Z1.** A level's closing solve
    keeps using its children's predicted mass. The diagnostic
    `RADRAY_PM_CORRECTOR_CHECK=1` computes the corrector, reports its
    difference from the prediction near each level boundary and discards
    it (results unchanged), so Z1 can decide whether it is needed.
* **Decision (user, 2026-11-02): `pm_level_solve`'s restriction exact
  always, no flag.** `restrict_and_spill` divides the fine boxes' summed
  partials once (floor quotient and remainder per box) instead of
  truncating each box's partial, which made level 0's deposit depend on
  the fine box layout (the rank count) by ~1e-13. `pm_level_solve` has no
  Fortran original, so the old bits are not kept (`docs/stage_g.md` §1
  item 3).
* **Decision (user, 2026-10-31): rectangular zoom levels, no irregular
  levels for now.** Each zoom level is the bounding box of its tagged
  region (the cells holding particles of a finer mass class) plus the
  nesting buffer: one rectangle per level that follows the region's bulk
  flow, so the level solve's multigrid always coarsens to a few cells.
  The cost is the cells between the Lagrangian region and its box
  (estimated 1.5–3× per level, not measured). Irregular levels (tight
  Lagrangian levels, or `pm_level_solve` in density-tagged runs) would
  need the gravity mesh padded to the bounding box (`docs/stage_g.md`
  §5.1); not built until needed.

## Zoom-in turbulence programme (2026-10-22)

* **Request (user):** a plan to zoom repeatedly on one region of the box
  and resolve the turbulence an I-front drives as it passes, the physics
  of Cain, McQuinn, Scannapieco, D'Aloisio & Trac 2026 (PRD 113, 023050;
  uniform 0.25 h⁻¹ Mpc boxes with plane-parallel fronts) inside a full
  reionization run. The ICs are seeded at the region's resolution; the
  region holds at least 1024³ cells; klone builds it up and a proposal
  for allocation time funds the suite; magnetic fields come later.
* **Plan:** `docs/zoom_turbulence.md` (work packages WP1–WP8, the
  ladder Z1–Z4, the validation rungs T0–T5, cost estimates, the proposal
  skeleton). No decision taken yet: the open choices are its §9 (base
  box, rungs, regions, IC tool and cosmology, the RT's HEALPix cap or
  beams and the coarse-substep rule in the zoom, preheating variants,
  MHD scope, proposal venue).
* **Decisions (user, 2026-10-22):** base 40 h⁻¹ Mpc / 512³; the rungs
  Z1–Z4 of `docs/zoom_turbulence.md` §3; one mean-density region first,
  then a void and a filament patch; 1LPT ICs with Planck cosmology (so
  the cosmology becomes a runtime parameter set, the original as the
  default); raise the HEALPix cap first, beams only if the ray counts
  demand it; no preheating in the first runs; MHD later, with the
  Biermann battery and one more non-ideal term at the I-fronts; the
  proposal to NSF ACCESS as Discover (< ~10⁶ core-hours, a paragraph,
  quick) then Accelerate (< ~3 × 10⁶, a few pages). On the IC tool the
  user asked why extending `make_ics.py` was recommended over MUSIC; the
  answer (`docs/zoom_turbulence.md` §4.1) proposes MUSIC with a
  converter, to be confirmed.
* **Decisions (user, 2026-10-22, later):** MUSIC with a converter for the
  zoom ICs (confirmed); a slow ĉ such as 0.1c is acceptable provided the
  light-crossing time of the smallest subregion exceeds the sound-crossing
  time of one of its cells (`docs/zoom_turbulence.md` §4.4: ĉ ≲ 0.07c on
  a 1024³ rung at 20 km/s; and the RT–hydro coupling interval, today the
  50–100 Myr hydro step, must be shortened while the front crosses the
  zoom, which the T4 test is to size); regions are chosen by ionization
  time as well as by density.
* **Request (user, 2026-10-22):** a stage that reproduces C26's uniform
  small boxes and the turbulence they show, before and alongside the
  zooms: `docs/zoom_turbulence.md` §3b (WP0: the plane-parallel RT-domain
  mode of `docs/plane_parallel.md`, the 0.25 h⁻¹ Mpc resolution ladder
  C1–C2, the E(k) comparison), a parallel track from now and the content
  of the ACCESS Discover request.
* **Request (user, 2026-10-22, later):** WP5's runtime cosmology
  (`omegam`, `omegab`, `hubble0`, `sigma8`, `ns` as params.txt keys, the
  original's float literals as defaults so that every stored reference and
  Fortran comparison stays bitwise, threaded through cosmology.hpp, the
  rates' and halo units and `tools/ics`), `z_init` as a parameter, and a
  temperature floor `T_min` from a redshift `z_floor` in the RT cell
  physics, off by default; tests and `docs/production_run.md`. Done:
  `docs/production_run.md` §10. Choices made there (no user decision
  needed, recorded for review): params.txt values are rounded to real(4)
  like the original's literals; the floor applies at z < `z_floor` and
  `T_min > 0` without `z_floor` is an error; the floor also lifts the
  neutral photon-free cells the original's RT physics skips, but not the
  hydro/PM limits; `radhydro` and `pm_driver` check the ICs' `ics_info.txt`
  (z_init and cosmology) unless `ics_check = 0`.

## X-ray preheating from the source model (2026-10-26)

* **Question (user):** does the code include Compton cooling? Yes: Compton
  cooling and heating off the CMB (`coef_cool(14)`), as in the original, but
  only in cells the RT processes (ionised or reached by photons), and with no
  residual electrons in the neutral ICs (`docs/xray_heating.md` §0).
* **Request (user):** start a preheating model from the X-ray background,
  with the X-ray emissivity predicted from the mass function fit that the
  source model was calibrated with and the SFR the source model implies.
  The user will supply papers with an X-ray emission model later; until then
  a simple model, to be improved.
* **Done (behind `xray_heating = 1`, default off):** a uniform background from
  ρ̇_*(z) of all halos above 10⁴ K (the Sheth–Tormen refit × L_UV(M, z)/l_per_sfr),
  L_X/SFR = 10^40.5 in 0.5–2 keV with an E⁻¹ spectrum from 0.5 to 10 keV,
  cosmological transfer with the box's mean absorbers, the Shull & van
  Steenberg energy split in the cell physics; `docs/xray_heating.md`.
* **Open for the user:** the emission model from the papers (L_X/SFR and its
  dependence on metallicity, the spectrum and its soft cut-off), the
  secondary-electron fractions, whether to go on to an inhomogeneous
  treatment (an X-ray group in the RT) (`docs/xray_heating.md` §5).
* **Request (user, 2026-10-26, later):** check that the simulations reproduce
  the expected temperature history before preheating, Compton cooling off
  the CMB in particular. Result (`docs/thermal_history.md`): they do not.
  The unheated gas follows the code's floor (instantaneous decoupling at
  z ≈ 216), 0.60–0.76× RECFAST, because the ICs start at the floor and
  neutral gas has no residual electrons for Compton coupling (quirk T1).
  **Decision needed:** whether to add the proposed fix (RECFAST initial
  temperature plus residual-electron Compton coupling), behind
  `legacy_physics = 0` or a new key, and whether to lower the unsplit
  hydro's 1 K floor.
* **Decisions (user, 2026-10-26):** implement the fix with a new key
  `thermal_init` (not `legacy_physics = 0`), and lower the thermal floor.
  Done: `thermal_init = floor | recfast` and `thermal_floor` (K; 0.1 K by
  default with recfast, chosen to stay below the coldest physical gas,
  voids at ~0.2 K at z ≈ 6, while bounding the unsplit hydro's
  numerically over-cooled cells; `docs/thermal_history.md` §4).

## Zoom ICs from MUSIC, thread D (2026-10-23, branch `zoom-ics`)

The converter `tools/ics/music_convert.py` and the ladder generator
`tools/ics/music_ladder.py` (`tools/ics/music/README.md`). Decisions taken
in the thread; **confirmed by the user on 2026-10-23**, including the
ladder below (Z1 = the Z3 ladder at levelmax 13, 96³):

* **Amplitude and velocities from the code's growth (as asked).** MUSIC
  normalises σ₈ today and scales back with its own growth, which has no
  radiation (Ω_r = 0 in its log; D₊ at z = 300 is 6 % below the code's,
  f = 1.000 against the code's 0.944). The converter multiplies every field
  by r_D = D_code(a)/D_MUSIC(a) (MUSIC's computed from the exact integral and
  checked against its log), so the fields carry σ₈ evolved back with the
  code's growth, as `make_ics.py` does. Velocities: without velocity
  transfer functions (Eisenstein–Hu) v = (dD/dτ)/D × displacement, the
  code's growing mode exactly; with CAMB's v_CDM, v_b columns (which carry
  f(k) at z_start) v = (d ln a/dτ) × MUSIC's velocity displacement, i.e.
  CAMB's f(k) with the code's H(a) (using (dD/dτ)/D there would count f
  twice).
* **Ndm = Ngas = N on every level**, one particle per MUSIC cell; the base
  `xv_dm.init` keeps all N³ particles so the code reads it as today, and
  the finer classes (`xv_dm.L<l>`, the cells not covered by the next level)
  supersede the base particles under level 1 (`ics_levels.txt`). Velocities
  of every level in level-0 cell units (the AMReX hierarchy's convention).
* **Cosmology until thread C:** a preset (`original`, `planck_c26`) or the
  five keys `omegam omegab hubble0 sigma8 ns` (`pmcosmo.Cosmology`, the
  names thread C is to read from params.txt); the converter refuses a MUSIC
  run made for another cosmology and writes the target into
  `ics_info.txt`. The code itself does not yet check `ics_info.txt`
  (thread C).
* **The ladder: the region is given once, at the deepest level**
  (`--ladder-max`), and every rung's grids follow from it by MUSIC's own
  coarsening rule, the finest one written exactly (`ref_center` +
  `ref_dims`). Reason: MUSIC2 constrains a level's noise to its parent by
  Fourier splicing over the level's whole patch, so the noise depends on the
  grid; with `ref_extent` at each rung's own levelmax (as `zoom_z3.conf` was
  written) Z1's level 13 would be a different grid from Z3's and its noise
  redrawn. With the generator the shared levels are identical (noise to
  1e-15, the gas outside the deeper rung's new level bit for bit). A rung's
  finest region is therefore the deepest region plus the shells of the
  levels below it: Z1 = level 13 over 96³ cells (0.47 Mpc/h) for the
  0.3125 Mpc/h Z3 region. **Open (user):** `docs/zoom_turbulence.md` §3's
  table gives Z1 as 512³ over 2.5 Mpc/h and Z2 as 1024³ over 1.25 Mpc/h,
  while the README calls Z1 and Z2 `zoom_z3.conf` at levelmax 13 and 15;
  both cannot hold with an exact ladder (a Z3 that kept a 2.5 Mpc/h level 13
  would carry 512³ cells there, not a thin shell). The generator does the
  latter; the former needs per-level minimum extents (a small addition).
* **Seeds:** seed[l] = seed + 1000 (l − base level) for the zooms (the rule
  of the hand-written `zoom_z3.conf`); the uniform C ladder keeps one seed
  at the finest rung's level (`c2_uniform.conf`, MUSIC restricts it down).
* **Test data:** the fast suite's zoom is a committed MUSIC output packed to
  `.npz` (895 KB, mantissas rounded to 14 bits; numpy only), not the
  in-repo nest of §4.1 steps 1–2, which is not built.
## Plane-parallel RT-domain mode (2026-10-26)

* **Decisions (user, 2026-10-26, the open questions of
  `docs/plane_parallel.md`):** cooling fully on in the plane-parallel
  problems (`cool_suppress_overdensity = 0`; the code default stays the
  original's 200); one face per domain and direction (`plane_faces = +x
  +y`, two orthogonal directions as DM20 and C26); no Supplemental §C 2
  procedure (follow the C26 text: hydro and gravity to z_re, then every
  face at the full Γ_HI at once, the reduced ĉ from the existing
  schedule); the C1 ladder with fixed 8³ domains of 31.25 kpc/h at every
  resolution. **Also requested:** a mode with one plane-parallel front
  crossing the entire box: `plane_ndom = 1` with a single face.
* **Implementation choices (this thread; `docs/plane_parallel.md`,
  "Implementation"):** the 5 groups carry the equal-photon bins of ν^−1.5
  with the photon-weighted mean frequency of each bin as the group's
  effective frequency, and the grid's optical depths use these
  frequencies; the photons per ray are set so that Γ = n_γ σ ĉ of a lit
  cell equals Γ_HI exactly (checked to 5e-8); the face rays are never
  split, merged or redshifted and are deleted at the far face; the halo
  finder and the halo sources are off in the mode; the step before z_re
  lands on it. **`photon_consume_dense = 1` in the plane-parallel problems
  (user decision, 2026-10-29):** the original lets cells denser than 50×
  the mean ionise without consuming photons (`rho_source` in
  `docs/port_notes.md`); the plane-parallel problems and
  `make_production.py --plane-parallel` set 1 so dense gas self-shields.
  **With P11 (user decision 2026-10-28, below)** `photon_consume_dense`
  follows `legacy_physics`, so `legacy_physics = 0` turns it on and
  `make_production.py` no longer writes the explicit line; with
  `legacy_physics = 1` the default stays the original.
* **The default floor of the plane-parallel problems (user decision,
  2026-10-29):** no preheating floor by default (`T_min = 0`), and the
  original's 1 K floor lowered to 0.1 K in the plane-parallel problems
  (`make_production.py --plane-parallel` writes `thermal_floor = 0.1`):
  the mean-density adiabat crosses 1 K at z ≈ 8, so in the C26 boxes the
  unheated gas ahead of the fronts sat on the clamp. With `legacy_physics
  = 0` a `thermal_floor` below 1 K now also lowers the 1 K clamp of the
  RT physics floor (`docs/thermal_history.md` §4); the code default and
  every legacy combination stay byte-identical.
* **The pre-heating floor (user decision, 2026-10-29):** the C26 / DM20
  stand-in for X-ray heating is a temperature floor with a plain switch-on
  at z = 15, no ramp. The keys are PR #8's `T_min` (K, default off) and
  `z_floor` (`docs/production_run.md` §10), whose floor acted in the RT
  cell physics only; it now also raises the hydro floor and the PM clamp
  (`docs/thermal_history.md` §5), so it holds in the plane-parallel mode
  before `plane_z_re`, where the RT does not run. `make_production.py
  --T-min` writes `z_floor = 15` unless given. The existing `thermal_floor`
  is global from the ICs, so a 1000 K floor from z = 100 would hold the
  gas far above its adiabat through the whole pre-reionisation history
  and suppress the minihaloes and filaments that form before z = 15; the
  switch-on reproduces what C26 did, an impulsive injection the gas then
  smooths on its sound-crossing time. `xray_heating` is the physical
  alternative (serial only). (This thread's `preheat_floor`/`preheat_z`
  of PR #12's first commit were folded into `T_min`/`z_floor` when PR #8
  reached `main` first.)
* **The step caps (the T4 test of `docs/zoom_turbulence.md` §4.4):**
  `dt_max_myr` and `rt_substeps_max`, default off; in plane mode they act
  from the turn-on, otherwise always.
* **The turn-on step (user request, 2026-10-28: "could we just make sure
  the first step after turn on of RT is small in plane parallel
  cases?"):** `plane_turnon_cfl` (default 1 in plane mode, 0 = the step
  before 2026-10-28) and `plane_turnon_temp` (default 2e4 K). The hydro
  step runs before the RT of the same interval, so the step that starts
  at z_re is sized by the cold gas (25 Myr at 64³ in the T4 problem) and
  the photoheated gas waits that long for its first hydro response. That
  one step is now at most the CFL step 2 dt_gas_factor / (cmax_gas +
  c_hot), c_hot the sound speed of fully ionised gas at 2e4 K; the steps
  after it are unchanged (their cmax_gas already holds the hot gas).
  Implementation choices (this thread; `docs/plane_parallel.md`, "Turn-on
  and the step caps"): μ of H II + He III (2X + 3Y/4 particles per m_H,
  the code's own X, Y, γ, k, m_H); the cap applied after the other caps
  so that it changes nothing when it does not bind; a function of a only
  (a = a_re to 1e-9), so a restart at z_re repeats it bit for bit.
  `make_production.py --plane-parallel` needs nothing (the default is on).
  Added in this thread: `plane_turnon_courant` (default 1), because the
  T4 runs at 64³ show the requested CFL step with c_hot (20 Myr) does not
  remove the lag while a ~1 Myr turn-on step (0.05) does.
* **Decision (user, 2026-10-28):** `plane_turnon_courant = 0.05` is the
  default (the turn-on step ~1/20 of the hot cell crossing, ~1 Myr at
  64³, one extra hydro step).
* **No `dt_max_myr` cap in the production plane-parallel problems (user,
  2026-10-30):** the short turn-on step is the solution to the coupling
  lag; `make_production.py --plane-parallel` writes no `dt_max_myr`, so
  the steps after the turn-on stay the CFL steps (the T4 runs at 64³ leave
  12–14 % in E(k) at 200–400 Myr from them, against 2 % with a 1-Myr cap;
  `--dt-max-myr` remains for tests).
* **The C1 ladder's initial conditions (2026-10-30, after PR #15):**
  `tools/hyak/c1_ladder.sh` makes C26's set-up by default: MUSIC in uniform
  mode from z = 300 with CAMB's separate CDM and baryon transfer functions
  (`c2_uniform.conf` at level log2 N, the seed at level 10, so the rungs
  and the linear-growth box share their modes), the C26 cosmology, and
  `thermal_init = recfast` with that cosmology's `recfast_table`.
  `ICS=zeldovich` keeps the ladder of before (z = 100, original
  cosmology, floor history). Because recfast is refused with
  `amrex_state = 1`, every rung with recfast runs the serial build on a
  whole node (512³ included, ~100 GB with the sweep transport);
  `THERMAL=floor` gives the 512³ rung the backend as before.
* **No SN heating in any run (user, 2026-10-30: "I want supernova
  heating to be zero in all runs").** `photo_cell`'s sub-grid SN heating
  (T > 10⁴ K and ρ > `rho_source` = 50× the mean: eSN eSF ρ c²/t_dyn,
  with or without sources) is behind the new key `sn_heating` (1, the
  default, is the original and byte-identical; 0 = off, both drivers and
  both RT paths); `make_production.py` writes `sn_heating = 0` for every
  problem (`--sn-heating 1` restores it). Found in the C1 ladder: with
  `cool_suppress_overdensity = 0` its (200/x)^1.5 damping is gone and the
  photoheated minihalo gas exploded (vmax_gas ~2000, 0.2-Myr steps at
  128³/256³; `docs/plane_parallel.md`, "The C1 ladder from C26's ICs").
  Every reionisation run before 2026-10-30 had it (damped above 200×
  there); its effect on them was not measured. Not tied to
  `legacy_physics`; no Fortran mirror.
* **The coupling cap scales with the cell (user, 2026-10-30), replacing
  "no cap" for the plane-parallel problems.** With the CFL step after the
  turn-on (≈ 0.45 Δx/c_hot) gas next to a cooling clump was drained and
  heated numerically within one RT–hydro coupling interval (2 × 10⁶ K at
  Δ = 0.1, 64³). A hard `dt_max_myr` was not well motivated (user: "shouldn't
  it scale with size of cell?"), so the new key `plane_couple_courant` = C
  caps every step from z_re at C Δx/c_hot (c_hot of the turn-on rule);
  C = 0.15 (user decision; the loosest value tested that removes the hot
  cells at 64³: 5 Myr there, 2.6/1.3/0.65 Myr at 128³/256³/512³).
  Default 0 = off; `make_production.py --plane-parallel` writes 0.15.

## Dense gas consumes photons: P11 under `legacy_physics = 0` (2026-10-28)

* **User decision:** dense gas must consume photons by default in
  production. Following the ground rules (the original stays the
  default; corrections go behind `legacy_physics`), the key
  `photon_consume_dense` now works like `photon_conserve` (B17): −1 (the
  default) follows `legacy_physics`, so it is on with `legacy_physics = 0`
  and off (the original `rho_source` factor of `photo_cell`) with
  `legacy_physics = 1`; an explicit 0 or 1 overrides in either mode. ID
  **P11** (`docs/port_notes.md` §5b).
* **Scope:** only the photon-consumption factor of `photo_cell`. The other
  two uses of `rho_source` stay as they are in both modes: the SN heating
  above 50× the mean (a subgrid feedback term, not photon bookkeeping)
  and the `rho_source`-weighted clumping factor of the gas summary (an
  output diagnostic compared with the Fortran full harness).
* **No Fortran mirror** (user decision 2026-10-08: new flags need none),
  so every comparison of a `legacy_physics = 0` run with the Fortran
  harnesses or their stored outputs sets `photon_consume_dense = 0`.
* **Production:** `make_production.py` (`legacy_physics = 0`) gets it
  without a line; `--photon-consume-dense 0` restores the original. It
  lowers the effective escape fraction, so the f_esc(z) calibration
  (`docs/production_run.md` §8, already pending for the ĉ schedule) must
  be redone with it. A run already in progress keeps the old behaviour
  only if `photon_consume_dense = 0` is added to its `params.txt` before
  it is restarted with a binary that has P11.

## The unsplit hydro's over-cooled cells, U7 (2026-10-27)

* **`dual_e_self = 1` for production and for `thermal_init = recfast`**
  (user, 2026-10-27). `make_production.py` writes `dual_e_self = 1` with
  the unsplit hydro (`--dual-e-self 0` for the scheme before the key).
  In `apps/radhydro`, `thermal_init = recfast` makes it the default; an
  explicit key wins. Without `recfast` the code default stays 0, so
  every existing run is byte-identical (`docs/hydro_unsplit.md` §7, U7).

## Rank 0 without the full grid copy (2026-10-29, branch `rank0-no-mirror`)

User decisions (2026-10-29):

- Remove rank 0's full copy of the grid under `amrex_state = 1`
  (`docs/rank0_streaming.md`). At 1024³ it was about 270 GB of the
  458 GB peak of rank 0, and at 2048³ it would be about 2 TB.
- Leave the halo finder on rank 0's particle copy for now. A distributed
  friends-of-friends is a separate, later project. Runs that need no halo
  sources, such as the plane-parallel mode, can turn the halo finder off.
- Recommendation adopted: do the grid part first, then the power spectrum
  on the level, which frees the host PM mesh arrays on rank 0.

## Why the closures do not change ⟨Γ_HI⟩ after overlap (2026-11-06, branch `absorbers-wu21`)

Thread prompt of 2026-11-06 (the paper's §5): find out why the moment
methods' Γ_HI, λ_mfp and ⟨F⟩ agree with the rays' in the 512³ suite when
Wu, McQuinn & Eisenstein 2021 predict over-ionised absorbers. Decisions
in the prompt, followed:

* Phase 1 on the existing snapshots only (no new runs): the photon sink
  by density and neutral fraction with the code's own rates, the
  self-shielding curves, Wu's ratio in δ bins, the resolution of the
  absorbers; tool `tools/analysis/absorber_budget.py` with a synthetic
  self-test under ctest (a new label `analysis`, none existed); report
  `docs/absorbers_closures.md`. Result: H1 decisive (no self-shielding
  cell in any run), H2 a hidden 5–11 % emissivity difference at z ≈ 6
  that P11 would expose, H3 yes (the sink is diffuse and, after overlap,
  mostly the growing in-flight reservoir).
* Phase 2 proposed with node-hours and disk, **not launched**: (c)-cheap
  the single-absorber `rt_driver` test, (a) 256³/20 Mpc/h with P11 on
  and off, (b) 512³/20 Mpc/h. Wu+21 taken only from
  `docs/otvet_closure_literature.md` §1 (arXiv unreachable from klone);
  the 1.3–1.4× and 0.4× are quoted from those notes.
* **User decisions (2026-11-06):** run Phase 2 (c) and (a), not (b)
  ("yes, let's start with 1 and 2 but not 3"); an AMR run with M1/OTVET
  may follow if the absorbers can be resolved; PR #27 merged. Results in
  `docs/absorbers_closures.md` §5–7: the cone tensor is the closure to
  carry forward; P11 needs the f_esc(z) recalibration (f6 ≈ 0.13).

## τ_eff over 50 Mpc/h and 21cmFAST against the RT methods (2026-11-05/06, branch `taueff-21cmfast`)

Thread prompt of 2026-11-05 (the RT-closure paper's Figures 7 and 8;
report `docs/taueff_21cmfast.md`). Decisions in the prompt, followed:

* The seven runs of the uniform 512³ suite, read only; every parameter
  from their `params.txt` (the §1 table of `docs/rt_suite_512.md` is
  stale); compare at fixed z (user decision); outputs under
  `$RUNS/rt_closure_paper/`.
* Part A: `igm_stats.py --taueff L` (a new option, the default output
  unchanged) keeps each redshift-space skewer's flux; box-length and
  50 Mpc/h segments (a skewer joined to 10 Mpc/h of another: not one
  sightline; the box misses > 40 Mpc/h modes, so the scatter is a lower
  bound), raw and rescaled by A to Bosman+22's mean flux. Figure 7 by
  `taueff_plot.py`. The prompt's expectation (thin OTVET broader, M1
  narrower) does not hold: the order is reversed, because on the box's
  scales Γ is correlated with density and τ ∝ ρ²/Γ (the uniform-Γ
  diagnostic added to `--taueff`). The optional slab analysis (A4) was
  cheap and done, its real-space offset measured first.
* Bosman+22's τ_eff distributions were **not** transcribed from memory:
  the user is asked for the paper's table (open).
* Part B: 21cmFAST 4.3.1 (PyPI) in its own conda env; it accepts an
  external density (FAQ: own OutputStruct objects), so B1 runs 21cmFAST
  itself, with a numpy mirror for ζ and a cross-check. M_min = the
  suite's smallest source halo, R_min raised to its radius, the
  top-hat filter (the `const-zeta` template's `sharp-k` overridden). The
  optional emissivity variant was not run (no source field is written by
  the suite). B2: 21cmFAST's own ICs (seed 12345, DIM 1024 → 512³), ζ per
  z matched to the rays' x_V; 2 node-hours or less.
* References from memory flagged for the user (Mesinger+11, Murray+20,
  Becker+15, Bosman+18/22).

## OTVET with the isotropic background of Gnedin & Abel 2001 (2026-11-06/07, branch `otvet-background`)

* The task: an OTVET closure with G&A 2001's isotropic background (eqs. 4,
  17) and CROC's (Gnedin 2014, App. C), designed from the papers' LaTeX
  sources (downloaded from arXiv 2026-11-06), the design approved before
  any code (`docs/otvet_background.md`). Key off: byte-identical; one PR
  at the end; nothing at 512³ without the user's go-ahead; step 3 (the
  256³ validation) run by the user or on their go-ahead.
* **User decisions (2026-11-07):** build (a) `ga01` (two fields, the
  clipped Λ transfer), not `croc` and not (c) as a runtime option; Λ from
  the box's volume-mean opacity, as G&A (Λ_g = exp(−0.611 N_rt
  ⟨τ_cell,g⟩)); Λ per frequency group; case B recombination as the
  default (no recombination photons transported; with `recomb_rad = 1`
  they go into the local field and count in s̄, as G&A).
* **User decisions (2026-11-08):** go-ahead for step 3 at 256³; PR #30
  (21cmFAST with the suite's mass-weighted sources) merged. Step 3 added a
  case-B set (rays, thin, split, cone, ga01; ≈ 8 node-hours in all) since
  the October case-A suite predates P11 under `legacy_physics = 0`
  (`docs/otvet_background.md` §9).

## `moment_inject = 1` the default (2026-11-10)

* **User decision:** the moment RT injects a substep's source and
  recombination photons after the transport by default
  (`moment_inject = 1`, `docs/rt_moments.md` §5a). Production already used
  it (`make_production.py`). The moment RT is new code, not the
  original, so the ground rule that defaults keep the original does not
  bind it; `moment_inject = 0` keeps the first implementation.
* The tests that covered 1 explicitly now cover 0
  (`restart_smoke_m1_inject0`, the AMReX cases `m1inj0`, `m1recombinj0`);
  every other moment test runs with the new default.

## Assessment follow-up (2026-11-23): the merges, analysis set A and run set B

After the assessment of 2026-11-23 (`docs/STATUS.md`, "assessment of the
open PRs, the branches, the runs on klone and the next runs"):

* **User decisions (2026-11-23):**
  - Merge the four open PRs in the order #37, #39, #41, #40 (#40
    retargeted from `claude/dreamy-ride-nchi0z` to `main` first). Done the
    same day; #41 had just been merged by its own klone session.
  - Do the analysis set A and the small-run set B of the assessment.
  - **No box-size test:** the paper is a relative comparison of methods.
    That drops A5 (the 20 against 40 Mpc/h comparison from existing runs)
    and C2 (an 80 Mpc/h run).
  - Not decided: the deletions (the candidates' real sizes come first),
    the continuation of the 512³ convergence runs past overlap (C1), and
    the cone's default blend (`otvet_cone_blend` 4 in the code, 0 in the
    paper).
* **A and B need klone.** A cloud session cannot reach it, and its
  message to the klone session was not permitted, so the work is the
  thread prompt below, for the user to paste there.

Thread prompt of 2026-11-23:

> Read CLAUDE.md and the section "2026-11-23: assessment of the open PRs, the branches,
> the runs on klone and the next runs" of docs/STATUS.md (on `main` once the branch
> `claude/great-hypatia-stoo2m` is merged; until then read it on that branch). Do the
> analysis set A and the small-run set B below. `RUNS=/gscratch/astro/$USER/radhydro/runs`.
>
> **State of `main`.** PRs #37 (failed snapshot and movie writes are reported), #39
> (cone blend test), #41 (convergence runs) and #40 (`moment_order = 2`) are merged.
> Build the binaries for every new run from `main`: they must contain #37, because the
> disk is nearly full and a failed write would otherwise go unreported.
>
> **Disk first; delete nothing.**
> - Report `df -h /gscratch/astro`, the group quota, and `du -sh` of each deletion
>   candidate of that STATUS section (items 1–7 of "Runs that can go"). That list was
>   made from the documents only, so I need the real sizes to decide.
> - Delete nothing until I say so.
> - If the free space does not cover a run with margin, do not submit it; say what it
>   would need.
>
> **A question to answer from the logs.** Why did
> `rtconv_N512_{rays,rays_m1,rays_otvet}` stop? The documents say they ended normally
> on their last `zdata1` output, z = 5 (`land_outputs = 1`), and that at 512³
> reionization is later (x_V = 0.84 / 0.87 / 0.84 at z = 5), so they have no epoch
> after overlap. Confirm from `run.log`, `DONE` and the Slurm records that none of the
> three ended on an error, a time limit or the scrubbed-disk failure of 2026-11-20.
> Say whether each still has its last checkpoint, since a continuation below z = 5
> would start from it. Do not launch the continuation.
>
> **A. Analysis of existing outputs (no new simulation).** The late-end suite is
> `$RUNS/reion512late{,_caseA,_m1,_otvet_ga01,_otvet_screen,_otvet_conenb}`; read it
> through `$RUNS/paper_view` where the paper's figures do.
>
> 1. **The Γ excess at k ≈ 5 h/Mpc of the thin-tensor closures.** At the paper's four
>    epochs (the rays' steps 69, 84, 93, 99) give P_Γ(method)/P_Γ(rays) and r(k) for
>    M1, OTVET, the screen and the cone three ways: as is; with the source cells
>    replaced by the mean of their neighbours (`$RUNS/cone_blend_256/gamma_masked.py`);
>    with Γ capped at 3⟨Γ⟩. The question: is the 1.5–3.6× excess at k ≈ 5 the source
>    cells (the injection floor of docs/rt_moments.md §7), the proximity zones, or
>    neither, and does the ranking of the methods at k ≤ 2 h/Mpc survive?
> 2. **Stacked Γ(r)/⟨Γ⟩_ion around the sources** with `tools/analysis/gamma_profile.py`
>    (branch `claude/beautiful-archimedes-kcgsvx`, no PR yet: bring it in through a
>    PR), at z ≈ 5.97, 5.48 and 4.99 for the six runs. Take the sources from
>    gas-density peaks unless `Luv` can be had. Report each method's profile at
>    r = 1–3 and 10 cells as a ratio to the rays', and the logarithmic slope of its
>    excess over the background.
> 3. **The photon sink by density** (`tools/analysis/absorber_budget.py`,
>    docs/absorbers_closures.md §3) on the late-end suite (rays, M1, OTVET, cone), and
>    on `rtconv_N512_{rays,rays_m1,rays_otvet}` against `rtconv_N256_*`. That pair is
>    the 39 against 78 kpc/h test that §4 (b) of that document left unrun.
> 4. **T_ΓL(k) = [P_Γ(k)/P_L(k)]^½** of the late-end runs against their own source
>    field at the same epochs: the rays', M1's and OTVET's curves, with
>    arctan(kλ)/(kλ) for each snapshot's λ_mfp. Say how the source field was built.
>
> Not in this thread: the refined pair (`reion512late_amr_r2`, `reion512late_amr_m1`)
> is being analysed in the session "Reionization rerun for closure paper". No box-size
> comparison: the paper is a relative comparison of methods (my decision, 2026-11-23).
>
> **B. Small runs** in the configuration of `tools/hyak/rt_convergence.sh` (20 Mpc/h,
> the late-end sources).
>
> 1. **The cone with `otvet_cone_blend = 0`** (the paper's cone) **and the screen** at
>    N = 128 and 256, compared with the ray reference of the same N (f = 120) by
>    `rt_convergence_cmp.py` at the matched epochs. Then both at N = 512 against
>    `rtconv_N512_rays` if the disk allows. The cone's parameters are fixed in cells
>    (receivers every 4 cells, near field 8 cells) and it has no resolution test.
> 2. **M1 with `moment_order = 2` and `moment_inject = 0`** at N = 128, and at 256 if
>    the cost is acceptable. The uniform test says the excess over the rays goes away
>    with both together; §8.3 found that it does not with the second order alone. This
>    run separates the injection floor from the scheme.
> 3. **OTVET with `moment_inject = 0`** at N = 256 (and 128).
> 4. **The rays with `nside_merge = 4`** at N = 256. `nside_merge` is a kernel
>    parameter (`include/radray/kernels/ray_kernels.hpp`, `kNconeMax` allows 4) without
>    a `params.txt` key. Add a key whose default 2 keeps every stored reference
>    byte-identical, with a ctest, on a branch with a PR. Then run f = 15 and f = 64
>    against the f = 120 reference.
>
> **Reporting.**
> - Results go into docs/rt_moments.md §8 (new subsections) and docs/STATUS.md, on a
>   fresh branch off `main` with a PR. Leave the merge to me.
> - Do not edit the paper repository (`RT_closure`) for this unless I ask.
> - Say plainly what was not done and why.

## The sources' first cell in the moment RT (2026-11-28)

* **User decision:** "I think we should treat the first cell analytically."
  The moment RT gets a third injection mode, `moment_inject = 2`: a
  substep's source photons enter spread over their first cell of travel
  (0.61 in the source cell, the rest in the neighbours with an outward
  flux), as the rays deposit theirs (`docs/rt_moments.md` §10).
* **The default stays `moment_inject = 1`** until a reionization run with
  the new mode has been compared with the rays; changing it is the user's
  call.
* Dropped after tests: moving the photons left by the absorption to the
  end of their first path, and holding them for a second analytic cell.

## A 512³ M1 run with the first-cell injection (2026-11-28)

* **User decision:** after the uniform tests with `moment_inject = 2`
  (`docs/rt_moments.md` §10; 32³–256³, the grid-scale response 1.1–1.2 of
  exact against 1.75–1.85), run the late-end suite's M1 run again with
  the new injection, to see whether it changes anything: `reion512late_m1`
  with `moment_inject = 2`, compared with it and with the rays' run.
* It needs klone; the thread prompt was given to the user in the session
  (build from the branch of PR #46; a check that the new binary with
  `moment_inject = 1` reproduces the start of `reion512late_m1`; `Luv`
  added to the snapshot fields; the 256³ convergence sibling beside it).

## The first-cell injection on the AMReX backend (2026-11-28)

* **User request:** make `moment_inject = 2` work with `rt_backend =
  amrex`, for the klone runs.
* Done on slabs (bitwise identical to the serial solver) and on refined
  levels (`docs/rt_moments.md` §10.1).
* **Open for the user:** on refined levels a share whose cell the source's
  level does not evolve stays in the source cell. Handing it to the
  neighbouring level instead is possible and not done; say so if the
  refined runs should have it.

## Second order with the first-cell injection (2026-11-29)

* **User request:** the second-order transport with the first-cell
  injection on the fixed grid, to include the uniform mean free path test
  in the constant mean free path section of the paper's appendix.
* Done at 32³–128³ (`docs/rt_moments.md` §10.2). The comparison figure
  pairs each second-order run with the first-order run at the same
  resolution (user request); the limiter-off linear curves are to be left
  out of the final figure (agreed "eventually").
* **Open for the user:** 256³ needs klone.
* **User decisions (2026-11-29):** open a pull request for the AMReX
  first-cell injection and this second-order work; "let's keep the
  default as inject=1 for AMReX". The code has one default for every
  backend and it is unchanged, `moment_inject = 1`; `moment_inject = 2` is
  opt-in. (The next section has the same day's decisions on the runs: the
  paper's fixed-mesh moment runs use `moment_inject = 2`, the refined
  run keeps 1.) The paper's appendix is being edited on
  another branch of `RT_closure` by the user, so the figure and tables of
  this work stay on that repository's `claude/great-hypatia-stoo2m` branch
  and its text is not touched from here.

## The paper's fixed-mesh moment runs use `moment_inject = 2` (2026-11-29)

* **User decision**, after the comparison of `docs/rt_moments.md` §10.3:
  "let's switch to inject 2 and run cone and screen on the fixed mesh."
  The late-end 512³ suite's moment runs of the paper are the
  `moment_inject = 2` ones: `reion512late_m1_fc`,
  `reion512late_otvet_ga01_fc` (done) and, launched the same day,
  `reion512late_otvet_screen_fc` and `reion512late_otvet_conenb_fc` (the
  no-blend cone, the paper's cone).
* **User decision:** "for the amr run, let's keep inject 1." The refined
  rays + M1 pair is not rerun.
* **Not decided:** the code's default (`moment_inject = 1` still); the
  split run (not drawn in the paper's figures; its data rows and the
  statement that it follows OTVET are from the `moment_inject = 1` runs).
* **The convergence appendix** needs no production run: the uniform mean
  free path test with `moment_inject = 2` at 32³–256³ (run on klone,
  `runs/inj2_suite/unif`), and the ionization-front and shadow tests
  redone with it.

## The 512³ M1 run with second-order transport is made (2026-12-03)

* The 256³ test of `docs/rt_moments.md` §10.6 put every epoch in the
  grid-axis beam regime, for which the request said not to run 512³.
* **User decision**, after seeing that result and the Γ power spectra of
  the 256³ runs: "could we start the M1 512^3 2nd order transport". The
  run is `reion512late_m1_fc_o2`: `reion512late_m1_fc` with
  `moment_order = 2` and `moment_nsub = 6`, nothing else changed.
* **Not decided:** whether second order enters the paper.

## `ray_lside_max`: the HEALPix cap as a parameter (2026-12-10, branch `zoom-healpix`)

WP4's first step (`docs/zoom_turbulence.md` §4.4), started on the user's
approval of 2026-12-10. **The choices below are the implementing agent's
(Claude), not the user's: open for the user to confirm or change.**

* **Name and range.** `ray_lside_max`, 13 (default, the original) to 17
  (nside 131072; 12 nside² needs 38 bits). 18 and more would need another
  word in the ray record (below).
* **The 64-bit pixel index is packed into the two int32 words the ray
  already has**, instead of widening the record: the first word holds
  nside in its low 20 bits and the pixel index's bits 32 and above over
  them, the second the low 32 bits. With nside ≤ 8192 both words are the
  original `nside` and `ipix` bit for bit, so the default needs no second
  layout: the 80-byte payload, the checkpoints, the `Ray/` files, the MPI
  buffers and the particle components are unchanged, there is no memory
  growth at any cap, and the cost at the default is one mask and one test
  per use. The alternative (an int64 `ipix`, 88-byte payload, a layout
  switch for the default) was not taken. The record's fields were renamed
  (`nside_pk`, `ipix_lo`) so that code reading them raw does not compile;
  the access is `nside()`, `ipix()`, `set_pix()`.
* **What the cap does is unchanged: a ray that reaches nside = 2^cap is
  deleted** (the original's rule at 8192, `rrk::classify`). So the cap is
  a horizon, r_max(2^(cap−1)) cells of the level the ray is on (4003 at
  13, 64 000 at 17), not a resolution floor: beyond it the photons are
  lost, they do not travel on under-resolved. A cap that stops the
  splitting and keeps the ray instead would be a different rule and a
  flag of its own; not built.
* **Checkpoints: version 11 only when the cap is raised.** A run with the
  default writes version 10 byte for byte as before; `ray_lside_max` > 13
  writes version 11 (the cap appended), and a run refuses a checkpoint
  written with a larger cap than its own. (WP2's branch may also bump the
  version: to be reconciled at the merge.)
* **Ray dumps:** the record gets an 8-byte `ipix` only when the cap is
  raised (the default's dump is unchanged).
* **Refused above 13:** `ray_encoding = rstruct` (its packed
  nside/ipix field has no room; it needs a wider word, which changes its
  bytes per ray) and the research-only `ray_quant_*` encodings. Both stop
  with a message.
* **Tests in a periodic box instead of a deep hierarchy.** A test that
  needs nside > 8192 needs photons more than 4003 cells from their source:
  either a grid of ≳ 9000 cells across at the finest level, which the
  AMReX levels cannot hold in the fast suite (next point), or photons
  that circle a small periodic box. The tests use the second (8³ cells,
  ionised in a few substeps, `nside_merge = 1` to keep ~25 rays per
  cell), plus a nightly one with two refined levels, where the rays that
  crossed level 2 carry 4 times the nside of their base distance.
* **Found on the way, not changed (for the user and WP2/WP4's next
  step):** the RT levels' ghost region is the cells crossed per coarse
  substep plus one, 2^l + 1 cells on level l on every box, the kernels'
  path arrays hold 16 cells per substep (`kMaxCellsPerSubstep`; a level
  above 4 with `rt_cells_per_substep = 1` had no check against that and
  now stops with a message), and a level must be nested by more than its
  ghost width. Six to eight levels (Z2, Z3) are therefore not reachable
  with the Stage F rule (one coarse substep on every level) whatever the
  HEALPix cap: they need the transport sub-cycled in the zoom levels or
  the beams of §4.4. T3 (3 levels) and Z1 (4 levels) fit.
## Static zoom levels, WP2 (2026-12-10, branch `zoom-levels`)

* **Decisions (user, 2026-12-10, after the first report):**
  - **A zoom region across the periodic boundary is refused**; the box is
    shifted at IC time so that the region lies in its interior (the
    comparison with the base run applies the shift).
  - **The levels follow the particles with a trimmed box**,
    `zoom_tag_trim`, default 0.01 (99 % of the tagging particles per axis;
    the user chose 99 % over 99.9 %). The user's zooms are large regions
    with turbulent subregions, not halos; a static box stays possible
    (`zoom_tag = 0` with `amrex_refine_box`), but the region's bulk flow
    argues for following it.
  - **The base gas under the zoom is the average of the finer level files**
    (choice 6 below, accepted).
  - **The base run is 20 Mpc/h with 512³ gas and 512³ particles** (the
    particle mass of the 40 Mpc/h, 1024³-particle paper runs, one level
    fewer to 0.3 kpc/h), from MUSIC with the ladder's seeds: the zoom code
    needs Ndm = N and `pm_refine = 1`. The 40 Mpc/h base with 1024³
    particles needs code first and may follow.
  - **ACCESS:** the supplement was awarded (1.5 million core-hours); the
    zoom runs beyond Z1 go to Expanse.

* **Request (user, 2026-12-10):** WP2 of `docs/zoom_turbulence.md` §4.2:
  the per-level initial conditions, multi-mass dark matter on the AMReX
  PM, tagging by particle mass class with one box per level, the
  contamination diagnostic, the sources' mass floor checked, tests (a tiny
  zoom in the fast suite from the committed MUSIC data, T2 nightly).
* Everything is behind `zoom_levels = 1` (default 0: no change to any
  existing run or stored reference).
* **Design choices made by the implementing agent, open for the user**
  (none was a user decision; each is the conservative option, and each is
  one place in the code to change):
  1. **Particle order.** The dark matter of a zoom run is the base
     particles whose lattice cell is not under level 1, in lattice order,
     then class 1, class 2, ... in the files' order. The class of a
     particle follows from its index, so nothing but the class table
     (first index and weight per class) is stored; the container's mass
     component carries the class weight (mass / base particle mass, 8⁻ˡ
     for MUSIC's levels) and stays 0 in a single-mass run, whose
     arithmetic is untouched.
  2. **`Npart` in the units stays Ndm³** (the base particle's mass sets
     `mp_unit`); only the PM's particle count becomes the classes' total.
  3. **Requirements, refused otherwise:** `pm_backend = amrex`,
     `amrex_state = 1`, `pm_refine = 1`, `Ndm = N`. The serial PM stays
     single-mass. `amrex_pk = level` is refused and the P(k) outputs at
     `zdata1` are skipped in a zoom run (the host's P(k) deposit is
     single-mass); a mass-weighted P(k) is not written yet.
  4. **Tags.** Before every hydro call the PM finds, per level l and per
     axis, the shortest periodic arc holding every cell with a particle of
     class > l; the hydro tags that box. `amrex_n_error_buf` and AMReX's
     proper nesting add the shells. A region across the periodic boundary
     is one arc for the tags, but AMReX then makes two rectangles of it
     (the domain is not shifted): a zoom region should not straddle the
     box boundary if the level solve is to see one rectangle. **Open:**
     shift the box at IC time (the converter could do it), or leave it.
  5. **Density tagging inside a zoom is off** with `zoom_tag = 1` unless
     `zoom_density_tag = 1`; `amrex_refine_box` always acts.
  6. **The levels' gas.** A run from initial conditions builds all its
     levels at the first regrid (the passes repeat while they add a level;
     otherwise a level is added per regrid), then sets every refined cell
     from `u_gas.init.L<l>` where the file covers it, and averages the
     levels down onto their parents, level 0 included: the base level's
     gas under the zoom becomes the average of the finer files, not
     `u_gas.init`'s values there (they agree to MUSIC's restriction for
     the velocity; the densities differ at the per cent level of the fine
     modes). `zoom_gas_ics = 0` keeps the parent's interpolation. Levels
     made later (the region moved) are interpolated from the parent, as
     before.
  7. **FoF with several masses.** Two particles are friends when they are
     closer than b times the mean spacing of the *finer* of their two
     classes (the smaller linking length). The fine groups are then those
     of a uniform run at the fine resolution; a coarse particle joins a
     fine group only when it comes within the fine linking length of a
     member. The alternative (the larger length, or the pair's mean)
     bridges fine groups at the coarse length. Centre, velocity, mass and
     the SO profile are weighted by the class mass.
  8. **Minimum halo mass.** A halo needs `fof_min_npart` members and, new,
     a mass of at least `fof_min_mass` (M☉). With mass classes and
     `fof_min_mass = 0` the floor is `fof_min_npart` *base* particle
     masses, so a zoom's catalogue has the base run's mass floor and the
     source model sees no halo the base run could not have (item 5 of the
     request). Halos of the zoom below that mass need `fof_min_mass` set
     explicitly. `tvir_min`, `m_min` and the abundance-matching range are
     unchanged.
  9. **Checkpoint version 11** only for runs with mass classes (the class
     table before the particles); every other run still writes version 10
     byte for byte. A zoom checkpoint is refused by a non-zoom run and the
     reverse.
  10. **The contamination diagnostic** goes to `step_NNNN/zoom.txt` and one
      log line per step, not into `stats.txt` (whose format the stored
      references fix).
  11. **T2's initial conditions** are not MUSIC's: `tools/ics/zoom_from_uniform.py`
      coarsens the uniform 128³ `make_ics.py` set into a zoom set (block
      means of particles and gas), so the zoom starts from exactly the
      reference's field in the region and the comparison isolates the
      code. MUSIC's own multi-scale noise is exercised by the fast test.

## Deep RT levels, `rt_level_cells_max` (2026-12-11, branch `zoom-rt-deep`)

WP4's transport for six to eight levels (`docs/zoom_turbulence.md` §4.4,
"Deep levels"). **The choices below are the implementing agent's
(Claude); the user confirmed them on 2026-12-12** (design (c), K = 2–4
for production, parking without a catch-up cast, rates averaged over
substeps, a warning for a short nesting margin, the test-only
`amrex_refine_box_fine`), except the last bullet, which is still the
agent's and unconfirmed. The
time sub-cycling reverses the Stage F decision (no RT sub-cycling,
2026-10-14), and only when the flag is on.

* **Design (c): sub-cycle only the levels that are too deep.** The
  levels with `rt_cells_per_substep << l` ≤ K keep today's substep bit for
  bit. Deeper ones take substeps of K cells. Rejected: (b), more cells per
  substep, because of the ghost width, the nesting margin and the lagged
  τ.
* **The parameter.** `rt_level_cells_max` = 0 (default: today's
  transport and its refusal beyond 16 cells) or a power of 2 up to 16;
  rays only. **Recommended K = 2 to 4** for production, not 16: accuracy
  as k = K on a uniform grid (rt_multicell: k ≥ 4 fails light-limited
  fronts at 0.1c), and a nesting margin of only ceil((K+1)/2) parent
  cells.
* **Parked rays without a catch-up cast.** A ray leaving a sub-cycled
  level waits for its parent's migration, lagging by ≤ K/2 parent cells.
* **Statistics.** Counts are summed over a level's substeps; the
  live-ray count is the last substep's; Γ and the cell rates are averaged.
* **Short nesting margin: a warning, not a refusal** (`check_nesting`,
  only with the flag on). Today's transport is not checked (that would
  print for existing runs).
* **`amrex_refine_box_fine`**, a test-only key: the boxes of
  `amrex_refine_box` in the previous level's cells, up to 8 boxes (16 was a slip; since 2026-12-12 also up to 4 disjoint chains separated by `;`).
* **Cost.** The flag does not change the ray crossings. Z2/Z3 at 10 rays
  per fine cell extrapolate to 1e5–1e6 core-h for z = 12 → 5. Before Z2,
  the user needs to decide the deep levels' RT window or the ray budget.
* **Unconfirmed (the agent's, not put to the user): the reference of a
  sub-cycled run's accuracy check is K = 1, not K = 0** (2026-12-12). Every level at one cell per substep is the limit
  that K = 0 and K > 0 converge to. Against K = 0, the photons in flight
  differ by K = 0's own lagged-τ error: measured 2.8–3.3 % on 3 levels,
  so `--gtol 0.05` there. `RADRAY_RT_BUDGET` is kept as a diagnostic (an
  environment variable, like `RADRAY_RT_DEBUG`, not a parameter), and
  `amrex_rt_budget` as a fast test.

## Several zoom regions per level (2026-12-13, branch `zoom-multi`)

The user's target geometry (2026-12-11): a 20 Mpc/h base, one ~5 Mpc/h
region to about level 4, 2–4 separate deep sub-regions of 0.5–1.25 Mpc/h
at levels 6–7, uniform at the finest level. Design and status:
`docs/zoom_turbulence.md` §4.2, "Several disjoint regions per level".
**The choices below are the implementing agent's (Claude); the user
confirmed the first three on 2026-12-13 (the merging rule with the change
noted there) and designed the gas slices. **Production decision (user,
2026-12-13): the deep regions run as separate single-region zooms for the
time being** (each from the same base ICs, plain MUSIC; the shared region
repeated in each run, est. ~3 % of a run's cell-substeps; the sources,
Tvir floor ~1e8 Msun, are resolved by ~1e5 particles already at level 4, so
the other regions' emissivity is the same as in a joint run). The
superposition IC route below is deferred, possibly added later; the
multi-region code stays in, off unless the ICs have several patches.** (`pm_refine = 2` for zooms was considered on 2026-12-13 and
dropped by the user the same day: zooms keep `pm_refine = 1`.)

* **A patch tree in `ics_levels.txt`** (confirmed, user 2026-12-13). `[level l patch q]` blocks with
  `parent = p`; files `.p<q>` when a level has several patches; the mass
  class stays the level. The patch table enters `ParticleClasses` and the
  checkpoint (version 13) only when some level has several patches, so
  every existing set and run is byte-identical.
* **Tags per IC patch, not per connected component** of the occupancy
  (confirmed, user 2026-12-13): one box per patch (its subtree's
  particles, trimmed arcs), cut to the parent region's box. **Merging
  rule:** two boxes of a level merge when, grown by `amrex_n_error_buf` and
  rounded to `amrex_blocking_factor / 2`, they overlap, or their union
  fills `amrex_grid_eff` of the bounding box; to a fixed point. Boxes that
  only touch stay separate (the user's change, 2026-12-13: as first built,
  touching merged at any cost, and two regions meeting at a corner would
  become a bounding box several times their volume); radhydro reports a
  touching pair once. The user plans to space the regions so that they
  never touch. A region box across the periodic boundary is
  refused (as for one region).
* **`pm_level_regions`** (confirmed, user 2026-12-13; −1 default: on iff the ICs have several patches;
  0/1 force): one MLMG solve per connected component of a level (boxes
  grown by one cell, periodic images). Padding a level to its bounding box
  is rejected.
* **Contamination per finest region** (`leaf` lines in `zoom.txt`): per
  class, inside the hierarchy's region and inside the patch's tag box.
* **Gas slices: the user's design (2026-12-13).** Per leaf region, one
  plane through its middle, written on every level from the leaf's down to
  the base (`zoom_gas_slice.r<k>.L<l>.bin`): the bounding box of that
  level's region holding the leaf at that level's resolution, the finer
  regions binned to it (the conservative average-down). Replaces the first
  build's one slice per region over the whole level-1 region at the finest
  resolution (7.5 GB per region per output in the target geometry).
  `zoom_slice_stack = 1` gives a single-region zoom the same (default 0:
  the one file of before). PR #58's movie plane has the same default-plane
  problem; not changed here.
* **ICs (not built yet; deferred by the user 2026-12-13):** a `ref_level_grid` patch to our own MUSIC copy,
  run 0 plus one run per sub-region with the same seeds and shared grids,
  merged by superposition in the raw fields, the cross term measured.
  Rejected: one MUSIC run over the bounding box, our own nested generator,
  MUSIC's `region = multibox`. For tests, `zoom_from_uniform.py` takes
  several `--region`s.

## PPM reconstruction in the unsplit hydro (2026-12-12, branch `hydro-ppm`)

* **Decision (user, 2026-12-12):** the science goal is turbulence driven
  by ionization fronts in refined zoom regions; a refinement level costs
  about 16× per unit volume. Plan: (1) measure the dissipation scale of
  `hydro_scheme = unsplit` on turbulence; (2) add a PPM reconstruction to
  the unsplit solver behind a flag, default unchanged; (3) judge it by the
  same measurement. Aim: replace one or two refinement levels.
  Acceptance: dissipation scale at least 1.5× shorter than plm, no
  regression on the shock and pancake tests.
* **Outcome:** not met as stated (η_eff 1.40× shorter, ν_eff 1.5–1.6×
  lower; small regressions on the 123 problem at N = 64 and the pancake;
  cost 2×). `docs/hydro_unsplit.md` §11.
* **Decision (user, 2026-12-13):**
  * Try an extremum-preserving limiter; it was tried, with the results in
    §11.
  * Leave the limiter out of the merge. The code is kept at the tag
    `archive/hydro-ppm-ep`.
  * Merge `ppm` as a documented, flag-only option.
  * Following the recommendation, do not port it to the refined levels,
    and plan on level 7 for the C26-class turbulence.
* **Design choices made by the implementing agent, not confirmed by the
  user:**
  1. The key is `hydro_recon = plm | ppm`.
  2. Characteristic tracing in the face-normal direction with the Hancock
     transverse terms, not a method of lines.
  3. All three waves are traced (not CW84's reference state), because the
     Riemann solver is HLLC.
  4. CW84's original limiter; no steepening, no flattening (one was tried
     and removed), no artificial viscosity.
  5. The species and the `dual_e_self` internal energy keep the MC
     reconstruction.
  6. ppm is refused on the AMReX backend (needs 3 ghost layers there).
  7. The dissipation scale quoted is η_eff = (ν_eff³/ε)^{1/4} with
     ν_eff = ε/(2Ω), because it is the one measure that came out the same
     in cells at 64³ and 128³; the spectral scales are reported beside it.
  8. The turbulence and shear problems use `z_init = 10⁶`
     (`docs/hydro_tests.md` §13, note).
  9. One tube limit is widened for ppm (123 at N = 64) in `tolerances.py`;
     no pancake limit was changed.

## The deep zooms' RT cost: the window, ĉ and the ray budget (2026-12-17)

**Decided by Claude at the user's request** ("make the RT cost decision",
2026-12-17), from the numbers of `docs/zoom_turbulence.md` §4.4 ("Cost")
and §7. Nothing here changes code. The user can overrule any item; the
second one departs from the production default they set on 2026-10-18 and
is the one to look at.

The question (§4.4): at 10 rays per fine cell the deep levels' rays cost
10⁵–10⁶ core-h over z = 12 → 5, so the deep RT runs either over a short
window or with fewer rays per fine cell, to be decided before Z2.

1. **A window, not fewer rays.** A deep zoom ends 300 Myr after its region
   is half ionized, or at z = 5 if that comes first. The cap of about 10
   rays per fine cell (user, 2026-10-29) stays, during and after the
   front's passage; no beams at the zoom boundary, no reduced pool.
   - Why 300 Myr: C26 find E(k) ∝ k^(−5/3) from about 200 Myr after z_re
     (§1); this adds 100 Myr of developed turbulence.
   - Why not fewer rays: the front's structure inside the region is the
     measurement, and at Z2 the full budget is affordable (item 4).
   - No "RT off on the deep levels" switch is needed before the front
     arrives: the deep levels then hold almost no rays and cost the
     sub-cycling's fixed 8 core-h (Z2) per coarse substep.
2. **The deep zooms run at a constant ĉ = 0.1c, not on the production
   schedule.** The ray cost per Myr is proportional to ĉ. The schedule
   (0.1c below x_HII,V = 0.25, then 0.2c, 0.3c, 0.5c from 0.25, 0.5, 0.75)
   would make the window of item 3's region two to three times as
   expensive (83 Myr at 0.1c, 99 at 0.2c, the remaining 120 at 0.3c and
   0.5c: 2.1 to 3 times the cost at 0.1c, depending on the split; with
   the 40 Mpc/h suite's history: x_V = 0.5 at z = 6.94).
   - It also moves away from the user's condition for the zooms
     (2026-10-22: ĉ ≲ 0.07c on a 1024³ rung; 0.1c misses it by 1.5×,
     0.3c by 4×).
   - What it costs: the schedule exists because ĉ sets the end of
     reionization (`docs/production_run.md`, the `runs/sol` study). The
     box of a zoom run at 0.1c therefore ends reionization later than the
     base run. The window of an early region closes before that matters
     (z ≈ 6.2 for z_re = 8.5).
3. **The first Z2 region is one ionized early,** while the box has
   x_HII,V < 0.25 (z ≳ 7.7 in the 40 Mpc/h suite). Until then the schedule
   is at 0.1c too, so the zoom run and the base run that the region was
   chosen from have the same ĉ, and the region's z_re is the base run's.
   The user's choice of regions on both axes (density and ionization
   time, 2026-10-22) stands: the late region follows once the cost is
   measured, and its z_re has to be taken from a base run at constant
   0.1c.
4. **Budget and stop rule for Z2: 2 × 10⁵ core-h** (about 8 days of the
   992 owned klone cores) for the deep-level RT.
   - Estimate for z_re = 8.5: about 1300 coarse substeps from z = 12 to
     the front at 8 core-h, and about 1300 in the window at 32–92 core-h
     (24–84 for the rays at 0.2–0.7 core-µs per crossing, plus the fixed
     8): 0.5–1.3 × 10⁵ core-h. At the 1 core-µs per crossing that run A
     of §7 suggests, 1.8 × 10⁵.
   - After the first 100 coarse substeps with the front inside the
     region, measure the core-h per coarse substep and the rays per fine
     cell. Above 150 core-h per coarse substep, stop and report instead
     of continuing.
   - The other costs of §7's table (hydro, cell physics: 3 × 10⁴ core-h)
     come on top.
5. **Z3 waits for Z2's measurement and is not run on klone at this
   budget.** With the same window and ĉ: 80–260 core-h per coarse substep
   (390 at 1 core-µs) plus 25 fixed, 0.2–0.6 × 10⁶ core-h, one to four
   weeks of every owned core. It belongs in the allocation proposal (§8).
   If it has to shrink, the levers in this order:
   1. a smaller ray pool on the deep levels once the finest level is
      ionized (x_HII,V > 0.99 there), a new flag;
   2. ĉ = 0.05c, which meets the user's condition with margin and halves
      the cost, but changes the history before the front (the region's
      z_re);
   3. the beams of §4.4.

**The basis and its weak points.**
- The per-crossing cost (0.2–0.7 core-µs) is extrapolated from a 32³
  level on 4 threads (§4.4). Run A of §7 (5.3 × 10⁷ rays, 248 ns wall per
  ray and substep on 32 cores, level-3 rays moving 8 cells per coarse
  substep) gives about 1 core-µs. The upper figures are the ones to plan
  with.
- 10 rays per fine cell is a cap; the estimate assumes both deep regions
  (level 3 and level 5, 1024³ cells each) sit at it for the whole window.
  The measured test levels held fewer (§4.4).
- The coarse substep is §4.4's 0.23 Myr at z = 7 and 0.1c (Δx₀ =
  39 kpc/h), scaled as 1/(1 + z); cosmic times from the matter-dominated
  t ∝ (1 + z)^(−3/2).
- The redshifts of x_HII,V = 0.25 and 0.75 are read off the 40 Mpc/h
  suite's history between its tabulated points (x_V = 0.1, 0.5, 0.99);
  a zoom base box with other sources or another size shifts them.
