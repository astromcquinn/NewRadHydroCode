# Project status

*Last updated: 2026-12-30: `moment_level_subcycle = 1` is the default; 2026-12-28: is the refined M1's higher Γ an escape fraction? (branch `escape-fraction-amr`, `docs/absorbers_closures.md` §8, below). Before: 2026-12-28: how cheap the uniform-grid rays can be made against M1 (branch `ray-cost-scan`, `docs/rt_moments.md` §8.13, below): the keys `ray_lside_init` and `ray_per_cell`, a 256³ scan and two 512³ siblings of the paper's run; a pool of 4 with 12 rays per source costs 1.16 × M1's RT and beats every closure to x_V ≈ 0.9, then loses the level of Γ and the mean free path by 30 % after overlap. Before that, 2026-12-18: cache, TLB and NUMA locality of the RT on klone (branch `rt-cache-locality`, `docs/cache_locality.md`, below): a software prefetch of the next ray in the chain walks makes `ray_tracing_1`/`ray_tracing_3` 9–22 % and the RT 8–15 % faster at 96 and 192 threads, byte for byte the same outputs; the first touch of the grids and of the ray pool dropped, `MADV_HUGEPAGE` skipped (THP is `always`); no hardware counters on klone. Before that, 2026-12-17: density levels inside a zoom, `zoom_density_level`, and their measured cost: one level 1.5×, two 2× the zoom-only run, almost all of it RT, with the level-3 vorticity unchanged within 10 % (branch `zoom-amr-cost`, below). Before that, 2026-12-13: several zoom regions per level (branch `zoom-multi`): patch tree in the zoom ICs, tags per region, a level solve per connected region, per-region diagnostics; the MUSIC IC route not built yet. Before that, 2026-12-12: several disjoint deep sub-regions under one level-1 region tested with `rt_level_cells_max` (test `amrex_rt_disjoint_levels`; the per-region nesting warning; the per-level ray pool couples the regions, open for the user; branch `zoom-rt-deep`, below). Also 2026-12-12: the extra photons in flight of the sub-cycled RT levels explained, the lagged-τ error of today's transport, not a conservation bug (photon budget `RADRAY_RT_BUDGET`, test `amrex_rt_budget`; branch `zoom-rt-deep`). Before that, 2026-12-11: the ray RT on six levels and more, `rt_level_cells_max` (sub-cycling of the deep RT levels; branch `zoom-rt-deep`, below). Before that, 2026-12-12: `hydro_recon = ppm`, the PPM reconstruction in the unsplit hydro behind a flag, and the dissipation scale of the schemes on decaying turbulence (branch `hydro-ppm`, below). Before that, 2026-12-10: the HEALPix cap of the rays as a parameter, `ray_lside_max` (WP4 of the zoom plan, branch `zoom-healpix`, below). Before that, 2026-12-10: static zoom levels, WP2 of the zoom programme, behind `zoom_levels = 1` (multi-mass dark matter on the AMReX PM, tags by particle mass class, the levels' gas from the level files, the contamination diagnostic, a mass-weighted FoF, checkpoint version 11; T2 passes on klone; branch `zoom-levels`, below). Before that, 2026-12-01: why second-order M1 raised the small-scale power of Γ in the full runs: around isolated sources it collects the radiation into beams along the grid axes (`docs/rt_moments.md` §10.5; no solver change; the 256³ and 512³ runs of that request still need klone). Before that, 2026-11-30: the first-cell injection threaded on the serial solver, bit for bit the previous result (`docs/rt_moments.md` §10.4). Before that, 2026-11-29: the late-end 512³ suite's M1 and OTVET rerun with `moment_inject = 2` on klone, with 256³ siblings (`docs/rt_moments.md` §10.3, branch `inject2-suite-runs`, below); the second-order transport with the first-cell injection in the uniform mean free path test (§10.2, branch `claude/great-hypatia-stoo2m`, below). Before that, 2026-11-28: the sources' first cell of travel, `moment_inject = 2`, on the serial solver and on `rt_backend = amrex` (§10, §10.1). Before that, 2026-11-23: the assessment follow-up on klone (the disk, why the 512³ convergence runs stopped, analyses A1–A4 of the late-end suite, small runs B1–B4 under way; `docs/rt_moments.md` §8.6–8.11, below). Before that, 2026-11-21: second-order moment transport `moment_order = 2` (`docs/rt_moments.md` §9). Before that, 2026-11-20: the M1/OTVET check against Gnedin 2025 (constant-opacity transfer function, `docs/rt_moments.md` §7). Before that, 2026-11-15: the near-vacuum blowups of the refined late-end 512³ pair and their safeguards (`sf_max_fraction`, `floor_rho_reset`, `T_max` on the AMReX levels with a refusal below z = 4, the runaway-substep stop, the `RADRAY_HYDRO_SCAN` diagnostic), the moment levels' `PhysCtx` fix and the `add_stars` hand-off (branch `moment-amr-physctx`, below). Before that, 2026-11-10: `moment_inject = 1` the default (user decision); the rays of the moment-RT comparison (`docs/rt_moments.md` §4) rerun with the frame rotation `ray_rotate = 3`, the numbers refreshed for B17, P11 and the new injection default, and why the moment fronts run ahead early (branch `claude/trusting-feynman-2w7i8q`, below). Before that, 2026-11-09: repository cleanup (reading guides at the top of the RT sources, comments in the under-documented files, `docs/REVIEW_GUIDE.md`, the CMake configure without FFTW fixed, the stray klone build logs untracked; branch `claude/kind-cerf-9y6xp2`, below). Before that, 2026-11-08: `otvet_background = ga01`, the isotropic background of Gnedin & Abel 2001 as a second moment field, implemented and validated at 256³: thin OTVET bit for bit before overlap, then it removes thin OTVET's P_Γ excess, but only by z ≈ 4.9, about 1 in z later than the split and the cone (`docs/otvet_background.md` §9, branch `otvet-background`, below). Before that, 2026-11-07: the design and the implementation. Before that, 2026-11-06: why the closures do not change the mean Γ_HI after overlap: the photon sink by density of the 512³ suite, the single-absorber test (M1 2×, the cone 1.4× the rays' recombinations in a resolved absorber) and the 256³ P11 on/off set (P11 a 10–25 % effect on the IGM for every method, the closure difference 2–3 %) (`docs/absorbers_closures.md`, branch `absorbers-wu21`, PRs #27 and #29, below). Also 2026-11-06: the τ_eff distribution over 50 Mpc/h in every run (against z, λ_mfp, raw and normalised to the mean flux) and 21cmFAST's excursion set against the RT methods, the paper's Figures 7 and 8 (`docs/taueff_21cmfast.md`, branch `taueff-21cmfast`, PR #28, below). Before that, 2026-11-02: the user's decisions on `pm_level_subcycle` (4 FFTs, no corrector until Z1) and the corrector diagnostic. Also 2026-10-31: the AMReX RT across levels rank-independent through a regrid that rechops a refined level (branch `claude/elegant-volta-wekhho`, on `stage-g-subcycle`, below). 2026-10-31: Stage G follow-up, the refined levels' gravity on their own timescale, `pm_level_subcycle` (branch `stage-g-subcycle`, `docs/stage_g.md` §6, below); the user's decision of rectangular zoom levels (`docs/PLAN.md`). Before that, 2026-10-29: the AMReX RT's checkpoints with a partial refined region made rank-independent and its restarts through an RT step bit-identical (the refined levels' ray order, `dr`, the uninitialised `TF`; checkpoint version 9; branch `claude/modest-mendel-8k29sb`, below); the user's zoom decisions (about 10 rays per fine cell; fine-level gravity on its own timescale, `docs/PLAN.md`). Also 2026-10-29: linear growth of DM and gas from MUSIC ICs against CAMB, and `recfast_table` (branch `music-linear-growth`, below). Also 2026-10-28: `photon_consume_dense` (P11) part of `legacy_physics = 0` (branch `photon-consume-legacy`, below). Also 2026-10-28: the plane-parallel turn-on step, `plane_turnon_cfl` (branch `plane-turnon-step`, below). Also 2026-10-29: rank 0 without the full grid copy under `amrex_state = 1` (branch `rank0-no-mirror`, below). Before that, 2026-10-29: the plane-parallel problems' floor 0.1 K (below); the preheating floor `T_min`/`z_floor` extended to the hydro (below); `photon_consume_dense = 1` confirmed for the plane-parallel problems; PR #9 merged; the runtime cosmology, z_init and the preheating floor (PR #8, branch `claude/vibrant-albattani-8xnpwa`, below) merged with `main`. Before that, 2026-10-27: the unsplit hydro's over-cooling of the cold IGM found and fixed behind `dual_e_self` (U7, branch `claude/beautiful-dirac-8omh78`, below); the plane-parallel RT-domain mode (rays and the sweep transport), its tests, the T4 step caps and the C1 ladder scripts (branch `claude/eager-sagan-h6a0tu`, below). Before that, 2026-10-26: `thermal_init = recfast` and `thermal_floor` (below); the thermal history before heating checked against RECFAST (T1, below); X-ray preheating behind `xray_heating` (branch `xray-preheating`, below); `gammaHI_avg` for the moment RT on `rt_backend = amrex` (branch `gamma-avg-amrex`, below); the Fortran split for a public repository (below). Before that, 2026-10-22/24: Stage G, the level Poisson solve on the hierarchy, `pm_level_solve` (branch `claude/modest-mendel-8k29sb`, `docs/stage_g.md`, below; the klone profile 2026-10-24). Before that, 2026-10-23: zoom ICs from MUSIC, thread D (branch `zoom-ics`, below); MUSIC installed on klone (below). Before that, 2026-10-22: the uniform 512³ suite of every RT method run and reported (`docs/rt_suite_512.md`; the Sheth–Tormen sources, f6 = 0.11, the continuous ĉ schedule `c_reduced_schedule_interp`; branch `rt-suite-512`, below). Before that, 2026-10-22: the refined 512³ run against its control (branch `amr512-analysis`, below); the zoom-in turbulence plan and a PR audit (below). Before that, 2026-10-18: the substep-averaged Γ_HI (`gammaHI_avg`), the launch script of the uniform 512³ suite (`tools/hyak/rt_suite512.sh`) and the suite's decisions; before that the assessment and plan for the unified RT-methods suite (`docs/PLAN.md`, "Unified RT-methods suite", with the thread prompts; branch `claude/sleepy-feynman-dx6ic2`, below). Before that, 2026-10-17: ĉ by ionisation state, `c_reduced_schedule` (branch `c-schedule`, below); a falling escape fraction (branch `fesc-evolution`, PR #45, below). Before that, 2026-10-14 (evening): Stage F3, the 8 sources of `uniform_8src` with one and two refined levels, three fixes of the RT across levels (branch `stage-f3-8src`, below). Before that, 2026-10-15: Stage F3, the RT across refinement levels (branch `stage-f3`, below). Before that, 2026-10-14: Stage F decisions, B17 under `legacy_physics = 0`, Stage F1 (the gas hierarchy) and F2 (refined hydro validated, `cool_suppress_overdensity`, the star-formation sink), `srun --mpi=pmix` (branch `stage-f-decisions`, PR #40, below). Also 2026-10-13: Stage E2 on klone, the PM backend validated and scaled (PR #38, below). Before that, 2026-10-13: Stage E4, load balancing (`amrex_balance = 1`) and production runs on the backend (`make_production.py --backend amrex`, `reion_production.slurm` over several nodes), 512³ on 5 nodes, the SIGTERM backtraces (branch `stage-e-balance`, PR #37, below); Stage E3, the state on the levels, `amrex_state = 1` (PR #34 merged, `docs/stage_e_state.md`, below): 512³ runs on one node, bitwise identical to the 2-node host-state run; PR #32 (Stage E1 + the klone runs) and PR #33 (Stage E2) merged into `main`. Also 2026-10-13: OTVET closures merged (PR #35); faster OTVET tensor (branch `otvet-fft-speed`); OTVET closures implemented behind flags (`otvet_closure`, `otvet_split`) and validated at 256³ and 512³: the split and the cone remove OTVET's after-overlap P_Γ excess, and the cone also matches the rays' overlap era best; 512³ runs done (branch `otvet-closure`, PR #35, below, `docs/otvet_closure.md`). Also 2026-10-13: Stage E3, the state on the levels, `amrex_state = 1` (branch `stage-e-state`, `docs/stage_e_state.md`, below): 512³ runs on one node; PR #32 (Stage E1 + the klone runs) and PR #33 (Stage E2) merged into `main`. Before that, 2026-10-12 (evening): Stage E2, the PM gravity on AMReX behind `pm_backend = amrex` (branch `stage-e-pm`, below, `docs/stage_e_pm.md`); Stage E prerequisites on klone, the AMReX backend built, tested (81/81) and timed at 256³ and 512³ on 1–4 nodes, and the multi-node hydro slowdown found to be the UCX transport (`UCX_RNDV_THRESH=8m UCX_ZCOPY_THRESH=inf` in `env.sh`, also 10–15 % off the RT), box size 32³ (branch `claude/clever-fermi-aa4km4`, `docs/stage_d.md` §4.4, `docs/stage_e_hydro.md` §4.1/§5, below); Stage E1, the unsplit hydro on AMReX, `hydro_backend = amrex`, bitwise identical to the serial step (`docs/stage_e_hydro.md`); M1's neutral source cells, `moment_inject` (branch `m1-clumps`, below); what's next (Stage E, MPI, then AMR), the production default back to case B, the Hyak module-load fix (branch `claude/clever-fermi-aa4km4`, below); `pm_refine` (PM mesh finer than the gas grid), FoF cadence option and the Sheth–Tormen abundance matching (branch `pm-refine`, below); the nightly workflow fixed (branch `claude/new-session-knktw3`, below). Also 2026-10-12: rays vs M1 vs OTVET at 40 Mpc/h, 512³ with case A + recombination radiation, and the Γ_HI comparison (branch `rt-methods-512`, `docs/rt_methods_512.md`). Also 2026-10-12: the stored RT references that differ on klone are skipped there (label `platform_ref`); OTVET kept as implemented. Also 2026-10-12: rays crossing k cells per substep, `rt_cells_per_substep` with `photon_conserve` (B17) and `ray_deposit = exposure` (branch `rt-multicell`, PR #27, `docs/rt_multicell.md`, merged into `main`). Before that, 2026-10-11: production runs use `hydro_scheme = unsplit` and `redshift_per_distance = 1` (user decisions, now the `make_production.py` defaults); Stage D, the ray-tracing RT on AMReX (branch `stage-d-amrex`, PR #24, `docs/stage_d.md`, merged into `main`); the 256³ production run (branch `production-256`, PR #23, below) and slab-only movie frames `movie_slab`, the movie-reader speed fix and `POST=sbatch` (branch `movie-slab`, merged into `main`). Before that, 2026-10-10: `redshift_per_distance` (branch `redshift-per-distance`, merged); IGM diagnostics (branch `igm-diagnostics`, merged); recombination radiation with the moment RT and helium lines (branch `recomb-moments`, merged into `main`); status assessment and the Hyak production and Stage D prompts ("Threads to launch"); B16 fix `ray_rotate` merged into `main` (branch `claude/exciting-clarke-zn62ih`; production uses `ray_rotate = 3`). The same day: the framework-spike Hyak CPU and GPU benchmarks (PR #19, branch `spike-hyak-bench`: AMReX approved, no ACCESS proposal for now), case A recombination and recombination radiation (branch `recomb-radiation`), and moment RT (M1, OTVET) with its 256³ klone comparison (branch `claude/elegant-bell-rqd3l1`). Before that, 2026-10-09: the survey (PR #16), `hyak-setup` (PR #17), `movies` (PR #12) and `production-run` (PR #7).*

## Index by topic (the sections below, newest first within a topic)

The sections are in the order they were written. By topic:

- **RT methods and closures (the paper):** the refined M1's escape fraction (2026-12-28, `escape-fraction-amr`); 21cmFAST on a run's own sources, `run-src` (2026-12-04, `es-src-criterion`); second-order M1 at 512³ in the paper's box (2026-12-07, `m1-o2-beams`); second-order M1 and grid-axis beams at 256³ (2026-12-03, `m1-o2-beams`); the ray pool at 512³, `reion512late` with `nray_max_factor = 64` (2026-12-03, `ray-link64`); second-order M1 around isolated sources, beams along the grid axes (2026-12-01, `claude/great-hypatia-stoo2m`); the late-end suite with `moment_inject = 2` on klone (2026-11-29 and 11-30, `inject2-suite-runs`, `inject2-screen-cone`); τ_eff and 21cmFAST (2026-11-06, `taueff-21cmfast`, PR #28); the photon sink by density, the single absorber, P11 on/off (2026-11-06, `absorbers-wu21`, PR #29); the uniform 512³ suite (2026-10-22, `rt-suite-512`); `gammaHI_avg` and the suite's launch script (2026-10-18); the unified suite assessed (2026-10-17); the reduced speed of light by ionisation state (2026-10-17, `c-schedule`); a falling escape fraction (2026-10-17, `fesc-evolution`); a better Eddington tensor for OTVET (2026-10-13, `otvet-closure`, PR #35); the moment RT on AMReX (2026-10-14, `moments-amrex`); M1's neutral source cells (2026-10-12, `m1-clumps`); rays, M1 and OTVET at 40 Mpc/h (2026-10-12, `rt-methods-512`); rays crossing k cells per substep (2026-10-12, `rt-multicell`, PR #27); recombination radiation with the moments and helium lines, case A recombination (2026-10-10, `recomb-moments`, `recomb-radiation`); the moment RT itself (2026-10-10, `claude/elegant-bell-rqd3l1`); `gammaHI_avg` for the moments on `rt_backend = amrex` (2026-10-26). OTVET with the isotropic background of Gnedin & Abel 2001, `otvet_background = ga01` (2026-11-08, `otvet-background`, PR #32); the moment RT on the refined levels (2026-11-06/07, `moment-amr`, PR #31, merged 2026-11-09).
- **AMReX backends and AMR (Stages D to G):** the refined late-end pair's near-vacuum blowups and safeguards (2026-11-15, `moment-amr-physctx`); the RT levels through a rechopping regrid (2026-10-31); the refined levels' gravity on their own timescale (2026-10-31, `stage-g-subcycle`); rank 0 without the full grid copy (2026-10-29); the AMReX RT's checkpoints with a partial refined region (2026-10-29); Stage G, the level Poisson solve (2026-10-22); two refined levels rank-independent (2026-10-22); `fesc512_b2.5_amr` against its control (2026-10-22); rays at the refinement boundaries (2026-10-21); refined-run crash fix, `fields_levels` (2026-10-16); Stage F3 with 8 sources (2026-10-14) and Stage F3 (2026-10-15); Stage F decisions, F1 and F2 (2026-10-14, PR #40); Stage E2 on klone (2026-10-13, PR #38); Stage E4, load balancing (2026-10-13, PR #37); Stage E3, the state on the levels (2026-10-13, PR #34); Stage E2, the PM gravity on AMReX (2026-10-12); Stage E prerequisites and Stage E1, the unsplit hydro on AMReX (2026-10-12); Stage D, the ray-tracing RT on AMReX (2026-10-11, PR #24); the framework spike (Stage C, PR #11).
- **Hydro and thermal physics:** the unsplit hydro's over-cooled cells, `dual_e_self` (2026-10-27); the preheating floor `T_min`/`z_floor` in the hydro (2026-10-29, PR #12); `thermal_init = recfast`, `thermal_floor`, the thermal history before heating, X-ray preheating (2026-10-26, `xray-preheating`); `land_outputs = 1` (2026-10-30, PR #19); dense gas consumes photons, P11 (2026-10-28, `photon-consume-legacy`).
- **Plane-parallel RT-domain mode (the C1 ladder):** the turn-on step (2026-10-28, `plane-turnon-step`); the problems' floor 0.1 K (2026-10-29); the mode itself, rays and the sweep transport (2026-10-26, `claude/eager-sagan-h6a0tu`). the sweep's packets rescaled when dt_rt changes (2026-11-05, `claude/plane-packet-rescale`, PR #26, merged 2026-11-09); the C1 ladder from C26's ICs (`claude/wizardly-allen-b2oci5`, PR #18, merged 2026-11-09).
- **Zoom runs (`docs/zoom_turbulence.md`):** density levels inside a zoom and their cost (2026-12-17, `zoom-amr-cost`); several regions per level (2026-12-13, `zoom-multi`); `rt_level_cells_max`, the deep RT levels (2026-12-11, `zoom-rt-deep`); `ray_lside_max`, the HEALPix cap as a parameter (2026-12-10, `zoom-healpix`).
- **Initial conditions and gravity:** linear growth from MUSIC ICs (2026-10-29, `music-linear-growth`); zoom ICs from MUSIC (2026-10-23, `zoom-ics`); MUSIC on klone (2026-10-23); the zoom-in turbulence plan and a PR audit (2026-10-22); `pm_refine` (2026-10-11/12).
- **Production runs, movies, diagnostics:** the 256³ production run (2026-10-10, `production-256`); `movie_slab` (2026-10-11); `redshift_per_distance` (2026-10-10); IGM diagnostics (2026-10-10); `fesc-z` (2026-10-11); measured production costs (PR #10); the nightly workflow (2026-10-12).
- **Performance:** cache, TLB and NUMA locality of the RT, the prefetch of the ray chains (2026-12-18, `rt-cache-locality`).
- **Repository:** the Fortran split for a public repository (2026-10-26, `fortran-split`); branches and PRs merged on 2026-10-09; "Threads to launch"; Next; Open questions for the user; Known limits.

## 2026-12-28: the refined M1 against the rays is an escape fraction (branch `escape-fraction-amr`)

Details: `docs/absorbers_closures.md` §8. Runs `$RUNS/esc128_*` (eight,
128³ with two levels, 50 GB), analysis in `$RUNS/esc128_ana`.

- **Result:** M1 lets 13 % more light past one base cell from the sources
  at z = 5. With f_esc × 0.925 its Γ agrees with the rays' to 1 % (from
  × 1.37) and its λ is 4 % shorter (from × 1.17). Nothing is left for
  Wu+21's over-ionised absorbers at this resolution.
- The difference is in Δ > 10³ gas in and next to the source cells; 92 % of
  what the rays lose there outside source cells has travelled less than one
  base cell.
- **New options:** `rt_absorb_diag`, default off (outputs byte-identical
  with it on or off), and `moment_level_subcycle` (from the uncommitted
  worktree `rt-budget`; the November refined M1 runs used 1), **default 1
  since 2026-12-30 (user)**. This changes refined moment runs that do not
  set it; uniform runs are unchanged.
- **Tests on klone:** `amrex_rt_absorb_diag`,
  `amrex_moment_amr_ifront_subcycle0`,
  `amrex_moment_amr_ranks_smoke_subcycle0`, `escape_fraction_selftest`
  pass. Fast suite: the nine known platform failures
  (`lognormal_16src`) and no other. `amrex_moment_amr_restart_smoke`
  failed once because two jobs shared the build directory, and passes
  alone.
- **Open (user):**
  - a 512³ refined rerun with the diagnostic (33 000 core-hours for the
    rays, 13 000 per M1 run)?
- **Known:** the "Moments: injected/absorbed" totals of `Log/ray.log` are
  wrong on refined runs (0.30 injected where 3.56 were emitted); use the
  diagnostic's lines.
- **In progress (submitted 2026-12-30):** the 512³ / 40 Mpc/h refined M1
  with `rt_absorb_diag = 1`, `$RUNS/reion512late_amr_m1_f13_diag`
  (`tools/hyak/escape_fraction_512.sh`; 2 nodes, chained 5 h ckpt-g2 legs,
  jobs 44964817-44964830, about 35 h of compute). To do when it ends:
  compare Γ, λ, x_V with `reion512late_amr_m1_f13`, add f_esc,res and Δ_ss
  to §8.6, then ask the user before the old run is deleted. The jobs run
  scripts from the worktree `escape-fraction`: keep it until they end.

## 2026-12-28: how cheap can the rays be made (branch `ray-cost-scan`)

Details: `docs/rt_moments.md` §8.13; choices to confirm in `docs/PLAN.md`
("Cheap ray configurations"). On klone; runs `$RUNS/raycost_N256_*` and
`$RUNS/reion512late_rc_*`, analysis `$RUNS/raycost/ana` and `ana512`,
frozen binary `$RUNS/raycost/bin/radhydro` (18a4d626).
- **Result:** rays cannot be brought to M1's cost and keep an error below
  the closures' over the whole run. The cheapest configuration that is
  closer to the reference than every closure, a pool of 4 with 12 rays
  per source cell (`nray_max_factor = 4`, `ray_lside_init = 0`), costs
  1.16 × M1's RT and 1.24 × its wall time at 512³ and holds only to
  x_V ≈ 0.9: after overlap its median Γ is 30 % low and its mean free
  path 31 % short (M1 within 2–4 %).
- **Step 0 (logs of the paper's runs):** the rays' RT at 512³ is 80 %
  ray-proportional (7.2 ns per cast) and the casts follow the pool; the
  rays a source emits are 6–7 % of the live rays.
- **Keys:** `ray_lside_init` (12 · 4^level rays per source cell; default
  2) and `ray_per_cell` (default 1), serial ray tracer only, defaults
  byte-identical; ctests `ray_lside_init_key`, `ray_per_cell_key`. Fast
  suite passes; the nightly label was not run.
- **Step 1 (25 runs at 256³, one binary):** f = 15 costs 2.18 × M1's RT.
  The pool alone stops at 8 (f ≤ 4 overflows). 12 merge cones
  (`nside_merge = 1`) get below M1's cost but bring errors of the
  closures' size. Fewer rays per source save no casts but let a small
  pool run without forced merges. `ray_per_cell` saves nothing.
- **Step 2 (512³, the paper's box):** f = 4 with 12 rays and f = 6 with 48
  rays, plus M1 with `moment_inject = 2` rerun for the cost (RT 19 942 s,
  8:40 h; 31 848 s before the injection was threaded). The first
  submission failed at the first checkpoint write on `/gscratch/scrubbed`
  (98 % full); the runs were redone with `restart_every = 0`.
- **Open:** no 512³ run between the pool of 6 and 15; the cause of the
  after-overlap loss (the guard's split limit is the suspect) not
  isolated; the 256³ runs' checkpoints (about 0.3 TB) left on
  `/gscratch/astro` for the user to decide.

## 2026-12-18: cache, TLB and NUMA locality of the RT (branch `rt-cache-locality`)

Details: `docs/cache_locality.md`. Runs, binaries and scripts are in
`radhydro/runs/cache_locality`. These are performance-only changes with
no flag: every output must stay byte-identical, at any thread count.

The kept change:
- **Software prefetch** in `ray_tracing_1` and `ray_tracing_3`
  (`src/ray_tracing.cpp`, +20 lines). While a cell's chain is walked, it
  fetches the next ray, and before a cell it fetches the next cell's head
  ray.
- Two interleaved timing jobs on exclusive cpu-g2 nodes, each with 3
  repeats (44194251 on n3467, 44291577 on n3461), on the regenerated 128³
  and 256³ production checkpoints:
  - `ray_tracing_1`: −13 to −18 %; `ray_tracing_3`: −9 to −22 %.
  - RT: −8 to −15 %; step: −5 to −9 %, at 96 and 192 threads.
  - On one thread the RT is −13 to −14 %.
- Three small loops the prefetch does not touch (`sync`, and at 128³
  `calc_ray_1` and `radiative_physics`) are 0.016–0.06 s slower in some
  192-thread cells. Taken literally, the "nothing slower" rule would drop
  the change; it is kept, and flagged for review.

Dropped or skipped:
- **First touch of the grids:** +8.8 % in `radiative_physics` and +12 % in
  the step output at 128³/192.
- **First touch of the ray pool after a checkpoint read:**
  - At 256³/192 it gains 3 s of the serial step output (−5.8 % step) and
    cuts the NUMA page migrations by 30 %.
  - At 128³/192 the output is +8.8 % and the step +1.7 %.
- **`MADV_HUGEPAGE`:** skipped. THP is `always` on klone, with 94–97 % of
  the memory already in huge pages and no fallbacks.

Checks:
- All outputs are byte-identical to `main` at 1, 96 and 192 threads, by
  `diff -r` and `compare.py --rtol 0 --atol-frac 0`.
- Fast suite 195/195, with the live Fortran comparisons.
- After merging `main` (34c93dd1, with `RADRAY_RAY_LINK64`), the same
  checks were rerun at 1 and 32 threads, also with 64-bit links
  (job 44332251 on n3443: fast suite 195/195; all pairs identical).

Measured only:
- **AMReX backend** (job 44194252 on n3482): `SumBoundary` is 12.7 % of
  the RT at 128³ and 17.8 % at 256³ with `amrex_max_grid_size = 32`
  (13.6 % and 11.2 % at 64).
- The outputs of box sizes 32 and 64 are identical.

No hardware counters: klone has no `perf` binary or counter module.
`perf_event_paranoid = 2` would allow user-space counting.

Next, from the measurements (§5–6 of the doc):
1. `radiative_physics` with (k, j)-row work units. It speeds up only 1.3×
   from 96 to 192 threads because of its k-plane granularity.
2. Chain-order compaction of the ray pool.
3. The serial step output: 14–20 s at 256³.
4. Packing or fusing the grid fields is low priority (≤ 9 % of the RT).

## 2026-12-17: density levels inside a zoom and their cost (branch `zoom-amr-cost`)

Details: `docs/zoom_turbulence.md` §4.2 ("Density levels inside the
zoom") and §7 (the measurement). Runs and analysis are in
`radhydro/runs/zoom_amr_cost`.

The code change:
- `zoom_density_level` (default 0: unchanged): with
  `zoom_density_tag = 1`, the density criterion acts only on the
  levels ≥ this one.
- A value > 0 also confines the density tags to the zoom's tag box, less
  a margin, so the density levels do not grow the zoom levels through
  proper nesting. Test: `tests/zoom_levels_check.py` section 3d.
- Refused with several zoom regions (main's `zoom-multi`), which have no
  single tag box.

The measurement: three runs, z = 270 → 6, 20 Mpc/h, 128³ base, zoom
levels 1–3 on 2.5 Mpc/h:
- A: no density levels;
- B: + level 4 at 8 ρ̄;
- C: + level 5 at 64 ρ̄.

Results:
- **Cost:** B costs 1.5× A and C 2.0× A. RT is 95–97 % of the time.
  Rays grow 21–27 %, but the cost per ray-substep grows 1.35× and 1.8×.
- **Turbulence:** the rms vorticity at level 3 agrees within 10 %.
- **Clumping:** total C_ρ rises from 9.1 to 13, but below 100 ρ̄ it is
  4.2–4.7.
- **Conclusion:** leave density levels off for the turbulence runs.

Two caveats: the B and C runs stalled for three days on pre-emption with
`restart_every = 10` (fixed by checkpointing every step), and the per-step
times carry node-to-node scatter.

## 2026-12-13: several zoom regions per level (branch `zoom-multi`, merged 2026-12-14, PR #61)

Details: `docs/zoom_turbulence.md` §4.2, "Several disjoint regions per
level"; the choices in `docs/PLAN.md` (reviewed with the user
2026-12-13: patch tree, tags per patch and `pm_level_regions` confirmed;
two changes on the user's word, below). Runs and logs in
`radhydro/runs/zoom_multi`.
- A zoom set may hold several patches per level (`[level l patch q]`,
  `parent = p`). The run tags one box per IC patch, merged by an explicit
  rule; solves each connected region of a level on its own
  (`pm_level_regions`, −1 = on iff several patches); reports contamination
  per finest region. Checkpoint
  version 13 only with patches. Single-region zooms and every other run
  take the old paths.
- Changes after the review (user, 2026-12-13): boxes that only touch are
  not merged unless AMReX's efficiency test holds (a touching pair is
  reported once); the gas slices are the user's nested design, per leaf
  region one plane on every level from its own to the base, each level's
  region at its own resolution with the finer ones binned
  (`zoom_gas_slice.r<k>.L<l>.bin`; `zoom_slice_stack = 1` for a
  single-region zoom). The test checks the binned cells' alignment.
- **Production decision (user, 2026-12-13): the deep regions run as
  separate single-region zooms for the time being**; the multi-region
  path stays in, unused, the MUSIC IC route deferred.
- `zoom_from_uniform.py` cuts several regions (`--region` repeated, `@L`
  per region) from a uniform field: the test ICs.
- Tests: `zoom_regions_unit`, `amrex_zoom_regions` (+ `_ranks`,
  `_threads`, `_restart`), label `zoom`. Two regions at level 2 under a
  shared level 1: per-region solve = one solve to 2.4e-7 in the gas, 8
  instead of 12 V-cycles on level 2.
- **Not done (deferred):** the MUSIC route for production ICs (a `ref_level_grid`
  patch, per-region runs, the superposition merge, the cross term). Until
  then no multi-region production set can be generated.
- `pm_refine = 2` for zooms was started and dropped on the user's decision
  of the same day; nothing of it is on the branch.

## 2026-12-12: disjoint deep sub-regions (branch `zoom-rt-deep`)

Details: `docs/zoom_turbulence.md` §4.4, "Several disjoint boxes at one
level". Runs and logs are in `radhydro/runs/zoom_rtdisj`.
- `amrex_refine_box_fine` takes `;`-separated chains (a test key). Tested
  with 2 and 3 chains under one level-1 region: 5 levels at K = 2 and 4,
  6 levels at K = 2. One region per chain at every level ≥ 2, and on 3
  ranks the chains sit on different ranks. Byte-identical on 1/2/3 ranks,
  on 1/2 threads and through a restart. Fast test
  `amrex_rt_disjoint_levels`.
- **Restart bug fixed** (sub-cycling, any number of boxes). With K ≥ 4,
  or a thin margin, a ray entering a finer group could already lie inside
  a still finer level. It waited a substep on the coarser one, and was
  split on entry at the next step's sync. A restart skipped that split, so
  the restarted step differed at 1e-8. Now `migrate_group` moves such rays
  on down at once.
- `check_nesting` now warns per connected region and names the short
  one; one region prints the old message. `RADRAY_RT_GRIDS` prints the
  levels' grids and ranks.
- AMReX's clustering joins sub-regions closer than about their own size
  at `amrex_grid_eff` ≤ 0.9; the test uses 0.95.
- **Open for the user:** the faint-ray threshold and pool are per level,
  so when the pool binds, a level's disjoint regions share one budget.
  Here a source-free region C changed region B's level-5 x_HII by 20 %.
  With an ample pool (`nray_max_factor = 256`) the regions agree with
  each other to |ΔfHI| ≤ 3e-6. Per-region pools would be a flag.
- What remains against the same region run alone is the upstream
  resolution along the light path: the front arrives about one step
  apart, then agrees to 0.5 %. The photon budget closes as for one box
  (|loss − absray|/loss ≤ 7e-4 per step).
- Reported, not changed:
  - the zoom gas slice's window and plane assume one finest box;
  - `zoom.txt` gives bounding boxes;
  - the static zoom tagging (`zoom_boxes`) makes one rectangle per level
    and cannot produce disjoint deep boxes without 3-D components and
    multi-region ICs.
- AMReX subset (`ray_cap|ifront|amr|zoom|restart|deep|budget`, without
  long/nightly/platform_ref) at the final head on klone: 393 of 396 passed
  and none failed. The node was heavily loaded and the allocation was
  ending, so 3 were stopped unfinished: `amrex_moment_amr_ranks_smoke_cone`
  (stopped after ~35 min), `amrex_pm_full_ranks_smoke` and
  `amrex_pm_thread_smoke`.
- `docs/PLAN.md`: the deep-RT design choices were confirmed by the user
  on 2026-12-12. The K = 1 reference bullet stays unconfirmed.

## 2026-12-11: the ray RT on deep levels, `rt_level_cells_max` (branch `zoom-rt-deep`)

WP4's transport for six to eight levels (`docs/zoom_turbulence.md` §4.4,
"Deep levels", which has the numbers; PLAN entry with the choices to
confirm). On klone. Not pushed, no PR: for the user's review.

- **The limit was the substep.** Level l moves `rt_cells_per_substep << l`
  of its cells per coarse substep, and the path arrays hold 16. So with
  k = 1 the deepest level is 4; Z2 (level 5) and Z3 (level 7) are
  refused. ĉ does not change this.
- **Built.** `rt_level_cells_max` = K (0 default: today's transport and
  its refusal; else a power of 2 up to 16; rays only). Levels with more
  than K cells per coarse substep sub-cycle in substeps of K cells:
  - exact int64 sharing of the parent's deposits;
  - the child's outside deposits and fgam returned to the parent once per
    parent substep;
  - leaving rays parked until the parent's migration (≤ K/2 parent cells
    late);
  - a nesting-margin warning.
  Also `amrex_refine_box_fine` (test-only): boxes nested in the previous
  level's cells.
- **Verified.**
  - Six levels run with K = 2, five with K = 2 and 4. The deepest level
    ionises, and the photons and x_HII,V agree to 0.1 % with the
    four-level runs.
  - On 2–3 levels, K = 1/2 against today's transport: fronts within
    0.02 base cells and x_HII,V within 0.4 % (`ifront_multi.py --check`
    passes on 2 levels).
  - K ≥ the deepest level's cells is byte-identical to K = 0.
  - Defaults byte-identical.
    - `ctest --test-dir build-amrex -R "ray_cap|ifront|amr|zoom|restart|deep" -LE "long|nightly|platform_ref"`:
      392/393 pass. The one failure was the new `amrex_rt_deep_levels`:
      its rank-count-dependent checkpoint statistic is fixed in b4f5cfe5
      and passes since.
    - Serial fast suite: 182/182.
    - Before/after cmp against the pre-branch binary on 2 levels: 18/18
      step files identical.
  - Ranks, threads and restart identity, run with the fixed binary
    through `tests/rt_deep_levels_check.py`: 1/2/3 ranks, 1/2 threads and
    the restart are byte-identical, checkpoints included.
    - `amrex_rt_deep_levels` (5 levels, 4 steps): 49 files.
    - `amrex_rt_deep_levels6` (6 levels, 7 steps, nightly): 91 files.
  - The tightened nightly `amrex_ray_cap_full_amr` passes.
  - Not rerun under ctest after the fix: the allocation was preempted.
- **The extra photons in flight, explained (2026-12-12).** The 2–4 %
  more photons in flight with the sub-cycling are K = 0's lagged-τ error,
  not a conservation bug.
  - A per-level photon budget (`RADRAY_RT_BUDGET`) closes in every run:
    rays' loss = cells' absorption to ≤ 7e-5. The photons entering the
    rays are the same with and without the sub-cycling to ≤ 1.1e-6.
  - On a uniform grid, halving the cells per substep raises the photons
    in flight by 4–19 % with x_HII,V nearly unchanged.
  - Against K = 1 (every level at one cell per substep), K = 2 is within
    0.19 % (3 levels) and 0.50 % (2 levels); K = 0 is 3.3 % and 2.9 %
    off.
  - The 3-level ifront check now uses the K = 1 reference and passes with
    the default tolerances (`--gtol 0.05` if K = 0 is the reference).
  - New fast test `amrex_rt_budget`. Details in `docs/zoom_turbulence.md`
    §4.4, "The photons in flight".
- **Open.**
  - Not run: disjoint boxes at a deep level; a production-like ray load
    per fine cell (the test levels hold ≪ 1 ray per cell).
- **Found on the way.**
  - The two-level cap puzzle is explained: r is the split radius,
    reset by the base level's merges, not the distance.
    `ray_cap_full_check.py --amr` now checks this.
  - Today's transport loses deposits where a level's ghost region
    (cells + 1) reaches past its parent's grids. That needs a margin of
    ceil((cells+1)/2) parent cells, 9 at level 4. Seen in the deep test,
    where level 4 stalls without the flag.
- **Cost.**
  - Measured: K = 2 is +11 % (4 levels) and +57 % (2 levels) wall time.
    The fixed cost is 1.3 core-µs per cell-substep.
  - Extrapolated at 10 rays per fine cell: Z2 ≈ 30–90 and Z3 ≈ 100–290
    core-h per coarse substep, which is 1e5–1e6 core-h for z = 12 → 5.
    The ray crossings, not the sub-cycling, dominate. The user needs to
    decide the deep RT window or the ray budget before Z2.

## 2026-12-10: `ray_lside_max`, the HEALPix cap of the rays as a parameter (branch `zoom-healpix`)

WP4's first step (`docs/zoom_turbulence.md` §4.4, which has the numbers),
on klone. Not pushed, no PR: for the user's review.

- **Built.** `ray_lside_max` = 13 (default, the original) to 17. The
  64-bit pixel index is packed into the ray record's two int32 words
  (`rrk::RayP`: `nside()`, `ipix()`, `set_pix()`), so the record stays 80
  bytes and the default is the original bit for bit everywhere (payload,
  checkpoints, `Ray/` files, MPI buffers, particle components). 64-bit
  NESTED routines in `healpix_hd.hpp`. Checkpoint version 11 and the wide
  ray-dump record only when the cap is raised. `ray_encoding = rstruct`
  and `ray_quant_*` refuse a cap above 13. The AMReX RT refuses a level
  that would move rays more than 16 cells per substep (no check before)
  and prints a per-level ray census when the cap is raised.
- **The default is unchanged:** fast suite 190/190 on the serial build
  with the live Fortran comparisons, AMReX suite 355/355 (`-L "amrex|amrex_pm"`, 334 in the session's allocation and the 21 it cut off in a batch job); RT time and
  bytes per ray at the default the same before and after within the
  scatter.
- **Tests:** `healpix_deep`, `healpix_vs_healpy` (levels 12–17),
  `ray_cap`, `amrex_ray_cap`, `amrex_ray_cap_full` (fast); `ray_cap_threads`,
  `amrex_ray_cap_full_amr` (nightly). In a periodic 8³ box the original
  cap has deleted 34 % of the photons after 9776 cells of travel,
  `ray_lside_max = 17` loses < 0.9 %; byte-identical on 1–3 ranks, 1–2
  threads and through a restart.
- **Open.** (1) With two refined levels the rays on the levels do not
  reach the nside of their distance in level cells and the original cap
  deletes far fewer photons than expected (1.5 %): not understood, to be
  looked at before Z1. (2) Six to eight levels are out of reach of the RT
  levels as built whatever the cap (ghost width 2^l + 1, 16 cells per
  substep in the kernels): transport sub-cycling in the zoom or beams.
  (3) run in part (`tools/hyak/rt_amr_ifront8.slurm` with
  `LEVELS=3`): the three-level run of `uniform_8src` passes the F3 checks
  against uniform 256³ on steps 3–6 (x_HII,V to 0.22), which is as far as
  the 256³ reference got before the allocation ended; steps 7–10 need a
  256³ run of a few hours on 32 cores. (4) The design choices in `docs/PLAN.md` are the
  agent's and wait for the user. (5) WP2's branch may also bump the
  checkpoint version.
- **Initial conditions and gravity:** static zoom levels, WP2 (2026-12-10, `zoom-levels`); linear growth from MUSIC ICs (2026-10-29, `music-linear-growth`); zoom ICs from MUSIC (2026-10-23, `zoom-ics`); MUSIC on klone (2026-10-23); the zoom-in turbulence plan and a PR audit (2026-10-22); `pm_refine` (2026-10-11/12).
- **Production runs, movies, diagnostics:** the 256³ production run (2026-10-10, `production-256`); `movie_slab` (2026-10-11); `redshift_per_distance` (2026-10-10); IGM diagnostics (2026-10-10); `fesc-z` (2026-10-11); measured production costs (PR #10); the nightly workflow (2026-10-12).
- **Repository:** the Fortran split for a public repository (2026-10-26, `fortran-split`); branches and PRs merged on 2026-10-09; "Threads to launch"; Next; Open questions for the user; Known limits.

## 2026-12-12: PPM reconstruction in the unsplit hydro, `hydro_recon = ppm` (branch `hydro-ppm`, PR #60)

- **2026-12-13, user decision:** `ppm` is merged as a documented,
  flag-only option on the uniform grid. It is not ported to the refined
  levels; C26-class turbulence plans on level 7 instead. The
  extremum-preserving limiter (`ppm_ep`) was tried and is left out:
  1.45–1.49× in η_eff against plm (ppm 1.38–1.41×) at the same cost as
  ppm, with new failures (sound order, the N = 64 box at `max_steps`,
  pancake symmetry). The code is at the tag `archive/hydro-ppm-ep`;
  `docs/hydro_unsplit.md` §11 has the numbers.

Asked by the user (plan approved 2026-12-12, `docs/PLAN.md`): measure the
unsplit scheme's dissipation scale on turbulence, add PPM behind a flag,
judge it by the same measure.

- **Result: the acceptance criterion is not met as stated.** Effective
  Kolmogorov scale η_eff: plm 0.34–0.37 cells, ppm 0.24–0.27 cells, a
  ratio of 1.40 at 64³ and 128³ (asked: 1.5); effective viscosity 1.5–1.6×
  lower; legacy scheme 0.74–0.94 cells. Cost 2.0–2.1× per cell-substep.
  About half a refinement level, not one or two.
- **Regressions with ppm:** the 123 problem at N = 64 (L1 u 0.033 against
  0.023), the pancake's infall entropy at N = 64 (5×10⁻⁴ against 1×10⁻⁴)
  and its z = 0 shock position at N = 64 (one cell). Better on Sod, the
  strong shock, Galilean, Sedov, sound waves, KH.
- **Default unchanged**, byte for byte (872 files compared against the
  pre-branch binary); fast suite 184/184.
- **Not done:** the AMReX backend (refused; needs 3 ghost layers), the
  refined levels, the C1 ladder comparison. (The extremum-preserving
  limiter was tried on 2026-12-13 and not kept, as above.) The PPM formulas were written from memory and are validated
  numerically only.
- Docs: `docs/hydro_unsplit.md` §11, `docs/hydro_tests.md` §13. Runs:
  `/gscratch/astro/mcquinn/radhydro/runs/hydro_ppm/`.

## 2026-12-10: static zoom levels, WP2 (branch `zoom-levels`, on klone)

Asked by the user: WP2 of `docs/zoom_turbulence.md` §4.2. Everything is
behind `zoom_levels = 1` (default 0); the status paragraph of §4.2 has the
parameters, `docs/PLAN.md` ("Static zoom levels, WP2") the design choices
that were the implementing agent's and are open for the user.

- **Implemented:** the reader of the zoom set (`src/zoom_levels.cpp`);
  multi-mass dark matter on the AMReX PM (class weight in the container's
  mass component; deposits, momentum check and level solve weighted; host
  mirror, snapshots, summaries on all particles; checkpoint version 11
  with the class table, version 10 unchanged for every other run); tags by
  particle mass class as one periodic box per level (`zoom_tag`,
  `zoom_density_tag`); the levels' gas from `u_gas.init.L<l>` at the first
  regrid with all levels made at once and averaged down (`zoom_gas_ics`);
  the contamination diagnostic and a gas slice of the levels per step
  (`step_NNNN/zoom.txt`, `zoom_gas_slice.bin`); the FoF for several masses
  (the smaller linking length of a pair, mass-weighted properties,
  `fof_min_mass`; `find_halos --zoom`); refusals (serial PM, `pm_refine` >
  1, `Ndm` ≠ `N`, `amrex_pk = level`, a zoom checkpoint in a non-zoom run
  and the reverse).
- **Sources (item 5): checked, no code change.** The source model uses the
  catalogue's masses only; with the default floor (`fof_min_npart` base
  particle masses when `fof_min_mass = 0`) a zoom's catalogue has the base
  run's mass floor.
- **Fast-suite tests** (label `zoom`, on the committed MUSIC zoom, 32³
  base with two levels, 42 974 particles in three classes):
  `amrex_zoom_levels` (the classes tile the box; no base-class particle in
  the finest level and every finest-class particle in it at step 1; the
  tag boxes are the initial conditions' levels to a cell; after one step
  the finest level's gas density differs from its file by 1.6 × 10⁻³ rms
  where the file differs from its parent by 1.35 × 10⁻², and by 1.43 × 10⁻²
  with `zoom_gas_ics = 0`; the refusals; `find_halos --zoom`);
  `amrex_zoom_levels_ranks`: **1, 2 and 3 ranks byte-identical** (hydro,
  the sink, the level solve sub-cycled; checkpoints, `zoom.txt` and the
  gas slices included); `amrex_zoom_levels_restart`: **bit-identical
  restart** from the version-11 checkpoint. `halos` (unit test): the
  class FoF equals the sum over every pair with the smaller linking length
  (7450 particles in three classes, 0 labelled differently), one class
  equals `fof_partition`, the weighted mass and the floor.
- **T2** (`tests/zoom_t2_check.py`, nightly `amrex_zoom_t2`; run by hand on
  klone, 4 ranks × 2 threads): 10 Mpc/h, z = 100 to 5, 32³ base with
  levels 1 and 2 over the central eighth (the zoom set made by
  `tools/ics/zoom_from_uniform.py` from the uniform 128³ initial
  conditions; 24 768 + 31 232 + 262 144 particles), hydro, the sink
  (`sf_overdensity = 50`), the level solve sub-cycled, against the uniform
  128³ run. **Passes.** Inside the region at the end:
  - particles of the finest class against the same particles of the
    uniform run: 0.076 fine cells rms in the inner half (0.06 at the
    centre, 0.17 in the outer quarter), 0.18 over all, 1.8 maximum;
  - gas on the fine plane through the centre: mass ratio 0.998, rms
    log₁₀(ρ_Z/ρ_A) 0.024 per fine cell (0.010 in 4-cell blocks; the
    field's own rms is 0.27), cells above overdensity 1 / 10: 5.52 % /
    0.12 % against 5.54 % / 0.10 %, maximum 23.2 against 23.3; the
    mass-weighted specific thermal energy within 2 % (ratio 1.02), per
    cell 0.29 dex rms (the shocks' positions);
  - halos with ≥ 128 fine particles: 21 of 21 matched within 2 fine cells,
    all within 40 % in mass; the zoom's FoF masses are 6 % higher in the
    median (ratios 0.95 to 1.35);
  - the sink: 148 stars with 45.9 (fine cells of mean matter density)
    against 281 stars with 34.3 in the uniform run, a ratio 1.34 in mass;
  - contamination: no coarse particle in the inner half of the region;
    1856 coarse-class particles in its outer quarter (6 % of the region's
    dark matter); the finest level, grown by then (below), holds 3044
    base-class and 30 421 class-1 particles.
  - cost: 60 s against 130 s for the uniform run (27 and 31 steps).
- **Findings for the zoom runs** (§4.2): the bounding box of a class is
  set by its stray particles, so the levels grew (level 2 from 512 000 to
  743 424 cells, level 1 to the whole box along two axes) and "coarse
  particles inside the finest level" was 31 228 from the first step (the
  level's outer cells); a region across the periodic boundary gives two
  rectangles per level.
- **Added the same evening (user decisions):** `zoom_tag_trim` (default
  0.01: the box of each level holds 99 % of its tagging particles per
  axis), with which T2's level 2 stays at 512 000 cells to z = 5 and the
  comparison with the uniform run is unchanged; a zoom region across the
  periodic boundary is refused (`docs/zoom_turbulence.md` §4.2). Both
  checked by `amrex_zoom_levels`; the three `zoom` tests pass on klone.
  The fast suites were not rerun after these two changes.
- **Not done / not verified:** no mass-weighted P(k) (the outputs are
  skipped in a zoom run); the RT in a zoom run was not exercised (T3 is
  WP4's); the FoF's per-class grid was not timed beyond these sizes; MUSIC
  initial conditions were run for 3 to 4 steps only (the fast test), T2
  uses the coarsened uniform set; levels made after the first regrid are
  interpolated from the parent, not read from the files. A quirk met on the
  way, not changed: `fields_levels`' `levels_slice.bin` differs after a
  restart taken before the RT starts (the RT hierarchy is built at the
  first RT step in an uninterrupted run and at once after a restart).
- **Fast suite** (`-LE "long|nightly|platform_ref"`, klone, gcc 13, fresh
  build directories; the Fortran submodule is not checked out in this
  worktree, so the live Fortran comparisons were not built): serial build
  180 of 180 passed; AMReX build 528 of 528 passed (514 in the first pass
  and the last 14 in a second job after the allocation's time ran out;
  one of them, `thread_full_legacy_hydro_pm`, had been killed by hand
  while blocked in a filesystem read and passed when rerun). The suite's
  outputs (42 GB in the AMReX build tree) and T2's (1 GB) were deleted;
  the logs are in `runs/zoom_wp2`.
## Done 2026-12-07: second-order M1 at 512³ in the paper's box (branch `m1-o2-beams`)

The run the user asked for on 2026-12-03: `reion512late_m1_fc_o2` =
the paper's M1 run `reion512late_m1_fc` with `moment_order = 2`,
`moment_nsub = 6`. Everything is in `docs/rt_moments.md` §10.9.

- **Result.** The 256³ result (§10.6) holds, a little stronger. At all
  four epochs of the paper second-order M1 has 1.5–1.8 times first-order
  M1's P_Γ at k = 2–10 h/Mpc (256³: 1.4–1.6), which puts it 20–70 % above
  the rays before overlap where first order is 0–20 % below; r with the
  rays is lower by 0.1–0.17 at k = 2–6. The excess is in and near the
  coordinate planes of k space at all eight snapshots (plane-mode share
  1.4–2.2 times the rays'; first order within 5 %); away from the planes
  second order has 5–33 % less power than first order at k = 3–6. Around
  the 100 brightest sources Γ on the grid axes is 2.0–2.4 times Γ on the
  face diagonals at 8 cells (first order 1.0).
- **Other measures.** Reionization is earlier than first order's by
  Δz = 0.04–0.05 up to x_V = 0.75; the mean free path before overlap is
  7–20 % shorter and the same after; median Γ is 4–7 % lower before
  overlap and equal after; the τ_eff width
  moves 0.5–3 % towards the rays; the ionization field has more
  small-scale power and a lower r with the rays.
- **Cost.** 96.7 h on one cpu-g2 node (first order 12.2 h), 10.5 times
  the RT. The first job was cancelled after its step-90 checkpoint, since
  the remaining work did not fit its limit, and the run resumed from it.
- **Not done.** The paper was not changed here (the paragraph written for
  it on 2026-12-04 at the user's request, RT_closure PR 12, quotes the
  256³ numbers). The 21cmFAST, temperature and map figures of the paper's
  regeneration script were not made with the extra run. Nothing separates
  the effect of the beams from that of lower diffusion on the mean free
  path and the timing.
- **Left on klone.** The run's outputs and its step-99 checkpoint
  (70 GB, scrubbed); `$RUNS/m1o2/ana512/` (comparison outputs).

## 2026-12-04: 21cmFAST on the simulation's own sources (branch `es-src-criterion`)

* **The question** (user, 2026-12-03): the excursion-set criterion run on
  the photons the Rays sources actually emitted, in place of 21cmFAST's
  own source model. Then a check that our numpy criterion is what
  21cmFAST itself computes.
* **Tool:** `excursion_set.py run-src RUN --catalogs RUN/run/halos`. It
  reads the `write_catalogs` halo files, sums each source's photons over
  the steps up to the snapshot into its cell, and applies the criterion
  with the run's own hydrogen density. ζ is fit to the run's x_V.
  `--p21` also runs 21cmFAST 4.3.1's `compute_ionization_field` on the
  same photons, through `EmissivityFields` and the L-INTEGRAL source
  model, and writes its fHI.
* **21cmFAST quirks matched:**
  * For discrete sources 21cmFAST raises R_min to one cell when the cell
    is smaller than 1 Mpc (`rmin_src`).
  * `R_BUBBLE_MAX` must be the requested R_max (15 Mpc), not the top
    radius of the list (14.4 Mpc). Otherwise the rounding in
    `setup_radii` drops that radius.
* **Result** (512³ late-end suite at x_V 0.20/0.54/0.80):
  * 21cmFAST and run-src differ in 7, 16 and 17 cells of 134 M, with
    identical x_V.
  * Against Rays, r(k≈1 h/Mpc) is 0.96/0.76/0.44 (21cmFAST's own source
    model 0.62/0.35/0.12; Cone 0.997/0.994/0.98).
  * Large-scale power is within 20%/50%/60% (own source model: 2–3×).
  * The RT-closure paper now uses this comparison.
  * Details are in `docs/taueff_21cmfast.md`. The outputs are in
    `$RUNS/rt_closure_paper/xv02src`, and the catalogs come from the
    bit-identical rerun `reion512late_src`.
* **Tests:** the `excursion_set_selftest` ctest now also covers:
  * a run-src point source;
  * a catalog round trip;
  * with py21cmfast importable, 21cmFAST's discrete-source path on 12
    point sources against run-src.

## Done 2026-12-04: injection cannot make a one-cell source round at second order (branch `m1-o2-beams`)

Asked by the user: can the fluxes be seeded so the emission is isotropic,
does the injection help, is first order boxy too, and what do published
codes do. `docs/rt_moments.md` §10.8. No solver change; the test driver
`tools/analysis/moment_transfer.cpp` gained `ball` and `ballflux`.

- **Flux seeding does not help.** Photons injected as a point source's
  over a sphere of 1 to 4 cells, with the outward flux or without: the
  flux changes the anisotropy at 16 cells by 13–24 %, in either
  direction (rms/mean 1.53, 0.90, 0.57, 0.41 with it; 1.30, 1.04, 0.68,
  0.33 without). The rms radius of the injection region sets it, as for
  the Gaussian sources of §10.7.
- **First order is round** with the same injections (2–3 %) and with a
  one-cell source (1–2 % from 12 to 48 cells). The square outline of its
  field is the periodic box: it moves from 27 to 57 cells when the box
  is doubled.
- **Published codes:** RAMSES-RT reports the axis preference for
  first-order HLL and uses GLF (this solver's first-order scheme); the
  second-order codes read (AREPO-RT, Athena) spread their sources over
  several cells. Not all read verbatim; marked in §10.8.
- **Not done:** flux on a Gaussian profile, a shell without the central
  cusp, any solver change.

## Done 2026-12-03: the grid-axis beams of second-order M1 are not a coding error (branch `m1-o2-beams`)

Asked by the user: why the beams, are they spurious, run a resolved
source, implement another second-order method. `docs/rt_moments.md`
§10.7, data `docs/figures/moment_order2_resolved_source.{txt,png}`.

- **A resolved source is round.** With a Gaussian source of rms width σ
  cells the rms of N over the exact field at 16 cells is 1.53, 0.71,
  0.11, 0.02, 0.01 for σ = 0 (one cell), 1, 2, 3, 4 (first order: 0.01).
  The beams are set in cells from the source, not by the mean free path.
- **An independent solver** (`tools/analysis/m1_order2_check.py`, numpy)
  reproduces the solver's second-order field (same shell statistics, rms
  difference 3 · 10⁻⁵) and its first-order field to 7 · 10⁻⁷.
- **Other schemes make beams too:** without any realizability clamp (3.9
  times the exact field on the axes against 5.4), with the update split
  by axis (5.2), and with the HLL flux, which is anisotropic already at
  first order (1.5) and worse at second (11).
- **Not done:** no other code run; no change to the solver. Spreading
  the sources over a few cells would remove the beams but changes what a
  run means; not proposed without the user.

## Done 2026-12-03: second-order M1 is in the grid-axis beam regime at every epoch of a 256³ reionization run; no 512³ run (branch `m1-o2-beams`)

Asked by the user: is a reionization run with `moment_order = 2` in the
beam regime of `docs/rt_moments.md` §10.5? Decide from 256³
runs whether to make the 512³ run `reion512late_m1_fc_o2`. Everything is
in `docs/rt_moments.md` §10.6.

**Done 2026-12-07 (section above; what follows is the plan as written
on 2026-12-03):** after seeing the result the user asked
for the 512³ run anyway. `reion512late_m1_fc_o2` (`reion512late_m1_fc`
with `moment_order = 2`, `moment_nsub = 6`) is klone job 43753435 on one
cpu-g2 node. Measured on steps 24–27 it costs 17 times the first-order
run per RT substep, which projects to about 4.5 days, more than the job's
4-day limit (ends 2026-12-07 07:45; maintenance 2026-12-08 09:00). Plan:
cancel and resubmit right after the checkpoint of step 90
(`TIME=… runs/m1o2/make_512.sh submit` resumes from the newest
checkpoint). Still to do when it ends: the comparison with the
paper's tools (label `M1_o2`, Step 3 of §10.6) and the beam measures of
§10.6 at 512³.

- **Result.** Four 256³ runs with `moment_inject = 2`
  (`$RUNS/rtconv_N256_beam_{rays,m1,m1_n6,m1_o2}`). At all twelve
  snapshots, x_HII,V = 0.12 to z = 4.69, second-order M1's P_Γ has
  1.3–2 times the rays' share of power in the coordinate planes at
  k = 4–10 h/Mpc; first order is within 6 %. Around the 100 brightest
  sources Γ along the axes is 1.25–1.5 times Γ along the face diagonals
  at 8 cells until z = 4.96. The substep control (`moment_nsub = 6` at
  first order) matches first order.
- **The 512³ run was not made** (the user's rule: beams after overlap
  too). It would have cost 2.6–3.4 days on one node.
- **Many sources per mean free path volume do not remove the beams from
  P_Γ:** after overlap there are at least 10⁴ per λ³ and the anisotropy
  is as large.
- **All of second order's extra small-scale power is beams.** More than
  17° from the coordinate planes it has less P_Γ than first order before
  overlap and the same after. §8.3's unexplained extra power of the
  older second-order run is this.
- **By-products:** the threaded injection (§10.4) makes the 256³ M1
  run's RT 1.33 times faster; the reruns reproduce
  `rtconv_N256_rays` and `rtconv_N256_rays_m1_inj2` byte for byte in
  the shared cubes; `main` 8248903 passes the fast suite on klone (188
  of 188).
- **Code:** `tools/hyak/rt_convergence.sh beam`,
  `tools/analysis/gamma_beams.py` (`aniso`, `stacks`, `slices`,
  `nsrc`). No solver change.
- **Not done:** Step 3 of the prompt (the paper tools with `M1_o2` at
  512³), the 30-step reproduction of `reion512late_m1_fc` and the
  late-switch restart test, since all need the 512³ run. The paper is
  unchanged. Its appendix statement that a converged M1 would have less
  small-scale power is neither supported nor tested by these runs
  (§10.6, (c)).
- **Open:** first-order M1's last snapshot (z = 4.69) has a different
  `Luv` from the other runs' and r = 0.66–0.70 with the rays at
  k = 10–16; not looked into. PR #49's §10.4 has the same number
  as `main`'s §10.4 and needs a new one when it merges.

## Done 2026-12-03: the ray pool in the paper's box, `reion512late_f64` (branch `ray-link64`, PR #51)

Asked by the user on 2026-12-01: rerun the paper's Rays reference
`$RUNS/reion512late` (pool of 15 rays per cell) with
`nray_max_factor = 64` and nothing else changed, and compare, to test the
paper's footnote that the pool matters only after overlap (from the 256³
study, `docs/rt_moments.md` §8.1). All numbers: **`docs/rt_moments.md`
§8.12**; data `docs/figures/ray_pool_f64_512.txt`; scripts, logs and
frozen binaries in `$RUNS/rayf64/`.

- **Result: the pool does not matter in the paper's box.** Pool of 64
  against pool of 15: P_Γ within 4 % and r(k) ≥ 0.988 at all four epochs
  (k = 0.16–10 h/Mpc); the history shifts by Δz = −0.001; the median Γ of
  the ionised cells within 2 %; the mean free path within 2.5 % before
  overlap, 3–4 % longer after; the 84–16 % width of τ_eff within 1 %; the
  low tail of the Γ PDF at z = 4.99 within 1 %. The closures' differences
  from the Rays are several to a hundred times larger, except in the mean
  free path after overlap, where M1's is as small (4 %).
- **The footnote.** "Within 10 % at k ≥ 0.5 h/Mpc" holds (within 4 %).
  "20 % more power at the box scale after overlap" is not seen: the pool
  of 15 has 0.98–0.99 of the pool of 64's power at k = 0.16–0.3 h/Mpc.
  "Only after overlap": the largest systematic difference is before
  overlap (4 % at k ≥ 1 h/Mpc at x_V = 0.54). The footnote describes the
  256³ test in a 20 Mpc/h box and overstates the effect for the paper's
  run. **The paper was not changed; whether to reword it is the user's
  decision.**
- **The run.** Job 43686338, 45:33 h on one cpu-g2 node, peak RSS
  735 GB, 3.9 · 10⁹ live rays at the end (0.45 of the pool), pool guard
  never reached; the feasibility estimates held.
- **The code.** PR #51: build option `RADRAY_RAY_LINK64` (default off,
  nothing changes; on: int64 links, 96 B per ray); checkpoint version 14,
  written only by such a build, records the link width (`docs/parallel.md`
  §4.1; version 11 on the branch before main's zoom versions 11–13 were
  merged in on 2026-12-17).
- **Not done.** No pool of 120 at 512³ (the footnote's "eight times
  larger"). Why the 256³ test shows 13–20 % at its fundamental mode and
  this box does not is not established. The checkpoints of the f = 64
  run on scrubbed and its 102 GB of outputs were left in place.

Do not touch `$RUNS/reion512late` (the paper's reference).

## 2026-12-01: second-order M1 around isolated sources (branch `claude/great-hypatia-stoo2m`)

Asked by the user as a brief for a klone thread: M1 with `moment_order = 2`
in the 512³ suite, and first why second order raised the small-scale power
of Γ in the full runs of `docs/rt_moments.md` §8.3. This container cannot
reach klone, so only the diagnosis was made, with the constant-opacity tool
(`docs/rt_moments.md` §10.5, `docs/figures/moment_order2_point_source.txt`).

- **Cause found.** Around a source with no neighbour within a mean free
  path, second-order M1 collects the radiation into six beams along the
  grid axes (at one mean free path: 5.8 times the exact field on the axes,
  0.05 on the face diagonals, rms over the shell 1.5 against 0.01 at first
  order). The shell means stay right.
- It is the transport, not the injection: `moment_inject = 0`, `1`, `2`
  give the same beams. The slope limiter sets the strength (minmod rms
  0.35, van Leer 1.05, the code's monotonized central 1.53, unlimited 1.9);
  none removes it.
- With 16 or more sources per λ³ the beams overlap and second order lowers
  T(k) as in the uniform test; with 1 or fewer it raises it by 15–25 %.
- New tool `tools/analysis/moment_point_source.py`: the shell table for one
  source, and a grid-anisotropy ratio of T(k) usable on any field.
- **No solver change**, nothing to validate bit for bit; the fast suite was
  not rerun (docs and one analysis script).

**Still to do, on klone:** the 256³ pair with the anisotropy ratio of P_Γ
against the rays' at several x_V (§10.5, last list), then the decision on
the 512³ run `reion512late_m1_fc_o2`. Not started.

## 2026-11-23: assessment follow-up on klone: the disk, the 512³ convergence runs, analyses A1–A4, small runs B1–B4 (branch `assess-followup`)

Asked by the user, from the assessment of the same day (branch
`claude/great-hypatia-stoo2m`, "Runs to make" A and B). Results in
`docs/rt_moments.md` §8.6–8.11; outputs under
`$RUNS/assess_2026-11-23/`. PRs: #42 (`gamma_profile.py`, the branch
`claude/beautiful-archimedes-kcgsvx` with `main` merged), #43 (the
`nside_merge` key). Nothing was deleted.

**Disk** (2026-11-23 ~12:40; `df -h /gscratch/astro`: 39T, 38T used,
1.7T free, 96 %; `hyakstorage`: the group 38 094 / 39 936 GB (95 %),
16.7 / 39 million files, this user 5 650 GB). `du -sh` of the candidates
of the assessment (`radhydro/disk/du_candidates-43483619.out`):

| item | what | size |
|---|---|---|
| 1 | `reion512late_otvet_{ga01,split,screen,conenb}_z570` (four, not five) | 46 GB each, 184 GB; `paper_view` reads 3.6 GB of each, so about 170 GB could go |
| 2 | `reion512_rays*` (8 runs) | 32 GB; their checkpoints are already gone |
| 3 | `otvcl256*`, `otvcl256B*`, `abs256_*` | 1.1 GB (`otvcl256` 0.7 GB, the rest 15–19 MB each) |
| 4 | `reion512late_otvet_cone`, `reion512late_otvet` (`reion512late_amr` is already gone) | 102 GB each; `reion512late_otvet` holds a 66 GB checkpoint |
| 5 | `rtconv_N128*` (8) / `rtconv_N256*` (10) | 59 GB (checkpoints 41 GB) / 341 GB (checkpoints 219 GB; `_f8` 29 GB; the 128³ f = 15 run `rtconv_N128_rays` 8 GB) |
| 6 | October development runs | 296 GB: `reion128*` 76, `fesc256_b*` 75, `rt512cal256_f*` 40, `hmf*` 59 (`hmf512_40mpc_r2` 36), `rr_onspot_test` 9.9, `hydro256` 8.3, `pm_*` 12, `m1_clumps` 2.6, `recomb_*` 3.7, `rtm128_test*` 7.2, `iotest_20261028` 0.5, `reion256` 0.7; `multicell128*`, `reion512_40mpc_f0.23`, `hydro_conv` do not exist |
| 7 | `reion1024_otvet_cone` / `fesc512_b2.5*` (4) | 404 GB / 176 GB |
| 7 | `/gscratch/scrubbed/mcquinn/{reion512late,rtconv}` (not on the group quota) | 131 GB / 81 GB |

- **Keep `hmf512_40mpc_r2/ics`** whatever happens to item 6: they are the
  ICs of the whole late-end suite (`reion512late*/ics` links there).
- The candidates on `/gscratch/astro` add up to about 1.7 TB.
- New runs of this follow-up: about 0.2 TB at 128³/256³ and about 0.25 TB
  for the two 512³ runs. The refined rays run (`reion512late_amr_f13`,
  `restart_keep = 2`) needs about 0.4 TB of headroom while it writes a
  checkpoint. 1.7 TB free covers all of it.

**Why `rtconv_N512_{rays,rays_m1,rays_otvet}` stopped** (from `run.log`,
`DONE`, `slurm-*.out` and `sacct`): normally. Each last job exited 0
(43431083 rays 16:49 h, 43431084 M1 8:56 h, 43448025 OTVET 8:58 h, all
COMPLETED, 4-day limits), printed the end-of-run summary and wrote `DONE`.
The runs end after the step that passes the last `zdata1` output, z = 5:
the last steps are at z = 4.974 (rays), 4.996 (M1) and 4.969 (OTVET).
**`land_outputs` is not set** in their params.txt (the assessment said
`land_outputs = 1`). The scrubbed-disk failure of 2026-11-20 hit only the
first attempts: the rays' job 43427968 died writing `checkpoint_0030` on
`/gscratch/scrubbed` ("error writing ...checkpoint_0030.bin.tmp"); the
rerun resumed from `checkpoint_0020` on `/gscratch/astro`; M1's first job
43427969 failed after 2.5 min with a write error, and the second started
from scratch. OTVET had one job. x_V at z = 5 (reion.txt) is 0.826,
0.863, 0.823; the 0.84 / 0.87 / 0.84 of the documents were x_M (0.841,
0.875, 0.854; corrected in `docs/rt_moments.md` §8.2). **The last
checkpoints are there:** `checkpoint_0073.bin` (rays, 123 GB),
`checkpoint_0074.bin` (M1, 47 GB) and `checkpoint_0072.bin` (OTVET,
47 GB) in each `run/restart`. A continuation below z = 5 can start from
them with later `zdata1` outputs added. Not launched.

**A (analyses of the late-end suite), in brief** (details in
`docs/rt_moments.md` §8.7–8.10):
- **There is no source list.** The snapshots have no `Luv.bin`, the
  checkpoints are gone, and run.log's `Nsource` counts halos, not cells.
  A1, A2 and A4 use stand-ins: single-cell Γ spikes, and density maxima.
- **A1:** the closures' excess at k ≈ 5 h/Mpc is mostly the proximity
  zones, not the source cells.
  - Removing the single-cell spikes lowers OTVET/screen/cone by 0.2–0.45
    in the ratio.
  - Capping Γ at 3⟨Γ⟩_V brings OTVET to 0.9 and the cone to 1.05–1.44
    before overlap.
  - After overlap OTVET's excess is box-scale.
  - The ranking at k ≤ 2 h/Mpc survives the masks and, after overlap,
    the cap; before overlap the cap lifts M1 to the top.
- **A2:** the thin-tensor closures have 1.15–1.9 times the rays' Γ 1–3
  cells from dense peaks, falling as r^−1 to r^−1.3.
  - M1 has 0.75–0.97 of the rays' Γ there.
  - Every moment method has 1.5–2.4× the rays' Γ in the peak cell.
- **A3:** M1 recombines 14–19 % less than the rays in gas above 100× the
  mean, and leaves it twice as neutral; OTVET is 2–13 % less, the cone
  3–6 %.
  - From 78 to 39 kpc/h the dense sink grows 3.5–4.4× for every method.
  - The moments' dense-sink deficit shrinks with resolution (M1 17–23 %
    → 10–13 %).
- **A4:** during reionization T_ΓL falls 2–3× faster than arctan(kλ)/(kλ)
  for every method.
  - After overlap the rays follow the 1/(kλ) form, OTVET follows it at
    twice the amplitude, and M1 falls below it and decorrelates from the
    sources.

**B (small runs)**, submitted 2026-11-23 on `ckpt-g2` (the group's
`cpu-g2` was full):
- **Binaries:** `assess-followup/build/radhydro` (`main` 833c16f, with
  #37 and #40; fast suite 171/171 on klone). The `nside_merge` runs use
  `nside-merge-key/build/radhydro` (PR #43; 172/172).
- **Jobs 43483899–906:** `rtconv_N{128,256}_rays_{cone,screen,otvet_inj0,m1_o2_inj0}`.
  - The 256³ `m1_o2_inj0` costs about a day of a node (the 256³
    `moment_order = 2` run took 28 h).
- **Jobs 43483925–26:** `rtconv_N256_rays_f{15,64}_m4`.
- **Jobs 43484433–34:** `rtconv_N512_rays_{cone,screen}`, each after its
  256³ run succeeds (`afterok`).
- **State 2026-11-25:** all done except `rtconv_N256_rays_f15_m4`, which
  overflowed its ray pool during step 48 of 49 (it would need
  `nray_max_factor` ≈ 20; not rerun). The 512³ cone and screen stop at
  z ≈ 4.99 before overlap, like the rest of the 512³ series.
- **Results** (`docs/rt_moments.md` §8.11, against the f = 120 rays of
  the same N; at 512³ the f = 15 rays):
  - B1: the cone without the blend has 1.1–1.4× the rays' P_Γ at
    k = 1–2 h/Mpc and 1.7–2.3× at k = 4–8 at 256³, at every epoch; the
    screen 1.2–2.3× and 2.3–3.2×. After overlap OTVET is 7–10×. Both fall
    from 128³ to 256³. At 512³ (before overlap) the cone falls further at
    k = 4–8 (1.1–2.1×) and stays 1.1–1.3× at k = 1–2; the screen does not
    fall near x ≈ 0.8 (1.7–3.3×).
  - B2: order 2 with inject 0 removes M1's small-scale excess and gives
    the closest amplitudes of the M1 runs before overlap (k = 1–4:
    0.73–0.93 at 128³, 0.72–1.06 at 256³), but the lowest r(k) of any run
    (k = 2: 0.51–0.65 at 128³, 0.66–0.71 at 256³) and M1's after-overlap
    deficit (0.23–0.52 at k = 1–4, 256³).
  - B3: OTVET with inject 0 brings k = 1–8 to 0.78–1.00 of the rays at
    x_V ≈ 0.57–0.79 (256³): the small-scale excess before overlap is the
    injection, not the closure. After overlap it changes little (the
    closure's box-scale excess).
  - B4 (f = 64 only): `nside_merge = 4` keeps 1.5× more rays, matches the
    reference to 1–3 % before overlap (f = 64 without it 0.4–1.5 %) and
    after overlap has 0.61–0.91 of its P_Γ at k = 0.3–1 h/Mpc. No gain.

## Done 2026-11-21: second-order moment transport, `moment_order = 2` (branch `moment-order2`)

The user asked for a second-order transport scheme after §7 showed that the
first-order GLF diffusion sets M1's small-scale Γ power. `docs/rt_moments.md` §9.

- New key `moment_order` (default 1, unchanged bit for bit): 2 = MC-limited
  linear reconstruction, GLF flux of the realizable face states, Heun step;
  needs `moment_nsub >= 6`; uniform grid only (`rt_backend = amrex` refuses).
- Tests: unit tests in `moments` (pulse, second-order convergence of a smooth
  wave, threads), `restart_smoke_{m1,otvet}_order2`. Fast suite on klone:
  all pass but the nine `platform_ref` ray references (`docs/cluster.md` §3).
- Uniform-opacity transfer test: with `moment_inject = 1` order 2 lowers
  M1's T by 1.1–1.9 at kΔx = 0.1–0.8 but the injection's white floor
  remains (still 2–15× the continuum M1 at kΔx = 0.3–0.6). With
  `moment_inject = 0` the excess is gone and T falls to 0.3–0.9 of the
  continuum at kΔx ≤ 0.5 (limiter on a white-noise source field). OTVET changes little.
- Cost: the transport is 10–17× slower (6 subcycles × 2 stages × 6 closure
  evaluations per cell).
- **Not done:** a production run with it; AMReX levels; HLL; a cheaper
  reconstruction of the pressure tensor.

## Done 2026-11-20: M1 and OTVET checked against Gnedin 2025 (branch `claude/dreamy-ride-nchi0z`)

The user asked whether our Γ-fluctuation trends contradict arXiv:2504.10571
(ALTAIR M1 and OTVET both follow arctan(kλ)/(kλ)). `docs/rt_moments.md` §7:

- New `tools/analysis/moment_transfer.{cpp,py}`: the solver's own transport
  kernels in a uniform-λ medium, T(k) against the exact form and the
  linearised closures (Wu, McQuinn & Eisenstein 2021 eqs. 5.14–5.15) with
  the GLF numerical diffusion. Not a ctest (built by hand, line in the
  file's header).
- No bug found. Both closures follow their linear theory; at λ = L/8 M1
  follows arctan(kλ)/(kλ) to 11 % with 0.06 sources per λ³ (its exact case),
  and to 25 % with every cell a source only through the GLF diffusion
  (continuum M1: 0.2 of exact at kλ = 10);
  at λ = 2.5 L M1 has 0.06× and OTVET 11–26× the exact power, the 512³
  numbers after overlap. During reionization the 512³ M1 and OTVET agree in
  T to 0.73–1.15.
- Found: M1's small-scale Γ power at long λ is set by the first-order GLF
  diffusion (plateau T ≈ 1.5 Δx/λ), so it depends on resolution and scheme.
- Resolution test of the uniform-opacity transport (32³–128³, λ = L): M1
  crosses above the exact T at kΔx ≈ 1.3 at every resolution and not at
  all with `moment_inject = 0`; at fixed kλ its T falls toward the linear
  solution. M1's Γ power above k ≈ 1 h/Mpc after overlap is numerical.
- **Convergence runs done 2026-11-23** (`tools/hyak/rt_convergence.sh`,
  branch `rt-convergence-runs`; `docs/rt_moments.md` §8.1–8.5): rays, M1,
  M1 with `moment_inject = 0` and OTVET at N = 128, 256, 512 with fixed
  dark matter in 20 Mpc/h; the rays at `nray_max_factor` = 8–120 at 256³;
  `moment_order = 2` (PR #40) at 128³ and 256³.
  - Ray budget: the suite's 15 is converged in P_Γ during reionization
    (within 5 % of f = 120 at k ≤ 2 h/Mpc); after overlap 20 % high at the
    box scale. At 128³ 15 fails after overlap (forced merges).
  - M1's small-scale excess over the rays falls with N (3.05, 1.36, 1.05
    at k = 16 h/Mpc at x_V ≈ 0.58) and after overlap the crossing is at
    kΔx = 1.1–1.3, as §7 predicts. OTVET's excess falls with N at every k.
  - `moment_inject = 0`: P_Γ below the rays at every k ≥ 1 h/Mpc, rising
    toward them with N; reionizes earlier (x_V = 0.95 against 0.87 at
    z = 5, 512³).
  - `moment_order = 2` does not reduce M1's excess in the runs and lowers
    its correlation with the rays; cause unknown.
  - The uniform test with the rays (`tools/analysis/ray_transfer.cpp`,
    `tools/hyak/ray_transfer.sh`): the part correlated with the sources is
    the exact solution to 5–13 %; the rest is white noise of rms
    0.95 n_ray^−½ per cell.
  - Cost: rays / M1 wall time 4.1, 2.5, 1.9 at 128³, 256³, 512³.
  - The exact linear solution of the discrete first-order scheme
    (`tools/analysis/moment_transfer_exact.py`, §7.1): the code matches it
    to 3 % in every bin at 32³–256³.
  - OTVET with `moment_order = 2` at 256³ ended 2026-11-24 and is in the
    §8.2 tables: second order does not reduce OTVET's excess over the rays
    either (§8.3).
- Paper (`astromcquinn/RT_closure`, `main`): the Gnedin 2025 comparison,
  M1's numerical high-k power and the convergence caveat are in.
- Open: a T_ΓL(k) figure of the 512³ runs against their own source field
  (needs the cubes on klone); an HLL or second-order flux to see the
  continuum M1.

## Done 2026-11-15: the refined late-end pair's blowups and the safeguards (branch `moment-amr-physctx`)

The refined (two-level) rays and M1 runs matched to the late-end 512³ suite
(`reion512late_amr`, `reion512late_amr_m1`; for the Γ–emissivity test of
Wu, McQuinn & Eisenstein 2021) needed three fixes:

- **Moment levels' `PhysCtx`** (8234c91): `MomentLevel::physics` never set
  `cool_suppress` or `sn_heating`, so the moment RT on `rt_backend = amrex`
  always used 200 ρ̄ and SN heating on. Earlier moment runs on the AMReX
  backend that asked for other values did not get them.
- **`add_stars`** (b6bb7d7): a rank with sink events but no PM box hands
  them to the lowest rank with one (ids unchanged otherwise).
- **Near-vacuum blowups** (docs/stage_f.md §2, "Near-vacuum blowups"): a
  cell drained below the density floor kept its momenta and energies,
  heated without bound (e/ρ ~ 10¹⁶) and crashed M1 at z = 5.0 and the rays
  run at z = 6.07. New, all off by default: `sf_max_fraction`,
  `floor_rho_reset`, `T_max` on the AMReX hydro (refused below z = 4
  unless `T_max_low_z = 1`: it would remove the WHIM). Always on: a
  runaway substep count stops the run. Diagnostic: `RADRAY_HYDRO_SCAN`.
  The pair runs with `sf_max_fraction = 0.9`, `floor_rho_reset = 1`,
  `T_max = 1e6` (user, 2026-11-15); M1 restarted from step 130, the rays
  rerun from the start (`reion512late_amr_r2`).

Open: M1 has ~100 hot (10⁷–10⁹ K) cells at overdensity ~0.003 that the
rays run lacks; not yet explained.

## Done 2026-11-10: the moment-RT comparison with rotated rays, `moment_inject = 1` the default (branch `claude/trusting-feynman-2w7i8q`)

* **`moment_inject = 1` is the default** (user decision, `docs/PLAN.md`):
  the moment RT injects a substep's source and recombination photons
  after the transport (`docs/rt_moments.md` §5a). Production already used
  it.
  - The tests that set 1 explicitly now test 0: `restart_smoke_m1_inject0`,
    and the AMReX cases `m1inj0` and `m1recombinj0` (not run here, the
    container has no AMReX).
  - `make_production.py` writes the key explicitly.
  - Checkpoints do not store it, so a run started with the old default
    needs `moment_inject = 0` in its `params.txt` before a restart.
  - The rays and every legacy comparison are unaffected.

* **Why:** `tools/analysis/rt_methods.py` (the I-front, shadow, two-source
  and 16-source comparisons of `docs/rt_moments.md` §4) ran the rays with
  the default fixed HEALPix frame, `ray_rotate = 0`, while every production
  run since 2026-10-10 uses `ray_rotate = 3`. The shadow map's neutral holes
  were B16.
* **Script:** the rays now use `ray_rotate = 3`. The fixed frame is a
  fourth column, "rays, fixed frame". New diagnostics: the front's spread
  over directions, the neutral holes inside the shadow problem's front, and
  the photons in flight and the ionised volume outside the light cone in
  the I-front problem.
* **Results:**
  - With the rotation the holes are gone (33 neutral cells inside the front
    → 0), and the I-front's spread over directions halves (±0.32 → ±0.17
    cells).
  - The shadow behind the clump and the global x_HII of the box do not
    change. The rotation alone moves 6 % of the box's cells by more than
    0.1, which is the rays' sampling floor against the moments' 20–23 %.
* **Stale numbers:** the stored §4 numbers predated B17 and P11 joining
  `legacy_physics = 0`. With both off the script reproduces the old table
  exactly. In the box at step 60, M1 and OTVET are above the rays in x_HII
  by:
  - 8 % and 5 % in the old table;
  - 16 % and 11 % with B17 and P11 on, inject 0;
  - 6 % and 3 % with B17 and P11 on, inject 1.
* **Why the moment fronts run ahead early** (user question): fewer
  photons are in flight than with the rays, so more are absorbed. There
  are two causes.
  - **The injection order:** with inject 0, the I-front error at ĉt = 2
    cells is +61 %, and 0.42 of the rays' photons are in flight. With
    inject 1 it is +36 %, with 0.65 in flight.
  - **The GLF scheme's numerical diffusion:** at ĉt = 2 a tenth of the
    ionised volume (inject 1; a sixth with 0) lies outside the light cone,
    since the 4 subcycles of a substep reach 4 cells. Later the front is
    about 1.5× thicker than the rays'.
* **Literature for a shadow test (user question):** listed from memory in
  `docs/rt_moments.md` §5. Our test has no published counterpart. Iliev
  et al. 2006 Test 3 would need plane-parallel sources in the moment RT,
  which it does not have.
* **`docs/REVIEW_GUIDE.md` §6 fixed:** the stale parameter lists and
  comments of 2026-11-09, the unused `Npart`, the `photon_conserve` error
  text, `rms_dex` without the penalty and the three Release-build warnings.
  Open: the from-memory coefficients (need the papers). Fast suite 176/176
  with FFTW installed (3 skipped for optional tools).
* **Not changed:** the ctest RT tests (`ifront_rsla*` and the stored
  references) keep `ray_rotate = 0`, since they check the original bit for
  bit. The 256³ klone ray runs of §6 (2026-10-09) used the fixed frame and
  are only annotated.

## Done 2026-11-09: repository cleanup and a review guide (branch `claude/kind-cerf-9y6xp2`)

* **Why:** a read-through of the repository before the RT-closure paper.
  Nothing in the arithmetic changed: every edited source compiles to the
  same token stream with the comments stripped
  (`gcc -fpreprocessed -dD -E`), the fast suite passes as before, and the
  outputs of `rt_driver` and `radhydro` runs with every RT method are
  byte-identical to the binaries built from `main` (compare.py `--rtol 0
  --atol-frac 0`).
* **Reading guides** at the top of `src/rt_tools.cpp` (the RT substep loop
  and the chain snapshots), `src/ray_tracing.cpp` (the ray, the splitting
  and merging rules), `include/radray/kernels/ray_kernels.hpp` (the
  contents), `src/rt_moments.cpp` and `src/otvet_closure.cpp` (function
  maps, the photon budget), and the units of the photoionisation rate in
  `kernels/rt_cell.hpp`. File-header and function comments added to the
  under-documented sources (`src/rt_backend.cpp`, `hydro_backend.cpp`,
  `pm_backend.cpp`, `amrex_state.cpp`, `amrex/gas_state.cpp`, `io.cpp`,
  `rt_tensor_diag.cpp`, `ray_dump.cpp`, `abundance_matching.cpp`,
  `mass_function.cpp`, `thermal_history.cpp`, `xray_background.cpp`,
  `halos.cpp`, `halo_sources.cpp`, `plane_parallel.cpp`,
  `hydro_unsplit.cpp`, `fft.cpp`).
* **`docs/REVIEW_GUIDE.md`:** the layers of the code, the reading order of
  the documents, where each RT method lives (code, documents, tests), a
  method-by-method checklist of what the paper must state and where to
  verify it, the recipes that prove a change kept the results, and the
  branch hygiene.
* **Fixes:** `tests/CMakeLists.txt` referenced the `radhydro` target
  outside the `RADRAY_HAVE_PM` guards (`music_zoom`, `cool_suppress_*`,
  `cosmology_*`), so CMake failed to configure on a machine without
  FFTW3f; guarded. `build.cmake.log` and `build.make.log` (klone build
  logs committed by accident in `8eb059f`) untracked and ignored.
  `tools/analysis/thermal_history.py` imported matplotlib at module
  level, which made three fast-suite tests (`thermal_init_recfast`,
  `preheat_floor`, `unsplit_dual_e_self`) fail wherever matplotlib is
  missing although they draw nothing; the import is now inside the
  plotting code.
* **README:** the status paragraph (2026-10-09) brought up to date; the
  layout lists the moment RT, the closures and the backends.
* **Branches and PRs** (state on 2026-11-09): PR #32 (`otvet-background`)
  merged into `main` on 2026-11-09; PRs #31 (`moment-amr`), #26
  (`claude/plane-packet-rescale`) and #18 (`claude/wizardly-allen-b2oci5`,
  the C1 ladder) merged into `main` on 2026-11-09 as well;
  `claude/beautiful-archimedes-kcgsvx` (gamma_profile.py, 2 commits) has
  no PR. 23 remote branches are already merged into `main` and can be
  deleted (`git branch -r --merged origin/main`).

## Done 2026-11-08: OTVET with the isotropic background of Gnedin & Abel 2001 (branch `otvet-background`)

* **Design** (`docs/otvet_background.md` §1–7, from the papers' LaTeX):
  - In absolute variables, G&A's eq. 17 is a conservative two-field
    scheme.
  - CROC's background vanishes when the box's own absorption sets its
    mean free path.
  - The user chose `ga01`, with Λ from the box's volume-mean opacity, per
    frequency group, and case B recombination as the default.
* **Implementation:** `otvet_background = ga01` (§8).
  - A second, isotropic field per group. Each substep it receives
    min(N_L, Λ_g s̄_g) of each cell's photons.
  - Λ_g = exp(−0.611 N_rt ⟨τ_cell,g⟩).
  - Checkpoint version 10.
  - Serial moment solver only.
* **Checks:**
  - With the key off, byte-identical to `main` (rt_driver
    lognormal_16src with rays, otvet and m1; radhydro smoke with rays and
    otvet).
  - Λ = 0 is byte-identical to thin OTVET.
  - New `test_moments` cases; ctest `thread_rt_otvet_ga01_lognormal_16src`
    and `restart_smoke_otvet_ga01`.
  - Fast suite 171/180. The 9 failures are the `platform_ref` tests,
    which fail the same way on `main` on klone.
* **Validation at 256³** (§9; runs `$RUNS/otvcl256B*`,
  `otvcl256_otvet_{ga01,now}`; analysis `$RUNS/otvbg_post256v2`,
  `$RUNS/otvbg_apriori`; 7 one-node runs plus analysis, ≈ 8 node-hours):
  - A case-B set (rays, thin, split, cone, ga01) from one binary is the
    clean comparison. The October case-A suite predates P11 under
    `legacy_physics = 0` (aa30151), which moves thin OTVET's history by
    Δz = 0.03–0.05.
  - Λ ≈ 0 until x_V ≈ 0.99: ga01 is thin OTVET bit for bit through z =
    6.8. After overlap Λ_g = 0.8–0.99 (case B).
  - P_Γ ratio to the rays at k = 2.2 h/Mpc, z = 5.64 / 5.49 / 4.90: thin
    4.9 / 6.9 / 15.7, ga01 4.0 / 3.1 / 1.4, split 1.3 / 1.3 / 1.1, cone
    1.3 / 1.2 / 1.2. Only the new photons move to the background and its
    photons are absorbed at the volume-mean opacity, so it builds up over
    a photon lifetime (80 % of the photons by z = 5.0).
  - A priori: with G&A's Λ the proxy is too isotropic after z = 5.7; with
    the photon-budget Λ (k̄) it equals the split.
  - Cost 1.25× thin OTVET (61 against 48 min), +1.7 GB at 256³.
  - Conclusion: ga01 is "OTVET as G&A use it" for the paper; the cone
    stays the closure to carry.
* **Not done** (each departs from G&A): Λ from the photon budget in the
  run, moving part of L's stock, recombination photons into B (CROC),
  512³.

## Done 2026-11-06: τ_eff over 50 Mpc/h and 21cmFAST against the RT methods (branch `taueff-21cmfast`)

* **The question** (the RT-closure paper's Figures 7 and 8): the τ_eff
  distribution of every run of the 512³ suite, and the 21cmFAST
  excursion set on the suite's own density against the rays and the
  moment methods. Report `docs/taueff_21cmfast.md`; outputs
  `$RUNS/rt_closure_paper/`; job `tools/hyak/taueff_21cmfast.slurm`
  (phases taueff, slabs, es, standalone, figures; all of it ≈ 1
  node-hour, run on a 32-core allocation).
* **Tools:** `igm_stats.py --taueff L` (per-skewer fluxes, box-length and
  L Mpc/h joined segments, raw and A-rescaled, per-skewer ⟨ρ⟩ and ⟨Γ⟩_ion,
  a uniform-Γ counterfactual; `--lya-only`; default output unchanged),
  `taueff_plot.py` (Figure 7), `taueff_slabs.py` (real-space τ_eff from
  the movie slabs every Δz = 0.025, with its calibration),
  `excursion_set.py` (21cmFAST 4.3.1 on an external density, a numpy
  mirror, B2, Figure 8); ctest `igm_stats_selftest`,
  `excursion_set_selftest` (label `analysis`, skipped without scipy).
* **Figure 7:** the widths of the rescaled τ_eff distributions differ
  between methods by up to 15–20 % at the snapshots (35 % for M1 at the
  end of reionization in the slabs); the cone within 5 % of the rays. The order
  is the reverse of the prompt's expectation: after overlap thin OTVET is
  the narrowest (0.55 against 0.62 at z = 5) and M1 slightly broad; before
  overlap M1 is the broadest (+11–22 %). With a uniform Γ all methods have
  the same width: on the box's scales Γ correlates with density (0.6–0.7)
  and τ ∝ ρ²/Γ, so OTVET's excess Γ fluctuations cancel density scatter
  and M1's missing ones do not. The slabs add that the end of
  reionization (z ≈ 5.45–5.6) is where the methods differ most (M1 +35 %).
  Real space vs redshift space: widths 4–7 % narrower at z ≥ 5.7, equal
  after.
* **Figure 8 (B1):** 21cmFAST's criterion (CONST-ION-EFF, top hat, M_min =
  1.28×10⁸ M☉, ζ = 13.4–14.6 with R_max = 15 Mpc, 10.1–16.7 with
  R_max = λ_mfp) on the rays' gas density at the rays' x_V: 17–19 % of
  the cells differ from the rays by > 0.5 at x_V = 0.5–0.8 (M1 7–8 %,
  OTVET 3 %, cone 2 %); r(k) 0.85–0.93 at k = 0.2 h/Mpc but 0.05–0.5 at
  1 h/Mpc. B2 (own ICs, 512³): ζ within 7 % of B1's, the same small-scale
  power deficit.
* **Raw τ_eff against z and λ_mfp** (`taueff_z.py`, report A.6): the
  medians over 50 Mpc/h agree within 5 % at fixed z after z ≈ 5.6. At
  fixed λ_mfp (the user's preferred match) thin OTVET is 11–15 % more
  opaque at every λ, split/screen 10–16 % for λ ≤ 10 pMpc, the cone
  +2–6 %, M1 −2 to −5 % (the slabs' −10 % at z ≥ 6 is slab sampling:
  the full-box snapshots, now overplotted, give −2 %), A + RR within 2 %.
  The raw slab level is 13–22 % above the full box's (real against
  redshift space); the ratios between methods agree within 2–3 %.
* **Normalised to the mean flux** (`taueff_z.py --norm`, A.6): medians
  within 2 % in every method; the widths keep the ordering (thin OTVET
  16–19 % narrow after z ≈ 5.4, M1 31–34 % broad at z ≈ 5.5–5.6, the cone
  within 6 %). M1's bumps: after its earlier overlap Γ decorrelates from
  density (r = −0.10 at z = 5.47 against +0.6 for the others), so Γ
  fluctuations add to the τ scatter instead of cancelling it.
* **The τ_eff figures to use** (user, 2026-11-06): the full-box
  snapshots only, connected (`taueff_z.py --full` without `--slabs`;
  `figures/taueff_21cmfast_*_snap*.png`). Normalised: medians within 2 %;
  width M1 +24 % at z = 5.47 and +11–14 % at z ≥ 6, thin OTVET −12–14 %
  after overlap, cone within 7 %.
* **21cmFAST with our mass weighting** (B1m, `excursion_set.py run-mass`,
  report B.1): E-INTEGRAL, ALPHA_STAR = a(z) − 1 = 0.43–0.46 from the
  abundance matching, ALPHA_ESC = 0, POP2_ION tuned to x_V. It is now the
  21cmFAST column of Figure 8, which shows only R_max = 15 Mpc (no
  λ_mfp variant, no own-ICs B2: user, 2026-11-06). It agrees slightly
  less well than constant ζ: more power at large scales, r(k) lower by
  0.05–0.13 at k ≈ 0.5–1 h/Mpc. The source weighting is not what limits
  21cmFAST here.
* **Deferred (user, 2026-11-06):** the observed τ_eff distributions
  (Bosman+22) and the reference check are on hold; the comparison
  between methods is to be made at the same mean free path. Optional:
  the criterion at 21cmFAST's usual resolution (R_BUBBLE_MIN = 0.62 Mpc,
  ~1 Mpc cells).

## In progress 2026-11-06: the moment RT on the refined levels (Thread C stage 2, branch `moment-amr`)

* **Why:** the user's decision after `docs/absorbers_closures.md` (an AMR
  run with M1 or the OTVET cone where the absorbers are resolved); the
  moment RT on the AMReX backend ran on level 0 only. Design and status:
  `docs/moment_amr.md`.
* **Built:** `MomentHierarchy` in `src/amrex/moment_level.cpp` (the
  levels follow the gas state's grids; the base level on the hydro's
  boxes with fixed-point sums, since the refined levels refuse slabs; a
  level's units, covered mask and budgets in base units; the sources on
  the finest cells; the coarse-first subcycling with the fine ghosts
  interpolated in time between the parent's old and new moments; the
  refluxing of the GLF face fluxes in fixed point; average-down of
  moments, cells, gas and `gammaHI_avg`; the OTVET tensor on a slab
  shadow of level 0 prolonged onto the levels; the checkpoint's level
  directory). Tests: `amrex_moment_amr_{ranks,restart}_smoke{,_cone}`
  (byte-identical over 1/2/3 ranks and through a restart),
  `amrex_moment_amr_ifront` (the refined M1 front against the uniform
  runs at N and 2N). The transport conserves photons to 10⁻¹¹ per substep
  (`RADRAY_MOMENT_AMR_DEBUG`).
* **Found on the way:** the parent's covered cells counted the children's
  absorption again (3× with three levels); a refined level injected with
  the base cell's volume (8× too few photons, caught by the I-front
  test); without refluxing, and with the fine level run before its
  parent, photons were created at the coarse-fine faces (6 % of the
  injection over the I-front run).
* **Queued 2026-11-07 (user: match the rays' refined run and report ⟨Γ⟩
  and λ_mfp, each method refined against its uniform twin):**
  `fesc512_b2.5_amr_otvet_cone` (5 nodes, job 43012838) and
  `fesc512_b2.5_uniform_otvet_cone` (1 node, job 43012839), the rays'
  runs' parameters plus the cone keys (`tools/hyak/amr_moment_runs.sh`),
  the binary `$RUNS/moment_amr_bin/radhydro`; they start once the four C1
  1024³ runs release the group's cores (~11-10) and after the
  maintenance of 11-10/11. Then `igm_stats.py` on the four runs. M1 on
  the levels is built and tested too (not queued).

## Done 2026-11-06: the photon sink by density of the 512³ suite, why the closures do not change ⟨Γ_HI⟩ (branch `absorbers-wu21`)

* **The question** (for the paper's §5): Wu, McQuinn & Eisenstein 2021
  predict that the moment closures over-ionise self-shielding absorbers
  (recombinations 1.3–1.4× the exact for an r⁻² absorber, Γ 0.4× at fixed
  emissivity), yet the suite's rays and moment methods agree on the
  median Γ to 10 % and on Γ, λ_mfp, ⟨F⟩ at z = 5–6. Report
  `docs/absorbers_closures.md`; tool `tools/analysis/absorber_budget.py`
  (per cell: photoionisations Γ n_HI V, the photons removed under
  `photo_cell`'s rule x = min(e^{−(δ−50)/50}, 1), case-B recombinations
  with the code's α_B lookup; binned in δ and x_HI; the moment runs'
  `ray.log` photon budget; the periodic absorbers of x_HI > 0.5 and their
  grid-line HI columns), self-test `absorber_budget_selftest` (ctest
  label `analysis`), job `tools/hyak/absorber_budget.slurm` (2 min on a
  node for 6 runs × 4 snapshots); outputs `$RUNS/absorbers_wu21/`.
* **Phase 1 (existing snapshots at z = 5.98, 5.49, 5.25, 4.99):**
  - **H1, resolution: decisive.** No cell self-shields in any run (the
    median x_HI at δ = 100–1000 is 10⁻⁵–10⁻⁷); at z = 4.99 the rays have
    2 neutral cells and 16 with τ_912 > 1 in 1.3×10⁸, 70 % of the 912 Å
    opacity is in τ < 1 cells and λ_mfp = 1/(σ⟨n_HI⟩) = 31 pMpc. Before
    overlap the x_HI > 0.5 regions are the last neutral islands (three of
    10⁵ cells), not dense absorbers.
  - **H2, the dense-gas rule: a hidden difference.** Confirmed from
    `params.txt` (no key) and the binary (no `photon_consume_dense`
    string; built 2026-10-21, before P11). δ > 50 (0.01–0.03 % of the
    volume) removes 4–6 % of the photons but hosts 21–30 % of the
    recombinations and 12–15 % of the rays' photoionisations, 30 % of
    M1's at z = 5.98 (M1 ionises the dense cells 2.5× more, Wu's
    mechanism, as free ionisations). With P11 on, the effective
    emissivities would differ by 5–11 % between M1 and the rays at
    z ≈ 6 and ≤ 1 % after overlap. The median x_HI(δ) falls above
    `rho_source` in every method.
  - **H3, the sink is elsewhere: yes.** Half of the recombinations are
    at δ < 10 and 65–75 % of the removed photons; after overlap 22–28 %
    of a step's emission is absorbed in that step, 4–6 % redshifts away
    and 70 % goes into the in-flight reservoir (12 steps' emission at
    z = 5, n_γ ≈ ṅλ/ĉ with λ growing); the rays and every moment method
    agree on this budget to 0.01–0.03.
  - **Wu's ratio at this resolution:** M1 recombines 5–12 % more than
    the rays between δ = 30 and 1000 (Wu's sign, a quarter of their
    size), the OTVET family 3–9 % less (thin OTVET the least: its
    proximity excess over-ionises the dense cells); on 30–45 % of the
    sink, so 2–4 % of the total, invisible in Γ at the 10 % level.
* **Phase 2 (user's decision 2026-11-06: (c) and (a), not (b); an AMR run
  with M1/OTVET later if the absorbers can be resolved), done the same
  day (§5–7 of the report; commits on `absorbers-wu21`, PR #29):**
  - **(c) one r⁻² absorber** (`tools/analysis/absorber_single.py`,
    `tools/hyak/absorber_single.slurm`; δ_c = 100, r_c = 20 pkpc, cut at
    δ = 10, in a 5 Mpc/h box at z = 6 with 64 lattice sources set for
    Γ = 5×10⁻¹³ at the absorber, `rt_driver`, ĉ = c, 60 Myr, 32/16/8 pkpc
    cells): every moment method's Γ diffuses into the absorber that the
    rays shadow; the recombinations inside are 2.0–2.3× the rays' for
    M1, 1.6–1.75× OTVET thin, 1.9–2.0× split and screen, and **1.8 →
    1.4× for the cone**, the only closure that converges toward the rays
    with resolution; Wu+21's mechanism reproduced, larger than their
    1.3–1.4×. Pitfalls recorded: the rays of symmetric sources focus on
    the centre cell without `ray_rotate` (B16); the periodic background
    keeps rising while the images within a mean free path arrive, so the
    calibration is read at the measurement step; the ray pool scales
    with the box.
  - **(a) 256³ in 20 Mpc/h, P11 on and off** (`tools/hyak/absorber_p11_runs.sh`,
    `$RUNS/abs256_{rays,m1,cone}_p11{1,0}`, 64 threads each under the
    account's CPU limit, the rays 4.9 h, the moments 1.8 h; analyses in
    `$RUNS/absorbers_wu21/p11_256/`): P11 lowers the median Γ by 18–24 %
    at z ≥ 5.49 and 10–13 % after overlap, λ_mfp by 10–27 %, ⟨F⟩ by
    6–25 %, ends reionization 0.05–0.10 later and τ_es 0.0003 lower, the
    same for every method (f_esc needs recalibrating: f6 ≈ 0.13 for the
    suite's Γ). **The M1-to-rays difference in the median Γ changes by
    2–3 points with P11** (0.97 → 0.94 at z = 5.49), the cone's not at
    all: the hidden difference of H2 is a few per cent, not the 5–11 %
    the per-cell photoionisation count had suggested (the dense cells
    cycle within a hydro step; the code's own budget is the number to
    use; §3.2/3.5 corrected). The closure does not matter at 78 kpc/h
    with P11 either: the box has no self-shielding cell.
  - The `absorber_single_selftest` joins the `analysis` label.
* **Phase 2 as proposed on 2026-11-06 (before the decision):** (c)-cheap first,
  one r⁻² absorber in `rt_driver` with every method (an hour, no code;
  Wu's uniform background needs the moment RT in the plane-parallel
  mode, which refuses it today, about a day of code); then (a) 256³ in
  20 Mpc/h (the precheck configuration) with the rays, M1 and the cone,
  P11 on and off, ≈ 10 node-hours and 0.1–0.2 TB; (b) 512³ in 20 Mpc/h
  (39 kpc/h, the suite's particle mass kept so the sources are the
  same) with the three methods, ≈ 70–75 node-hours, 0.35–0.4 TB, a
  trend point only.

## Done 2026-11-05: the plane-parallel sweep's packets rescaled to the current RT substep (branch `claude/plane-packet-rescale`)

The user saw the domain boxes slide along +x +y in the C1 1024³ movies
(z ≈ 6.6). The cause: a sweep packet holds the photons of one RT substep
at launch and moves k cells per substep however long it is, while the
cell rates divide by the current dt_rt, so every change of dt_rt sent a
Γ wave across all the domains at once. The worst case is the 0.1c → 0.0025c
switch at z = 7, after which Γ_HI,V was 16× low. Hot-cell-shortened steps
gave ±11–15 % ripples, and the landing steps gave ~10× spikes.
`plane_packet_rescale = 1` (default 0; sweep, serial and AMReX) rescales
the packets in flight by dt_new/dt_old (`docs/plane_parallel.md` "Packet
rescaling"). Tests `plane_rescale` and `amrex_plane_rescale` pass; in the
16³ test the default's Γ dip at the switch (5.98 → 2.06 × 10⁻¹²) becomes
0.23 %. `make_production.py --plane-parallel` writes the flag. The four
running C1 1024³ runs keep the old behaviour (user decision 2026-11-05):
they will be rerun with the flag after the Nov 10–11 maintenance. The
512³ halo-source runs have the same property in their rays, but only
≲ 5 % changes of dt_rt per step (interpolated ĉ), so the bias is a few
per cent and makes no pattern.

## Found 2026-11-05: a stale configuration table in `docs/rt_suite_512.md`

- §1 of `docs/rt_suite_512.md` still lists f_esc(z) = 0.135 ((1+z)/7)^2.5
  and the step ĉ schedule. The final (continuous-schedule) set used
  **f6 = 0.11** and **`c_reduced_schedule_interp = 1`** with the
  `radhydro_interp` binary (this file, "the uniform 512³ suite": "all with
  `c_reduced_schedule_interp = 1`, f6 = 0.11"). To fix from the runs'
  `params.txt` on klone.

## Done 2026-10-31: the RT levels survive a rechopping regrid (branch `claude/elegant-volta-wekhho`)

The open item of `stage-g-subcycle` below (`docs/stage_g.md` §6.9 item 3;
`docs/stage_f.md` §3, "Regrids that only rechop a level").

- **Cause:** a regrid that changes a refined level's boxes or mapping
  rebuilt the RT level from scratch: TF = 0 (the fgam of the last
  substep, which `exchange_deposits`' `conserve` weight reads on the
  parent) and its rays sent to the parent and back (dr recomputed, split
  on entry again). AmrMesh chops the refined grids by the rank count, so
  whether a level was rebuilt depended on it: the smoke problem's
  checkpoint 14 restarted on 3 ranks rebuilt level 1 at its first regrid
  (the checkpoint's grids were chopped for 1 rank), on 1 rank it did not.
  Found with new per-phase checksums, `RADRAY_RT_LEVEL_DEBUG=N` (every
  level's cells, TF, deposits and rays after each phase of each substep
  from substep N; `RADRAY_RT_LEVEL_DUMP=N` writes substep N's TF and rays
  per rank): level 1's fgam and the dr of 27 rays (one ulp) differed at
  the first substep's start.
- **Fix** (`Hierarchy::sync`, `Level::inherit`): the rebuilt level takes
  over the old one's TF (valid cells; 0 in newly refined cells as
  before), its split thresholds and counters, and keeps the rays whose
  cells the new grids hold as they are; only the others go to the parent.
- **Checks** (4-core VM, OpenMPI 4.1.6, AMReX 26.10; the `subcyc_sets`
  configuration of the nightly tests, the smoke problem to step 15):
  - before the fix, checkpoint 14 of the 1-rank run restarted for one step
    on 3 ranks: 19 of 38 files differ from the uninterrupted run (on 1
    rank: none);
  - with the fix, checkpoints 13 and 14 restarted on 3 ranks: identical
    to the uninterrupted 1-rank run (66 and 38 files); uninterrupted 1, 2
    and 3 ranks byte-identical (347 files with the checkpoints);
  - uninterrupted 1 and 3 ranks were byte-identical to step 15 before the
    fix as well here (no regrid rechopped a level differently): what the
    fix removes is the rebuild that rechopped grids cause, which a restart
    on another rank count always triggers;
  - the fix changes nothing in these runs otherwise: the 1-rank run with
    `pm_level_subcycle` 1 and 0 byte-identical to the binary before it.
- **Tests:** the nightly `amrex_pm_subcycle_rt_ranks` runs to step 15 again;
  new nightly `amrex_pm_subcycle_rt_restart_ranks` (the 1-rank run's
  checkpoint 13 restarted on 3 ranks; `restart_check.py --restart-np`).
- **Suites:** `ctest -L amrex -LE nightly` (326 tests) and `ctest -R restart
  -LE "long|nightly"` (36) pass. One test, `amrex_moment_full_pair_split_r2t2_p2`
  (single-level OTVET, which does not reach this code), timed out at 1800 s
  under `-j4` on the 4-core VM, then passed alone in 7 s. That looks like an
  MPI stall under oversubscription; watch for it in CI.

## Done 2026-10-31: the refined levels' gravity on their own timescale (branch `stage-g-subcycle`)

User request (the decision of 2026-10-29, `docs/PLAN.md` "Stage G"):
sub-cycle the level solve and the kicks with the refined levels' hydro.
`docs/stage_g.md` §6 (design and results).

- **`pm_level_subcycle = 1`** (default 0; with `pm_level_solve = 1`,
  refinement and `pm_refine = 1`): every refined level does kick–drift–
  kick inside each of its hydro substeps (its gas, ghosts included, and its
  particles kicked by g(T) h/2, the hydro substep, its particles drifted,
  its density deposited and solved at T + h with the parent's potential
  interpolated in time as the boundary values, kicked by g(T + h) h/2), its
  particles reassigned at the end of the parent's substep (orphans up to 2
  cells outside their level until then). Level 0 keeps its one kick per
  base step (its second drift deferred to the step's end); for level 1's
  boundary values level 0 is solved (FFT) after each of its hydro substeps
  as well, and every level at each hydro call's start (nothing carried
  between calls: restarts need no new state). Momentum averaged down by
  the hydro, gravity not refluxed; the push-down untouched
  (`average_down_momenta` and `level0_is_current` after level 0's kick).
- **Results** (4-core VM): an orbit inside level 2, energy error 77×
  smaller (64× expected: 8 level-2 kicks per base step); a collapsing
  halo on two levels against the uniform fine run with level 2's step:
  profile within 0.8 % (8.8 % without), M200 exact (+7.5 %); T1: the inner
  region's displacement error halved (0.14 → 0.07 fine cells), the rest is
  the coarse base's inflow; momentum as before (2e-8 whole box, 2e-5 half
  box); 1/2/3 ranks byte-identical, bit-identical restarts; byte-identical
  to 0 without a refined level; the fast suite (488 tests, the stored
  references bitwise; no live Fortran comparisons here: no submodule)
  unchanged with the flag off.
- **Cost:** 16 solves and 4 FFTs per step with two levels (2 and 1
  before); the small tests run 3–5× slower per step (particle deposits,
  most of their particles on level 0); the klone 128³ profile is to be run
  by the user: `CONFIGS="level_solve level_subcycle" LOCAL=1 sbatch
  tools/hyak/pm_level_solve_profile.slurm`.
- **Decided (user, 2026-11-02, `docs/PLAN.md`):** level 0's 4 FFTs per
  base step accepted (its kick still once); no corrector solve after the
  children for now, revisited at Z1 with the new diagnostic
  `RADRAY_PM_CORRECTOR_CHECK=1` (the corrector computed, compared with the
  prediction and discarded; results byte-identical). Measured with it: the
  force next to the refined region changes by ≤ 9e-4 of max |F| in T1 and
  ≤ 1e-2 in the collapse test's linear era (`docs/stage_g.md` §6.7). Phase
  2 (each level's substep count from its own CFL limit) needs no change on
  the gravity side; it awaits the user's go.
- **Found on the way** (`docs/stage_g.md` §6.9 item 3): `restrict_and_spill`
  truncated each fine box's partial sum before adding, a rank dependence
  (the refined grids are chopped by the rank count) of 1e-13 in level 0's
  deposit; exact under the flag at first, and since 2026-11-02 exact for
  every `pm_level_solve` run (user decision, no flag; `docs/stage_g.md`
  §1 item 3). From the smoke problem's checkpoint 14
  (two levels, the RT on) the RT of step 15 differed between 1 and 3
  ranks from identical gas and particles, with the flag off too: an
  RT-across-levels rank dependence, not the gravity's (fixed, above).
- Tests: `ctest -L subcycle` (`amrex_pm_subcycle_orbit`, `_momentum`,
  `_ranks_smoke`, `_restart_smoke`, `_identity_smoke`; nightly `_rt_ranks`,
  `_rt_restart`, `_collapse`, `amrex_pm_zoom_t1_subcycle`).


## Done 2026-10-30: the C1 ladder from C26's ICs; the open PRs stacked (branch `claude/wizardly-allen-b2oci5`)

* **The PRs, stacked in merge order** (user request): each open PR edits
  the top of this file, so each was merged with the one before it and its
  conflicts resolved: #17 (`rank0-no-mirror`, unchanged) → #13
  (`plane-turnon-step`) → #14 (`photon-consume-legacy`) → #15
  (`music-linear-growth`) → #11 (`claude/modest-mendel-8k29sb`); #6
  (`compare-movie-res`) merges on its own. Merged in this order, each PR
  merges cleanly; until its predecessors are on `main` its diff shows
  theirs too. (All five merged by 2026-11-02; #18 merged with
  `main` on 2026-11-04.) Besides the documents:
  * #13 against the runtime cosmology of `main` (PR #8):
    `calc_da_from_dt` now takes the `Cosmology`; the turn-on cap passes
    `cfg.cosmo` (a compile error after the merge, no change of results).
  * #14 on top of PR #12: the plane-parallel problems no longer write the
    explicit `photon_consume_dense = 1` (`legacy_physics = 0` turns it on,
    P11); the documents say both.
  * #11 against #17: `read_checkpoint` returns its version (#11) and skips
    the grid blocks under `amrex_state = 1` (#17). The serial build
    compiles; the AMReX build (rt_level.cpp has both PRs' changes, merged
    without conflict) and the `amrex_state`/`level_solve` restart tests
    are to be run on klone before #11 merges.
  * Fast suite on the top of the stack (#15 with #17, #13, #14; cloud
    container, serial build, no `reference/fortran`): 166/166 pass (the
    live Fortran comparisons are not built without the submodule; CI runs
    them).
* **`tools/hyak/c1_ladder.sh`, C26's set-up by default (`ICS=music`):**
  MUSIC in uniform mode (`c2_uniform.conf` at level log2 N, `seed[10] =
  MUSIC_SEED` = 2026, so the rungs share their modes with each other and
  with the 128³ linear-growth box of #15) from z = 300 with CAMB's separate
  CDM and baryon transfer functions, the C26 cosmology (0.305, 0.048, 0.68,
  σ8 0.82, n_s 0.9667), converted by `music_convert.py`, and
  `thermal_init = recfast` with the table of that cosmology
  (`make_recfast_table.py --out`, `recfast_table`); the steps of
  `tools/hyak/linear_growth.slurm`. `THERMAL=floor` for the floor history;
  `ICS=zeldovich` gives the ladder of before (z = 100, original cosmology:
  `params.txt` and ICs byte-identical to the old script's at 64³).
  `make` runs MUSIC and CAMB (on a compute node, or `MAKE_SBATCH=1`
  submits it); `run` refuses a MUSIC rung without its ICs. recfast is
  refused with `amrex_state = 1`, so with recfast every rung, 512³
  included, runs the serial build on the whole node (no ray pool with the
  sweep transport, ~100 GB at 512³); `THERMAL=floor` or `BACKEND_512=amrex`
  gives the 512³ rung the backend.
* **Checked here:** a 64³ problem as the MUSIC branch writes it (the C26
  cosmology, z_init = 300, recfast with a table from CAMB 2.0.5; Zel'dovich
  ICs of the same cosmology standing in for MUSIC, which this container
  may not build) runs: mean-density gas at 465 K at z = 200, RECFAST's
  table 466 K (the floor history: 366 K). MUSIC itself and the conversion
  are those of #15's linear-growth runs on klone.
* **Decided (user, 2026-10-30):** no `dt_max_myr` in the production
  plane-parallel problems; the short turn-on step of #13 is the fix
  (`docs/PLAN.md`).
* **Found, left:** in the plane-parallel mode the stats before z_re print
  `xHII_M = T_M = -nan` and the `temp` field is 0: the RT grid is not
  filled before the RT turns on (the gas temperatures are in
  `Log/hydro.log`). Diagnostic only.
* **On klone (2026-10-30 evening):**
  * **PR #11 with #17** (`claude/modest-mendel-8k29sb` at `acdf4e2`) on
    the AMReX build: `-L "amrex_state|level_solve|amrex_plane"` 35/35, and
    the refined-level nightly tests `amrex_pm_level_solve_rt_ranks`,
    `amrex_pm_level_solve_rt_restart`, `amrex_state_full64_vs_serial`
    pass. No fixes needed (reported on #11).
  * **The C1 ladder from C26's ICs** (`docs/plane_parallel.md`, "The C1
    ladder from C26's ICs"; runs in
    `/gscratch/astro/mcquinn/radhydro/runs/c1_c26`). 64³: the RECFAST
    history to ≤ 0.6 % to z = 15, a 0.81-Myr turn-on step, the fronts
    across the domains in the first step at ~2 × 10⁴ K, E(k) like the
    Zel'dovich rung from z ≈ 6.2 on (the old rung lagged before that).
  * **Found: SN heating in source-free boxes.** The original's sub-grid
    SN heating (T > 10⁴ K, Δ > 50) acts without sources, and with
    `cool_suppress_overdensity = 0` it exploded the photoheated minihalo
    gas at 128³/256³. **Decided (user):** no SN heating in any run: new
    key `sn_heating` (default 1 = the original, byte-identical),
    `make_production.py` writes 0. The 128³–512³ rungs were cancelled
    (kept as `run_sn1`).
  * **Found: numerical hot cells** next to cooling clumps with the long
    post-turn-on CFL steps of the unsplit hydro. **Decided (user):** a
    coupling cap that scales with the cell, new key
    `plane_couple_courant` = 0.15 (every step from z_re ≤ 0.15 Δx/c_hot;
    default off; `make_production.py --plane-parallel` writes it).
    `plane_full` checks it.
  * **Relaunched** all four rungs with both (21:25). Done
    (2026-10-31): 64³ 10 min / 0.29 GB, 128³ 2 h 39 / 2.1 GB, 256³
    5 h 40 / 15.7 GB (to z = 4), 512³ 22 h 13 / 110 GB on 192 threads
    (stopped at z = 5). T_V, T_M converge to 1–1.5 % per doubling;
    ⟨v²⟩ at z = 6: 54, 66, 73, 78 (km/s)² (after the 2026-11-01 cosmology fix of `velocity_power.py`). **512³ shows a k^−5/3
    range**: slopes −1.5 … −1.95 at 0.25–1 h/kpc for z = 6.2–5; the
    dissipation cutoff is numerical (~10 cells per wavelength). 1024³
    extrapolates to ~350 h on one 192-core node and ~0.9 TB (fits one
    1.5-TB cpu-g2 node with the serial build). Data and figures:
    `docs/data/plane/c1_c26_*`, `docs/figures/plane_c1_c26_*`.
  * **Found: late hot cells** (a near-empty 10⁸ K cell beside a clump
    cooling without limit): 128³ from z ≈ 4.15, 256³ from z ≈ 4.9,
    512³ from z ≈ 5.1. **Decided (user):** the ladder ends at z = 5 for
    now, and sinks are tried alongside. New: `sf_overdensity > 0` on
    the serial unsplit hydro (mass loss, no particles; default 0
    byte-identical). At 128³ to z = 4, thresholds 3 000× and 1 000×
    remove the episode, take 2.0 % and 3.1 % of the gas, change T_V by
    ≤ 0.25 % and E(k) by ≤ 1.5–2.7 % at z = 5.
  * **Open:** 256³/512³ with the sink (ask first); whether the sink
    threshold should scale with N; the C26 Fig. 3 comparison
    (digitised points from the user); PREHEAT variants and 1024³ (ask
    first).
## Done 2026-10-30: `land_outputs = 1` ends the run on its last output (branch `land-outputs-end`, PR #19)

- **Symptom:** the nightly `plane_dm20` failed every night from its
  addition (PR #9) to 2026-10-30 with "the run ended at z = 6.770"; the
  same on klone, so not a platform or cosmology-merge effect.
- **Cause:** the test did not set `land_outputs`, so its last step
  crossed z = 7. With `land_outputs = 1` the step lands on the output, but
  the clock adds `da_sim` in two halves and its redshift ends a few ulp
  above it (7.0000000000000178). The exit test `redshift <= zdata1(Ndata1)`
  missed it, the run took one more step, and that step's data1 trigger
  read `adata1` one past its end and wrote an extra output (z = 6.755).
  Any `land_outputs = 1` run (every `make_production.py --plane-parallel`
  run) could do this, depending on how its last landing rounds; the
  linear-growth runs were not affected.
- **Fix** (`apps/radhydro.cpp`): with `land_outputs = 1` the run also ends
  once every `zdata1` output is written, and the data1 trigger checks
  `idata1 <= Ndata1`. `land_outputs = 0` (the default) is unchanged.
- **Test:** `plane_full_check.py --dm20` uses `land_outputs = 1`, requires
  |z - 7| < 1e-9 at the end and exactly the ten `zdata1` outputs. The
  nightly on `main` has passed every day since (2026-10-31 to 2026-11-03).

## Done 2026-10-29: linear growth from MUSIC ICs (branch `music-linear-growth`)

User request: "Have we tested linear growth for DM and gas with MUSIC ICs?"
(set up after PR #8). `docs/thermal_history.md` §6; `tools/hyak/linear_growth.slurm`,
`tools/analysis/linear_growth.py`; runs in `/gscratch/astro/mcquinn/radhydro/runs/linear_growth`.

- 0.25 Mpc/h, 128³, C26 cosmology, MUSIC + CAMB (separate CDM and baryon
  transfer functions) from z = 300, hydro + gravity, `thermal_init =
  recfast`, outputs at z = 100, 50, 30.
- With σ8/10 (linear everywhere): DM and gas growth within 1–3 % of CAMB
  at ≥ 16 cells per wavelength, the baryon catch-up included. **Open:** the
  gas grows 6–8 % (power) more than CAMB's at 8 cells per wavelength (k ≈
  400 h/Mpc), not the timestep. At ≤ 4 cells per wavelength the PM force
  and the hydro damp the growth.
- The full-amplitude box is nonlinear on every scale by z ≲ 50 (20–75 %
  above linear at z = 30).
- New key `recfast_table = FILE` (`make_recfast_table.py --out`) for the
  RECFAST history of a non-original cosmology; the run checks its cosmology.


## Done 2026-10-28: dense gas consumes photons with `legacy_physics = 0` (P11, branch `photon-consume-legacy`)

* **User decision (2026-10-28):** dense gas must consume photons by
  default in production. `photon_consume_dense` now follows
  `legacy_physics` like `photon_conserve` (B17): −1 (default) =
  `!legacy_physics`, an explicit 0 or 1 overrides in either mode
  (`Config::photon_consume_dense_effective`; parsed by both drivers, no
  longer a plane-only key). ID **P11** (`docs/port_notes.md` §5b, P11).
  Only `photo_cell`'s photon-consumption factor changes; the SN heating
  above `rho_source` and the `rho_source`-weighted clumping diagnostic of
  the gas summary stay as in the original.
* **Tests:** no Fortran mirror, so the Fortran comparisons of
  `legacy_physics = 0` set `photon_consume_dense = 0` (`ref_fixed_*`,
  `ray_dump_fixed_*`, `ref_c01_*`, `FULL_SET_rt0`, the spike case
  `amrex_bitwise_ln16p0_*`); `photon_conserve_check.py` and the nightly
  `amrex_full64_check.py` pin 0 to keep the conditions their numbers and
  tolerances were measured with. P11 on vs off: bitwise identical on the
  uniform problems; `lognormal_16src` step 10 ⟨x_HII⟩_M −2.0 %,
  ⟨x_HII⟩_V −1.3 %. The default equals the explicit key bitwise in both
  modes.
* **`make_production.py`:** `--photon-consume-dense -1|0|1` (default −1,
  no line); the explicit `photon_consume_dense = 1` of `--plane-parallel`
  is dropped (redundant with `legacy_physics = 0`).
* **Consequence for production:** the reionisation runs
  (`make_production.py`, `legacy_physics = 0`) now consume photons in
  cells denser than 50× the mean, i.e. in the source cells, which lowers
  the effective escape fraction. The f_esc(z) calibration (already
  pending for the ĉ schedule, `docs/production_run.md` §8) must be redone
  with P11. A run in progress keeps its old physics on a restart with a
  new binary only if `photon_consume_dense = 0` is added to its
  `params.txt`.

## Done 2026-10-28: the plane-parallel turn-on step (branch `plane-turnon-step`)

User request: "could we just make sure the first step after turn on of RT
is small in plane parallel cases?" (`docs/PLAN.md`; `docs/plane_parallel.md`,
"Turn-on and the step caps").

* **The rule** (`timestep_core`, `src/cosmology.cpp`, shared by the serial
  and AMReX paths): with `plane_parallel = 1` the step that starts at
  `plane_z_re` (the first with the RT on) is at most `plane_turnon_courant`
  × 2 dt_gas_factor / (cmax_gas + c_hot), c_hot the sound speed of H II +
  He III gas (μ = 0.588, the code's γ, X, Y) at `plane_turnon_temp` = 2e4 K
  (21.6 km/s), converted with `vel_unit`. `plane_turnon_cfl = 1` (default;
  0 = the old step), `plane_turnon_courant = 0.05` (default, user
  decision 2026-10-28; 1 = the plain CFL step with c_hot). Applied after
  the other caps, so it changes nothing where it does not bind; a function
  of a only, so a restart from the checkpoint at z_re repeats it bit for
  bit (checked). `plane_parallel = 0` untouched.
* **Tests:** `plane_full` (the turn-on step = `plane_turnon_courant` × the
  CFL step with c_hot converted independently, to 1e-7; the steps before
  z_re bit for bit; `plane_turnon_cfl = 0` the old step), `amrex_plane_full`
  (the backend's steps bit for bit to the turn-on step); the fast suite
  passes except the 9 `platform_ref` tests (2e-16, klone), the Fortran
  live comparisons included; `amrex_plane_*` pass.
* **T4 at 64³ on klone** (`tools/analysis/t4_coupling.py`, the 2026-10-27
  problem, rays; reference `dt0.1`; `docs/data/plane/t4_turnon_N64.txt`,
  `docs/figures/plane_t4_turnon_N64.png`; runs in
  `/gscratch/astro/mcquinn/radhydro/runs/t4_turnon_64`). `base` reproduces
  the 2026-10-27 numbers exactly. Its turn-on step was 25 Myr, not 44
  (the 44 Myr step is the one before z_re; `land_outputs` cuts the
  turn-on step at the 25 Myr output); the CFL step with c_hot is 20.2 Myr.
  Max |E/E_dt0.1 − 1| over 0.5 < k < k_N/2, and ⟨v²⟩ at 25 Myr:

  | variant | 25 Myr | 50 | 100 | 200 | 400 | ⟨v²⟩ 25 Myr [(km/s)²] |
  |---|---|---|---|---|---|---|
  | base (`plane_turnon_cfl = 0`) | 0.99 | 1.99 | 2.92 | 1.37 | 0.28 | 9.2 |
  | turnon (Courant 1: 20.2 Myr) | 0.99 | 2.11 | 2.06 | 1.04 | 0.26 | 8.9 |
  | turnon0.05 (`plane_turnon_courant = 0.05`, now the default: 1.0 Myr) | 0.09 | 0.20 | 0.17 | 0.12 | 0.14 | 26.0 |
  | sub (every substep) | 0.015 | 0.020 | 0.021 | 0.024 | 0.012 | 26.8 |
  | dt0.1, ICs × (1 + 1e-6) in one cell (the floor) | 1.4e-7 | 1.1e-7 | 1.4e-7 | 1.5e-7 | 1.2e-7 | 27.06 |
  | dt0.1 (reference) | 0 | 0 | 0 | 0 | 0 | 27.06 |

  **The rule as requested (Courant 1) does not remove the lag:** a one-cell
  CFL step with c_hot is ~20 Myr here, as long as the old turn-on step.
  **What removes it is a turn-on step of ~1 Myr** (Courant 0.05, or
  equivalently `plane_turnon_temp = 2e7`, run as `turnon1`: the same E(k)
  errors to 2e-3): E(k) within 9–20 % of dt0.1 from 25 Myr on and ⟨v²⟩ 26.0 against
  27.1, although the second step is again a 21 Myr CFL step; the response
  lags by the first step only. The 12–14 % left at 200–400 Myr (dt1 of the
  2026-10-27 table: 2 %) comes from the later CFL steps. The perturbed run
  shows no chaotic decorrelation over the 400 Myr (1e-7), so every
  difference above is the coupling. **Decided (user, 2026-10-28):** the
  default of `plane_turnon_courant` is 0.05 (the first step ~1/20 of the
  hot cell crossing, ~1 Myr at 64³, one extra hydro step). Cost: dt0.1 and sub took 2.0 h and 1.2 h on 6–8
  threads, the turn-on variants 34 min on 4–8.

## Done 2026-10-29: rank 0 without the full grid copy (branch `rank0-no-mirror`, `docs/rank0_streaming.md`)

- Under `amrex_state = 1`, rank 0 no longer keeps a full copy of the RT and
  gas grids (228 B per cell, about 245 GB at 1024³; the 1024³ cone run
  peaked at 458 GB on rank 0).
  - Every output that needs the whole box streams the level to rank 0 in
    8-plane slabs and processes them in the serial cell order: the stats,
    the gas summary, the fields, the movie, the snapshots, the power
    spectrum's gas and the checkpoint.
  - Restarts and the initial conditions are read slab by slab onto the
    levels.
- All outputs are byte-identical:
  - `amrex_state` 26/26;
  - `amrex` 321/321;
  - the serial fast suite 163/163.
- Peak memory at 256³ on 4 ranks: rank 0 11.45 → 7.79 GB (the expected
  3.8 GB).
- User decisions (`docs/PLAN.md`): the halo finder stays on rank 0's
  particle copy; plane-parallel runs can turn it off.
- Next (step 11): the dark-matter power spectrum on the PM level, so rank
  0 can free the host PM mesh arrays (about 70–100 GB at 1024³ with
  `pm_refine` 2).

## Done 2026-10-29: the plane-parallel problems' floor 0.1 K (branch `claude/eager-sagan-h6a0tu`)

User decision: no preheating floor by default (`T_min = 0` already), and
the original's 1 K floor lowered to 0.1 K in the plane-parallel problems
(`make_production.py --plane-parallel` writes `thermal_floor = 0.1`;
`--thermal-floor` sets it): the mean-density adiabat crosses 1 K at z ≈ 8,
so in the C26 boxes the unheated gas ahead of the fronts sat on the clamp.
With `legacy_physics = 0` a `thermal_floor` below 1 K now also lowers the
1 K clamp of the RT physics floor `temp_min` in `calc_sim_var`
(`docs/thermal_history.md` §4); the default and every legacy combination
are byte-identical (unit test `thermal_init`; the fast suite).

## Done 2026-10-29: the preheating floor `T_min`/`z_floor` in the hydro (branch `claude/eager-sagan-h6a0tu`, PR #12)

The C26 / DM20 stand-in for X-ray pre-heating (`docs/thermal_history.md`
§5; user decision: a plain switch-on at z = 15, no ramp). PR #8's floor
(`T_min` at z < `z_floor`, `docs/production_run.md` §10) acted in the RT
cell physics only; `calc_sim_var` now also raises the hydro floor and the
PM clamp to it, so it holds in the hydro steps the RT does not run in
(the plane-parallel mode before `plane_z_re`). `make_production.py --T-min
K` writes `z_floor = 15` unless `--z-floor` is given; `c1_ladder.sh
PREHEAT=K`. Test `preheat_floor` (`tests/preheat_check.py`, no RT): the
steps above the redshift byte-identical to the run without the keys, the
mean-density gas at the floor below it, 1 vs 2 threads byte-identical; the
AMReX hydro level gives the same temperatures. (The branch's own
`preheat_floor`/`preheat_z` keys were folded into `T_min`/`z_floor` when
PR #8 reached `main` first.) Also recorded: `photon_consume_dense = 1` in
the plane-parallel problems (user decision 2026-10-29). PR #9 (the
plane-parallel mode) merged into `main` on 2026-10-28.

## Done 2026-10-27: the unsplit hydro's over-cooled cells, `dual_e_self` (branch `claude/beautiful-dirac-8omh78`)

The open item of `thermal_init` below; `docs/hydro_unsplit.md` §7 (U7),
`docs/thermal_history.md` §4. Started on `xray-preheating` (PR #5, merged
into `main` since), whose `thermal_floor` the runs need.

- **Cause:** in cells whose pressure comes from E − KE (η₁ < (E − KE)/E_nb
  < η₂, most of the pre-reionisation IGM, where KE/e ~ 10³–10⁴) ρe was
  updated with the face values and the pressure of E − KE instead of its
  own, so it random-walked: down to the floor (the over-cooled cells), up
  in compression (numerical heating of voids and mean-density gas: the
  64³ warming of `thermal_history.md` §3). Not the work-term centring, the
  CFL, the PM kick or the frame fold (all checked).
- **Fix:** `dual_e_self = 1` (default 0, byte-identical): ρe advected with
  its own reconstructed e/ρ and its own pressure where es ≠ eD; cells
  whose pressure comes from ρe are updated as before. Serial driver and
  AMReX level (`kernels/hydro_mh.hpp`).
- **Result** (no-source 10 h⁻¹ Mpc runs, floor 0.01 K): cells below 0.1×
  their adiabat 13% → 0 (64³), 5.5% → 0 (128³) at z ≈ 18; with
  `recfast` ~1% → 0 at 128³. None at any z. Mean-density gas within 1.5%
  of its adiabat to z ≈ 7 at both resolutions (default 64³: 3.1× at
  z = 7). Shock-heated dense gas kept. Hydro suite (quick) pancake
  identical, box cools as the adiabat says.
- **Tests:** `unsplit_dual_e_self` (fast: no over-cooled cell, adiabat to
  1%, threads, key inert, the default sensitive), and
  `amrex_hydro_dual_e_self_vs_serial` (label `amrex`: AMReX level
  byte-identical to serial). The AMReX build and the label `amrex_hydro`
  were run in the cloud container (AMReX fetched, OpenMPI).
- `run_suite.py --set K=V` passes extra driver keys;
  `tools/analysis/cold_cells.py` gives the numbers and the figure.
- **Found, left:** the "floors T" counter of the unsplit summary
  mostly counts E − KE floors in cells whose pressure comes from ρe (a
  no-op line in `finalize_cell`); diagnostic only (U7 in the doc).
- **Decided (user, 2026-10-27):** production and `recfast` use
  `dual_e_self = 1`. `make_production.py` writes it (`--dual-e-self`);
  `thermal_init = recfast` makes it the default in `apps/radhydro` (an
  explicit key wins; `unsplit_dual_e_self` checks it). Existing runs
  without `recfast` are unchanged.

## Done 2026-10-26: the plane-parallel RT-domain mode (branch `claude/eager-sagan-h6a0tu`)

WP0 of `docs/zoom_turbulence.md` §3b, specified in `docs/plane_parallel.md`
(its "Implementation" section has the details; the user's answers to its
open questions and the implementation choices are in `docs/PLAN.md`,
"Plane-parallel RT-domain mode").

* **The mode** (`plane_parallel = 1`, `include/radray/plane_parallel.hpp`,
  `src/plane_parallel.cpp`): rays launched from chosen faces of cubic RT
  domains (`plane_ndom`, `plane_faces`, default `+x +y`), one per face
  cell per substep, never split or merged, deleted at the domain's far
  face; J_ν ∝ ν^−1.5 in five equal-photon bins between 1 and 4 Ry, each
  group at its bin's photon-weighted mean frequency (the grid's optical
  depths use these frequencies); the amplitude set so that Γ_HI in the
  source cells is `plane_gamma12` × 10⁻¹² s⁻¹; turn-on at `plane_z_re`
  (the hydro step before lands on it); the halo finder and the halo
  sources are off in the mode; the rays are not redshifted. One front
  across the whole box (the user's additional request) is `plane_ndom =
  1` with one face. Serial RT (`plane_emit`, parallel over a plane with
  `deterministic_parallel`) and the AMReX backend (the face rays as extra
  input rays of `step1_count/write`, the far-face deletion in
  `substep_advance`). `stats.txt` carries `plane_emitted`,
  `plane_absorbed`, `plane_escaped` (exact fixed-point sums).
* **New flags, all default off (the bitwise suite is untouched):**
  `photon_consume_dense` (every photoionisation consumes its photon; the
  original's `rho_source` factor lets cells denser than 50× the mean
  ionise for free, which spoils self-shielding in these runs; the
  plane-parallel problems use 1, user decision 2026-10-29; since P11,
  2026-10-28, on with `legacy_physics = 0`, above),
  `dt_max_myr` and `rt_substeps_max` (the T4 step caps, acting from the
  turn-on in plane mode), `land_outputs` (steps end on the `zdata1`
  outputs). `tools/production/make_production.py --plane-parallel` writes
  the production parameters (DM20's ĉ schedule `0.1 0.99 0.01`, cooling
  on, `photon_consume_dense = 1`, `land_outputs = 1`).
* **Tests** (`plane_rt`, `plane_full`, `plane_dm20` nightly,
  `amrex_plane_rt`, `amrex_plane_full`; the table in
  `docs/plane_parallel.md`): Γ_HI in the source cells to 5e-8 for 1, 2
  and 4 cells per substep; the slab transmission per bin = Π(1 − τ_j) to
  4e-4 (e^−τ to 2 %); one front across the box against the photon budget
  to 0.5 % (thin) and, at 100× the mean density, the H column = the
  code's photoionisations + collisional ionisations − recombinations to
  3e-4 with α_eff = 8.6e-14 cm³/s against the case B fit 1.2e-13 at the
  3e4 K interior; the light-limited front at ĉ; photon conservation to
  3e-5; 2³ domains ionising identically (1e-6) with no ray crossing a
  domain edge; 1 vs 2 threads byte-identical; in the full loop the
  landing on z_re, DM20's schedule switching once (substeps 1263 → 133),
  the caps reproducing the uncapped T_M(z) and x_HII,V(z) to 0.6 %; the
  backend (2 ranks) against the serial run: x_HII,V to 6e-14, fHI to
  9e-13.
* **Tools:** `tools/analysis/plane_front.py` (folded front profiles, the
  front speed in units of ĉ), `tools/analysis/velocity_power.py` (E(k),
  with `--ref` for digitised C26 points), `tools/analysis/t4_coupling.py`
  (the T4 test: make / run / analyse), `tools/hyak/c1_ladder.sh` (the C1
  ladder 64³–512³ and the T4 variants on klone).
* **`plane_transport = sweep` (2026-10-27, user request):** the packets in
  flight as a field of 5 floats per cell and lit face, shifted along its
  axis every substep through the same `cast_1`, physics and `cast_3`
  kernels (`src/plane_sweep.cpp`; the backend's `PF` fields with k ghost
  cells, the deposits into its fixed-point accumulator, the fields
  following their cells on a rebalance). No ray pool, so the `Nray_max`
  int32 limit no longer applies to 1024³ and 2048³, a fifth of the
  transport memory, no sorting or migration. Against the rays (test
  `sweep`: one front, 2³ domains, 1 and 2 cells per substep): fHI, temp
  and the photon fields agree to 1e-5 and the bookkeeping to 5e-5 (float
  round-off: the same deposits in the same order per cell, the packets
  rebuilt from cell indices); every physics check passes with the sweep
  (`plane_rt_sweep`, `amrex_plane_rt_sweep`) and the full loop too. Serial
  transport time at 32³ (cast + advance, the physics unchanged): 2.1 s
  against 3.5 s for the rays over 64 substeps; the backend also drops
  the binning, sorting and migration of its ray containers. The packets in flight are
  not checkpointed (a restart refills a domain within one crossing, a
  few substeps out of thousands per step; the bitwise restart test does
  not use the sweep). `make_production.py --plane-parallel` writes
  `sweep` by default.
* **C1, the local 64³ rung** (the cloud container; klone has no route
  from here, so the ladder's 128³–512³ runs are launched by the user with
  `tools/hyak/c1_ladder.sh make|run|post`; the figure and data of the 64³
  rung are `docs/figures/plane_c1_N64_ek.png`, `docs/data/plane/c1_N64_*`):
  0.25 Mpc/h, 64³ gas and DM (Δx = 3.9 kpc/h), Zel'dovich ICs from z =
  100, z_re = 7, Γ_−12 = 0.3, 8³ domains of 8 cells from +x and +y, the
  schedule 0.1 c → 0.01 c at x_HI,V = 1 %, cooling on, no preheating, to
  z = 3.94 (2063 RT substeps, 15 min of RT on 2 threads after a restart).
  The fronts cross the box in the first RT step (z = 7 → 6.64, 56 Myr,
  2411 substeps): x_HII,V = 0.99997 and T_M = 17 900 K at its end (DM20:
  about 2 × 10⁴ K behind the fronts), then the schedule drops ĉ to 0.01 c
  (30–100 substeps per step) and the gas cools to T_M = 7300 K at z =
  3.9; after the crossing only 10⁻⁴ of the emitted photons are absorbed
  (the rest leave at the far faces). E(k): ⟨v²⟩ rises from 9 to 51
  (km/s)² between z = 7 and 6, the spectrum steepens from k^−3.6 to k^−5
  over 0.3 < k < 3 h/kpc and never shows a k^−5/3 range, as C26 Fig. 3
  (bottom) finds at Δx ≥ 0.5 kpc/h; the rung at 512³ (0.49 kpc/h) is
  where C26 sees the onset. The C26 curves themselves are not in the
  repository (`velocity_power.py --ref` takes a digitised k, E(k) table).
  This run was made before `land_outputs` existed, so its outputs are at
  the first step past each redshift (z = 6.64 instead of 6.9, …); the
  klone problems land on them.
* **T4, the RT–hydro coupling interval** (`tools/analysis/t4_coupling.py`;
  the C1 set-up at 64³, every variant from the same problem;
  `docs/figures/plane_t4_N64.png`, `docs/data/plane/t4_N64.txt`): the
  uncapped run (`base`: steps of 44 Myr before the fronts and 7–35 Myr
  CFL steps after them; `dt_max_myr = 100` never binds and is identical),
  the heating coupled every 10, 1 and 0.1 Myr (`dt_max_myr`), and every
  RT substep (`rt_substeps_max = 1`: 0.023 Myr at 0.1 c, 0.23 Myr at
  0.01 c; 3200 hydro steps). Against the per-substep run, the largest
  relative difference of E(k) over 0.1 < k < k_N/2 and of the folded ⟨T⟩
  profile, at 25 / 50 / 100 / 200 / 400 Myr after z_re:

  | coupling | E(k) 25 Myr | 50 | 100 | 200 | 400 | ⟨T⟩ 25 Myr | ⟨v²⟩ at 25 Myr [(km/s)²] |
  |---|---|---|---|---|---|---|---|
  | uncapped (44 Myr first step) | 0.99 | 1.98 | 2.97 | 1.35 | 0.29 | 5.5 % | 9.2 (vs 26.8) |
  | 10 Myr | 0.78 | 1.20 | 0.74 | 0.42 | 0.20 | 1.9 % | 16.0 |
  | 1 Myr | 0.08 | 0.07 | 0.05 | 0.02 | 0.02 | 0.2 % | 26.1 |
  | 0.1 Myr | 0.015 | 0.02 | 0.02 | 0.02 | 0.01 | 0.3 % | 27.1 |
  | every substep | 0 | 0 | 0 | 0 | 0 | 0 | 26.8 |

  The ionisation profiles are identical in every variant (the fronts cross
  the 8-cell domains within the first step at any coupling). What the
  coupling interval changes is the gas's dynamical response to the
  heating impulse: with one hydro step per 44 Myr the kinetic energy
  reaches the per-substep value only after ~100 Myr and E(k) differs by
  factors of 2–4 until 200 Myr; 10 Myr still leaves 40–120 % differences
  during the first 100 Myr; **1 Myr reproduces the per-substep coupling
  to 8 % at 25 Myr and to 2–5 % after, 0.1 Myr to 1–2 % throughout**, i.e. a coupling interval of
  order the sound-crossing time of a cell (Δx/c_s ≈ 0.7 kpc / 20 km/s ≈
  35 Myr here, so ~1/30 of it; at Z3's 0.3 kpc/h cells ≈ 0.2 Myr by the
  same ratio) is enough, and the per-substep coupling is not needed. Cost
  at 64³ on one thread: a hydro + PM step is 0.5 s against 0.7 s for one
  RT substep, so the per-substep coupling costs ~1.7× the RT alone, the
  1-Myr coupling ~1.03×.

## Done 2026-10-26: `thermal_init = recfast`, `thermal_floor` (branch `xray-preheating`)

User decisions: a new key (not `legacy_physics`), and a lower floor.
`docs/thermal_history.md` §4.

- **`thermal_init = recfast`:** the ICs start at T_RECFAST(z_init), and
  every hydro step couples every cell to the CMB through the residual
  electrons. It is exact relaxation with `coef_cool(14)`, using only the
  electrons the cell lacks. The table is compiled in (`src/recfast_table.inc`,
  `tools/thermal/make_recfast_table.py`).
- **`thermal_floor`** (K) replaces the hard-coded 1 K hydro floors (legacy
  `check_temp`, unsplit, AMReX level). Default 1 K, 0.1 K with recfast.
  With recfast the RT floor `temp_min` = `thermal_floor` (≥ 1 K with
  `legacy_physics = 1`) and there is no T_CMB ceiling.
- **Result:** unheated mean-density gas on RECFAST to 0.4% from z = 100 to
  11 at 64³ and 128³ (2–4% above at z ≲ 8, non-linear). Defaults
  byte-identical.
- **Tests:** `thermal_init` (unit), `thermal_init_recfast` (RECFAST to 1%,
  threads, keys inert), `restart_smoke_thermal`.
- **Found:** the lower floor uncovers a numerical over-cooling of cold
  supersonic cells in the unsplit dual-energy hydro: without Compton
  14% (64³) and 6% (128³) of cells below 0.1× their adiabat by z ≈ 18;
  with recfast ≲ 1% at 128³. Fixed behind `dual_e_self = 1` (2026-10-27,
  above).
- `thermal_init = recfast` is refused with `amrex_state = 1` (the
  production backend configuration) and with refined hydro levels: the
  Compton step acts on the host gas grid only.

## Done 2026-10-26: the thermal history before heating (branch `xray-preheating`)

`docs/thermal_history.md`, quirk T1 (`docs/port_notes.md` §5b). The user
asked whether the unheated runs reproduce the expected temperature history,
Compton cooling off the CMB in particular. They do not.

- **Unheated gas follows the code's floor,** an instantaneous decoupling at
  z ≈ 216. Against CAMB + RECFAST for the simulation cosmology
  (`data/thermal/recfast_sim_cosmology.txt`) it is 0.76× at z = 100 and
  0.60× from z ≈ 30.
- **Two causes, about equal:** the ICs start at the floor, and neutral gas
  has no residual electrons, so no Compton coupling. A one-zone model with
  both fixed reproduces RECFAST to 1%.
- **No-source runs** (10 h⁻¹ Mpc, 64³ and 128³, z = 100 → 6,
  `tools/analysis/thermal_history.py`, `docs/figures/thermal_history_noheat.png`):
  - unsplit: mean-density gas on the floor curve to 1–2%, then the hydro's
    1 K floor below z ≈ 8;
  - legacy: numerical heating of the cold gas to 160–280 K by z = 7.
- **Proposed fix, not implemented:** RECFAST initial temperature plus
  residual-electron Compton coupling, behind a flag
  (`docs/thermal_history.md` §4). Waits for the user's choice of flag
  (`legacy_physics = 0` or a new key) and of the hydro floor.
- `build/xray_bkg --zstart z --T0 K`: the one-zone model from any start.

## Done 2026-10-26: X-ray preheating, a first model (branch `xray-preheating`)

`docs/xray_heating.md`. Answer to the user's question: Compton cooling and
heating off the CMB is in the code (the original's `coef_cool(14)`), only in
cells the RT processes, and with no residual electrons in the neutral ICs.

- **`xray_heating = 1`** (default 0, every reference byte-identical): a
  uniform X-ray background from the source model's SFR. ρ̇_*(z) integrates
  the Sheth–Tormen refit (`data/hmf/st_fof_40mpc_1024.txt`) times
  L_UV(M, z)/l_per_sfr of `sfr_model = abundance` over all halos with
  T_vir ≥ 10⁴ K. L_X/SFR = 10^40.5 erg/s per M☉/yr in 0.5–2 keV, an E⁻¹
  spectrum from 0.5 to 10 keV (placeholders from memory until the user's
  papers). J_E comes from the cosmological transfer with the box's
  mass-weighted absorbers, and Γ_j, φ_j once per hydro step. The cell
  physics adds the primary and secondary ionisations and f_heat × the
  photoelectron power (Shull & van Steenberg 1985), and processes every
  cell, the neutral ones too. `Log/xray.txt`. Serial RT only.
- **`build/xray_bkg`**: the background and a one-zone thermal history of the
  mean-density neutral IGM without a simulation. With the default the IGM
  passes T_CMB at z ≈ 11.5, ~120 K at z ≈ 10, ~330 K at z ≈ 8; 0.3–5×10³ K
  at z ≈ 8 for log L_X/SFR = 39.5–41.5 (`docs/figures/xray_onezone.png`).
- Tests: `xray_background` (unit: ρ̇_*, M_min, the thin and opaque limits
  of the transfer, the cell physics), `xray_heating` (threads, keys inert
  when off, neutral cells heated), `restart_smoke_xray`.
- **Next:** the user's papers for the emission model (`docs/xray_heating.md`
  §5); an X-ray group in the RT for the soft, short-range photons; heating
  before the first source; the AMReX backends.


## Done 2026-10-23: zoom ICs from MUSIC, thread D (branch `zoom-ics`)

* **`tools/ics/music_convert.py`:** MUSIC's generic HDF5 → `xv_dm.init`,
  `u_gas.init` (the base as today, Ndm = Ngas = N), `u_gas.init.L<l>` per
  refined level on its grid (velocities in level-0 cell units),
  `xv_dm.L<l>` per mass class (cells not covered by the next level),
  `ics_levels.txt` (grids, counts, class masses), `ics_info.txt` (the
  cosmology and growth factors). Amplitude and velocities from the code's
  growth (`pmcosmo`, now with an optional `Cosmology`: presets `original`,
  `planck_c26`, the five keys of thread C; defaults byte-identical); MUSIC's
  shift undone; a cosmology mismatch refused; guards against corrupt MUSIC
  velocities. `--pack` writes a numpy-only `.npz` of a small run.
* **`tools/ics/music_ladder.py`:** the ladder's MUSIC configurations: the
  region given once at the deepest level (centre + extent, or the
  Lagrangian bounding box of particle ids + pad, periodic), every level's
  grid by MUSIC's own rule and each rung's finest grid exact, so all rungs
  share the grids of their common levels; seeds seed + 1000 (l − base).
  `tools/ics/music/zoom_z{1,2,3}.conf` regenerated with it (the
  hand-written `zoom_z3.conf` used `ref_extent`, which would have given Z1
  a different level 13).
* **Tests:** `music_zoom` (fast suite, numpy only, a committed 895 KB MUSIC
  zoom: the generator reproduces its `.conf` and MUSIC's grids, the classes
  tile the box, v/ψ the code's, restriction, region from ids, radhydro
  runs from it); `music_t0` and `music_ladder` (label `music`,
  `-DRADRAY_MUSIC=…`): T0 against `make_ics.py` on MUSIC's own white noise,
  mode by mode amplitude 0.99999998, scatter 1.5 × 10⁻⁶ (gas δ) and
  3–5 × 10⁻⁸ (velocities), v/ψ to 10⁻⁷, radhydro from both agreeing to
  2.4 × 10⁻⁵ after the half-cell shift; the ladder: shared noise identical,
  the coarser rung's level bit-identical outside the deeper rung's new level.
* **klone:** C2 at 256³ (72 s, 18 GB) and Z1 (96³ finest, 102 s, 6.9 GB;
  conversion 100 s, 10.6 GB; 15 GB HDF5, 5.5 GB of files); §3's Z1 (512³
  over 2.5 Mpc/h at level 13): MUSIC 229 s, 12 GB, conversion 163 s, 13 GB;
  30 GB HDF5, 12 GB of files. Numbers in `tools/ics/music/README.md`.
* **Found:** MUSIC2 splices each level's noise in Fourier space over the
  level's patch (the ladder needs fixed grids); MUSIC 2.0a writes corrupt
  velocities in about half the runs with levelmin = 4 (use ≥ 5; the
  converter catches it); `ref_dims` with spaces misparses; MUSIC's growth has
  no radiation (r_D = 1.059 at z = 300); its generic velocities are km/s per
  box length, not km/s.
* **Fixed (environment):** since `setup_music.sh` (2026-10-23 08:37) the
  radray conda env holds conda's gcc/gfortran 15 toolchain, whose activation
  exported CC, FC, LD and the flags: every Fortran live comparison failed to
  link and new CMake builds took an rpath into the env. `tools/hyak/env.sh`
  now restores those variables after `conda activate`; with it the fast
  suite passes on klone (the `platform_ref` references excepted, as
  before). Builds or harness objects made from an env.sh-sourced shell
  between 08:37 and this fix should be redone (the main checkout's are
  older and clean).
* **Decided (user, 2026-10-23):** the thread's choices in `docs/PLAN.md`
  and Z1 = the Z3 ladder at levelmax 13 (96³). The run outputs were deleted
  with the user's OK (regenerable in minutes). Still to come: the code
  reading the cosmology and checking `ics_info.txt` (thread C), and the
  refined files (WP2).


## Done 2026-10-26: `gammaHI_avg` for the moment RT on `rt_backend = amrex` (branch `gamma-avg-amrex`)

- Needed by the 1024³ cone run (`runs/reion1024_otvet_cone`, the 512³
  cone's parameters at N = 1024 on four nodes), whose comparison with the
  512³ cone uses `gamma_power.py --field gammaHI_avg`.
- The moment level (`src/amrex/moment_level.cpp`) keeps the per-cell sums
  of gamma(1) · dtsec_rt in a double FabArray: zeroed in its prep, added
  after every substep's physics with the serial expression;
  `amrex_gamma_avg_field` (`amrex_state.hpp`) gathers sum/time onto rank 0
  slab by slab (collective; `write_fields` and `write_frame` call it on
  every rank). `radiative_transfer` keeps only the time and the substep
  count on the host for the backend, so no N³ array per rank. The ray
  levels still refuse it.
- Tests `amrex_moment_gamma_avg_{m1_state_r2t1, cone_state_r4t1,
  otvet_state_r3t2, m1_host_r2t2}`: fields and a frame after every
  substep byte-identical to the serial moment RT (state on the slabs and
  host state). Label `amrex_moments` 104/104 on klone.

## Done 2026-10-22: the uniform 512³ suite on klone (branch `rt-suite-512`)

The launch of `tools/hyak/rt_suite512.sh` (the Thread D prompt of
`docs/PLAN.md`): base rays (case B), the case A + RR rays, M1 and the four
OTVET variants, one cpu-g2 node each. Report: `docs/rt_suite_512.md` (when
the set is done).

- **Disk before the launch** (`du -sh`, 2026-10-19): the 2026-10-11 set
  without its checkpoints (deleted earlier): `reion512_rays` 84 GB,
  `_caseB` 80, `_m1` 80, `_otvet` 83, `_otvet_split` 137, `_otvet_screen`
  137, `_otvet_cone` 137 (738 GB; the six names the suite overwrites
  hold 658 GB; `reion512_rays_caseB` is not overwritten and stays).
  `/gscratch/astro` was at 97 % (38.8 of 39.9 TB, 1.1 TB free), so the
  suite's ≈ 1.3 TB while running (one checkpoint kept per run) fits only
  with the old set removed and leaves ≈ 0.4 TB for the group.
- **Build** (2026-10-18, `tools/hyak/build_hyak.sh` on a cpu-g2 node,
  gcc 13.2.0): `ctest -R "gamma_avg|c_schedule|movie_slab"` 6/6
  (`gamma_avg_rays`, `gamma_avg_m1`, `c_schedule`,
  `restart_smoke_c_schedule`, `movie_slab`, `restart_smoke_det_movie_slab`).
- **Probe** (`rt_suite512.sh probe`, job 42013527): the old
  `reion512_rays` removed; three steps of the base at the 2048³ PM mesh
  for the peak memory and the PM time per step: **peak RSS 311 GB**
  (326178764 kB; the estimate was ≈ 275 GB of PM arrays plus the fields,
  no RT yet), **PM 220–235 s per step** (hydro 6–13 s, summaries 5.5 s;
  13.7 min for the three steps on node n3440, 192 threads). Both are under
  the stop limits (700 GB, 10 min); the PM adds ≈ 4 min × ≈ 55 steps ≈ 3.7 h
  to each run against ≈ 1 h with `pm_refine = 1` at 512³.
- **Base** `reion512_rays` submitted 2026-10-18 20:55 (job 42014611, one
  cpu-g2 node, 192 threads, 1000 GB, 4 days); started 20:51 on n3440: 23
  hydro steps of PM alone (≈ 240 s each) to z = 15 in 1.6 h, the first
  sources (10191 halos) at z = 13.7 in step 24, steps of 380–760 s with
  the RT at z = 13.7–12.4.
- **Siblings** submitted 2026-10-18 23:17 after the base had run four RT
  steps with sources (f6 is fixed, so the base's check is a report, not a
  gate): the old `_m1`, `_otvet`, `_otvet_{split,screen,cone}` removed
  (80–88 GB each by then); `reion512_rays_caseA` 42020712, `_m1`
  42020713, `_otvet` 42020714, `_otvet_split` 42020715, `_otvet_screen`
  42020716, `_otvet_cone` 42020717. Each sibling's `params.txt` differs
  from the base's only in `rt_method` and the closure keys, or the
  recombination keys (checked with diff). The old `reion512_rays_caseB`
  (80 GB) is not part of the suite and stays.
- **STOPPED 2026-10-19 08:30: the suite's sources are 20× too bright.**
  The base reads x_HII,V = 0.29 at z = 12.1, 0.83 at z = 10.8 (the ĉ
  schedule reached 0.5c at step 34) and 0.99999 at z = 9.2 with
  Γ_HI ≈ 5.6×10⁻¹² s⁻¹, against z50 = 7.1 and z99 = 5.5 of the
  calibration run `fesc512_b2.5`. Cause (from `step_NNNN/stats.txt`,
  `Luv` = the source luminosity density): with 1024³ particles the
  20-particle FoF floor (`fof_min_npart = 20`) is 1.3×10⁸ M☉ instead of
  the 1.0×10⁹ M☉ of the 128³/512³ calibration, and the fitted
  L_UV(M, z) of `am_params_128_10mpc.txt` (L ∝ M^1.19 below the break,
  with the +0.4–0.9 dex high-z normalisation) is applied to those far more
  numerous halos: 10191 sources at z = 13.7 against 15 at z = 13.2 in
  `fesc512_b2.5`.

  | z | `reion512_rays` (this suite) Luv | `fesc512_b2.5` (512³ particles) | `fesc512_b2.5_uniform` (1024³, ST L(M)) |
  |---|---|---|---|
  | 13.7 | 2.1×10²⁶ | 3.5×10²⁴ (z = 13.2) | 3.0×10²⁵ |
  | 12.1 | 5.8×10²⁶ | — | 4.8×10²⁵ |
  | 11.5 | 6.8×10²⁶ | 3.1×10²⁵ (z = 11.6) | 9.1×10²⁵ |
  | 11.0 | 7.5×10²⁶ | — | 1.4×10²⁶ |
  | 10.5 | 7.0×10²⁶ | 7.1×10²⁵ | 9.7×10²⁵ |
  | 9.4 | 5.0×10²⁶ | 8.8×10²⁵ (z = 9.5) | 9.5×10²⁵ |

  (erg s⁻¹ Hz⁻¹ per comoving volume unit of `stats.txt`; the calibration
  run peaks at 2.1×10²⁶ at z = 6.9.) The decision of 2026-10-18 ("with
  1024³ particles the halo counts shift a little") does not hold: the
  emissivity at z = 11–13 is 20–60× the calibration's, and the RT itself
  is consistent with it (the ionised volume per photon matches the other
  runs). The six siblings carry the same sources. The runs were left to
  the user to cancel (the session's `scancel` was blocked): base
  42014611, siblings 42020712–42020717. Options for the relaunch (user
  decision): a halo-mass floor equal to the calibration's, `m_min =
  1.02e9` M☉ (or `fof_min_npart = 160`; neither is a `make_production.py`
  option yet, `fof_min_npart = 20` is written by it), which keeps the
  512³-calibrated luminosities literally; or a refit of L(M) to the 1024³
  FoF mass function (`am_fit`, the route the Sheth–Tormen table took,
  whose uniform run ended at z = 5.27 with Γ at half the data at 0.1c
  with the sink).
- **User decision 2026-10-19 (morning): the Sheth–Tormen table**
  `data/uv_lf/am_params_st_fof.txt` with the 1024³ particles and
  `fof_min_npart = 20`, the source population of `fesc512_b2.5_uniform`
  and `fesc512_b2.5_amr` (the 2026-10-11 decision to calibrate to an
  analytic mass function); no precheck, f6 = 0.135 and β = 2.5 kept. The
  seven jobs cancelled at 09:05 after 9–11.5 h; the base relaunched with
  `AM_PARAMS=data/uv_lf/am_params_st_fof.txt OVERWRITE=1 rt_suite512.sh
  base` (job 42035621; **every later phase needs the same `AM_PARAMS`**,
  the script's default is still the 128-box table). Plan: let the base
  reach x_V ≈ 0.3 and compare its x_V(z) with the two earlier runs
  (0.1c, the sink, cooling suppression 0, `ray_deposit = exposure`,
  `fof_dt_myr = 30`, the AMReX backend; identical sources otherwise):
  they had x_V = 0.023 at z = 12.05, 0.059–0.062 at 11.05, 0.113–0.118 at
  10.05, 0.170–0.174 at 9.05, 0.204–0.206 at 8.55, 0.263–0.265 at 8.05,
  0.35–0.36 at 7.55, 0.48–0.49 at 7.05; the schedule stays at 0.1c until
  x_V = 0.25, so the base should track them to z ≈ 8.1 and then run
  ahead. Then the siblings.
- **The base's check, 2026-10-19 12:45 (z = 9.67, 4.2 h, still at
  0.1c):** the sources are the reference's (`stats.txt`: at the steps
  where `fesc512_b2.5_uniform` refreshed its FoF catalogue, N and Luv
  agree to 3 digits: 10191 / 2.964×10²⁵ at z = 13.69, 79664 / 1.412×10²⁶
  at 11.00, 171906 / 1.354×10²⁶ at 9.73; between refreshes the reference
  lagged, e.g. 21601 against 36516 sources at z = 12.11). The base runs
  ≈ 1.3× more ionised at fixed z from z = 13 on (x_V 0.0107 / 0.0085 at
  z = 13, 0.0563 / 0.0419 at 11.5, 0.116 / 0.086 at 10.5, 0.172 / 0.133 at
  9.7 against the uniform run; the AMR run is within 0.005 of the
  uniform one): the reference's 30 Myr FoF cadence (fewer photons), the
  sink and cooling suppression 0 against none and 200 (more
  recombinations in dense gas there), and `ray_deposit = exposure`. Same
  shape, a constant ratio, the sources verified: taken as the rough match
  asked for.
- **Siblings relaunched 2026-10-19 12:48** with the same `AM_PARAMS`
  (the first launch's partial outputs removed, 204 + 104 + 102 GB):
  `reion512_rays_caseA` 42044005, `_m1` 42044006, `_otvet` 42044007,
  `_otvet_split` 42044008, `_otvet_screen` 42044011, `_otvet_cone`
  42044012; each `params.txt` differs from the base's only in the method
  or recombination keys (diff).
- **Stopped again 2026-10-19 15:30 (user): tune f6 so that reionization
  ends at z = 5.5.** The base had reached z = 8.02, x_V = 0.345 (7 h; the
  schedule at 0.2c from z = 8.59); the siblings 2–2.6 h. Two estimates of
  the base's end disagreed: the lead over `fesc512_b2.5_uniform` at
  fixed x_V (Δz = 0.41–0.47 from x_V = 0.05 to 0.3) plus the schedule's
  faster end (≈ 0.4 from the ĉ study) gave z99 ≈ 6.1; a one-zone model
  (dQ/dt = ṅ/n̄_H − C α_B n̄_e Q with the run's own emissivity, the
  reference's refresh-step `Luv` below z = 8, C = 4.75 fitted to the
  base's x_V(z) to 25 %; `scratchpad/onezone.py`) gave z50 = 7.13,
  z90 = 5.76, z99 = 5.53 at f6 = 0.135, and 5.28 / 5.10 / 4.92 at f6 =
  0.12 / 0.11 / 0.10 (β = 2.5), 5.46 / 5.42 at β = 2.0 / 1.5 with f6 =
  0.135. So the calibration is measured instead: **`rt_suite512.sh
  precheck`** with `AM_PARAMS=data/uv_lf/am_params_st_fof.txt` and
  `PRECHECK_F6="0.06 0.08 0.1 0.135"` (0.135 anchors the 20 → 40 Mpc/h
  offset against the cancelled base's history to z = 8): the ICs job
  42051860 (256³ gas, 512³ particles, 20 Mpc/h, seed 7), the runs
  `$RUNS/rt512cal256_f{0.06,0.08,0.1,0.135}` 42051864, 42051915–42051917
  (one node and ≈ 3 h each, the suite's configuration at the suite's
  cell size and particle mass, `pm_refine = 2`). Then `precheck-post`;
  pick the f6 whose z99 at 256³ in 20 Mpc/h is ≈ 5.3 (the 40 Mpc/h box
  ends ≈ 0.2 later, `docs/fesc_evolution.md` §4), β = 2.5 kept; then the
  base with `F6=<that>` and the siblings.
- **Precheck results (2026-10-19 20:46; ICs 3 min, the runs 1.6–2.9 h
  each):**

  | f6 (β = 2.5) | z10 | z25 | z50 | z75 | z90 | z99 | z99.9 | τ_es | x_V(z = 4.95) |
  |---|---|---|---|---|---|---|---|---|---|
  | 0.135 | 10.30 | 8.33 | 7.37 | 6.80 | 6.51 | 6.21 | 6.09 | 0.0614 | 1 |
  | 0.1 | 9.55 | 7.67 | 6.72 | 6.03 | 5.67 | 5.36 | 5.26 | | 1 |
  | 0.08 | 8.67 | 7.18 | 6.09 | 5.33 | 5.05 | — | — | | 0.944 |
  | 0.06 | 7.89 | 6.42 | 5.13 | — | — | — | — | | 0.574 |

  z99 moves by 2.8 per e-fold of f6 between 0.1 and 0.135 (the earlier
  "0.07 per 11 %" reading was wrong; the one-zone model, which gave
  z99 = 5.53 at f6 = 0.135, is 0.6–0.7 too early and is dropped; the
  lead-based estimate of ≈ 6.1 for the 40 Mpc/h base was right). The
  anchor: the 40 Mpc/h base at f6 = 0.135 was *ahead* of the 20 Mpc/h
  256³ run early (z at x_V = 0.05, 0.1, 0.2, 0.3, 0.34: 11.64 / 11.28,
  10.74 / 10.30, 9.29 / 8.79, 8.28 / 8.07, 8.05 / 7.93), the gap
  shrinking from 0.4–0.5 to 0.1 by x_V = 0.34, unlike the 128-table
  calibration where the big box was later throughout (0.3 at z10, 0.2 at
  z99). Taking the end offset as ≈ +0.1 (the big box a little later), the
  target is z99 = 5.6 at 20 Mpc/h, i.e. **f6 = 0.11** by interpolation in
  ln f6 (5.36 + 2.8 ln(0.11/0.1) = 5.63); the expected 40 Mpc/h end is
  z99 = 5.5 ± 0.15. **Base relaunched 2026-10-19 20:52 with `F6=0.11`**
  (job 42061340; the cancelled f6 = 0.135 base removed). `precheck-post`
  running (igm_diag 42061305, summary 42061306:
  `$RUNS/rt512cal256/igm/summary.md`, done 21:05): the IGM of the grid
  against the data (ratio in brackets):

  | f6 | τ_es | ṅ(5.4) [log] | Γ(5.4) | Γ(5.1) | ⟨F⟩(5.4) | ⟨F⟩(5.1) | λ(5.4) | λ(5.1) |
  |---|---|---|---|---|---|---|---|---|
  | 0.1 | 0.0548 (+0.1σ) | 50.74 | 0.190 (0.51×, x_V = 0.98) | 0.403 (0.79×) | 0.043 (0.5×) | 0.168 (1.2×) | 5.9 (1.2×) | 21.0 (2.3×) |
  | 0.135 | 0.0614 (+1.1σ) | 50.87 | 1.072 (2.9×) | 1.339 (2.6×) | 0.265 (3.3×) | 0.353 (2.5×) | 39.2 (8.1×) | 60.5 (6.7×) |

  (f6 = 0.08 and 0.06 are unfinished at z = 5.1: Γ 0.16× and 0.07×.)
  f6 = 0.11 sits between: at z = 5.1 Γ ≈ 1.0–1.2× and ⟨F⟩ ≈ 1.4× the
  data, ṅ_ion ≈ 0.4 dex below Becker+21 as in `docs/fesc_evolution.md`;
  λ_mfp stays 2–3× the data after overlap (the known resolution excess,
  §5–6 there).
- **The f6 = 0.11 base's check (2026-10-20 04:05, z = 7.75, x_V = 0.300,
  7.2 h; 0.2c from z = 7.94):** z at x_V = 0.05, 0.1, 0.2, 0.25, 0.3 is
  11.32, 10.28, 8.42, 7.98, 7.75 against 10.94, 9.79, 8.26, 7.88, 7.66
  interpolated (in ln f6) between the 256³ f6 = 0.1 and 0.135 runs: the
  40 Mpc/h box ahead by 0.4–0.5 early, 0.1 by x_V = 0.3, as the 0.135
  anchor was. On track for z99 ≈ 5.5. **Siblings launched 04:08** from
  this base (the cancelled second launch's partial outputs removed, 73 +
  90 + 88 + 74 GB): `reion512_rays_caseA` 42070978, `_m1` 42070979,
  `_otvet` 42070980, `_otvet_split` 42070981, `_otvet_screen` 42070982,
  `_otvet_cone` 42070983; `params.txt` checked (f_esc = 0.11, the ST
  table; the method or recombination keys the only differences).
- **Base done 2026-10-21 01:00** (job 42061340, n3476; 28 h 10 min wall,
  99 hydro steps, 5225 RT substeps, peak RSS 475 GB; `DONE` at z = 4.99;
  the ray pool guard never fired; 281 GB with the last checkpoint).
  Cost (`timing.txt`): RT 16.3 h (ray_tracing_1 6.4 h + ray_tracing_3
  5.8 h + physics 3.1 h), PM 6.3 h (the 2048³ mesh, 230 s per step), I/O
  4.4 h, halos 0.6 h, P(k) 0.5 h, hydro 0.2 h. Against the 2026-10-11
  case-B rays (8.6 h): the schedule's 0.5c end, the PM and twice the
  steps. **History** (`reion_history.py`, volume-weighted): z10 = 10.28,
  z25 = 7.98, **z50 = 6.92**, z75 = 6.27, **z90 = 5.95**, **z99 = 5.59**,
  z99.9 = 5.46, **τ_es = 0.059** (+0.7σ); mass-weighted z50 = 7.33, z99 =
  5.62. The end is 0.09 above the z = 5.5 target (the 256³ interpolation
  put the 20 Mpc/h box at 5.63; the 40 Mpc/h box ended 0.04 earlier, not
  0.1 later). Against `fesc512_b2.5` (z50 = 7.11, z99 = 5.51, τ = 0.056):
  a later start and midpoint, the same end to 0.1. IGM statistics: job
  42100957 (`$RUNS/rt_methods_512/igm_base/`). The automatic post job
  42100693 (stills, movie).
- **The checkout moved (2026-10-21 01:10):** another session checked out
  `split-on-entry` in `NewRadHydroCode/`. The suite's jobs resolve
  `build/radhydro` there at start, so the suite's binary (built
  2026-10-18 20:28 from `rt-suite-512`) was copied to
  `$RUNS/rt_suite512_bin/radhydro` (with `COMMIT`, `README`) and the
  three queued closure jobs were resubmitted with `EXE=` that path:
  `_otvet_split` 42101054, `_otvet_screen` 42101055, `_otvet_cone`
  42101056 (the running three keep their loaded binary; a resubmission
  after a failure must use the copy). This thread's docs work continues
  in the worktree `$RADHYDRO/worktrees/rt-suite-512`.
- **The base's IGM (2026-10-21, `igm_diag.slurm` 22 min + `fesc_summary.py`;
  `$RUNS/rt_methods_512/igm_base/`), next to `fesc512_b2.5` (128-box
  table, 512³ particles, 0.2c, case A + RR; `docs/fesc_evolution.md` §4);
  ratio to the data in brackets; Γ is the mean over x_HI < 10⁻² as in that
  table, the PR #48 median estimator (G_medx, the neutral volume as zero)
  in the last column:**

  | z | run | x_V | Γ_HI [10⁻¹²] | λ_mfp [pMpc] | ⟨F⟩ | A | Γ_medx/obs |
  |---|---|---|---|---|---|---|---|
  | 5.9 | `reion512_rays` (f6 = 0.11, this suite) | 0.918 | 0.205 (1.36×) | 3.9 (3.6×) | 0.023 (2.0×) | 1.41 | 1.05 (z = 5.98) |
  | | `fesc512_b2.5` | 0.924 | 0.237 (1.6×) | 3.2 (2.9×) | 0.022 (1.9×) | 1.40 | |
  | 5.4 | `reion512_rays` | 0.9999 | 0.462 (1.24×) | 19.0 (3.9×) | 0.149 (1.9×) | 1.82 | 1.10 (z = 5.49) |
  | | `fesc512_b2.5` | 0.997 | 0.371 (1.00×) | 9.4 (1.9×) | 0.090 (1.1×) | 1.12 | |
  | 5.1 | `reion512_rays` | 1 | 0.721 (1.42×) | 37.0 (4.1×) | 0.259 (1.8×) | 2.09 | 1.28–1.45 (z = 5.25–4.99) |
  | | `fesc512_b2.5` | 1 | 0.493 (0.97×) | 16.3 (1.8×) | 0.155 (1.1×) | 1.14 | |

  ṅ_ion = 10^50.73–50.82 at z = 5.9–5.1 (0.4–0.75 dex below Becker+21).
  Reported only (f6 not retuned): Γ is 1.2–1.4× the data by the mean
  estimator (1.05–1.1× by the median one at z ≥ 5.5, rising to 1.45× at
  z = 5), ⟨F⟩ 1.8–2.0× and λ_mfp 3.6–4.1× the data, i.e. about 2× the λ
  excess of `fesc512_b2.5` at the same Γ: the Sheth–Tormen sources with
  the schedule's 0.5c end give a more transparent post-overlap IGM at
  this resolution (the faint 1.3×10⁸ M☉ halos ionise the voids early;
  the 1024³ particles on the 2048³ mesh do not add Lyman-limit opacity,
  the open item of `docs/fesc_evolution.md` §6).
- **M1 done 2026-10-21 04:52** (job 42070979, 14 h 32 min, peak RSS
  367 GB; RT 6.7 h, PM 6.2 h) and **OTVET thin done 05:08** (42070980,
  14 h 45 min, 373 GB; RT 6.8 h). Histories (V-weighted): M1 z50 = 6.93,
  z90 = 5.98, z99 = 5.67, τ = 0.0593; OTVET 6.92 / 5.99 / 5.64 / 0.0594;
  the rays 6.92 / 5.95 / 5.59 / 0.0591: the same midpoint, the moment
  methods end 0.05–0.08 later. Running: the case A + RR rays (z = 5.60 at
  22 h), `_otvet_split` (z = 9.9), `_otvet_screen` (started 05:10);
  `_otvet_cone` queued.
- **The Γ spikes and the continuous schedule (2026-10-21 morning).** The
  median Γ_HI of the ionised cells (and Γ_V) jumps at every switch of the
  ĉ schedule, in the rays and M1 alike: ×1.9 at step 52 (0.1 → 0.2c,
  z = 7.94), ×1.46 at step 63 (0.2 → 0.3c, z = 6.89), ×1.71 at step 74
  (0.3 → 0.5c, z = 6.25), then a relaxation over 3–5 steps: the photon
  reservoir n_γ ≈ ṅ λ/ĉ of the old speed is drained at the new one
  (Γ = σ ĉ n_γ; the steady state σ ṅ λ is ĉ-independent; no photons are
  created). Built: `c_reduced_schedule_interp = 1` (ĉ linear in x_HII,V
  between the plateau midpoints, `docs/production_run.md` §1;
  `make_production.py --c-schedule-interp`; the `c_schedule` test's
  third check; 4/4 tests on klone, commit df3f26a; the binary
  `$RUNS/rt_suite512_bin/radhydro_interp`). **User decision: rerun the
  whole suite with the continuous schedule, overwriting the step-schedule
  runs; the base first, checked, then the six siblings.** The step-schedule
  set's record: the histories and IGM tables above, the partial movie
  `$RUNS/rt_methods_512/compare_partial.mp4` (rays, M1, OTVET, case A + RR
  to z = 5.2) and `igm_base/`; its runs are overwritten. The four running
  jobs (case A + RR at z = 5.2 after 27 h, split, screen, cone) cancelled
  at 09:55; **base relaunched 09:56** (job 42114332; `MAKE_EXTRA="--c-schedule-interp 1"
  EXE=$RUNS/rt_suite512_bin/radhydro_interp`, submitted from the
  worktree so the job's scripts are the branch's). Every later phase:
  the same `AM_PARAMS`, `F6=0.11`, `MAKE_EXTRA`, `EXE`.
- **The continuous base's check (2026-10-21 17:56, z = 7.70, x_V = 0.305,
  5.1 h):** ĉ rose from 0.1c at x_V = 0.125 by ≈ 0.0045c per step to 0.169c
  at x_V = 0.30 (the step schedule would have jumped to 0.2c at 0.25); no
  spike: Γ_V 2.92 → 3.07 → 3.36 ×10⁻¹⁴ over steps 50–52 (the step base:
  2.86 → 5.43); z at x_V = 0.05, 0.1, 0.2, 0.25, 0.3 = 11.32, 10.28, 8.46,
  8.02, 7.72 against 11.32, 10.28, 8.42, 7.98, 7.75 of the step base.
  **Siblings launched 18:00** (the step-schedule runs removed, 985 GB):
  `_caseA` 42132367, `_m1` 42132368, `_otvet` 42132369, `_otvet_split`
  42132370, `_otvet_screen` 42132374, `_otvet_cone` 42132375, all with
  `c_reduced_schedule_interp = 1`, f6 = 0.11 and the `radhydro_interp`
  binary (checked). Another session's `conserve-test` job holds one of
  the account's five nodes.
- **Continuous set, M1 and OTVET thin done 2026-10-22 03:5x** (9 h 47 min
  and 9 h 56 min; peak RSS 367 / 373 GB). Histories: M1 z50 = 6.95, z90 =
  5.97, z99 = 5.66, τ = 0.0594; OTVET 6.94 / 5.98 / 5.64 / 0.0594, within
  0.02 of the step-schedule runs (6.93 / 5.98 / 5.67 and 6.92 / 5.99 /
  5.64): the continuous ĉ changes the history by nothing measurable. Cost:
  the RT the same (6.6–6.8 h) but the PM 1.65 h against 6.2 h in the step
  set (60 against 230 s per step, M1 on the same node n3484 both times):
  the step set's binary (`rt_suite512_bin/radhydro`, built 2026-10-18 in
  the main checkout) was linked against the single-threaded FFTW because
  that checkout's `build/CMakeCache.txt` of 2026-10-12 still named
  `fftw-3.3.10-float` (`FFTW3F_OMP_LIBRARY-NOTFOUND`), so the 2048³ PM
  FFTs ran on one thread; the worktree's fresh build (`radhydro_interp`)
  has `libfftw3f_omp`. The probe's 220–235 s per PM step was this too.
  The continuous set is consistent within itself (one binary); the
  cost table of the report uses it.
- **Continuous set: OTVET split done 2026-10-22 05:00** (10 h 38 min;
  z50 = 6.94, z90 = 5.98, z99 = 5.64, τ = 0.0594; RT 7.5 h) and **the base
  done 12:41** (job 42114332, 23 h 52 min, peak RSS 475 GB; RT 16.4 h, PM
  1.9 h, I/O 4.4 h; `DONE` at z = 4.99). Base history: z10 = 10.28, z25 =
  8.02, **z50 = 6.94, z90 = 5.94, z99 = 5.58**, z99.9 = 5.46, **τ_es =
  0.0591**, within 0.02 of the step-schedule base. Across the former
  switch points Γ_V now moves by 4–5 % per step (7.62 → 7.96 ×10⁻¹⁴ at
  step 63, 1.24 → 1.29 ×10⁻¹³ at step 74) instead of ×1.46 and ×1.71. IGM
  diagnostics: job 42163385 (`$RUNS/rt_methods_512/igm_base_interp/`).
  Running: case A + RR (z = 5.54 at 19 h), screen (z = 5.24), cone
  (z = 5.38). **Its IGM** (`igm_base_interp/`, done 13:05): the same as
  the step base's at every snapshot after z = 5.98 (Γ_medx/obs 1.06, 1.06,
  1.09, 1.28, 1.45 at z = 5.98, 5.70, 5.49, 5.25, 4.99; ⟨F⟩ 1.76–2.03×;
  λ 2.4–4.3×), but at the z = 6.20 snapshot Γ_medx is 0.118 against 0.153
  in the step base, whose snapshot there sat inside the 0.3 → 0.5c spike:
  the continuous schedule removes a 30 % artefact from that snapshot and
  changes nothing after relaxation.
- **OTVET screen done 2026-10-22 13:59** (10 h 08 min, peak 370 GB; z50 =
  6.96, z90 = 6.01, z99 = 5.68, τ = 0.0596) and **OTVET cone done 14:34**
  (10 h 35 min, 376 GB; z50 = 6.94, z90 = 5.96, z99 = 5.60, τ = 0.0594;
  RT 7.4 h of which the cone tensor 0.5 h). **Case A + RR rays done
  18:50** (24 h 51 min, peak 483 GB; z50 = 6.98, z90 = 5.97, z99 = 5.61,
  τ = 0.0595; RT 17.7 h, only 1.04× the case-B rays' wall time against
  1.67× in the 2026-10-11 set: with `recomb_rad_cell_onspot = 1` most
  recombination photons are absorbed on the spot and the pool guard never
  fired). **The continuous set is complete** (7 runs, 1.40 TB with one
  checkpoint each: 281 + 284 GB the ray runs, 167 GB each moment run;
  /gscratch/astro at 96 %, 2.0 TB free). Analysis jobs submitted 19:05:
  `rt_suite512.sh post` (42179001: `rt_methods_runs.py`, the seven-run
  movie, `igm_stats.py` on every run into `$RUNS/rt_methods_512/`),
  `gamma_power.py --field gammaHI_avg` (plain and `--clip 3`), the
  last-substep field for comparison, and `rt_methods_runs.py --gamma-field
  gammaHI_avg` (42179002, `logs/rt512_gamma_avg.slurm`), and the paper
  figures `tools/analysis/rt_suite_figures.py` (42179003: maps of x_HII and
  Γ_HI at x_V = 0.5, 0.8, 0.97 (and 1 for Γ), the 3D P(k) of both fields
  and r(k) against the case-B rays; `figures/` and `figures_clip3/`).
- **Report written 2026-10-22: `docs/rt_suite_512.md`** (configuration,
  the first launch and the table change, the probe, cost, histories, Γ
  maps and PDFs, P(k) and r(k) of x_HII and Γ against the rays, the IGM
  table, the movie `docs/movies/rt_suite_512.mp4`, conclusions and what
  differs from the first set; figures `docs/figures/rt_suite_512_*`).
  Headline: histories method-independent to 0.1 in z (z99 = 5.58–5.68,
  τ = 0.059); M1 the outlier (fronts decorrelated at k ≈ 1 h/Mpc, no
  proximity zones, 25× too little large-scale P_Γ after overlap); OTVET
  thin 11–14× too much P_Γ after overlap, removed by split/screen/cone
  (0.7–1.9× the rays with r = 0.92–0.96); the cone the best match to the
  rays overall; case A + RR within 5 % of case B in Γ and r ≥ 0.99 at
  k ≤ 2 h/Mpc; Γ within 10 % of Gaikwad at z ≥ 5.5 for every method,
  λ_mfp 3.5–5× and ⟨F⟩ 1.9–2.1× the data for all. New tool
  `tools/analysis/rt_suite_figures.py`. Ordering changes from the first
  set: the moment methods now end slightly *later* than the rays (the
  schedule's 0.5c end), and recombination radiation costs 4 % instead of
  67 % (`recomb_rad_cell_onspot = 1`).
- `origin/main` merged into the branch 2026-10-22 (one STATUS conflict);
  the fast suite on klone 145/145 (job 42184776, 38 min). PR opened.
- **2026-10-26, after the repository move:** `origin` re-pointed, the
  branch reset to the re-created `origin/rt-suite-512` (no unpushed
  commits), the new `main` (the Fortran split) merged, the submodule
  `reference/fortran` initialised; PR #2 on the public repository. **The
  live Fortran tests had been broken on klone since 2026-10-23:** the
  conda-forge gcc/gfortran 15 compilers installed into the shared `radray`
  env (for MUSIC) are exported by conda's activation as `CC`/`CXX`/`FC`,
  and the harness Makefiles' `$(FC)` then built PIE objects that cannot
  link the static FFTW ("relocation R_X86_64_32S ... recompile with
  -fPIE"). Fix: `tools/hyak/env.sh` exports the module's gcc 13 `CC`,
  `CXX`, `FC` after the activation (commit 5c4c6c5), **and** the stale
  `reference/fortran/harness*/build` directories must be removed once
  (objects from gfortran 15 with compressed debug sections the gcc 13
  linker rejects: "file not recognized"). With both, the fast suite is
  145/145 (137 in job 42408423 plus the 8 `fortran_live` tests rerun on a
  node, job 42409410). Other checkouts built after 2026-10-23 need the
  same cleanup. Merged with `main` the same day: the `zoom-ics` branch had
  fixed the same breakage by restoring every `CONDA_BACKUP_*` variable
  after the activation (above, 2026-10-23); `env.sh` now does both, the
  restore and then the explicit gcc 13 paths.

## Done 2026-10-18: `gammaHI_avg` and the 512³ suite's launch script (branch `claude/sleepy-feynman-dx6ic2`)

- **`gammaHI_avg`** (`fields`, `movie_fields`; `docs/igm_diagnostics.md`,
  `docs/movies.md`): Γ_HI averaged over the hydro step's RT substeps,
  weighted by the substep length, accumulated in double after every
  substep's physics (`Simulation::gamma_avg`, `gamma_avg_begin/add/field`
  in `rt.hpp`, hooked in `radiative_transfer`); the step average in the
  snapshots, the running average in frames written inside a step. Output
  only (every other file byte-identical), thread-independent, serial RT
  only (rays and the moment methods; `rt_backend = amrex` refuses it).
  `movie_every_substep = 1` writes a frame after every RT substep (tests).
  Tools: `gamma_power.py --field gammaHI_avg`, `rt_methods_runs.py
  --gamma-field gammaHI_avg`. Tests `gamma_avg_rays`, `gamma_avg_m1`
  (`tests/gamma_avg_check.py`: the mean of the per-substep frames, the
  step field against the last frame, 1 against 2 threads, with against
  without the field).
- **`tools/hyak/rt_suite512.sh`**: the uniform 512³ rerun of every RT
  method with the user's decisions of 2026-10-18 (`docs/PLAN.md`): phases
  `probe` (a few steps at the 2048³ PM mesh, peak memory and PM time),
  `base` (the ray run, case B), `siblings` (the case A + RR rays, M1,
  OTVET thin, split, screen, cone, through the existing sibling scripts)
  and `post`; one checkpoint kept (`RESTART_KEEP`);
  `OVERWRITE=1` removes the old directories of the same names; never
  reuses an old `params.txt`; the disk estimate in its header.
- Decisions recorded in `docs/PLAN.md`: the 512³-calibrated luminosities
  kept, cooling suppression 200 and no sink (a serial-path sink later),
  overwrite, no dark matter in the outputs, case B as the suite's default
  with one case A + RR ray run; the disk estimate.

## 2026-10-17: the unified RT-methods suite, assessed (branch `claude/sleepy-feynman-dx6ic2`)

**`docs/PLAN.md`, "Unified RT-methods suite".** The user's target: every
RT method at the same motivated ĉ, 512³, the same f_esc, ideally with
AMR, plus flux-limited diffusion. Against it: the moment methods exist
only in the serial code (no MPI, no AMR); the AMReX backend has no
recombination radiation, so the AMR production runs are case B while the
method comparison was case A + RR; the 512³ sets so far differ in ĉ (0.2
against 0.1) and f_esc (constant 0.23 against the falling law of
`fesc-evolution`, since confirmed at 512³ and merged, PR #45); the ĉ study of
`docs/production_run.md` §9 covers the history but not the post-overlap
Γ; FLD does not exist and is not an isotropic Eddington tensor (the flux
is slaved to ∇N; it needs an implicit solver). **Decided the same day
(user): the default ĉ is a schedule on x_HII,V**, implemented by another
thread as `c_reduced_schedule` (PR #46) and revised on 2026-10-18 to 0.1c
below 0.25, 0.2c to 0.5, 0.3c to 0.75, 0.5c after. Proposed order:
the schedule's check against full c (thread A, two runs; #42, #44, #45
and #46 are in `main` as of 2026-10-18, and #43, AMR gravity, is not
needed for the uniform suite); FLD in
the serial moment framework (thread B) and the uniform 512³ suite of all
methods at one ĉ, f_esc and recombination treatment; then the moment
methods, FLD and `recomb_rad` on the AMReX hierarchy (thread C) and the
suite with two levels. Five decisions are listed for the user there.

## Done 2026-10-26: the Fortran split for a public repository (branch `fortran-split`)

Hy Trac agreed to this repository being public with his code removed.
`docs/fortran_split.md` is the plan and the record. The tree: his original
(`reference/Radhydro`), the harness sources, Makefiles, run scripts and
`PATCHES.md`, `harness_common`, and the two Fortran test helpers moved to
the **private** repository `astromcquinn/RadHydro-fortran` (with their
history, 20 commits), carried here as the submodule `reference/fortran`;
the stored `outputs*` stay. CMake: `RADRAY_FORTRAN_DIR` and
`RADRAY_HAVE_FORTRAN_REF`; the live gfortran comparisons exist only with
the submodule, the stored-reference comparisons always. The workflows
populate the submodule from the Actions secret `FORTRAN_TOKEN`. CLAUDE.md
rule 1, README, `reference/README.md` and the path mentions updated.
Verified in the cloud container: the fast suite with the reference absent
and the `fortran` tests with it present. **Done the same day (§3b of the plan):** the
private repository created and filled, #61 merged, the old repository
renamed `NewRadHydroCode-private` (the archive), and this public
`astromcquinn/NewRadHydroCode` created from the scrubbed history (42
branches, `main` db2f4b4); the open PRs re-opened as #1 (`zoom-ics`) and
#2 (`rt-suite-512`). Every pre-move clone must be re-pointed (§3b). Left
for the user: the `FORTRAN_TOKEN` secret.

## Done 2026-10-23: MUSIC on klone (user)

`tools/hyak/setup_music.sh` ran on a klone login node: `$RADRAY_SW/music/MUSIC`
built (cosmo-sims/MUSIC, the radray conda env with gsl, hdf5, the double
FFTW and camb), `tools/ics/music/test32.conf` ran, and the CAMB table of
`camb_transfer.py` (the Cain et al. 2026 cosmology at z = 300) is at
`$RUNS/ics_test/camb_z300.dat`. Thread D of `docs/zoom_turbulence.md` §6
(the MUSIC converter) is unblocked; the configs for the C26 box and the
Z3 zoom are in `tools/ics/music/`.

## Done 2026-10-29: the AMReX RT's checkpoint and restart with a partial refined region (branch `claude/modest-mendel-8k29sb`)

Found by Stage G's rank and restart tests once they ran into the smoke
problem's RT steps (`docs/stage_g.md` §3, "Found on the way, and
fixed"): (1) the checkpoints of 1 and 3 ranks listed a refined level's
rays in different orders (AMReX chops the refined grids by the rank
count); now gathered by layout-independent order boxes and sorted;
(2) the round trip of a refined level's rays through the base-unit
checkpoint recomputed `dr`, which the kernel advances separately; the
checkpoint (version 9) keeps it, and `amrex_rt_restore_levels` rebuilds
the RT levels of the checkpoint at the restart and moves the rays down
with it; (3) `TF` (tau, `fgam`) was never initialised, and
`exchange_deposits` read the parents' `fgam` of the "previous substep"
from it in the first substep after a level was built (first RT step,
regrid, `remap`, restart): now 0 when defined, carried through a
`remap`, and every level's `fgam` saved in the checkpoint's level
directory. The hydro's push-down reference (`Level_0_prev`) is saved
too (not needed by these tests). Checked: 1 and 3 ranks byte-identical
through steps 13–15, restarts from step 13 bit-identical with
`pm_level_solve` and with `pm_gas_levels`; nightly tests
`amrex_pm_level_solve_rt_ranks`, `amrex_pm_level_solve_rt_restart`.

## Done 2026-10-22: Stage G, the level Poisson solve on the hierarchy (branch `claude/modest-mendel-8k29sb`)

`pm_level_solve = 1` (`docs/stage_g.md`; default 0; acts only with
`amrex_max_level > 0`, needs `amrex_state = 1`): the particles live on
the finest level covering them (one `ParticleContainer` with the
hierarchy's levels, `Redistribute` by level after every drift and regrid),
every level deposits its particles and gas on its own mesh (its gas boxes
times `pm_refine`, int64 fixed point with per-level bits), the deposits
are restricted onto the parents with the [1, 3, 3, 1]/8 stencil (the
parent CIC's spectrum: the plain mean of the children made the coarse
source NGP-like, 5–8 % far-field force errors), level 0 keeps the FFT
(bitwise the Stage E level when no refined level exists) and every
refined level solves lap φ = (2a/3)(ρ − mean) with AMReX MLMG
(`MLPoisson`, Dirichlet values from the parent's potential, a fixed
number of V-cycles, the smoother as the bottom solver, the multigrid depth
fixed by the blocking factor: every operation per cell, so the solve is
bitwise rank- and layout-independent); the 4-point gradient, the DM and
gas kicks per level, the kicked momenta averaged down. `pm_gas_levels`
stays as the comparison. `pm_mlmg_iters` (20), `pm_mlmg_tol` (1e-10),
`pm_mlmg_verbose`; `step_timers = 1` prints the iterations and residual
per level. AMReX built with its linear solvers (`AMReX_LINEAR_SOLVERS=ON`,
the `LSOLVERS` CMake component; klone: `tools/hyak/build_amrex.sh` →
`amrex-26.10-mlmg`). More particles than base-mesh cells are allowed
(`PMConfig::dm_mass_ratio`).

* **Validation** (`ctest -L level_solve`, 10 tests + the nightly T1, all
  passing on the 4-core VM): the single-particle force against Ewald on
  a 32³ state with level 1 everywhere (the uniform `pm_refine = 2` mesh at
  every distance; its forces on 16³ random particles match the uniform
  backend's to 3.7e-7: the same discrete problem), with level 1 over a
  16³-cell region and with two nested levels (the finest level's
  resolution inside, 0.6 % at 8 cells across the boundary, the base
  mesh's own 0.9 % beyond); no self-force (< 4e-6); momentum conserved to
  2e-9 with levels over the whole box, 5e-4 with a region (the Dirichlet
  boundary); the refined-everywhere 16³ run matches the uniform 32³ run
  as `pm_gas_levels` does (ρ 2.7e-3, momenta 7.5e-3, particles 1.0e-4
  cells); 1, 2 and 3 ranks byte-identical and bit-identical restarts with
  two levels over half the box for `pm_refine` 1 and 2; the identity
  without refinement.
* **T1** (`tests/pm_zoom_t1_check.py`, nightly `amrex_pm_zoom_t1`, 3 min
  on 2 ranks; `docs/stage_g.md` §4): a 32³ base with two levels over the
  central eighth and the level solve (B), the same hierarchy with the
  uniform 128³ mesh (C), both with 128³ particles, against the uniform
  128³ run (A), 10 Mpc/h, z = 100 → 5, gravity and uniform gas. C's
  particles are A's to 6e-3 fine cells (the fine mesh everywhere); B's
  are within 0.14 cells rms in the inner half of the region, 0.30 over
  the region and 0.84 outside: the coarse base's resolution carried into
  the region by the infalling matter, not the solver's (the
  refined-everywhere test is 1e-4 cells). All 12 of A's halos above 128
  particles in the region are found in B within 0.5 cells, 11 within 25 %
  in mass (two at the region's edge at 0.64 and 0.75); the density PDF
  fractions above overdensity 1 and 10 agree to 10 % and 4 %.
* **klone profile** (2026-10-24, one node, 24 × 8, `docs/stage_g.md`
  §5.1; the build job's 311 AMReX tests all pass): 128³ with two levels
  over the central eighth (levels of 3.0 M and 16.8 M cells), 10 steps:
  the level solve's PM 0.17 s per step against 0.27 s for the uniform
  512³ mesh of `pm_gas_levels`; the step 1.5 s in both, dominated by the
  hydro hierarchy (1.2 s); unrefined 0.23 s. It showed level 1 (144
  cells wide, a 9³ bottom grid) stalling at the 20-cycle cap (4e-7):
  fixed with `pm_mlmg_bottom_sweeps` (default 64; reproduced here: 20
  cycles → 8, 5.6e-7 → 3.5e-11, the solve 2.2× faster).
* **Timing on the VM** (`docs/stage_g.md` §5; the 4-core VM, 2 ranks × 2 threads,
  128³ gas and particles, two levels over the central quarter width,
  level 2 of 2.1 M cells): the level solve adds 1.0 s per step to the
  base PM (0.4 s; the two MLMG solves 0.56 s, 16 and 7 V-cycles to 4e-11),
  the uniform 512³ mesh of `pm_gas_levels` 9.1 s (its FFT 4.4 s); the
  hydro hierarchy costs 7.5 s per step in both. The klone profile at the
  central eighth (level 2 of 17 M cells, too much for this VM's memory)
  is `tools/hyak/pm_level_solve_profile.slurm`, ready to submit.
* **Follow-up (2026-10-27, branch `claude/modest-mendel-8k29sb` after
  PR #7):** the bottom solve's sweeps scale with the bottom grid's width
  (at least width² on a rectangular level, 81 for the 144-cell level of
  the klone profile, confirmed cycle by cycle with `pm_mlmg_verbose`);
  a warning when a level ends at `pm_mlmg_iters` above 1e-6;
  `pm_level_solve_table.py` ends the levels block at the hydro timers.
  The klone re-run (2026-10-28) confirms the convergence (level 1: 8
  cycles to 1.5e-11) but the level solve took 0.146 s per step against
  0.124: the 64-sweep floor of PR #7 made level 2 (bottom width 2) pay
  for sweeps it does not need, so the floor is now AMReX's 8 and only
  wide bottom grids get width² sweeps; the profile job takes `EXTRA` for
  `pm_mlmg_verbose = 1` to time the bottom solve itself.
* **Resolved (2026-10-28, `docs/stage_g.md` §5.1):**
  - **The level solve's cost.** MLMG's own timers (24 × 8, one node):
    level 1 0.070 s per solve, of which the bottom 0.045 s (81 sweeps ×
    8 cycles at ~70 µs per sweep on a 9³ grid: boundary fills and kernel
    launches); level 2 0.054 s, its bottom 0.0008 s with the floor of
    8. The level solve is 0.122 s per step (0.136 in a second run, the
    same code): the cost of 7faad08 (0.124, level 1 stalled at 4e-7) with
    level 1 at 1.5e-11. a28d87c's 0.146 was level 2's 64-sweep floor
    (~27 ms per solve). New key `pm_mlmg_bottom_scale` (⌈scale ×
    width²⌉, default 1, unchanged results): scales 0.5–0.15 save bottom
    sweeps but cost more V-cycles (level 1 0.071–0.095 s per solve, 13
    sweeps reach the 20-cycle cap at 9e-9), so width² stays; the key is
    for measuring the zoom's wide bottom grids. Padding the PM mesh is
    not worth it for 0.045 s of a 1.5 s step.
  - **The 1.6 s per step of the second run** was `t_io`: one step
    directory and a 1 KB `stats.txt` on `/gscratch/astro` (93 % full),
    whose metadata latency swings from 0.4 ms to over 1 s from minute to
    minute (the same binary, node and 24 ranks: 1.3–3.5 s per step on
    `/gscratch/astro`, 0.03 s on `$TMPDIR`; 4 against 24 ranks make no
    difference). Not the build (the binary links gcc 13 and ompi 4.1.6
    only; the gather is 0.13 s per run in both jobs). Without the I/O the
    runs agree (level_solve 1.46–1.52 s, uniform 0.20–0.21 s per step).
    `pm_level_solve_table.py` prints `io` and the step without it;
    `LOCAL=1` runs the profile in `$TMPDIR`.
* **Open:** the zoom itself needs WP1/WP2
  (multi-mass particles tag the levels). The composite solve is not
  planned (user decision 2026-10-23, `docs/PLAN.md`): the level solve of
  Enzo and RAMSES is enough unless the zoom's boundary misbehaves.

## Done 2026-10-22: zoom-in turbulence plan; PR audit (branch `claude/epic-cannon-5laltb`)

* **Plan:** `docs/zoom_turbulence.md`: refine one region of the 40 h⁻¹ Mpc
  base to ≥ 1024³ cells at 0.3–1.2 kpc/h (C26's requirement for
  reionization-driven turbulence), with hierarchical zoom ICs, levels
  tagged by particle mass class, multigrid gravity on the hierarchy
  (Stage G, now a prerequisite: the uniform `pm_refine` mesh stops at
  20 kpc/h), rays into the zoom (the HEALPix cap `lside_max = 13` blocks
  splitting below r/8192, 1.2 kpc/h at 10 Mpc/h), a preheating floor,
  diagnostics, the ladder Z1–Z4, cost estimates (Z3 ≈ 10⁵ core-hours,
  days on the owned klone cores; the suite a few 10⁶ for a proposal) and
  MHD afterwards (kinematic induction with constrained transport first).
  Decisions needed from the user: its §9. Request recorded in
  `docs/PLAN.md`.
* **Open PRs and branches (2026-10-22, against `main` at 1132b74):**
  - PR #47 `moments-amrex` (moment RT on the backend, 25 commits, +4243):
    no CI check recorded; conflicts with `main` in `apps/radhydro.cpp`,
    `config.hpp`, `rt_backend.hpp`, `src/amrex/rt_level.cpp`,
    `rt_level_stub.cpp`, `src/rt_backend.cpp` (PRs #48 and #50 landed after
    its last merge of `main`). Needs a conflict resolution and a CI run
    before it can merge.
  - PR #49 `claude/sleepy-feynman-dx6ic2` (gammaHI_avg, `rt_suite512.sh`,
    the unified-suite plan; CI green): conflicts only in `docs/PLAN.md`.
  - Branch `rt-suite-512` (no PR, 33 commits, contains PR #49 plus
    `c_reduced_schedule_interp`, `docs/rt_suite_512.md`, the suite's
    launch and status): conflicts only in `docs/PLAN.md`. It supersedes
    PR #49: one PR from `rt-suite-512` (and closing #49) is the simplest.
  - Branch `claude/kind-wozniak-4fiw74` (docs only, 2026-10-11, the
    "thread 10" planning that `rt-methods-512` carried out): stale, can be
    deleted.
  - Every other remote branch is merged.

## Done 2026-10-22: two refined levels rank-independent (branch `rank-independent-deposits`)

The open item of 2026-10-16 is fixed. Two refined levels differed between
rank counts from about step 8 (relative 1e-10). It was a dependence on the
fine levels' box layout, which AMReX chops by the rank count (level 1 of
the 8-source test: 1, 2, 4 boxes for 1, 2, 3 ranks; on one rank, fine boxes
of 16 instead of 32 cells also changed the result from step 6): the
deposits a fine level's rays leave in ghost cells outside the level were
summed per fine box, and each box's partial sum was divided (by 8, or the
`conserve` weight) and rounded before the boxes' sums were added in the
parent. Now the raw int64 sums are added in the parent and divided or
weighted once per parent cell. 1 rank (fine boxes 32 or 16) and 2 and 3
ranks give byte-identical outputs (all 51 files of the 8-source two-level
run). New nightly CTest `amrex_rt_amr_layout` (16³, two nested levels; 1 rank
with two box sizes, 2 and 3 ranks; ~18 min). `ctest -L amrex -LE nightly`
183/183 on klone. Refined results change in the last digits.

## Done 2026-10-22: `fesc512_b2.5_amr` against `fesc512_b2.5_uniform` (branch `amr512-analysis`)

`docs/stage_f.md` §4 (results, cost, figures `docs/figures/amr512_*`,
movie `docs/movies/amr512.mp4`); the cost also in `docs/zoom_turbulence.md`
§7 (on the zoom-plan branch `claude/epic-cannon-5laltb`, PR #52).
Analysis jobs `igm_diag.slurm` (13 min) and `fesc_post.slurm` (13 min;
now takes `REF`/`REFLAB`/`REFTITLE`/`NEWTITLE`, `SPREAD=` for no third
run); `fesc_summary.py` for the tables.
* **IGM:** two levels above 8 ρ̄ / 64 ρ̄ (19.5 kpc/h cells, ≥ 6 % more
  cells at z = 5) end reionization 0.1 later (z99 5.16 against 5.27),
  lower Γ_HI by 10–17 % and λ_mfp by 20–33 % at fixed z (≈ 10–20 % at
  fixed Γ), raise the relative P_Γ by 1.3–1.8× at k ≤ 5 h/Mpc with the
  same pattern, and keep self-shielded specks in the ionized gas. The sink
  takes 1.0 % of the gas (0.012 % unrefined).
* **Cost:** 2.6× the step time (11.3 h against 4.3 h on 5 nodes; 3–4× per
  step after z = 6): the RT 3.7× (2.9× the rays, born at the finest level
  where the sources are), the hydro 46× (FillPatch, refluxing and the CFL
  reduction: per-box overhead of small scattered boxes on 119 ranks), a
  typical rank 39 GB against 17 GB. Checkpoints at `restart_every = 1`
  cost 760 s each (290 s unrefined) and were 62 % of the last job's 23.2 h.
  Wall-clock of the refined run 37.5 h over three jobs (two crashes, a
  9.5 h hang); core-hours 10 900 (steps) / 36 000 (wall) against
  4 100 / 12 900.
* **Open:** the λ excess at fixed Γ is only partly removed by this
  refinement (`docs/fesc_evolution.md` §6 remains to discuss); the
  per-box hydro overhead (a larger `amrex_max_grid_size` / blocking
  factor, or fewer ranks for the fine levels) before the next refined
  production run; the refined cell count per level is not logged
  (add it to the timers line).

## Done 2026-10-21: rays at the refinement boundaries (branch `split-on-entry`)

`docs/stage_f.md` §3, "Rays at the level faces". Two new defaults, refined
runs only: `amrex_split_on_entry = 1` (a ray entering a finer level splits
at once, without the kernel's radius clamp, which pulled its children back
toward the source); `amrex_ghost_rule = conserve` (a fine ray's deposit in
a ghost cell outside its level goes to the parent with weight
1/(1 + √fgam), photon conserving; the previous rule created photons just
outside the level: up to +0.008 in x_HII there). With both, the cells
outside a refined level are as accurate as a uniform base-grid run. The
`parent` and `half` rules stay as options (not recommended: `half` loses
photons in thick cells). Two refined levels were not rank-independent at the 1e-10 level
(fixed 2026-10-22, above).

## Done 2026-10-17: the reduced speed of light by ionisation state (branch `c-schedule`)

`docs/production_run.md` §1, "By ionisation state". Decision: `docs/PLAN.md`,
"Reduced speed of light by ionisation state".
* **`c_reduced_schedule = c0 x1 c1 x2 c2 ...`** (apps/radhydro, default
  off = the original): each hydro step's ĉ from the box's x_HII,V at the
  end of the previous step (x = 0 until the RT has written its grid).
  Stateless, so restarts are exact with no checkpoint change; on the AMReX
  backends rank 0 computes x and broadcasts it.
* **Production default** (`make_production.py --c-schedule`, user
  decision, revised 2026-10-18): 0.1c for x < 0.25, 0.2c to 0.5, 0.3c to
  0.75, 0.5c after (was 0.1c / 0.2c from 0.3 / 0.4c from 0.8). An explicit
  `--c-reduced` alone keeps a constant speed; `calibrate_fesc.py` and the
  stored-tolerance AMReX test are unchanged.
* **Tests:** `c_schedule` (a one-speed schedule is the constant
  `c_reduced` byte for byte; the switching rule), `restart_smoke_c_schedule`,
  and on the backends `amrex_state_restart_smoke_c_schedule` and
  `amrex_state_c_schedule_r2` (2 ranks). Fast suite 141/141, `amrex_state`
  9/9 on klone, nightly `amrex_state_full64_vs_serial` passes (114 s).
* **The nightly 64³ backend test is pinned to 0.01c** (`--c-schedule none`,
  the speed its tolerances were measured at). With the schedule it failed on
  per-cell fHI (0.57 rms against 0.15): both runs switched ĉ at the same
  steps, but at 0.1–0.4c the snapshot Γ is ray-sampling noise, independent
  between the serial and backend runs, and the run took 70 min.
* **Next:** (f6, β) of `docs/fesc_evolution.md` were calibrated at a
  constant 0.2c and need a recalibration with the schedule.


## Done 2026-10-17: a falling escape fraction (branch `fesc-evolution`)

Report: `docs/fesc_evolution.md`. Decisions: `docs/PLAN.md`, "f_esc
evolution thread". Parameters only; no code change.
* **Model:** f_esc(z) = f6 ((1+z)/7)^β (`f_esc`, `f_esc_beta`,
  `f_esc_z0 = 6`, the pivot redshift), already in the sources.
* **256³ calibration** (20 Mpc/h, the 512³ cell size; `otvcl256` with only
  the source lines changed; `tools/hyak/fesc_runs.sh`): β = 0, 2, 2.5, 3, 5,
  7 with f6 = 0.23, 0.15, 0.135, 0.12, 0.075, 0.045 (f6 for z50 ≈ 7 from a
  one-zone model; z50 came out 7.04–8.04). β ≥ 5 does not finish by
  z = 5. β = 2 and 3 bracket Γ_HI and ⟨F⟩; λ_mfp ∝ Γ^≈1 at fixed z.
* **512³ run `fesc512_b2.5`** (β = 2.5, f6 = 0.135; otherwise
  `reion512_rays` + `recomb_rad_cell_onspot = 1`): z99 = 5.51 (predicted
  ≈ 5.5), z50 = 7.11, τ_es = 0.056. At z = 5.1–5.4 Γ_HI = 0.97–1.00×
  Gaikwad+23, ⟨F⟩ 1.1× Bosman+22 (A = 1.1); λ_mfp 1.6–1.9× the observed
  at z = 5.1–5.7 (from 4.2–5.1×), 2.9× at 5.9. P_Γ: the rays' pattern
  (r ≥ 0.99), relative power 1.5–3× during the end of reionization,
  within 10–20 % by z = 5. Movie `docs/movies/fesc_evolution_512.mp4`.
* **Left for discussion with the user:** the remaining ≈ 1.8× λ excess at
  fixed Γ (resolution: 1024³ or AMR; a flag-gated subgrid Lyman-limit
  opacity; or accept it), §6; and the recalibration of (f6, β) with the new
  ĉ schedule (§7).
* Tools: `fesc_summary.py`, `fesc_post.slurm`. Census of all reionization
  runs: `$RUNS/reion_census.md`. The finished runs' checkpoints (459 GB)
  were deleted with the user's OK (quota at 99 %).

## Done 2026-10-16: refined-run crash fix, abort on error, `fields_levels` (branch `fields-levels`)

- **Crash of the refined runs** (`fesc512_b2.5_amr` at step 23, `amr_val128/amr128` at step 20: "a rank with rays to add but no box"): a refined level with fewer boxes than ranks; rays parked or leaving a finer level arrived on a rank without a box of that level. `add_rays` now hands such rays to the owner of box 0 (commit a90c2ec on `claude/pensive-goodall-kvpwgz`). `fesc512_amr` resumed from its checkpoint with the fix and PR #42's RT fixes and passed step 23.
- **An error on one rank ends the job** (`backend_abort`: `MPI_Abort` with more than one rank, from the error handlers of radhydro, rt_driver, pm_driver, hydro_driver; 72f7731). Before, the failing rank hung in the collective `amrex::Finalize` and the others waited: `fesc512_amr` held 5 nodes for 9.5 h after its crash. Tested: an error on rank 0 alone ends a 2-rank run in about 30 s.
- **`fields_levels = 1`**: a plane at the finest resolution of the RT levels with every field output (`levels_slice.bin/.txt`; `docs/full_run.md`, `docs/stage_f.md` §3); CTest `amrex_fields_levels`; `tools/analysis/amr_figures.py` (the AMR figures of `docs/stage_f.md`).
- **Open: two refined levels are not rank-independent.** The 8-source problem with two levels differs between 2, 3 and 8 ranks from step 8 on (relative 1e-10 in x_HII, the photons in flight); also with the binary before the `add_rays` fix, so it predates it. One level was checked byte-identical across ranks in F3; two levels never were. To find (the RT hierarchy with nested levels, or the hydro's fine layouts, which AMReX chops by the rank count).
- Jobs after the 2026-10-16 cluster restart: `fesc512_b2.5_uniform` finished (z = 4.98, 13.4 h); `fesc512_amr`, `amr_val128/{amr128,u256}` resubmitted on `build-amrex-fix2` (resuming from their checkpoints); the cost probe has no usable checkpoint (`reion512_40mpc_f0.23`'s was removed; `fesc512_b2.5`'s has recomb_rad = 1).

## Done 2026-10-14 (evening): F3 validation with 8 sources (branch `stage-f3-8src`)

**`docs/stage_f.md` §3, "Eight sources".** `make_ifront.py --sources 8src`
puts the 8 sources of `tests/problems/uniform_8src` in the full-loop
problem; `tools/hyak/rt_amr_ifront8.slurm` runs uniform 32³, 32³ with one
level over a box where fronts cross its faces and overlap there, uniform
64³, then two nested levels against uniform 128³;
`tools/analysis/ifront_multi.py` compares x_HII,V/M, the photons in
flight and the ionised volume around each source, and checks for jumps.
Both pass: with one level, x_HII,V/M and the photons in flight are better
than the 32³ run's at steps 3–7 and equal within 0.0006 after; per-source
radii within 0.013 cells of the base run's error (sources 3 and 6, whose
fronts meet at the level's faces, are 0.03 cells worse late); no jump at
any crossing (≤ 0.026 cells). Two levels: errors as the base run's (per
source 0.13 against 0.10 cells). With the whole box refined the hierarchy
reproduces uniform 64³ with `rt_cells_per_substep = 2` to 1e-4. Nightly
CTest `amrex_rt_amr_ifront8`. On the way:
- **Fix: the covered cells' fgam.** A parent ray crossing a cell under a
  finer level lost 1 − fgam of that cell, which was one step stale (no
  physics there; only `average_down` refreshed it); rays entering the
  level through newly ionised gas lost photons (4.2 % of the photons in
  flight at step 10, 14 % near the level's faces). Now the mean of the
  children's fgam of the same substep (`fill_covered_fgam`).
- **Fix: each level's ray pool** is `Nray_max × cells(l)/N³` (the split /
  merge thresholds and the pool guard used the base pool on every level).
- **Fix: `ngam_rays_total` in base units** (it summed the levels' rays in
  their own units).
- **Correction:** the 1.5 % lag of the whole-box one-source run reported
  on 2026-10-15 was not the coarse substep's (k = 2 is 0.013 cells *ahead*
  of k = 1 at 64³) but gravity: `make_ifront.py` wrote Zel'dovich dark
  matter, and the refined runs (PM on level 0 only) grew different gas
  structure. The problem now has the dark matter at rest; the one-source
  refined run is then 3–4× closer to 64³ than the 32³ run at every step.
- `amrex_refine_box` takes one box per level (nested regions);
  `RADRAY_AMR_DEBUG=1` prints each level's bounding box.
- Tests: `ctest -L amrex -LE nightly` 176/176 on klone; the two nightly
  I-front tests pass. `amrex_max_level = 0` is bitwise as before.
- Open: a residual of a few hundredths of a cell at the level's faces
  (more ionisation just outside), likely the fine-ghost deposit sent up
  as photons over the whole coarse cell (absorbed 1 − fgam there, the ray
  losing 1 − √fgam); unverified.

## Done 2026-10-15: Stage F3, the RT across refinement levels (branch `stage-f3`)

**`docs/stage_f.md` §3.** F3a: the gas state holds every refined level
(the hydro copies them in and out per call, the checkpoint writes the
state's floats). F3b: the RT hierarchy in `src/amrex/rt_level.cpp`, one
`Level` per level of the state with its own cells, deposits, rays, units
and RT parameters; the substep in four phases interleaved across the
levels; a refined level's outside ghosts take the parent's tau (halved)
and transmitted fraction (√fgam); the deposits cross the level boundary
both ways and the rays migrate after every substep, with the photons
rescaled by the cell volume; a level's cells under the finer level emit
nothing and have no physics; the finer levels are averaged down after
the step; the statistics are summed over the levels; the sources go to
the finest cell holding them; the checkpoint carries every level's rays
in base units. `amrex_max_level = 0` is bitwise Stage E (176/176 on
klone); the refined smoke runs are byte-identical across ranks and
through a restart. Validation: one source in uniform gas (`make_ifront.py`,
`rt_amr_ifront.slurm`, `ifront_full.py`): the refined 32³ run tracks the
uniform 64³ front to 0.004–0.14 base cells inside the refined region and
across its boundary (the lag is the two-cell coarse substep's, the user's
choice); CTest `amrex_rt_amr_ifront` (nightly). Traps met: the per-level
periodic wrap, the hydro's push-down after the RT, the photon
normalisation across levels, the transmitted fraction of a half cell.
Left for later: the PM on the refined levels (Stage G), FoF/P(k) on
rank 0, the pancake/KH suite cases with refinement, the flux-register
and FillPatch overheads, a refined production run (and the sink's
production threshold).

## Done 2026-10-14: Stage F decisions; B17 under `legacy_physics = 0`; Stage F1 and F2 (branch `stage-f-decisions`, PR #40)

- **Stage F decisions taken** (`docs/PLAN.md`, "Stage F decisions"): one
  coarse RT substep across levels (rays cross 2^l fine cells, no time
  sub-cycling of the transport); B17 (`photon_conserve`) part of
  `legacy_physics = 0`; cooling on in dense gas with an aggressive
  star-formation sink (overdensity of a few thousand); the rest the
  implementer's choice; order: gas AMR with refinement off (bitwise),
  refined hydro on the test suite with the cooling flag and the sink,
  then the RT across levels.
- **B17 folded into `legacy_physics = 0`:** the key `photon_conserve`
  defaults to −1 = `!legacy_physics`, 0 | 1 override
  (`Config::photon_conserve_effective`, both drivers, `make_production.py
  --photon-conserve -1|0|1`). The Fortran harnesses mirror it (RT harness
  PATCHES.md 14: `photo_cell` iterates while any group is photon-limited,
  `nit_max = 1000`; the full harness reads the key too), so every
  combination of the mirrored flags stays byte-identical. The stored
  `legacy_physics = 0` references (`outputs_legacy_rt0_phys0`,
  `outputs_c0.1_fixed`, harness_full `*_rt0`) are regenerated on the CI
  platform by the new on-demand workflow
  `.github/workflows/regen_references.yml` (artifact `references`), with
  `reference/harness/store_outputs.py` for the RT subset; the legacy sets
  are untouched.
- **Stage F2, refined hydro validated** (`docs/stage_f.md` §2): the hydro
  suite with refinement (`run_suite.py --amr L`, one klone node): one
  level on 32³ matches or beats the uniform 64³ run (Sod L1 ρ 0.0098
  against 0.0120; Sedov's shock radius 4.3 % off against 3.0 %, two levels
  3.5 %; the strong shock 0.16 → 0.086 → 0.036). Three traps on the way,
  all fixed with tests (§1): the fine levels' dtdx (half speed per level
  before), the interpolation interval reset per call, and the
  positivity of the interpolater (`mf_linear_slope_minmax_interp`).
- **The star-formation sink (F2b)** (`docs/stage_f.md` §2):
  `sf_overdensity`, `sf_efficiency`; star particles on the PM level (the
  dark matter deposits bitwise as before), `DM/stars.<ztag>`, `sink.txt`,
  checkpoint version 8, rank-independent ids; tests label `sink`.
- **klone: `srun --mpi=pmix`** (`docs/cluster.md` §3): the backend's
  intermittent start-up crash is a use-after-free inside `ompi/4.1.6-2`'s
  PMI-1 `MPI_Init` (found with an address-sanitizer build); `pmix` avoids
  it; the test launcher and the job scripts pass it.
- **Stage F1, the gas hierarchy** (`docs/stage_f.md` §1):
  `amrex_max_level` (0 = Stage E, bitwise: `ctest -L amrex_hydro` 27/27
  on klone), AmrMesh regridding on the gas overdensity
  (`amrex_refine_mass` · 8^l), FillPatch ghosts, two substeps of dt/2 per
  parent substep, refluxing and average-down, the CFL over every level,
  the push-down of the level-0 changes the RT and PM make between hydro
  calls, the refined levels through the checkpoint (`<checkpoint>.amr/`)
  and across a rebalancing. Tests (label `amr`): conservation against
  the uniform run and layout independence at 1 and 2 levels.
- `cool_suppress_overdensity` (§2; 200 = the original, 0 = dense gas
  cools), `make_production.py --cool-suppress-overdensity`.
- Next: Stage F3, the RT across levels (`docs/stage_f.md` §3); the
  pancake, KH and full-tier suite cases with refinement; the flux-register
  and FillPatch overheads (to profile).
- Storage: the Stage D/E one-step timing outputs (581 GB) were deleted on
  the user's instruction.
## Done 2026-10-13: Stage E2 on klone, the PM backend's validation and scaling (branch `stage-e-pm-klone`, PR #38)

Report: `docs/stage_e_pm.md` §3.1 (64³) and §4.1 (1024³). Decisions and
choices: `docs/PLAN.md`, "Stage E2 on klone". Nothing changes a result;
the serial PM is untouched.
* **Tests on klone** (`build_amrex.sh`, AMReX 26.10 + FFT): the labels
  `amrex_pm`, `amrex`, `amrex_state`, `pm` 185/185 (at the start and again on
  the final branch); the fast suite of the default build 137/137.
* **64³ production configuration** (`make_production.py --N 64`,
  `legacy_rt = legacy_physics = 0`, unsplit): the three backends with
  `amrex_state = 1` against the serial code. x_HII,V 1.2e-6, x_HII,M
  1.5e-6, T_V 3.2e-5, T_M 1.9e-5, τ_es 2.2e-7; per cell at z = 5, fHI rms
  5.4e-2, T 7.1e-4, ρ 5.2e-5. The fHI difference is the rays' Γ noise
  reshuffled by the PM round-off (the RT-only and RT + hydro runs give
  1.6e-4). New nightly test `amrex_state_full64_vs_serial` (95 s).
  Also fixed the nightly `amrex_full64_vs_serial`, which crashed on the
  frame layout of `be49827`.
* **`pm_refine = 2`, 1024³ particles** (`hmf512_40mpc_r2` restarted for 3
  steps, 24 ranks × 8 threads per node):
  - Bitwise identical across 1/2/4 nodes and box sizes 32/64 for each FFT
    (every step file, the particles, P(k), the halo catalogues). The
    amrex FFT is bitwise as well; `pencil` stays the default.
  - Against the serial code: round-off (gas ≤ 5e-6 rms, particles
    3e-6 cells rms, P(k) 1e-6, a few halos out of 4.6·10⁵).
  - PM per step: serial 11.2 s, backend 4.1 s (1 node), 3.0 s (2), 1.3 s
    (4); hydro 15.9 / 3.1 / 2.1 / 0.9 s.
  - But the step is 3× slower than the serial code (224–232 s against
    74 s): FoF and P(k) run on rank 0 with 8 threads (188 s and 48 s
    against 32 s and 20 s). Peak RSS: rank 0 120–126 GB, other ranks
    7–12 GB, serial 168 GB.
* **Fixes:**
  - `init_pm(..., host_arrays)`: with `amrex_state = 1` the non-I/O ranks
    no longer allocate the host PM arrays (45 GB per rank, OOM on one
    node).
  - The amrex FFT's planner reset is guarded (klone's AMReX never
    initialises FFTW threads; the reset ran `fftwf_cleanup` and the plans'
    destruction segfaulted at exit).
* **Tools:** `--set step_timers=1` (output only),
  `tools/hyak/amrex_pm_scaling.slurm`, `amrex_pm_scaling_table.py`,
  `amrex_pm_vs_serial.py`.
* **Open:** the distributed halo finder and P(k) (E3's open item), now the
  bottleneck of the PM-heavy runs; until then, FoF less often
  (`fof_dt_myr`).

## In progress 2026-10-14: the moment RT on AMReX (branch `moments-amrex`)

Design: `docs/stage_e_moments.md` (approved 2026-10-14, PLAN
"Moments-on-AMReX thread"). `rt_backend = amrex` with `rt_method = m1 |
otvet` on z-slabs (`amrex_slab = 1`), every sum in the serial order.

* **Phase 0, done** (`f6f971c`): `amrex_slab = 1` (z-slabs in z order, also
  the shared decomposition of `amrex_state = 1`); sparse sources from
  `calc_halo` (`RTGrid::src_*`, byte-identical; no N³ `Luv`/`sfr`/`per_cell`
  on the ranks other than 0); `src/amrex/exact_sum.hpp`.
* **Phase 1, M1, done** (`f6f971c`): `src/amrex/moment_level.cpp`, the
  serial per-cell arithmetic shared through
  `include/radray/kernels/moment_cell.hpp`; `amrex_moment_stats = exact |
  fixed`.
* **Phase 2, OTVET thin / split / screen, done** (`63af7ab`): the direct sum
  per cell, or the serial FFT one component per task (`OtvetConvolver`).
* **Phase 3, the cone, done** (`68233e5`): 12 FFT tasks, mip-maps per slab
  with the finest level used gathered, the march per slab, the budget's
  receiver sum as a chain, the Gaussian's z pass on y-slabs.
* **Phase 3b, `recomb_rad = 1`, done** (`d25c694`). Needed for the 1024³
  comparison: the 512³ cone run used `recomb_case = A`, `recomb_rad = 1`.
* **Phase 4, checkpoints, done** (`098a9f9`): the format unchanged, streamed
  through rank 0; a serial moment checkpoint restarts on the level
  byte-identically (so the serial 256³/512³ checkpoints seed phase 5).
* **Validation:** label `amrex_moments` (84 tests): `rt_driver` against the
  serial moment RT for M1, thin (direct, FFT), split, screen (fixed and
  budget λ), cone (λ_x from the budget, no blend), recomb_rad, on 1-4
  ranks × 1-2 threads × slab planes; the full loop with the state on the
  slabs against the serial moment RT; restarts. All bitwise.
  The fast suite: only the 10 `platform_ref` tests fail, as on `main`
  (outputs byte-identical to `main`'s).
* **Threaded OTVET FFT plans, done** (`fd1d8f0`): `amrex_moment_fft_threads`,
  the guard at the first convolution (tests `otvet_fft_threads_{64,128}`).
* **Phase 5, 256³ on klone (2026-10-14):** the serial production runs
  `otvcl256_*` restarted from their step-40 checkpoints on the level with
  the serial PM (`tools/hyak/moments_validate.slurm`, MODE = host; the
  AMReX PM agrees with the serial PM to round-off only, so the production
  configuration is compared with the serial RT by the full-loop pair
  tests instead): M1, thin, split, screen + split bitwise the production
  runs' step 41 (19 files each); the cone bitwise the current serial code
  on 1 and 2 nodes (7 files, 12 movie frames). The cone production run
  itself predates the final cone code (its step 41 differs from today's
  serial code, λ_x 760.865 vs 760.866).
* **Transport:** rewritten on raw indices (`5a4f5d4`), GLF 3× faster;
  the FFT tasks of all kernels computed at once (`9637d0e`; the cone tensor
  107 → 38 s at 512³ on one node); a movie frame gathers only its 6 fields
  (`44e431d`).
* **Phase 5, 512³ cone on klone:** bitwise the production run (steps 53-54,
  8 files, 12 movie frames) on 1 and 2 nodes (host mode; the current serial
  code reproduces those steps too). Production configuration on 1 node: RT
  293 s against the serial 495 s for the two steps, run 415 against 594 s
  (`docs/stage_e_moments.md` section 10). Pending (ckpt-g2 queue, frequent
  preemptions): 4 nodes bitwise; 2 and 4 nodes timed.
* **Fast suite on the final code (`44e431d`):** 411/422; the 10
  `platform_ref` tests as on `main`, and `end_to_end_legacy0`, which hung
  in MPI_Finalize (a Slurm PMI barrier of a singleton run inside an srun
  step) and passes alone (13.5 s).
* **Phase 6:** `runs/reion1024_otvet_cone` (ICs with the 512³ run's large
  scales), job 41889599 queued on ckpt-g2 (4 nodes × 16 × 12, binary
  `scratch/moments_bin/radhydro_44e431d`). Disk: ~1.4 TB expected
  (0.85 TB of checkpoints), 2.0 TB free on 2026-10-14.
* **Then:** the comparison with the 512³ cone (`gamma_power.py`,
  `reion_power.py`, `rt_methods_runs.py`, `igm_stats.py`).

## Done 2026-10-13: a better Eddington tensor for OTVET (branch `otvet-closure`, PR #35)

Report: `docs/otvet_closure.md`. Decisions and choices: `docs/PLAN.md`,
"OTVET-closure thread". `main` merged in after PR #31.

* **Step 1, ground truth: done.**
  - `tensor_dump = 1` (radhydro): the rays' Γ-weighted S0, S1, S2 per
    cell at the zdata1 snapshots, with odd substeps for the noise, the
    thin OTVET tensor and the sources. The moment methods dump the same
    moments of their own N, F, D N.
  - Off by default and byte-identical. Tests `tensor_dump_rays`,
    `tensor_dump_otvet` and `thread_full_tensor_dump`; fast suite 127/127
    after the merge.
  - 256³, 20 Mpc/h runs: `otvcl256` (rays), `_m1`, `_otvet`.
  - Analysis tools: `tensor_compare.py`, `cone_tensor.py` (numpy
    prototypes) and `tensor_summary.py`.
* **Findings.**
  - Before overlap, OTVET is good in the bulk but too isotropic in shadowed
    and low-Γ cells.
  - During overlap it is too isotropic on large scales: it adds sources
    behind neutral gas.
  - After overlap it is too anisotropic by λ_eff/0.61 L, Wu+21's
    normalisation, which is measured here. Its large-scale force is
    anti-correlated with the truth.
  - The 256³ runs reproduce the 512³ symptom: OTVET's P_Γ excess grows from
    1.1–1.4× at z = 6.4 to 15–19× at z = 4.9, with r ≥ 0.9.
* **Step 2, candidates: done.** Ranking: cone + budget + blend, then the
  split, then the screened kernel. The user approved implementing all three
  and running them at 512³.
* **Step 3, implementation: done** (`include/radray/otvet_closure.hpp`,
  `src/otvet_closure.cpp`, `docs/otvet_closure.md` §5).
  - `otvet_closure = thin | screen | cone`, `otvet_split`,
    `otvet_screen_lambda`, `otvet_cone_*`. The defaults run the original
    code path, byte-identical (smoke and lognormal runs against e55def7).
  - `apps/otvet_tensor` checks the C++ against the numpy prototypes on the
    rays' snapshots: ≤ 2.5·10⁻⁵ S0-weighted at 256³.
  - New unit and ctest tests (threads, restart, tensor dump); fast suite
    green.
* **256³ full runs** (`otvcl256_otvet_{split,screen,screensplit,cone}`,
  45–47 min each; `docs/otvet_closure.md` §6). P_Γ / rays on the hydro-step
  means after overlap, at k ≤ 7 h/Mpc:

  | run | P_Γ / rays |
  |---|---|
  | split | 0.85–1.09 |
  | cone | 0.69–1.29 |
  | screen | up to 1.5 |
  | OTVET | 3–17 |
  | M1 | 0.1–0.5 |

  - r(k) ≥ 0.92 for all closures.
  - The cone also has the best overlap-era morphology and the closest end
    of reionization (x_V = 0.99 at z = 6.05, against the rays' 6.00).
  - The split and the cone match the upper Γ quantiles. Their lower tail is
    too narrow by z = 4.9.
  - `gamma_power.py --s0` uses the tensor dump's step-averaged Γ. The rays'
    snapshot Γ is dominated by single-substep sampling noise on cell
    scales.
* **The cone's photon budget counts the ionised cells only** (`c53a503`).
  Before overlap the unattenuated near field had driven λ_x to 1 cell, and
  the first 256³ cone run's own tensor at z = 9.6 was worse than OTVET's.
  The rerun (`otvcl256_otvet_cone2`) fixes that; nothing changes after
  overlap.
* **512³ runs: done** (`reion512_rays_otvet_{split,cone,screen}`;
  `docs/otvet_closure.md` §7; analysis in `$RUNS/otvet_closure_512`).
  - **Wall time:** split 4.90 h, screen 4.77 h, cone 5.22 h; thin OTVET
    4.80 h.
  - **After overlap:** OTVET's 2.3–9× P_Γ excess is gone with every
    closure. The split keeps a 1.8× excess on the box scale; the cone does
    not.
  - **The cone is the best overall.** End of reionization at z = 5.838
    against the rays' 5.816 (OTVET and split 5.868). It has the best
    overlap-era morphology, x_HII power and temperatures, and the rays' P_Γ
    during overlap (r = 0.98–1.00).
  - **Still pending:** the IGM statistics and the comparison movie
    (job 41825950) run after the Oct 13–14 maintenance.
* **2026-10-13:** PR #35 merged into `main`.
  - **Movie:** `$RUNS/otvet_closure_512/compare.mp4` (rays, M1, OTVET,
    split, cone, screen).
  - **After-overlap P_Γ figure** (`docs/otvet_closure.md` §7) at the epochs
    of `rt_methods_512.md` §6. The case-B rays differ from the rays by
    4–16 %; the split is within 0.77–1.06 except 1.8× on the box scale; the
    cone within 0.72–1.16 except 0.5× at k ≈ 0.5 h/Mpc.
  - **Faster tensor** (branch `otvet-fft-speed`): cached kernel spectra
    and component-parallel FFTs, byte-identical. At 256³: thin 5.1×,
    screen 3.1×, cone 2.8×. Fast suite 137/137.
* **Open question for the user:** make the cone the recommended OTVET
  setting?
* **Open:** the user referred to a "previous message" with numbered
  instructions that never reached the session. Only its point 1, the
  merge of `main`, is done.

## Done 2026-10-13: Stage E4, load balancing and production runs on the backend (branch `stage-e-balance`, PR #37)

**`docs/stage_e_state.md` §5.** `amrex_balance = 1` (with `amrex_state =
1`): before every RT step the shared decomposition is rebuilt on the cost
cells + `amrex_balance_ray_weight` × live rays per box (space-filling
curve or knapsack) and, when the balance efficiency gains more than
`amrex_balance_min_gain`, the gas, the RT cells and rays and the
particles move onto it. The levels are mapping-independent, so the run
is byte-identical to the fixed mapping: `amrex_balance_full_pair_r2/r3`
(remapped at every RT step, knapsack and sfc) in `ctest -L amrex_state`,
26/26 with the restart label on klone. The checkpoint's rays are now
gathered box by box in a canonical order (sorted by home cell and bytes),
so the file does not depend on the mapping or the rank count. Also
fixed: `radray_amrex` links the threaded FFTW itself (its objects reach
the PM level now), and `env.sh` prefers the threaded float FFTW over a
stale `RADRAY_FFTW` in the login environment.
- **klone:** the RT step at 512³ is 4 % faster on 2 nodes, 13 % on
  4 and 10 % on 5 nodes, the whole allocation (936, 470 and 398 s
  against 974, 538 and 444 s), at 256³ 11 % and 12 % (74 and 42.5 s),
  all bitwise identical to the fixed mapping; 512³ on 5 nodes: the step
  506 s, 5.7× the serial code on one node (§4). One fixed-mapping run
  at 256³ on 4 nodes hung inside the RT step with identical data up to
  the hang; eight further runs of the case were clean and bitwise
  identical (§5). For the next one the backend writes every rank's call
  stack to `Backtrace.<rank>` on SIGTERM (`scancel`, the time limit),
  `tools/hyak/backtrace_lines.py` resolves them, the job scripts run in
  the run directory and the klone build keeps line tables.
- **Stage E is complete** (hydro, PM, the state on the levels, load
  balancing, scaling on the whole allocation, production runs). Left
  over, none blocking: rank 0's restart transient for serial
  checkpoints (the serial ray pool, ~100 GB at 512³; backend
  checkpoints stream), the per-step mirror gathers and the host P(k)
  and FoF on rank 0 (deferred by decision until round-off there is
  accepted; with FoF every step at 1024³ particles they are 90 % of the
  step and make it 3× slower than the serial code, `docs/stage_e_pm.md`
  §4.1), `Luv`/`sfr` on every rank. Next: Stage F (AMR); the
  user's decisions (rays across levels, `photon_conserve` under
  `legacy_physics = 0`, cooling in dense gas) were taken on 2026-10-14
  (`docs/PLAN.md`, "Stage F decisions"); and the group's
  storage: `/gscratch/astro` is 96 % full, the timing runs of this and
  the Stage D/E threads hold about 450 GB under
  `runs/reion512_40mpc_f0.23/amrex_*` and 40 GB under
  `runs/reion256_f0.2/amrex_*`, all one-step outputs that can go.
- **Production runs on the backend** (`docs/stage_e_state.md` §6):
  `make_production.py --backend amrex` writes the backend configuration
  into `params.txt`, and `reion_production.slurm` launches MPI ranks
  when it sees it there (24 × 8 per node, the module and UCX settings,
  restart/`DONE`/post-processing unchanged). Validated at 128³ to z = 5
  against the serial code (histories to 1 in the fifth digit, 20 %
  less wall time on one node) and through a time-limit kill and
  resubmission (bitwise the uninterrupted run).

## Done 2026-10-13: Stage E3, the state on the levels (branch `stage-e-state`, PR #34, merged)

**`docs/stage_e_state.md`.** `amrex_state = 1`: the gas lives in one
MultiFab on a decomposition shared by the RT, hydro and PM levels, which
read and write it locally; the particles live in the PM container
(drifts and `Redistribute` on the level); the host grids and particle
arrays exist only on rank 0, as a mirror refreshed by slab gathers for
the statistics, the outputs and the checkpoint (formats unchanged); the
halo finder runs on rank 0's mirror and the catalogue is broadcast.
Needs the three backends, `hydro_scheme = unsplit`, `rt_method = rays`.
- **Byte-identical** to the same three backends with the host state on
  every rank (`amrex_state = 0`): the smoke problem at 1/2/3 ranks and 2
  threads, every file (fields, stats, frames, checkpoints), and a
  bit-identical restart (`ctest -L amrex_state`, 5 tests); the whole
  `amrex` label 159/159 on klone with the phase-2 build.
- **klone, 256³ on one node:** bitwise identical to the host-state
  three-backend run; the ranks other than 0 hold 4.5 GB (8 GB with the
  host state, 12.8 GB in Stage D); RT 151 s. **512³ on one node runs**
  (24 ranks × 8 threads, rank 0 293 GB in the restart, the others 35 GB
  with the phase-1 build): RT 1756 s, step 1849 s, 1.48× faster than the
  serial code on the same node (Stage D needed 2 nodes, or 8 fat ranks
  at 3258 s), and **bitwise identical at 512³** to the 2-node run with
  the same backends and the host state; with phase 2 the other ranks
  hold 24 GB. On 2 and 4 nodes: RT 974 s and 538 s (1.83× per doubling,
  bitwise identical to the one-node run), the other ranks at 13 GB; the
  step on 4 nodes 598 s, 4.8× the serial code on one node.
- Costs to remove next: the per-step mirror gathers (60 B per cell, for
  bitwise statistics; a 128-bit on-level path where round-off is fine),
  rank 0's restart transient (the serial ray pool and list of the
  checkpoint), the host P(k) and FoF on rank 0, and `Luv`/`sfr` on every
  rank.
- Also: the checkpoint's backend rays are streamed in chunks (written
  while gathered, scattered while read: rank 0 holds one chunk, and the
  2 GB `MPI_Gatherv` limit is gone); the live-Fortran full-loop tests
  link again in an AMReX build (`radray_backend_stubs`, which they
  could not since Stage D); `build_amrex.sh` builds AMReX with the FFT module on
  klone (`AMReX_FFTW_IGNORE_OMP`); `amrex_hydro_max_grid_size = 0` means
  `amrex_max_grid_size`.

## Done 2026-10-12: Stage E2, the PM gravity on AMReX (branch `stage-e-pm`)

**`docs/stage_e_pm.md`.** Item 2 of Stage E (`docs/framework_decision.md`
§6): `pm_backend = amrex` (default `serial`, byte-identical). The dark
matter in an AMReX `ParticleContainerPureSoA`, the CIC deposit in int64
fixed point with `SumBoundary`, the Poisson solve, the mesh force, the DM
kick and the gas kick (`calc_kick`, `calc_kick_unsplit`, `pm_refine`) on
one AMReX level of the PM mesh (`src/amrex/pm_level.cpp`; stub without
AMReX). Stage E2's MPI model: the hydro and the RT hold the full state on
every rank, so the level copies the host state in at the start of the PM
step (each rank creates the particles of its own boxes from `xv_dm`) and
gathers the kicked velocities and gas back onto every rank (bitwise-OR
all-reduce of disjoint pieces); the two drifts stay on the host; the level
holds no state between steps (checkpoints unchanged).
- **Shared kernels:** `include/radray/kernels/pm_kernels.hpp` (CIC, force
  stencil, Green's function), called by `src/pm.cpp`: the `pm` label
  unchanged (stored gfortran references byte-identical).
- **FFT:** `amrex_pm_fft = pencil` (default; per-line 1-D FFTW transforms
  on slab layouts, rank- and thread-independent by construction) or
  `amrex` (`amrex::FFT::R2C`; also bitwise rank/thread-independent in
  every test here, not guaranteed by construction). AMReX needs
  `-DAMReX_FFT=ON` (FFTW double and float on the CPU; `build_amrex.sh`
  builds the double library on klone).
- **Tests, `ctest -L amrex_pm` (65, all pass here; the `amrex` and `pm` labels and the fast suite unchanged):** Ewald single-particle
  force, no self-force, gas kick, momentum (MF/non-MF/unsplit, r = 1, 2, 4)
  and backend-vs-serial fields on the level (1/2/4 ranks, both FFTs);
  round-off against `pm_driver` on the 8 PM problems (1e-4 relative or
  1e-5 of the maximum; growth_3d reaches 5e-6 of the maximum force after
  30 steps); the physics checks (momentum, pancakes incl. r = 2, growth,
  the r = 2 twin bit-identical) on the backend's runs; bitwise identical
  for (ranks, threads, box) ∈ {1,2,4,8} × {1,2} × {32,16,8} on pm_refine
  1 and 2, both FFTs; the full loop with `rt_backend = amrex` +
  `pm_backend = amrex` rank-independent (1, 2, 4), thread-independent,
  bit-identical restarts (legacy, unsplit, pm_refine = 2).
- **Full loop vs the serial PM:** the 16³ smoke problem amplifies the
  force round-off (1e-6 of the maximum) to 2e-5 in T_V by step 15 (the RT
  backend's round-off: 1e-8–3e-7); the 64³ production-configuration
  nightly comparison is `amrex_state_full64_vs_serial` (2026-10-13, above).
- **Timing (4-core VM, `pm_driver`, 3 steps, Ngas = Ndm):** per step, serial PM on 4 threads
  0.39 s (128³) / 2.74 s (256³); backend 1 rank × 4 threads 0.44 / 2.74 s,
  1 × 1 0.85 / 7.07 s (serial 1 thread 0.83 / 7.16 s), 4 ranks × 1 thread
  1.02 / 8.1 s. On one rank the backend matches the serial OpenMP PM; more
  ranks cost more because every rank walks the full host particle array
  and the gathers all-reduce 340 MB per step at 256³ (the Stage E2 model
  of a full host state, not the level).
- **Not done / open:** the particles staying on the level between steps
  (needs E1 and the end of the redundant host state); E3–E6; the GPU
  build (plain OpenMP loops here).

## Done 2026-10-12: Stage E prerequisites on klone (branch `claude/clever-fermi-aa4km4`)

**`docs/stage_d.md` §4.4 and `docs/stage_e_hydro.md` §4.1, §5.** The AMReX
backend built, tested and timed on `cpu-g2`, 1 to 4 nodes.
- **Build and tests** (build of commit `5c0c974`, Stage E1 included):
  `tools/hyak/build_amrex.sh` on a 32-core allocation, `ctest -L amrex`
  **81/81** (54 RT + the 27 `amrex_hydro` tests: the hydro backend
  byte-identical to the serial unsplit step for every rank, thread and
  box-size combination), launched with `mpirun --oversubscribe`; the
  default build's fast suite **125/125** outside `platform_ref`. Fixed in
  the repo earlier the same day: the module loading under `set -u`
  (`radray_module_load`), the test launcher flags, the slab-wise field
  broadcast and the chunked restart scatter (`d927abd`).
- **256³ RT** (`reion256_f0.2`, step 49, 144 M rays; 24 ranks × 8
  threads per node): RT 156.8 s on one node against the serial code's
  144.4 s on 192 threads (**9 % slower**: physics 1.8× faster, casts
  equal, plus sort, migration, boundary sums and the gather), 100.2 s on
  2 nodes (1.56×) and 76.8 s on 4 (2.04×; the spike's RT scaled 1.42×
  and 2.13×). Peak RSS 37.3 GB on rank 0 (the restart), 12.5–15 GB on
  the others (the redundant serial state, 12 GB per rank, does not
  shrink with more nodes), serial 30.6 GB. The fields are bitwise
  identical across 1, 2 and 4 nodes and agree with the serial run to
  round-off (rms 1e-4 fHI, 4e-4 Γ, 6e-7 T, ρ identical, single I-front
  cells up to 0.3–0.5; global statistics to 1e-9, ray counts to 3e-7).
- **512³ RT** (`reion512_40mpc_f0.23`, the only case B `legacy_rt = 0`
  checkpoint; `reion512_rays_caseB` kept none and `reion256_c01` has no
  `run/` at all, so the 256³ run is `reion256_f0.2`): step 53, 1.12 G
  rays, 12 ranks × 16 threads per node (24 × 8 ran out of memory in the
  restart). **One node does not fit** (12 ranks sum to 1.7 TB: 300 GB on
  rank 0, 126 GB on each other rank, the redundant serial state about
  100 GB per rank, 200 B per cell); 2 nodes RT 1460.7 s, 4 nodes 782.1 s
  (1.87×) against the serial 2593.4 s on 192 threads (1.78× and 3.3×);
  peak RSS 292.9 GB on rank 0, 100–112 GB on the others, serial 203.8 GB.
  The 2-node `SumBoundary` of 368 s (a quarter of the RT) was memory
  contention on the node holding rank 0, 50 s on 4 nodes. Fields to
  round-off as at 256³, bitwise identical between 2 and 4 nodes. These
  512³ runs are from the earlier build (`d927abd`); the RT level is
  unchanged since. Stage D needs ≥ 2 nodes at 512³ until Stage E removes
  the redundant state; 8 ranks × 24 threads on one node (2026-10-13) fits
  (rank 0 293 GB, the others 171–196 GB) but takes 3258 s for the RT,
  1.26× the serial code, fields bitwise identical.
- **The multi-node hydro slowdown is the UCX transport, not the ghost
  volume** (`docs/stage_e_hydro.md` §5; 256³ random3d, 2 steps, 24 × 8
  per node, every layout byte-identical to the serial run). With the
  klone module's defaults the hydro step is 8.1 s on 1 node, 7.9 on 2,
  12.3 on 4: no speed-up, all of it `FillBoundary` (0.44 → 3.9 → 6.8 s),
  independent of the box size (16³/32³/64³ within 15 %). UCX's
  rendezvous zero-copy path is the cost (per message, growing with the
  ranks per node; UCX over TCP as slow; registration-cache knobs,
  memory hooks and OpenMP waiting policy change nothing); **`UCX_RNDV_THRESH=inf
  UCX_ZCOPY_THRESH=inf`** brings `fill` to 0.3–0.5 s on 2 and 4 nodes
  (as on one) and the step to 5.3 s on 2 and 4 nodes against 7.0 on one,
  the rest being the Stage E1 gather (2.4–3 s) and the redundant host
  work (2 s). But eager for everything slows the RT's large transfers
  (the field broadcast, the ray gather, the deposit sums): 256³ RT on 2
  nodes 95.1 s against 100.2 with the module defaults, 512³ on 4 nodes
  844.5 against 782.1. **`UCX_RNDV_THRESH=8m UCX_ZCOPY_THRESH=inf`**
  (eager below 8 MB) is the compromise and the best of all for the RT:
  256³ 2 nodes 89.7 s (−10 %), 512³ 4 nodes 667.1 s (−15 %), hydro
  `fill` 0.34–0.38 s on 2 nodes in a fixed-node-pair sweep (the module
  defaults 4.0–4.4 s, 16 MB and above 0.5–1.5 s: the gather's 16–32 MB
  broadcast blocks then go eager too, `amrex_hydro_ucx_sweep.slurm`);
  every run bitwise identical to the module-default one. `tools/hyak/env.sh` exports it for every AMReX
  job (`radray_ucx_eager`; `RADRAY_UCX_RNDV_THRESH`, `RADRAY_UCX_EAGER=0`).
  Box size for production: **32³** (16³ costs 5–10 % more, 64³ leaves
  ranks idle at 4 nodes). The backend on one node is 4.7× faster than
  the serial OpenMP hydro (8.1 against 38.0 s).
- Substitutions: `reion256_c01` has no checkpoint, so the 256³ run is
  `reion256_f0.2`; the 512³ checkpoint without `recomb_rad` is the case
  B run `reion512_40mpc_f0.23`.
- `radhydro` reports the peak RSS of every rank (min/max in
  `timing.txt`); `amrex_scaling.slurm` runs on several nodes and compares
  the fields (`tools/hyak/amrex_scaling_compare.py`).

## Done 2026-10-12: Stage E1, the unsplit hydro on AMReX (branch `claude/clever-fermi-aa4km4`)

**`docs/stage_e_hydro.md`.** `hydro_backend = amrex`: the unsplit
MUSCL-Hancock + HLLC step with the dual-energy formulation on AMReX
MultiFabs, MPI + OpenMP (`src/amrex/hydro_level.cpp`), `hydro_scheme =
unsplit` only; the legacy split scheme stays serial by design.
- The face and update arithmetic moved into `include/radray/kernels/hydro_mh.hpp`
  (`face_all`, `face_neighbour_max`, `update_from_faces`), so the serial
  driver and the level share one implementation; the serial unsplit
  outputs are bitwise unchanged.
- **Bitwise identical to `hydro_backend = serial`** for 1–8 ranks × 1–2
  threads × box sizes 32/16/8 on `sod_x`, `random3d`, `sound_x`, and in
  the full loop with either RT backend at 1–3 ranks; bit-identical
  restarts. `ctest -L amrex_hydro`: 27/27 here; the whole `amrex` label
  54/54 + 27 and the default build's fast suite 135/135 (gfortran live
  tests included) after the change.
- Stage E1 model: every rank still holds the full gas grid; a step copies
  its boxes in and gathers the level back with per-rank broadcasts (40 B
  per cell per half step). `hydro_driver` gained `--set` and rank-0 I/O.
- Timing on the 4-core VM (`docs/stage_e_hydro.md` §4): with 4 ranks × 1
  thread the backend is 17 % faster than the serial OpenMP code at 128³
  (10.1 vs 12.2 s), 2 × 2 is 13 % faster at 256³ (99 vs 114 s); one rank
  × 4 threads is 20 % slower (per-box fork/join); `FillBoundary` 5 % and
  the host gather 7 % at 256³. Memory: the full host state per rank (0.8
  GB at 256³) plus the level (330 B per cell): 4 ranks at 256³ exceed the
  15 GB VM, 2 ranks need 12 GB against the serial 6.3 GB.
- The spike's multi-node hydro slowdown: hypothesis (ghost volume of 16³
  boxes against the node's injection bandwidth) and the job that measures
  it on 1/2/4 nodes with box sizes 16/32/64,
  `tools/hyak/amrex_hydro_scaling.slurm` (+ `make_hydro_problem.py`);
  **the user runs it** (the Hyak thread).
- Open: the state on the level between steps (after E2–E4), GPU target
  for the hydro level, the hydro level's decomposition vs the RT level's.

## 2026-10-12, branch `claude/clever-fermi-aa4km4`: what's next, Stage E prerequisites

* Assessment for the user (`docs/PLAN.md`, "Stage E prerequisites"): MPI
  next (Stage E: hydro, PM, halos/sources, I/O distributed on AMReX; the
  RT already is), then AMR (Stage F). Before the port: the klone 256³
  timing of the Stage D backend (`tools/hyak/amrex_scaling.slurm`, the
  user's Hyak thread), the multi-node hydro slowdown of
  `docs/framework_decision.md` §3.3, and the open Stage F decisions (RT on
  AMR mixture, `photon_conserve` in `legacy_physics = 0`, cooling in dense
  gas).
* **Production default back to case B** (user): `make_production.py`
  defaults `--recomb-case B --recomb-rad 0`, so the production
  configuration runs on `rt_backend = amrex`. Case A + RR with
  `--recomb-case A --recomb-rad 1`.
* Hyak scripts: `module load` after `env.sh` failed under `set -u`
  (`build_amrex.sh` on klone: "mpicxx: command not found"); every script now
  loads modules through `radray_module_load` (`tools/hyak/env.sh`).

## Done 2026-10-12: M1's neutral source cells, `moment_inject` (branch `m1-clumps`)

**`docs/rt_moments.md` §5a.** After overlap the 512³ M1 run kept 1.5 × 10⁻³
of its hydrogen neutral (rays 1.3 × 10⁻⁴), 96 % of it in 1590 cells at
100–500 ρ̄ that the rays and OTVET ionise. At 128³ with the source map
written (`fields = ...,Luv`), most of that HI sits in the brightest source
cells. Cause: the moment RT injected the source and recombination photons
before the transport, which moves 3/4 of a cell's photons to its
neighbours in the first subcycle, so dense source cells saw too few of
their own photons. **Fix:** `moment_inject = 1` injects after the
transport (C++ default 0; `make_production.py --moment-inject` default 1).
At 128³ M1's post-overlap neutral fraction falls 30–60× to the level of
OTVET and case B rays; the moment proximity peaks rise to 2–3× the rays';
the diffuse Γ distribution does not change. New test
`restart_smoke_m1_inject`. Runs `$RUNS/m1_clumps/`. The 512³ moment runs
used 0 and are not rerun; `docs/rt_methods_512.md` §6b, §6c and §9 carry
the correction.

## Done 2026-10-11/12, branch `pm-refine` (merged with `main` 2026-10-12; PR pending)

**`pm_refine`: a PM mesh of pm_refine·N cells for Ndm up to pm_refine·N
particles (`docs/pm_refine.md`).** Goal: 1.3×10⁸ M☉ halos (20 particles)
in the 40 Mpc/h, 512³ runs.
- How it works:
  - The gas density is spread onto the fine mesh and the mesh forces are
    averaged back (adjoint) in `calc_kick` and `calc_kick_unsplit`.
  - CIC, `link_dm` and the particle mass are on the mesh.
  - `x_dm_gas = Ngas/Ndm` is now a real number (`summarize_dm`,
    `halos.cpp` halo velocities).
  - Threaded FFTW: `fftw-3.3.10-float-omp`, the same SSE2 build with
    `--enable-openmp`, which `env.sh` now selects; capped at 32 threads.
  - `make_ics.py` handles Ndm > Ngas and has `--phases-from-ndm`.
  - `make_production.py --pm-refine 2 [--data-files dm]`.
  - The checkpoint format is unchanged (the mesh has no state).
- **pm_refine = 1 is byte-identical.** Fast suite 115/125 (the known 10
  stored-RT failures); every PM and hydro stored reference passes;
  nightly 22/22 with the OpenMP FFTW library. **After the merge with
  `main` (2026-10-12, b56d4ed, and again after PR #29, c7a5f3f): fast suite 125/125 on klone** (the
  platform-dependent RT references are skipped there since `main`'s
  `platform_ref` label), including every pm_refine / FoF-cadence test;
  nightly 22/22 (jobs 41787154 and 41791863, 58–59 min).
- Tests (all pass), 16 new:
  - single-particle force against Ewald: the error is a function of the
    distance in mesh cells, so pm_refine = 2 is as good at d/2;
  - no self-force;
  - momentum conserved to 3×10⁻⁹ for every kick variant;
  - an r = 2 pancake is bit-identical to its r = 1 twin on a gas grid as
    fine as the mesh;
  - pancakes with r = 2;
  - FFT and full-loop thread-count independence;
  - restart with Ndm > N.
- Gas+DM Zel'dovich pancake (both kicks): the DM errors of pm_refine = 2
  at N equal those of the original at 2N, and the gas is as good or
  better.
- **HMF, 40 Mpc/h with 1024³ DM** (`$RUNS/hmf512_40mpc_r2`, 55 steps,
  173 GB), against `hmf256`:
  - 0.73–0.89 down to 20 particles (1.3×10⁸ M☉), with no extra falloff
    near the limit;
  - pm_refine = 1 (512³ DM) has none of these halos and 10–45% at
    10⁹–10^9.5 M☉;
  - 10 Mpc/h controls with the same DM ICs attribute the 10–25% deficit
    to the gas grid being 2× coarser than the mesh;
  - against the same-configuration 10 Mpc/h control the big box is flat
    in particle number (0.84–0.94, sample variance).
- Cost per step (no RT): ~60 s against 29 s, mostly the on-the-fly FoF on
  10⁹ particles (32 s). PM 13 s (30 s before the r > 1 speed-ups:
  parallel `link_dm`, stored mesh force, FFT cap); 174 GB peak.
- **FoF cadence** (user: "FoF should definitely run less often than
  every step"): `fof_dt_myr`.
  - The FoF runs every Δt Myr; in between the cached halos are reused,
    drifted, and the sources re-assigned at the current z.
  - The cache is in the checkpoint (version 7).
  - Default 0 = every hydro step (byte-identical).
  - Tests: `thread_full_fof_cadence`, `restart_smoke_fof_cadence`.
  - In the 512³ production schedule (39 source steps, 20–30 Myr apart
    until overlap): 20 Myr → 33 FoF calls, 30 Myr → 22, 50 → 16. That is
    only 3–12 min saved at 1024³; 20 Myr suggested.
- **Abundance matching (user decision 2026-10-11):** Sheth–Tormen refit to
  the FoF halos ≥ 1000 particles of the 40 Mpc/h 1024³ run (A = 0.3458,
  a = 0.6164, p = 0.3), `data/uv_lf/am_params_st_fof.txt`, for every box
  and pm_refine. Data/fit 0.92–1.07 at z = 5.5–8; the 512³ and 10 Mpc/h
  boxes agree; the 1024³ box LF matches the observed LFs to 0.9–1.1
  wherever halos are resolved. `am_fit`/`hmf_table --st-params`,
  `tools/analysis/fit_st_fof.py`. FoF stays every hydro step (user).
  **f_esc needs recalibrating with the new parameters.**
- Decided (user, 2026-10-11): FoF every hydro step (`fof_dt_myr` stays
  as an option, default 0); abundance matching on the ST refit (the
  R(N, z) correction is superseded).
- **Open (user):** a production run with pm_refine = 2 (f_esc to
  recalibrate with `am_params_st_fof.txt`).

## Done 2026-10-12: nightly workflow out of disk (branch `claude/new-session-knktw3`)

The first scheduled `nightly.yml` run (on `main` at d8d6029) died after
2 h 50 min with "No space left on device", leaving no log.
- **Cause:** the full hydro tier keeps every run in `build/`. A dry run
  of the generated problems gives 6.9 GB for the legacy scheme and 7.6 GB
  for unsplit (KH and the pancake ~2 GB each). The repository is private,
  so the job gets the standard private-repo runner: 2 cores and 14 GB of
  disk (from memory, not checked against GitHub's docs; the workflow now
  prints `nproc`, `free` and `df`).
- **Fix:** `run_suite.py --clean` removes each test's problem and run
  directories once it is analysed (the results JSON stays); the nightly
  full-tier CTests pass it. `nightly.yml` runs the label as three jobs,
  each on its own runner: `rt-full` (full-loop references, pool guard,
  Stromgren), `hydro-legacy` and `hydro-unsplit`. It uses ctest
  `-j$(nproc)` and a 350-minute limit per job.
- **Measured here** (4-core container; each hydro scheme pinned to 2
  cores, as on a runner): `rt-full` 8/8 in 30 min on 4 cores, peak 2.5 GB
  (`recomb_stromgren` 2.2 GB). `hydro-legacy` 7/7 in 1 h 41 min, peak
  3.1 GB. `hydro-unsplit` 7/7 in 1 h 39 min, peak 2.7 GB. Not yet run on
  GitHub.
- **Open, for the user:** the daily cadence uses roughly 4–5 runner-hours
  per night, beyond the included Actions minutes of a private repository
  on the Free and Pro plans. The hydro jobs could run weekly instead.

## Done 2026-10-12: rays, M1 and OTVET at 40 Mpc/h, 512³ (branch `rt-methods-512`)

**`docs/rt_methods_512.md`.** Three runs differing only in `rt_method`
(case A + transported recombination radiation, `c_reduced = 0.2`,
f_esc = 0.23, `redshift_per_distance`) plus rays with case B; runs
`$RUNS/reion512_rays{,_m1,_otvet,_caseB}`, comparison
`$RUNS/rt_methods_512/`, movie `docs/movies/rt_methods_512.mp4`.
- **Code:** whole-box Γ_HI columns in `movie/frames.txt` (volume mean,
  median and mean over x_HII > 0.5, f_V(Γ > 10⁻¹⁴)); field `gammaHI`
  (HI rate only) for movie frames and snapshots; `restart_keep = n`;
  `data_files = gas`; `make_production.py --fields --restart-keep
  --data-files --recomb-case --recomb-rad --recomb-rad-block`, **case A +
  RR is now its default** (user); readers of `frames.txt` accept both
  formats. Fast suite on klone 107/107 after merging `main`; `movie_slab` checks
  the Γ columns against the cubes.
- **Tools:** Γ row in `compare_movie.py`, Γ column in `stills.py`, Γ
  history/maps/PDFs in `rt_methods_runs.py`, `gamma_power.py` (P_Γ, r(k)),
  `igm_stats.py` reads `gammaHI.bin`, `rt_methods_post.slurm`
  (`SETS`, `EXTRA`, `IGM=1`), `field_cubes.slurm` (field cubes at every
  step from a checkpoint or a rerun, bit-identical).
- **Cost (one node):** rays A + RR 14.3 h / 246 GB, rays B 8.6 h / 207 GB,
  M1 4.2 h / 143 GB, OTVET 4.8 h / 146 GB; pool guard never fired.
  Recombination rays cost the rays 1.67× (up to 20× per step at z ≈ 11).
- **Results:** histories and τ_es (0.053) agree to |Δx_V| ≤ 0.017; the
  mean Γ after overlap agrees to 1–2 %; the Γ distribution does not
  (16–84 %: rays ±35 %, OTVET ±22 %, M1 ±13 → ±6 %). P_Γ at k ≲ 6 h/Mpc:
  M1 0.07–0.4× the rays and decorrelated (r = 0.1–0.6 at k ≲ 1.5), OTVET
  2–9× with r ≥ 0.95; both grow with time after overlap. ⟨F_Lyα⟩ at fixed
  ⟨Γ⟩ differs by 20–35 % between methods. RR: Γ +10 %, λ_mfp −30 %.
- **Found and fixed (2026-10-12):** the rays' block emission of recombination
  radiation moves a dense cell's own recombination photons to the block's
  emitting cell, so case A + RR makes spurious self-shielded clumps (≈ 90
  cells holding 62 % of the HI at z = 5.44; case B none). New option
  `recomb_rad_cell_onspot = τ` (default 0; `make_production.py` 1): cells
  thicker than τ at the HI edge keep their photons on the spot. 128³ test:
  residual HI −4×, history and τ_es unchanged (`docs/rt_methods_512.md` §6c).
  The 512³ case A + RR ray run predates it and is not rerun (user); its
  post-overlap residual HI, ρ_HI power and λ_mfp are flagged in the doc.
- **Open:** compare P_Γ with the user's analytic prediction; a
  substep-averaged Γ to remove the rays' sampling noise; disk — the runs'
  checkpoints (≈ 0.9 TB, incl. a saved 166 GB step-48 checkpoint of the
  ray run) can be deleted once no restart is needed.

## Done 2026-10-12: rays crossing k cells per substep (branch `rt-multicell`, PR #27)

**`docs/rt_multicell.md`.** This tests a coarse RT substep for the RT on
AMR (Stage F). Instead of sub-cycling level l 2^l times, rays cross 2^l
fine cells per coarse substep. On the uniform grid that is k cells per
substep with a k times longer substep at the same ĉ.
- **Flag:** `rt_cells_per_substep = k` (1–16, default 1 = the original,
  byte-identical; `legacy_rt = 0` and `rt_method = rays` only; `rt_driver`
  and `radhydro`; checkpoint version 6, a restart may change k). In the
  shared kernels, so the AMReX backend supports it (ghosts and local
  `Redistribute` ≥ k + 1; round-off tests at k = 2, 4).
  `deterministic_parallel` domains d ≥ 2k + 2.
- **Generalisations k forced:** the rate uses the crossing speed
  k·len_rt/dtsec_rt; the split clamp is [rmin, rmin + k]; for k > 4
  sources emit at the nside that covers the first path.
- **New options, off by default:** `photon_conserve = 1` fixes **B17**
  (new in `docs/port_notes.md`: the photon limit of `photo_gas_cell` stops
  before converging, so photon-starved front cells ionise without the
  photons; 1.8 % of the ionisations at k = 1, growing as k²).
  `ray_deposit = exposure` keeps a ray's photons for the cells further
  along its path unless absorbed. With the share deposit they jump up to
  k − 1 cells past I-fronts.
- **k = 1:** byte-identical; fast suite 117/117 (5 new tests), nightly label 22/22, AMReX label 54/54.
- **Results** (exposure + pc against k = 1): the uniform I-front at c = 1
  is within 0.04 cells for k ≤ 4 and 0.15 for k = 8. At 0.1c, k = 4 lags
  2.3 cells while the front is light-limited. `uniform_8src` fronts are
  within 0.02 cells (k ≤ 4); `lognormal_16src` x_HII,M is −1.8/−2.9/−14 %
  at k = 2/4/8. In the 64³ production configuration at 0.1c, τ_es is off
  by −0.12/−0.52/−1.6 % and T_M by 5/10/20 % early. At c = 1 (to z = 9), k = 4 matches k = 1 to 3e-5 in τ_es, Δz = 0.003 and 0.07 cells, with T_M 3 % high. The RT per hydro step falls only 1.3× at k = 2 and 4 (more live rays, k cells per ray-substep). k = 8 is 2× slower at 64³, because the deterministic domains leave one per colour.
- **What fails first:** the lagged τ at fronts moving more than one cell
  per substep (v_front > ĉ/k). The transport over k cells is accurate
  (k = 8 at 8ĉ matches k = 1 at ĉ to 1 %); the error is the longer
  substep. So on the uniform grid k > 1 equals fewer substeps and is not a
  speed option.
- **Recommendation for the AMR RT (§9, for the user to decide):** a
  mixture. Use the coarse substep with 2^l cells per substep, the exposure
  deposit and `photon_conserve`. Add photo-chemistry sub-cycling in fine
  cells, and transport sub-cycling only in patches where a front outruns
  the substep.
- **Tests:** `ctest -L multicell` (`multicell`, `multicell_exposure`,
  `photon_conserve`, the thread and restart tests, AMReX round-off).
  `tools/hyak/rt_multicell.slurm` is a 128³ repeat of the production
  comparison for the user to run.
- **Follow-ups (not done):**
  - an exposure field for Γ and a corrector pass of step 1 (§6);
  - 27 deterministic colours so that k = 8 parallelises at 64³;
  - `amrex_full64_vs_serial` (nightly) was not re-run on this branch;
  - the 128³ repeat on klone.

## Done 2026-10-11: Stage D, the ray-tracing RT on AMReX (branch `stage-d-amrex`, PR #24)

**`docs/stage_d.md`.** Uniform grid, CPU first; the serial port stays the
bit-for-bit legacy reference and the AMReX path is the new option
`rt_backend = amrex` (`legacy_rt = 0` only; AMReX optional,
`-DRADRAY_AMREX=ON`).
- **Milestone 1, one physics implementation:** the spike's ray and RT-cell
  kernels moved to `include/radray/kernels/` (`ray_kernels.hpp`,
  `rt_cell.hpp`, `healpix_hd.hpp`, `consts_hd.hpp`) and the serial port
  calls them (`Ray` is `rrk::RayP` + links; cast, advance, split, merge,
  emission, redshifting, `photo_cell`, rates, HEALPix exist once). Fast
  suite 100/100 and the nightly label unchanged, every flag combination
  byte-identical. Checkpoint version 5 (the old ray layout is read).
- **Milestone 2, the library component** `src/amrex/rt_level.cpp`: rays in a
  `ParticleContainerPureSoA`, cell FabArrays, int64 deposits with
  `SumBoundary`, 2 ghost layers with the reach assertion, `Redistribute`
  every substep, 128-bit fixed-point RT statistics; the full source model,
  thick-source deposits, the pool guard, redshifting and `post_rt` in the
  hydro loop, movie frames, checkpoints; wired into `rt_driver` and
  `radhydro` (rank 0 writes; the hydro/PM run redundantly on every rank in
  Stage D). Bitwise identical to `spike/serial rt_serial` for 1/2/4/8
  ranks × 1/2 threads × box sizes 32/16/8 (and 4 ghosts, global
  Redistribute); round-off against `rt_driver --set legacy_rt=0` on the
  five RT problems; the full loop rank- and thread-independent with
  bit-identical restarts.
- **Milestone 3, R-struct:** `ray_encoding = rstruct`, 28 B of ray data per
  ray (80 B float; 48 vs 100 B per particle with AMReX's position and id),
  dithered. Errors against the float layout: x_HII ≤ 5e-4, τ_es ≤ 5e-6,
  T_M ≤ 1e-3, 1 % rms per ionised cell, I-front ≤ 0.03 cell on
  `lognormal_16src`/`uniform_8src` (100 steps) and the 64³ production
  configuration, i.e. 10–100× inside the acceptance metrics.
- **Milestone 4, tests:** `ctest -L amrex` (43 tests: the bitwise matrix,
  the five round-off comparisons, threads, R-struct, 1 vs 2 ranks of the
  full loop, restarts; nightly `amrex_full64_vs_serial`). The 64³
  production run on the backend reproduces the serial history to 1e-5
  (τ_es = 0.05224 in both). Timing (4-core VM, 64³, two hydro steps
  from a production checkpoint): serial OpenMP 23.5 s of RT on 4 threads,
  backend 24–27 s for any of 1×4, 2×2, 4×1 ranks×threads, 74 s on one
  core (serial 87 s), R-struct +30 %; after removing the CPU atomics
  (first measurement 137 s: a shared histogram and 13 atomics per
  deposit serialised the threads). 128³ (22.5 M rays): serial 149 s,
  backend 129–152 s on 4 cores (4 ranks × 1, 32³ boxes best), 391 s on one
  core (serial 599 s), R-struct +26 % time, −36 % memory. Rank 0's peak
  memory at restart (10–11 GB at 128³) is open. The klone
  256³ job (24 ranks × 8 threads) is `tools/hyak/amrex_scaling.slurm`,
  **the user runs it**.
- **Milestone 5, GPU:** scaffolding only (CUDA CMake target, device rate
  tables, `tools/hyak/build_amrex_gpu.sh`, `amrex_gpu.slurm`); **not
  compiled** (no nvcc ≥ 12.2 here).
- Open: `recomb_rad` on the backend; the per-box serial folds and host
  copies for a GPU build; a team-level step 1 for source cells; Stage E
  (distributed hydro/PM, the §3.3 multi-node hydro slowdown).

*Last updated: 2026-10-11: slab-only movie frames `movie_slab`, the movie-reader speed fix and `POST=sbatch` (branch `movie-slab`, not merged). Before that, 2026-10-10: `redshift_per_distance` (branch `redshift-per-distance`, not merged); IGM diagnostics (branch `igm-diagnostics`); recombination radiation with the moment RT and helium lines (branch `recomb-moments`, merged into `main`); status assessment and the Hyak production and Stage D prompts ("Threads to launch"); B16 fix `ray_rotate` merged into `main` (branch `claude/exciting-clarke-zn62ih`; production uses `ray_rotate = 3`). The same day: the framework-spike Hyak CPU and GPU benchmarks (PR #19, branch `spike-hyak-bench`: AMReX approved, no ACCESS proposal for now), case A recombination and recombination radiation (branch `recomb-radiation`), and moment RT (M1, OTVET) with its 256³ klone comparison (branch `claude/elegant-bell-rqd3l1`). Before that, 2026-10-09: the survey (PR #16), `hyak-setup` (PR #17), `movies` (PR #12) and `production-run` (PR #7).*

## Production run at 256³ (branch `production-256`, started 2026-10-10)

The production thread of the 2026-10-09 list ("Threads to launch", item 2),
run on klone from the worktree `/gscratch/astro/mcquinn/radhydro/prod256-worktree`
with runs under `$RUNS = /gscratch/astro/mcquinn/radhydro/runs` and Slurm logs
in `/gscratch/astro/mcquinn/radhydro/logs/prod256/`. Settings (user decisions):
256³, 10 Mpc/h, `c_reduced = 0.1`, `nray_max_factor = 16`,
`legacy_rt = legacy_physics = 0`, `deterministic_parallel`, `rt_substep_carry`,
`ray_rotate = 3`, `sfr_model = abundance`, log ξ_ion = 25.38, f_esc calibrated
to τ_es = 0.054, and **`hydro_scheme = unsplit`** (the recommendation of
`docs/hydro_unsplit.md` §10; the decision placeholder in the thread brief was
not filled in, so this thread took the documented recommendation; every
earlier 256³ run used `legacy`). `make_production.py` gained `--hydro-scheme`.

**Step 0, recovery of the earlier attempt (2026-10-09 16:35–16:46).** `sacct`
shows no production, calibration or no-source run from that attempt: its
build jobs 41686559/60 were cancelled, 41686777 is the fast suite (the 10
known stored-reference failures, hence "FAILED") and 41686778 the nightly
suite (19/19). The run directories it left: `$RUNS/cal128_c01/` (only the
`ics -> ../reion128/ics` link, no runs) and `$RUNS/hmf256/` (ICs and a
`params.txt` with `tvir_min = 1e30`, never run; its ICs are byte-identical
to `reion256/ics`, seed 7). Its draft `--c-reduced` option for
`calibrate_fesc.py` sits uncommitted in the main checkout; this thread uses
`--extra c_reduced=0.1` instead. Nothing was reusable except the ICs: the
finished 256³ runs of `docs/cluster.md` §7 and the rt_methods / recomb
siblings all use the global source model and `ray_rotate = 0`, so the
no-source, calibration and production runs below are all new. The older
root `/gscratch/astro/$USER/runs` no longer exists (moved to
`radhydro/runs` on 2026-10-09).

**Step 1.** `ray_rotate` was not on `main` at the start of the thread; while
this thread's merge of `main` into `claude/exciting-clarke-zn62ih` was in
its fast suite (job 41705532: 94/104, the known 10), the B16 thread merged
the same branch as PR #20. The duplicate merge was dropped and
`production-256` branched from `main` at 6dab3d1.

**Progress (updated as the thread goes):**

| step | state |
|---|---|
| 2. build and test `main` on a node | done: fast suite 94/104 (job 41705708; the 10 known stored-RT-reference failures), nightly 20/20 (job 41705709, 58 min); `docs/cluster.md` §3 |
| 3. 256³ mass function | done: `docs/hmf_validation.md` (256³ section), `data/hmf/fof_256_10mpc.txt`, `data/uv_lf/am_params_256_10mpc.txt`; run `$RUNS/hmf256` (2 min 15 s on 96 threads) |
| 4. f_esc at 0.1c | done: **f_esc = 0.28** (`docs/production_run.md` §8, runs `$RUNS/cal128/fesc_*`, 9–10 min each on 96 threads); the 256³ τ_es check is the production run itself |
| 5. production run | **done: `$RUNS/reion256_f0.2`, f_esc = 0.2** (`docs/production_256.md`): 1 h 30 min on a whole node, reionization ends at z = 5.6–5.7, τ_es = 0.057; movie `docs/movies/production_256_c01.mp4`. The f_esc = 0.28 run (`reion256_prod`, ends z = 6.44, τ_es = 0.063) 0.15 (`reion256_f0.15`, x_V = 0.87 at z = 5.5) and 0.1 (`reion256_f0.1`, does not finish) bracket it |
| 6. c convergence | done: `docs/production_run.md` §9; 0.1c delays the end of reionization by Δz = 0.4 against full c (0.3c: 0.14), the midpoint by 0.15, τ_es 2.5 % low |
| 7. ray-precision check | done: `docs/ray_compression.md` §6.2 (`$RUNS/p128/prec`, job array 41705715) |
| 8. STATUS, PLAN, PR | this entry; PR opened for `production-256` |


## Done 2026-10-11, branch `movie-slab` (merged into `main`)

**Slab-only movie frames, faster movie tools and post-processing as a
separate job (`docs/movies.md`, "Slab frames").**
- **Problem.** A movie frame was a full cube per field: about 160 GB per
  512³ run at Δz = 0.1. The tools read only a slab of it.
- **New option.** `movie_slab = t` (default 0 = the full cube, byte-identical
  to before) and `movie_slab_axes` (default `xyz`).
  - Each frame field becomes `movie/frame_NNNNN_<field>.slab`: one block
    per axis, holding cells N/2 − t/2 … N/2 − t/2 + t − 1 along that axis,
    float32, Fortran order.
  - The geometry is in `movie/slab.txt`. A restart with a different
    geometry stops with an error.
  - `frames.txt` is unchanged: x_HII,V and x_HII,M are whole-box sums.
  - Disk with t = 8, at 512³: 25 MB per field instead of 537 MB, so 75 MB
    instead of 1.6 GB per frame of fHI, temp and rhog.
  - `make_production.py --movie-slab 8` sets it, recommended for N ≥ 256;
    the default 0 writes no line.
- **Tools.** A shared reader, `tools/movies/movie_frames.py`, serves
  `make_movie.py`, `compare_movie.py`, `stills.py` and `compare_stills.py`.
  They read both kinds of frame.
  - With slabs, the slice must lie in the stored slab; otherwise the tool
    says which cells are stored.
  - `reion.py` and the other tools that read only `frames.txt` need nothing.
  - `rt_methods_runs.py` needs whole cubes for its field statistics. With
    slab frames it falls back to the zdata1 field outputs, and says so.
- **Speed: whole-cube reads fixed.** The old slab reader called `np.take` on
  the memory-mapped cube. That copies the whole file, so each 512³ field was
  read and transposed in full. This made `make_movie.py` take 1–2.5 h after
  every 512³ leg.
  - The new reader slices instead. It reads the same values, and stills are
    byte-identical to before.
  - Synthetic 512³, 6 frames: 106 s → 1.6 s (slabs) for files not yet in
    the page cache, and 9.5 s → 5.4 s for cached cubes. `stills.py`:
    46 s → 5 s.
- **Post-processing.** `tools/hyak/reion_post.slurm` now holds the
  post-processing that `reion_production.slurm` ran after every
  successful leg.
  - `POST=1` (default) runs it in the same job, as before.
  - `POST=0` skips it.
  - `POST=sbatch` submits it as a separate 16-core job (`POST_CPUS`,
    `POST_MEM`, `POST_OUT`), so the big node is released at once.
  - `POST=sbatch` has not been tried in a production job yet.
- **Tests.**
  - New: `movie_slab` (smoke full loop: slabs against the cubes, frames.txt,
    reion.py, identical make_movie and stills images from cubes and slabs,
    the error messages, the planar style) and `restart_smoke_det_movie_slab`.
  - Defaults: the main build (195426c) and this branch give byte-identical
    outputs on the smoke problem with movie frames, 337 files including 44
    frame files, for both legacy settings.
  - Fast suite on klone: 101/111 pass. The 10 failures are the known
    platform ones (`ref_*lognormal_16src*` ×6,
    `ray_dump_*_lognormal_16src_smallbuf` ×2, `ref_c01_*` ×2).

## Done 2026-10-10, branch `redshift-per-distance` (merged into `main`)

**Redshift per distance travelled with a reduced speed of light
(`docs/production_run.md` §1, "Redshifting per time or per distance").**
- Problem: `ray_redshifting` and `moment_redshift` scale frequencies by
  fscale = (a − da)/a once per hydro step, per unit time. At ĉ < c the
  radiation then loses c/ĉ times more energy per distance than real
  photons. At ĉ = 0.1c and z ≈ 5.5 the 15.7 eV group falls below 13.6 eV
  after ≈ 6–7 pMpc (≈ 70 pMpc at c), comparable to λ_mfp after overlap;
  at 0.01c after ≈ 0.7 pMpc. Γ_HI is biased low for a given emissivity.
- New option `redshift_per_distance` (params.txt / `--set`, `radhydro`
  and `rt_driver`; default 0 = the original code path):
  fscale_eff = fscale^s, s = min(nstep_rt·dl_rt/dl_c, 1), the distance the
  radiation moved in the step (actual `nstep_rt`, after nint,
  `rt_substep_carry` and the ≥ 1 guard) over the light distance of
  `calc_timestep`. No effect with `c_reduced ≥ 1`. Rays and M1/OTVET.
  Independent of `legacy_physics` (the running production runs use
  `legacy_physics = 0` and are unchanged). Not in the checkpoint: can be
  changed at a restart like `c_reduced`. Recorded in the `rt_driver` log,
  the `radhydro` summary line (when set) and the `ray_dump` json;
  `make_production.py` writes it; **production default `= 1` since
  2026-10-11 (user decision, `docs/PLAN.md`)**, `--redshift-per-distance 0`
  for the original.
- Tests: `redshift_distance` (unit) and `redshift_distance_smoke`
  (`rt_driver`, rays and m1; physics label), both pass. Fast suite on
  klone (gcc 13): 99/109 pass; the 10 failures are the same ones as on
  `main` without the change (`ref_*lognormal_16src*` ×6,
  `ray_dump_*_lognormal_16src_smallbuf` ×2, `ref_c01_*` ×2: mismatches with
  the stored references on this platform, e.g. last-digit rt_stats values).
- **Open (user):** whether production runs should use it. Not turned on
  anywhere.

## Done 2026-10-10, branch `igm-diagnostics` (merged into `main`)

**IGM diagnostics for the f_esc calibration (`docs/igm_diagnostics.md`).**
- `tools/analysis/igm_stats.py` measures a run's snapshots (z ≤ 7.1) to
  JSON:
  - Γ_HI from the `gamma` field (s⁻¹, last RT substep): volume average,
    ionized-cell averages, transmission-weighted;
  - the 912 Å mean free path from random, ionized and source starts
    (periodic random-direction sightlines, 1/e and exponential fit);
  - the Lyα mean flux in redshift space (u_gas velocities, Doppler,
    top-hat cells) and the τ rescaling A to Bosman+22;
  - ṅ_ion at every hydro step from `stats.txt` `Luv`:
    ṅ = 0.2·10^25.2·1.0001·Luv. **No C++ output is needed.**
- `tools/analysis/igm_plot.py` makes the 4-panel comparison with
  `data/igm/igm_z5_6.txt` (brought in from `fesc-z`) and a table.
  `tools/hyak/igm_diag.slurm` runs both on a node.
- 256³/10 Mpc/h runs: figure `docs/figures/igm_256.png`, outputs in
  `runs/igm_diag/`.
  - ⟨F⟩ and Γ both point to f_esc ≈ 0.23–0.25 at z = 5.4–6.
  - ṅ(f_esc = 0.2) = 10^51.0 at z = 5.42, within the Becker+21 errors.
  - At fixed Γ the simulated λ_mfp is ~2.7× longer than observed
    (unresolved absorbers, box 2.2 pMpc < λ), so λ cannot calibrate these
    runs.
  - The RSLA (ĉ = 0.1c: delay λ/ĉ, enhanced ray redshifting) probably
    lowers Γ/ṅ.
- Open:
  - run the tools on the 512³/40 Mpc/h run when it has z < 6.5 outputs
    (the memory and time were checked on a synthetic 512³ snapshot);
  - check the Gaikwad+23 Γ definition against the paper.

## Done, merged into `main` 2026-10-11 (branch `fesc-z`)

**Redshift-dependent escape fraction and the emissivity of the runs.**
- `f_esc_beta`, `f_esc_z0`, `f_esc_max` (abundance-matched sources):
  f_esc(z) = min(f_esc_max, f_esc ((1+z)/(1+f_esc_z0))^β), the power law of
  D'Aloisio et al. (declining emissivity near the end of reionization).
  β = 0 (default) is the constant f_esc exactly. Unit test in
  `test_abundance_matching`; `make_production.py --f-esc-beta`.
- `tools/analysis/emissivity.py` (on `main`): escaped ṅ_ion(z) of the runs
  from FoF catalogs (hmf256: same ICs), vs the Lopez et al. median read by
  eye from D'Aloisio et al. Fig. 1. `reion256_prod` (f_esc = 0.28) matches
  that median at z ≳ 9 but is 2–2.5× above it at z < 7.5. Matching it with
  these halos needs f_esc ≈ 0.123 ((1+z)/7)^1.31 (0.12 at z = 6, 0.22 at
  z = 10), a milder decline than their β = 2.6–3, because the
  abundance-matched intrinsic emissivity already flattens at z < 7.
- The z = 5–6 data (`data/igm/igm_z5_6.txt`, `emissivity.py --obs`) need
  more than that law at z ≈ 5: a constant f_esc ≈ 0.15–0.2 with the hmf256
  halos. The run with that law (`reion256_fz131`) was therefore cancelled,
  and calibration moved to the 40 Mpc/h 512³ runs (constant f_esc; see
  the IGM diagnostics entry above). No run uses `f_esc_beta` yet.
- Production runs now end at z = 5 (user, 2026-10-10: Lyα forest
  comparison); `make_production.py` default.

## Done, merged into `main` 2026-10-10 (branch `recomb-moments`)

**Recombination radiation with the moment RT, the photon energy, and the
helium lines (`docs/recomb_radiation.md` §2.1–2.3, §3, §4.3).**
- **Moment RT:** `recomb_rad = 1` now works with `rt_method = m1 | otvet`.
  - Every cell adds its recombination photons to its own photon density
    (isotropic, zero flux), with no blocks or pool, and case A everywhere.
  - Strömgren: R/R_B = 1.007 (M1) and 1.006 (OTVET).
  - 256³ at 0.1c (`reion256_c01_{m1,otvet}_caseA_rr`):
    - history within Δz ≤ 0.03 of the same method's case B, τ_es
      unchanged;
    - ionised gas 3–5% hotter before overlap and 18% hotter at z = 6 (rays:
      14%);
    - about 20% of the recombination photons are lost to redshift;
    - cost +4% RT time (rays: +43%).
  - Movie: `docs/movies/recomb_256_c01_moments.mp4`.
- **Photon energy:** the mean excess over threshold now comes from the
  Milne relation, integrated with the code's cross-sections, replacing kT.
  - H: 0.96 kT at 10⁴ K and 0.88 kT at 4×10⁴ K.
  - This matches the extra case-A cooling of the Hui & Gnedin fits to 2–3%
    of kT, so the energy is consistent with `legacy_physics = 0`.
- **`recomb_rad_lines = 1`:** H-ionising helium recombination photons:
  - HeI 19.8 and 21.2 eV lines and two-photon decay: 0.97 per HeII
    recombination;
  - HeII Lyα, two-photon decay (1.42 photons per decay) and Balmer
    continuum.
  - Strömgren with M1: +3.2% in R, as expected for ~8% extra photons.
  - **The branching fractions are from memory (Osterbrock & Ferland ch. 4;
    Nussbaumer & Schmutz 1984 two-photon fit) and need checking against
    the sources.**
- Fast suite: 94/104, the same 10 known failures. New tests:
  - fast: `thread_rt_recomb_m1_lognormal_16src` and
    `restart_smoke_recomb_otvet`, both with the lines;
  - nightly: `recomb_stromgren_{m1,otvet}`.
- Open: no 256³ run with the lines (user, 2026-10-10: helium is unimportant enough that one is not needed); helium branching fractions and the two-photon fit still to check against Osterbrock & Ferland (2006) and Nussbaumer & Schmutz (1984).

## Done, merged into `main` 2026-10-10 (branch `recomb-radiation`)

**Case A recombination and recombination radiation transported by the rays
(`docs/recomb_radiation.md`).**
- New flags, all off by default:
  - `recomb_case = A|B`;
  - `recomb_rad = 1`, which needs case A, the rays and `legacy_rt = 0`;
  - `recomb_rad_nside`, `recomb_rad_block`, `recomb_rad_pool`.
- How it works:
  - Each ionised cell's ground-state recombinations (α_A − α_B, for HII,
    HeII and HeIII) are buffered.
  - Each b³ block launches them as 12·nside² rays from one rotating cell,
    while there is room in the ray pool. The stellar splits are reserved
    first.
  - Blocks that are optically thick, too faint, or have no room fall back
    to case B on the spot, so no photons are lost.
  - Checkpoint version 4.
- With the defaults the code is bit-identical. The fast suite gives
  92/102: the same 10 known 1-ulp failures, with mismatch details
  byte-identical to `main`.
- New tests:
  - fast: `thread_rt_recomb_lognormal_16src`, `restart_smoke_recomb`;
  - nightly: `recomb_stromgren`, run by `tools/analysis/recomb_stromgren.py`.
- Strömgren check: case A gives R_A/R_B to 1% of the temperature-corrected
  value, and case A + RR recovers R_B (1.002 with block 1).
  With `ray_rotate = 3` (2026-10-11): the B16 holes in case B are gone,
  and the block-2 excess of A + RR falls from 5.0% to 3.7%; the rest is
  the wider edge (`docs/recomb_radiation.md` §3).
- 256³ at 0.1c (block 4), runs
  `/gscratch/astro/mcquinn/radhydro/runs/reion256_c01_caseA{,_rr}`, comparison
  in `.../recomb_reion256_c01/`. Movie: `docs/movies/recomb_256_c01.mp4`.
  - Case A alone delays reionization by Δz ≈ 0.25 and lowers τ_es from
    0.0904 to 0.0880.
  - Case A + RR follows case B to Δz ≤ 0.013 up to overlap (τ_es 0.0905),
    with ionised gas 1–3% hotter.
  - After overlap it moves toward case A, as it physically should, since
    the ionised IGM is thin to its own recombination photons. At z = 6 the
    ionised gas is 14% hotter than case B (case A: 25%), and the residual
    x_HI is about α_A/α_B higher.
  - The pool is full during overlap, so only 53–56% of the recombinations
    up to then are launched; 82% are by the end.
  - Cost: 1.46× wall (2:16:39 against 1:33:51), with 13% more memory.
- Tools: `tools/hyak/recomb_runs.sh` and `tools/hyak/recomb_post.slurm`.
- Found, not caused by this work: with `deterministic_parallel`,
  `lognormal_16src_smallbuf` (`nray_max_factor = 1`) overflows the ray pool
  on `main` too.
- Open:
  - transport HeII Lyα and the other ionising recombination lines;
  - a larger pool, or coarser emission during overlap, so that more of the
    emission is launched;
  - tag recombination rays to measure their losses separately.

## Done, merged into `main` 2026-10-10 (branch `claude/elegant-bell-rqd3l1`)

**Moment RT: M1 and OTVET as alternatives to the ray tracing
(`docs/rt_moments.md`).**
- `rt_method = rays (default) | m1 | otvet` in `rt_driver` and `radhydro`.
  A two-moment photon solver per frequency group on the RT grid
  (`src/rt_moments.cpp`): explicit first-order GLF transport at ĉ,
  `moment_nsub = 4` subcycles per RT substep, and the M1 closure or the
  optically thin variable Eddington tensor (direct sum or FFT, every hydro
  step).
- Sources, `photo_cell` (absorption through `rt_grid%fgam`) and the redshift
  are the rays' physics, unchanged. `ray_redshifting`'s spectrum update is
  factored out (`redshift_spectrum`) with identical arithmetic.
- The defaults are untouched: the full fast suite, 93 tests including the
  live gfortran comparisons, passes. New: `ctest -L moments`, 7 tests (unit,
  I-front vs finite c, threads, restarts). Checkpoint version 3.
- Results:
  - Photons are conserved to float precision.
  - Thread-count independent; bit-identical restarts.
  - I-fronts converge to the finite-c solution: +9% (M1) and +7% (OTVET)
    at 10 cells of light travel, +2.5% and +1.6% at 30. The first-order
    diffusion makes small fronts run ahead (+63% at 2 cells).
  - Shadows behind a dense clump: OTVET sharp, M1 slightly filled in
    (x_HII 0.06).
  - 16-source lognormal box: the moment methods end 4–8% above the rays in
    x_HII, with about 1.6× thicker fronts.
  - 5.5–6.5× faster than the rays on that box (1 thread, 32³), at about
    0.7 µs per cell-substep.
- **256³ production comparison on klone, done** (`docs/rt_moments.md` §6).
  M1 and OTVET siblings of `reion256_c01` (0.1c) and `reion256` (0.01c),
  made by `tools/hyak/rt_methods_runs.sh` and post-processed by
  `tools/hyak/rt_methods_post.slurm`. Runs are in
  `/gscratch/astro/mcquinn/radhydro/runs/reion256{,_c01}_{m1,otvet}`, the
  comparison in `.../rt_methods_{c01,c001}/`.
  - History: |Δx_HII,V| ≤ 0.018 from the rays at every z, and τ_es within
    1% (0.1c: 0.0904 / 0.0905 / 0.0906). The end of reionization moves by
    Δz ≤ 0.12.
  - Morphology: OTVET is much closer to the rays than M1. It has 2–3× fewer
    cells off by more than 0.1 in x_HII, and corr(log T) ≥ 0.87, against
    0.08–0.6 for M1 around overlap. The last neutral islands sit in
    different places with M1.
  - The temperature of ionised gas agrees to 1–2%.
  - At 0.01c only, the small early fronts run ahead (+20% x_V at z = 13).
  - Cost: 1.8× less RT time than the rays at 0.1c (49:35 and 51:39 wall,
    against 1:32:42), and 2.4–3.3× less at 0.01c. Half the memory.
    - The transport, 0.29 s per substep on 192 threads, meets the
      projection.
    - The unchanged `radiative_physics` is now 51–55% of the moment RT time.
    - The cost per substep follows the ionised volume, not N_source.
  - Side-by-side movies (rays | M1 | OTVET): `docs/movies/rt_methods_256_{c01,c001}.mp4`,
    made with the new `tools/movies/compare_movie.py` (`docs/movies.md`).
  - Fast suite on klone: 90/100. The 10 failures are the known 1-ulp
    stored-RT-reference platform differences (`docs/cluster.md` §3, plus
    the two ray-dump tests on the same references).
  - `rt_methods_runs.py` now compares at matched movie frames. The zdata1
    output redshifts drift apart once the hydro steps differ.
- Open: second-order transport; Iliev-test validation; M1 crossing beams;
  the OTVET formulation (time-dependent two-moment here; the published
  implementations differ and could not be checked, no journal access).

## Done (merged into `main`)

**Port of the original, bit-identical to gfortran builds (single-threaded, FFTW in place of MKL):**

| Component | C++ | Fortran reference | Notes |
|---|---|---|---|
| RT: ray tracing with HEALPix split/merge, photo-chemistry/heating | `apps/rt_driver` | `reference/harness` | `docs/port_notes.md` |
| Hydro (`hydro_tools.f90`, -DMF) | `apps/hydro_driver` | `reference/harness_hydro` | `docs/port_notes_hydro.md` |
| PM gravity (`pm_tools.f90`, `fft_tools.f90`) and Zel'dovich ICs | `apps/pm_driver`, `tools/ics` | `reference/harness_pm` | `docs/port_notes_pm.md` |
| Full `radhydro.f90` loop | `apps/radhydro` | `reference/harness_full` | `docs/full_run.md` |
| On-the-fly FoF halo finder, source model, legacy catalog reader/writer | `src/halos.cpp`, `src/halo_sources.cpp` | Fortran calls the same finder via a C API | `docs/halos_and_sources.md` |

The full loop works with legacy catalogs and with on-the-fly sources.

**Flags.** In both codes, `legacy_rt=1` and `legacy_physics=1` (the defaults)
give the original code.

`legacy_rt=0` turns on these RT bookkeeping fixes:
- B1: freed rays no longer steer the split/merge thresholds;
- B2: the thresholds are reset every substep;
- B3: the direction field is reset;
- B4: τ is updated in all cells;
- B8: up to 4 segments per step;
- B9: a 32-bit overflow is avoided.

`legacy_physics=0` turns on these physics fixes:

| Fix | Change |
|---|---|
| P1 | case-B recombination cooling |
| P2 | HeI 2³S excitation |
| P3 | HeII dielectronic recombination cooling |
| P4 | HeIII recombination typo |
| P5 | collisional-ionisation cooling uses the ionisation potential |
| P6 | HeII dielectronic recombination in the ionisation balance |
| P7 | HeII case A (Hui & Gnedin 1997) |
| P8 | T-dependent Gaunt factor |
| P9 | interpolated rate tables |
| P10 | HeI ground-state excitation (Glover & Jappsen 2007) |

Recombination radiation stays off. Deliberate model choices are unchanged:
overcooling suppression, the rho_source photon consumption, SN heating.

**Tools:** the comparison tool, quick-look figures
(`tools/analysis/test_gallery.py` → `docs/figures/tests_*.png`), and the cooling
figure.

**Ray compression study (ROADMAP §4, Stage B): done** (PR #13, branch
`ray-compression`); see `docs/ray_compression.md`.

- Optional ray snapshots (`ray_dump_*`) and a research-only lossy-precision
  instrument (`ray_quant_*`). Both are off by default, and the C++ stays
  bit-identical to the Fortran (`ctest -L raycomp`).
- Never-merged rays are determined by (source, age, nside, ipix) to
  float32 precision.
- Ray size:
  - fixed-width "R-struct": 29–31 B per ray (80 B of ray data, 88 B per slot);
  - rANS prototype (`build/ray_codec`): 5–9 B before overlap and 12.7 B
    after, with a 6-bit dithered photon total and 10-bit offsets. It costs
    230–310 ns to decode and 290–450 ns to encode per ray, against ~2 µs of
    RT per ray-substep.
- Dithered photon quantisation: 8 bits is at the 10⁻⁴ level in every
  test including the 64³ production configuration (0.01c); 1–2 bits pass
  the 32³ tests but reach 1 % and 15 % per-cell T scatter at 0.01c.
  Round-to-nearest is biased (≈1 % error at 6 bits).
- Many sources (128³, up to 1506 sources at the dumps): the source id
  costs ~3 bits per ray; the spectra diversify and the models must be
  refit every hydro step (redshifting), after which the size is the same
  12–14 B per ray as with 17 sources.
- Recommendation: R-struct with 8 dithered photon bits as the Stage D
  in-memory format, and rANS for checkpoints and MPI.
- The 128³ production-configuration precision check
  (`tools/production/hyak_precision.sbatch`) was run on 2026-10-10
  (`docs/ray_compression.md` §6.2): the 64³ conclusion holds.

**Design doc for Phases 2–3:** `docs/design_parallel_and_encoding.md`
covers Kokkos, MPI, sorted ray arrays, compact ray encoding and adaptivity.

**Production readiness (PR #10; `docs/production_run.md`, `docs/parallel.md`):**
- `c_reduced`: reduced speed of light via the original's `cscale`. Bit-identical
  between C++ and both Fortran harnesses. Includes an nstep_rt ≥ 1 guard,
  `rt_substep_carry` for exact total light travel, and an I-front test against
  the finite-c solution.
- OpenMP in hydro, PM, summaries, FoF and all RT grid loops. These are
  bit-identical to serial for any thread count.
- Ray tracing runs in parallel only with `deterministic_parallel = 1`
  (needs `legacy_rt = 0`). It uses 8³ domains swept by colour and is
  thread-count independent. It differs from the legacy order at about 1e-7.
  The 4-core speedup was not measured on an idle machine; re-measure on Hyak.
- Ray-pool guard (F3, `legacy_rt = 0`). Rays are now 88 B.
- F1 fix; bit-identical restarts (`restart_every`, `--restart`).
- `movie_dz` frames, written from inside the RT substeps; `ra_max` parameter
  (`legacy_rt = 0` only); `fields` and `data_files` output options.
- `nightly` CTest label (`-DRADRAY_NIGHTLY_TESTS=ON`).
- `tools/production/`: `make_production.py` (parameters), the timing table
  and the speed-up scripts.

**Hydro test suite (PR #10; `docs/hydro_tests.md`, `tests/hydro_suite/`):**
- Covers Sod (axes and diagonals, strong shock, 123), Galilean invariance,
  Sedov, sound waves, the Zel'dovich pancake with gas, an adiabatic
  cosmological box, and Kelvin–Helmholtz.
- **Key finding: the original scheme spuriously heats cold supersonic gas.**
  The temperature of unshocked cold gas is wrong by factors of 10–1000:
  underdense gas sits near 10⁴ K instead of 0.02–2 K, and pancake gas before
  the caustic is too hot. The error falls steeply with resolution only for
  smooth flows. There is no entropy fallback. **Don't trust pre-reionisation
  gas temperatures** from this scheme.
- Densities, velocities and shocks are accurate (Sod L1 order ≈ 0.8, Sedov
  radius to 1% at 128³, sound-wave order ≈ 2).
- Other issues: energy is not conserved (up to 5% in Sedov); contacts smear
  over about 5 cells; orientation dependence (H2); the Courant step shrinks
  with the bulk speed.
- These matter for the plane-parallel / DM20-type runs, whose cold
  pre-reionisation gas structure is the point. A fix, e.g. a dual-energy /
  entropy formulation for cold supersonic gas behind a flag, is a candidate
  next task.

**Unsplit hydro scheme with dual energy (PR #15, branch `hydro-unsplit`;
`docs/hydro_unsplit.md`, `docs/hydro_tests.md` §12):**
- `hydro_scheme = legacy | unsplit` (default `legacy`, bit-identical to the
  Fortran; every stored-reference, live-Fortran, restart and thread test
  passes unchanged). `unsplit` is the spike's MUSCL-Hancock + HLLC kernel
  (`include/radray/kernels/hydro_mh.hpp`, header-only, the AMReX thread
  takes it from here) with the dual-energy formulation of Bryan et al.
  1995 (`GasGrid::e`, η₁/η₂ against the ±2-cell maximum, a total-energy
  reset) and the species advected with the mass flux. Two sub-cycled
  unsplit steps around the PM kick, same call sites, same `calc_timestep`.
- **The spurious heating of cold supersonic gas is fixed**: pancake infall
  median T/T_adiabatic 1.000 at every N (legacy 7–20 at N = 64), box
  median 2–9 K at z = 10 (legacy 6500 K), coupled 64³ run 2.7 K at z = 14
  (legacy 133 K). Also: energy conserved to round-off except ahead of
  strong shocks in Mach ≫ 1 gas (U4, ≤ 0.6 %), contacts 3.4 cells, exact
  symmetry and orientation independence for 1-D problems, 2–3× less
  dissipative sound waves, KH grows at 1 cell per layer, half the cost per
  hydro step. Worse: Sedov at 128³ (radius +1.5 % vs +0.9 %, slower
  convergence), two hot stagnation cells before a caustic (U2), the
  cold-gas temperature depends on the hydro step (use `ra_max` ≈ 0.02).
  Convergence checks done 2026-10-10 (`docs/hydro_unsplit.md` §6,
  `tests/hydro_suite/convergence.py`): the Sedov bias is a first-order
  0.6-cell offset, +0.63 % at 256³ (legacy −1.1 %, its energy leak grows
  with N); the cold-gas heating converges with the step, and in the
  production box (10 Mpc/h, 128³ and 256³, z ≥ 3) the original step
  already keeps the underdense gas on its adiabat. Fit for 256³ production.
- The RT's `photo_cell` reads and writes the field (the one physics
  coupling point); the RT grid temperature and `summarize_gas` read it for
  diagnostics. Checkpoint format version 2 (version 1 still readable).
- **Constants confirmed** against the Enzo (Bryan et al. 2014 §4.1.1) and
  Nyx (Almgren et al. 2013 §3.2) method papers: η₁ = 10⁻³, η₂ = 0.1, the
  total-energy reset, and tested: the exact Enzo form reproduces the
  cold-gas results (energy to round-off, but 28× stagnation cells at z = 10
  in the pancake); the Nyx resync rule does not work in this kernel (box
  underdense gas at 5000 K). Deliberate deviations (the ±2 all-axis
  neighbourhood, the time-centred pressure in the work term) are measured
  and documented in `docs/hydro_unsplit.md` §2; all are parameters.
- Suite: `run_suite.py --scheme unsplit`, tolerances per scheme,
  `hydro_suite_unsplit_*` (fast) and `hydro_suite_full_unsplit_*`
  (nightly), `restart_smoke_unsplit`, `thread_full_unsplit_hydro_pm`.

**Hyak klone setup (PR #17, branch `hyak-setup`, 2026-10-08; `docs/cluster.md`):**

- **Environment:** gcc/g++/gfortran 13.2.0 (module `gcc/13.2.0`), FFTW
  3.3.10 float built SSE2-only in user space (AVX2 / no-SIMD builds break 5–6
  stored PM/hydro references), CMake 4.4.4, Python 3.12, numpy, matplotlib
  and ffmpeg from a conda env, all under `/gscratch/astro/mcquinn/sw`.
  `tools/hyak/` holds env, setup, build, production (auto-restart) and
  scaling jobs. `radhydro` has a new `run_steps` parameter (stop after n steps
  of an invocation; for timing).
- **Tests:** fast suite 72/80, nightly 12/12. The 8 failures are RT stored
  references (`ref_*lognormal_16src*`, `ref_c01_*`): 1-ulp differences in
  double-precision stats and 2–10 cells of ray photons at the removal
  threshold. The live gfortran RT harness built on klone shows exactly the
  same differences and agrees with the C++ byte for byte (17/17), so the
  stored references are platform-dependent (glibc 2.28 vs 2.39 is the likely
  cause). They were not regenerated.
- **OpenMP scaling on an idle node:** byte-identical outputs for 1–192
  threads. RT 50× on 96 threads at 128³, flat beyond that (512 domains per
  colour); 94× on 192 threads at 256³ (ray tracing 116×).
- **Runs** (global source model): 128³ 0.01c in 3 min, 0.1c in 16 min;
  256³ 0.01c in 26 min (shared nodes); 256³ 0.1c with movie in 1 h 32 min on
  a whole node, 27 GB peak RSS. **0.01c delays reionization by Δz ≈ 2–2.5**
  against 0.1c and lowers τ_es by 20% (same ICs at each N). The 128³ and 256³ ICs are
  different realisations (make_ics.py phases depend on N), so N = 128 vs 256
  is not a clean resolution test. Both c reionize too early with the uncalibrated global model
  (τ_es = 0.07–0.09).
- **Findings for later:** movie frames written before the RT starts log
  x_HII,V = 1 and x_HII,M = nan. (The other two findings of this thread,
  uninitialised checkpoint padding bytes and the `ctest -L long` label that
  selected no test, were fixed in the 2026-10-09 survey.)
- **Open PRs touched:** #7 (`production-run`, draft): its `tools/hyak/`
  scripts were copied into `hyak-setup` and adapted (env, time limits,
  restart from the newest checkpoint); the `hyak-setup` versions are the
  ones to keep when #7 is merged.

**Movie tooling (PR #12, branch `movies`; `docs/movies.md`):**
- `tools/movies/make_movie.py` renders an `apps/radhydro` run directory to an
  MP4 (ffmpeg, piped raw frames) and a few PNG stills.
- Style `cosmo` shows slices or thin projections of x_HII (or log x_HI), T
  and ρ_gas, with fixed scales and perceptually uniform colour maps. The time
  panel has x_HII,V/M(z), τ_es accumulated, the total τ_es if the IGM were
  ionised below z, and a Planck band. Labels give z, cosmic time and the box.
- Style `planar` shows a slice along the ray direction and the I-front
  position against time, for the future plane-parallel mode.
- Options for zoom, slice axis, position and thickness. Memory is bounded:
  frames are memory-mapped one slab at a time.
- `make_production.py` now writes `rhog` in the movie frames as well.
- Test: CTest `movie_tool` (synthetic run).
- Test movie: `docs/movies/reion64_test.mp4` (0.9 MB), from a 64³ production
  run (90 s run, 16 s render).
- Finding (B16, `docs/port_notes.md`): the original ray tracer leaves a
  photon deficit along ±x/±y from every source. Its HEALPix frame is fixed
  to the grid, so those axes are pixel vertices and the rays around them
  are symmetric. In the movies this shows as grid-aligned neutral streaks
  and "+" crosses on sources. The deficit is up to 0.25 in x_HII near the
  front in the uniform test, and present in the legacy (= Fortran) runs.
  Fixed behind a flag on 2026-10-10 (`ray_rotate`, below).
- Finding: frames written before the first RT step have an uninitialised
  rt_grid (fHI = rhog = 0). The tool skips them; a C++ fix that skips them at
  write time is optional.

**B16 fix: `ray_rotate` (branch `claude/exciting-clarke-zn62ih`, 2026-10-10;
`docs/port_notes.md` B16):**
- `ray_rotate = 1 | 2 | 3` rotates the 192 HEALPix directions a source
  emits: one fixed rotation, a new one every RT substep, or a new one every
  substep and source cell (default 0 = the original, so every reference
  test is unchanged). `ipix` becomes the grid-frame pixel that contains the
  rotated direction, and the existing split deviation handles the rest. So
  there is no frame id and no extra ray memory. The rotation is a hash of
  `ray_rotate_seed`, the substep (restart-safe) and the cell, so it is
  deterministic and independent of the thread count. Works in
  `rt_driver` and `radhydro`, with any `legacy_*` flags. It also rotates
  the recombination-radiation rays (`recomb_rad`, merged from `main`; own
  hash stream; checked thread-count independent). No effect with
  `rt_method = m1 | otvet`.
- Uniform test: the worst axis cell goes from −0.46 to −0.018 in x_HII
  (also −0.47 → −0.024 at `c_reduced = 0.1`). A fixed rotation (1) leaves
  −0.10 on one axis, so use 2 or 3. In the 240-step run with production
  ray settings, the 12-fold ring of neutral, cold cells inside the sphere
  (`docs/figures/raycomp_slices_uniform_1src.png`) is gone: 36 → 0
  interior cells below x_HII = 0.9, and the scatter of log T in the
  interior falls from 0.52 to 0.03 dex. So the ring was B16 too.
- 64³ cosmological run: the streaks, the "+" crosses and the faint grid
  lines through bubbles are gone, and x_HII,V(z) is unchanged. In exchange,
  cell-to-cell noise of log x_HI in ionised gas rises by 0.0–0.03 dex
  (`docs/figures/ray_rotate_stills64.png`).
- Cost: ray tracing takes 3–10 % longer single-threaded
  (`rt_driver`, 30 steps, fixed flags). Part of it is extra work (on
  `lognormal_16src` about 4 % more casts and 3 % more splits; callgrind:
  5–6 % more instructions in the casts, same mispredicts), cause not
  pinned down. A fixed rotation costs the same, so it comes from rays
  that are no longer grid-aligned, not from changing frames. Not visible
  in the 64³ `radhydro` run at 4 threads (RT 40.8 s → 39.1 s, within the
  noise).
- Tests: `rays` (unit: proper rotations, the keys, the emitted rays) and
  `ray_rotate` (physics label, 2 s: the deficit is seen without and gone
  with the flag, same front and photons).
- Tools: `tools/analysis/ray_rotate_compare.py`
  (`docs/figures/ray_rotate_uniform.png`).
- **Production uses `ray_rotate = 3`** (user decision 2026-10-10);
  `make_production.py` writes it (`--ray-rotate 0` for the original). The
  user notes that the single-source tests exaggerate the effect for a full
  cosmological run, where many overlapping sources already fill each
  other's gaps. The f_esc calibration (`calibrate_fesc.py` calls
  `make_production.py`) now includes the rotation; the 64³ history did not
  change with it.

**Production-run thread (PR #7, branch `production-run`; merged 2026-10-09):**

*Abundance-matched sources* (`docs/abundance_matching.md`):
- `sfr_model = abundance`, a new source model; the existing models are
  unchanged and bit-identical.
- L_UV(M_halo, z) from abundance matching to the observed UV LFs, with all
  LF parameters read from the papers the user supplied: Bouwens+22
  (z ≈ 6, 8), GLIMPSE/Atek+26 (z ≈ 7), Donnan+24 (z = 9–12.5). The shape
  is fitted at z ≤ 9 with the faint end extrapolated to M_UV = −12; at
  z = 10–12.5 only the normalisation is fitted; L(M) is held fixed beyond
  the data. L(M) is matched to the simulated FoF mass function
  (`data/hmf/fof_128_10mpc.txt`; user decision), so the box's LF matches
  the observations. The fit is `data/uv_lf/am_params_128_10mpc.txt`.
- Ionizing rate = f_esc ξ_ion L_UV with log ξ_ion = 25.38 (Pahl et al.
  2025). The RT code is untouched.
- Tools: `apps/am_fit`, `apps/hmf_table` (Tinker in `MassFunction`),
  `tools/analysis/plot_am.py`, `box_lf.py`, `fit_fof_hmf.py`,
  `hmf_compare.py`, `tests/test_abundance_matching.cpp`.

*Halo mass function* at 128³ / 10 Mpc/h (`docs/hmf_validation.md`):
- FoF agrees with Sheth–Tormen above about 100 particles and is 1.3–2.2×
  above Tinker; a 2–4× deficit at 20–60 particles grows with z. The first
  halo forms at z ≈ 11.3. Not yet checked at 256³.

*f_esc calibration* (`docs/production_run.md` §8, folded in from the
thread's `reionization_production.md`):
- At 128³ and **0.01c**, f_esc = 0.5 gives τ_es = 0.0516 with the final
  LFs (Planck 2018: 0.054 ± 0.007), midpoint z = 6.72, x_M = 0.967 at
  z ≈ 5.3. τ is a weak constraint (f_esc 0.2–0.8 gives 0.046–0.058); the
  end of reionization is the sharper one.
- The production run was to start at f_esc = 0.5 (user decision), but the
  calibration **must be redone at 0.1c** (`docs/cluster.md` §7: 0.01c
  lowers τ_es by 20 %) and at 256³; `tools/production/calibrate_fesc.py`.
- Movie, test movie `docs/movies/reion_test_128.mp4` (the thread's own
  movie tool was dropped in favour of `tools/movies/make_movie.py` from
  PR #12; `reion_production.slurm` now runs `reion.py`, the stills and the
  movie when a run finishes). `make_production.py` gained `--am-params`,
  `--xi-ion`, `--f-esc` and `--restart-every`.

## Measured production costs (PR #10, `docs/production_run.md`)

Box 10 Mpc/h, Ngas = Ndm, factor 16, z = 100 → 5.5, fixed flags,
`deterministic_parallel`:

| N | c_reduced | Measured / projected time | Memory |
|---|---|---|---|
| 128 | 0.01 | 69 min measured on about 2 cores; about 30 min projected on 4 | 2.8 GB |
| 192 | 0.01 | about 2.5–3 h on 4 cores | 8–11 GB; checkpoints of 6–9 GB each |

At 0.01c the light horizon is only about 16 Mpc/h over z = 15 → 5.5.

## Framework spike (Stage C), PR #11 (branch `framework-spike`)

- `spike/`: AMReX and Parthenon prototypes of (a) an unsplit MUSCL-Hancock
  hydro step and (b) the sorted-ray-array RT substep with HEALPix split and
  merge, int64 fixed-point deposits and ray migration between ranks, all
  built on shared host/device kernels (`spike/common`).
- Validation:
  - the serial sorted-array reference `rt_serial` matches `rt_driver
    --set legacy_rt=0` with identical ray statistics on all five RT
    problems, fields to round-off (the explained exceptions are in
    `docs/framework_decision.md` §2);
  - both prototypes are bitwise identical to `rt_serial`/`hydro_serial`
    for 1–8 ranks, several block sizes and 1–2 threads.
- Local 4-core timings: the RT on one core costs serial 19.6 s, AMReX
  26.6 s, Parthenon 35.7 s (64³, 400k rays, 32³ blocks).
- **Recommendation: AMReX** (`docs/framework_decision.md`). Parthenon swarms
  do not support AMR, there is no sub-cycling, and the mesh overhead was
  higher. **Approved by the user on 2026-10-10.**
- Hyak CPU (2026-10-09, branch `spike-hyak-bench`, `docs/framework_decision.md`
  §3.2–3.3; built and validated bitwise on the node, AMReX 49/49, Parthenon
  52/52):
  - best layout 24 ranks × 8 threads per node (one rank per CCD);
  - RT 256³ on one node: AMReX 550 s, Parthenon 572 s, OpenMP-only
    `rt_serial` 738 s; at 128³ Parthenon is 13% faster than AMReX;
  - 1 → 4 nodes: weak scaling 75% (both), strong scaling at 256³ 53–54%
    (too small a problem for 96 ranks);
  - open: AMReX *hydro* across nodes is ~10× slower per cell than on one
    node (Parthenon is not); investigate before Stage E.
  The numbers do not change the recommendation. **AMReX approved by the
  user on 2026-10-10** (`docs/PLAN.md`).
- GPU (2026-10-10, §4): the Parthenon prototype runs on A100 and H200
  (Kokkos CUDA, CUDA 12.4.1) after two fixes: `--fmad=false` and native
  64-bit `atomicAdd` (Kokkos used CAS loops). Ray statistics are identical
  to `rt_serial`; deposits differ at the 1e-16 level from CUDA's `exp`
  (explained in §4.2). One GPU vs one `cpu-g2` node on the 128³ bench:
  **H200 5.0–5.9×, A100 3.3–3.8×**, so the ACCESS ≥ 5× rule is just met
  on H200-class GPUs, untuned. The AMReX prototype still has no CUDA
  target. **No ACCESS proposal for now** (user, 2026-10-10).

## Branches and PRs (merged on 2026-10-09)

The survey found three branches off `main`; they were merged in the order
`hyak-setup` (PR #17), `movies` (PR #12), `production-run` (PR #7), with
these resolutions: the `tools/hyak/` scripts of `hyak-setup` were kept
over the older copies on `production-run` (plus the post-run `reion.py`,
stills and movie calls); `tools/movie/make_movie.py` (sic) of `production-run`
was dropped for `tools/movies/make_movie.py` of PR #12;
`docs/reionization_production.md` was folded into `docs/production_run.md`
§8. Remote branches with no commits beyond `main` after the merges:
`framework-spike`, `hydro-unsplit`, `ray-compression`, `hyak-setup`,
`movies`, `production-run`, `claude/hopeful-thompson-w5m60t`,
`claude/relaxed-brahmagupta-9v7xb5`, `claude/lucid-brahmagupta-85vs76`.
All nine were deleted by the user on 2026-10-09. Each merge was
preceded by a merge of `main` into the branch and a full test run in the
cloud container (gfortran 13.3, FFTW 3): fast suite (including the live
Fortran, restart and thread tests) and nightly label, all passing.

**Facts from these branches that change the plan:**
- One klone node runs 128³ at 0.01c in 3 min and 256³ at 0.1c with a
  movie in 1.5 h (192 threads, RT 94× over one core). Resolution is no
  longer the constraint; 256³ is the production size.
- **c_reduced = 0.01 delays reionisation by Δz ≈ 2–2.5 and lowers τ_es by
  20 %** against 0.1c (same ICs). Use 0.1c; check convergence with one
  0.3c or 1c run at 128³.
- The f_esc = 0.5 calibration of PR #7 was done at 128³ and
  0.01c; it has to be redone at 0.1c (and at 256³, whose HMF has not been
  checked).
- On klone 8 RT stored-reference tests fail by 1 ulp in double sums and by
  rays at the removal threshold; the live gfortran harness built there shows
  the same differences and agrees with the C++ byte for byte. The stored RT
  references are platform-dependent (libm). Decided 2026-10-12: skip them
  on klone (label `platform_ref`, left out by `tools/hyak/build_hyak.sh`);
  CI keeps running them.
- B16 (PR #12, `docs/port_notes.md`): the fixed HEALPix frame leaves a photon deficit
  along ±x/±y from every source. Fixed behind `ray_rotate` (2026-10-10).
  A fixed global rotation was not enough; the frame has to change every
  substep.
- `make_ics.py` draws different phases for different N with the same seed,
  so 128³ against 256³ mixes resolution with cosmic variance.
- The linear growth of the fundamental mode is 2 % low in power by z = 5.4
  at both N and both c (not resolution); cause unchecked.

**Repository cleanup done in this survey:** `tools/compare/compare.py.orig`
removed; `ctest -L long` in CLAUDE.md replaced by the nightly label (no test
carried `long`); README status, layout and dependencies brought up to date;
`.gitignore` covers `out*/` and `runs/`; checkpoint files no longer contain
uninitialised padding bytes (`DriverState` is written from a zeroed copy;
format unchanged).

## Threads to launch (2026-10-09, revised 2026-10-10)

*Assessment of 2026-10-10 (session `lucid-heisenberg`): PR #19 merged.
The production-run thread (item 2) was started on Hyak in a session that
did not finish; nothing from it reached the repository (no branch, no 256³
mass function, no 0.1c calibration). Every 256³ run on klone so far used
the global SFR model and no frame rotation, so none is a science run. The
B16 fix `ray_rotate` (item 5) sits on the unmerged branch
`claude/exciting-clarke-zn62ih` and now conflicts with `main` in five
files; production needs it.*

On Hyak (`claude remote-control` in tmux, or batch jobs):

1. ~~Merge and validate~~ Done 2026-10-09 (PRs #16, #17, #12, #7). Still
   to do on klone: the fast and nightly suites on the merged `main`
   (expect the 10 known RT stored-reference failures of `docs/cluster.md` §3
   and `docs/rt_moments.md` §6.1).
2. **Production run at 256³, 0.1c, abundance-matched sources.** Opening
   prompt for the Hyak session (it also covers item 4):

   > Read CLAUDE.md, docs/PLAN.md, docs/STATUS.md and docs/ROADMAP.md.
   > You are on UW Hyak klone (`docs/cluster.md`): account `astro`,
   > partition `cpu-g2`, `source tools/hyak/env.sh`, build with
   > `tools/hyak/build_hyak.sh` on a compute node, runs under
   > `RUNS=/gscratch/astro/$USER/radhydro/runs` (the older runs of
   > `docs/cluster.md` §7 may be under `/gscratch/astro/$USER/runs`).
   > Work on branch `production-256` off `main`; commit often and push.
   >
   > Decisions already taken: 256³, 10 Mpc/h, `c_reduced = 0.1`,
   > `nray_max_factor = 16`, `legacy_rt = legacy_physics = 0`,
   > `deterministic_parallel`, `rt_substep_carry`, `ray_rotate = 3`,
   > `sfr_model = abundance`, log ξ_ion = 25.38, f_esc calibrated to
   > τ_es = 0.054. `hydro_scheme`: HYDRO_SCHEME_DECISION (`unsplit`, which
   > fixes the cold-gas overheating of `docs/hydro_tests.md`, or `legacy`,
   > which every 256³ run so far used); `make_production.py` does not set
   > it, so add `hydro_scheme = ...` to params.txt or `--hydro-scheme` to
   > the script.
   >
   > 0. **Recover the earlier attempt.** `sacct -S 2026-10-09 -X
   >    --format=JobID,JobName%30,State,Elapsed,NodeList` and the run
   >    directories under both roots (`DONE`, `run/reion.txt`,
   >    `run/restart/`). Reuse any finished no-source 256³ run,
   >    calibration run or production run that matches the settings
   >    above; list what you found in docs/STATUS.md.
   > 1. **`ray_rotate` must be on `main`.** If `git grep ray_rotate
   >    include/radray/config.hpp` on `main` finds nothing, merge `main`
   >    into `claude/exciting-clarke-zn62ih` (conflicts in
   >    apps/rt_driver.cpp, include/radray/io.hpp, tests/CMakeLists.txt,
   >    docs/STATUS.md, docs/PLAN.md: keep both sides, the branch adds
   >    the `ray_rotate*` options, a `rays` unit test and a `ray_rotate`
   >    physics test), rebuild, run the fast suite (only the known
   >    stored-reference failures allowed), push, open a PR and merge it.
   >    Then branch `production-256` from the new `main`.
   > 2. **Build and test** `main` on a node: `sbatch
   >    tools/hyak/build_hyak.sh`, then the nightly label
   >    (`CMAKE_EXTRA=-DRADRAY_NIGHTLY_TESTS=ON CTEST_LABELS=nightly`).
   >    Record the results in docs/cluster.md §3.
   > 3. **256³ mass function** (`docs/hmf_validation.md`): a no-source
   >    256³ run (`tvir_min = 1e30`, `write_catalogs`, 96 threads,
   >    minutes), `hmf_compare.py` at z = 5.5, 6.25, 8, 10, 12.6 against
   >    Sheth–Tormen, then `fit_fof_hmf.py` → `data/hmf/fof_256_10mpc.txt`
   >    and `build/am_fit --lf data/uv_lf/lf_params.txt --hmf st --sim-hmf
   >    data/hmf/fof_256_10mpc.txt` → `data/uv_lf/am_params_256_10mpc.txt`
   >    (`docs/abundance_matching.md` §3c). Add the 256³ figure and table
   >    to docs/hmf_validation.md.
   > 4. **f_esc at 0.1c.** `tools/production/calibrate_fesc.py $RUNS/cal128
   >    --N 128 --am-params data/uv_lf/am_params_128_10mpc.txt --fesc 0.2
   >    0.35 0.5 0.8 --threads 96 --extra c_reduced=0.1 data_files=dm
   >    fields_at_data1=0 hydro_scheme=<decision>` (later lines of
   >    params.txt override earlier ones, so `--extra` wins over the
   >    script's 0.01c). About 16 min per run on 96 threads.
   >    Then one 256³ run at the interpolated f_esc with the 256³ L(M) to
   >    confirm τ_es (1.5 h on a whole node). Write the table into
   >    docs/production_run.md §8 and the chosen f_esc into docs/PLAN.md.
   > 5. **The production run:** `make_production.py $RUNS/reion256_prod
   >    --N 256 --c-reduced 0.1 --am-params
   >    data/uv_lf/am_params_256_10mpc.txt --f-esc <calibrated> --xi-ion
   >    25.38 --movie-dz 0.025 --movie-fields fHI,temp,rhog
   >    --restart-every 4`, the hydro-scheme line, then `sbatch
   >    --exclusive -c 192 --mem=256G --time=1-00:00:00
   >    --export=ALL,PROB=$RUNS/reion256_prod,THREADS=192
   >    tools/hyak/reion_production.slurm`. The job writes `run/reion.txt`,
   >    stills and `run/movie/cosmo.mp4`. Put the history table, τ_es,
   >    stills and a compressed movie (`docs/movies/`, a few MB) into a
   >    new docs/production_256.md, and compare the history with the
   >    global-model `reion256_c01` run of `docs/cluster.md` §7.
   > 6. **c convergence:** one 128³ run at `c_reduced = 0.3` with the same
   >    sources as the 128³ calibration run at the chosen f_esc (about 50
   >    min on 96 threads), and if time allows one at 1.0 (hours). Compare
   >    x_HII(z) and τ_es with the 0.1c run (`tools/analysis/reion_history.py`).
   > 7. **Ray-precision check** (docs/ray_compression.md §9, the one unrun
   >    item): `make_production.py $RUNS/p128 --N 128 --movie-dz 0` then
   >    `sbatch --export=ALL,ROOT=$RUNS/p128
   >    tools/production/hyak_precision.sbatch` (a 6-task array, 24
   >    threads each, so it runs alongside the jobs above), then
   >    `precision_metrics.py` and `slices.py` as the script's header says.
   >    Record the result in docs/ray_compression.md §6/§9.
   > 8. At the end update docs/STATUS.md (this list), docs/PLAN.md (f_esc,
   >    hydro_scheme as used) and push; open a PR for `production-256`.

3. ~~Framework-spike benchmarks~~ Done 2026-10-10 (PR #19, branch
   `spike-hyak-bench`; `docs/framework_decision.md` §3.2–4). AMReX
   approved and no ACCESS proposal for now (user, 2026-10-10).
4. ~~Ray-compression 128³ precision check~~ Folded into the item 2
   prompt (step 7); `tools/production/hyak_precision.sbatch` is a klone
   job.

In the cloud (branch + PR each):

5. **B16 fix behind a flag**: done on branch `claude/exciting-clarke-zn62ih`
   (`ray_rotate = 1|2|3`, production uses 3, user decision 2026-10-10),
   **not merged**; merging now conflicts with `main` in five files. Merge
   it before the production run (step 1 of the item 2 prompt, or in the
   cloud).
6. **Stage D: sorted-ray-array RT in AMReX** on a uniform grid, with the
   R-struct encoding (8 dithered photon bits), validated against
   `rt_driver --set legacy_rt=0` as the spike was. AMReX is confirmed
   (2026-10-10), so this can start. Opening prompt (2026-10-10):

   > Read CLAUDE.md, docs/PLAN.md, docs/STATUS.md, docs/ROADMAP.md, then
   > docs/framework_decision.md (§1, §2, §6 Stage D, §8),
   > docs/design_parallel_and_encoding.md (§0.1, §2, §3, §4.2) and
   > docs/ray_compression.md (the R-struct recommendation). This is
   > Stage D of the roadmap: the ray-tracing RT on AMReX, uniform grid,
   > no refinement, CPU first. Branch `stage-d-amrex` off `main`; commit
   > often and push; one PR at the end (or one per milestone below).
   >
   > Starting point: `spike/` (`spike/README.md`, `spike/amrex/README.md`).
   > `spike/amrex/rt_amrex.cpp` already does the whole RT substep on
   > AMReX (sorted rays, two-pass emission/split/merge, canonical merge
   > order, int64 deposits with SumBoundary, Redistribute) and is bitwise
   > identical to `spike/serial/rt_serial` for 1–8 ranks and to round-off
   > against `rt_driver --set legacy_rt=0` on the five RT problems. Build
   > AMReX 26.10 with `-DSPIKE_FETCH_AMREX=ON` (MPI, OpenMP, 3D, particles
   > in single precision) as the spike did; cache the install.
   >
   > Ground rules: the serial port stays the bit-for-bit legacy reference
   > and every stored-reference, live-Fortran, restart and thread test
   > must keep passing unchanged. The AMReX path is a new option
   > (`rt_backend = amrex`, default the current code), implemented only
   > for `legacy_rt = 0` (sorted arrays cannot reproduce the zombie-ray
   > thresholds, design doc §0.1). AMReX is an optional dependency:
   > `-DRADRAY_AMREX=ON`, found with `find_package` or fetched; the
   > default build and the fast suite must not need it.
   >
   > Milestones, each validated before the next:
   > 1. **One physics implementation.** Move the ray and RT-cell kernels of
   >    `spike/common` (`ray_kernels.hpp`, `rt_cell.hpp`, `healpix_hd.hpp`,
   >    `consts_hd.hpp`) to `include/radray/kernels/`, as PR #15 did for
   >    `hydro_mh.hpp`, and make `src/ray_tracing.cpp` and
   >    `src/rt_tools.cpp` call them, so cast, advance, split, merge,
   >    emission, redshifting and `photo_cell` exist once. Bit-identical
   >    results in every flag combination (the whole fast suite, then the
   >    nightly label). Carry the serial code's newer physics into the
   >    kernels where it belongs: `ray_rotate` (if merged by then; it is
   >    on `claude/exciting-clarke-zn62ih`), the recombination-radiation
   >    emission (`recomb_rad`), and the `rt_substep_carry` / `ra_max`
   >    bookkeeping. Leave the moment solvers (`rt_method = m1|otvet`) on
   >    the serial path.
   > 2. **Library component.** Turn `rt_amrex` into
   >    `src/amrex/rt_level.cpp` (+ header) working on one level: a
   >    `ParticleContainerPureSoA` of rays, cell `FabArray`s, int64
   >    deposits with `SumBoundary`, 2 ghost layers with the assertion on
   >    the ray reach, `Redistribute` after every substep. Add what the
   >    prototype lacks: the full source model (`halo_sources`, including
   >    `sfr_model = abundance` and the local-deposit branch for thick
   >    source cells), redshifting and `post_rt` inside the hydro loop,
   >    the ray pool guard, movie frames, and checkpoints (a new section
   >    of the checkpoint format, version 5). Wire it into `rt_driver` and
   >    `radhydro` behind `rt_backend = amrex`.
   > 3. **Encoding.** Store the rays as the R-struct of
   >    docs/ray_compression.md (direction as HEALPix index + quantised
   >    offset, position as an in-cell offset, float photon total + 8-bit
   >    dithered log-quantised spectral shape, never-merged flag), decoded
   >    to float/double in registers. Keep a `ray_encoding = float|rstruct`
   >    switch so the float layout remains for bitwise validation; measure
   >    bytes per ray and the x_HII(z), τ_es and T errors of the encoded
   >    run against the float one on `lognormal_16src` and the 64³
   >    production configuration (the acceptance metrics of
   >    docs/ROADMAP.md: x_HII within 1–2 %, τ_es within 1 %).
   > 4. **Validation and tests** (CTest label `amrex`, skipped when AMReX
   >    is off): bitwise against `rt_serial` for 1, 2, 4, 8 ranks × 1, 2
   >    threads and box sizes 16³/32³ (the spike's `validate.sh` matrix);
   >    round-off against `rt_driver --set legacy_rt=0` on the five RT
   >    problems with `tools/compare/compare.py`; rank- and thread-count
   >    independence; bit-identical restarts; a full 64³ `radhydro` run
   >    compared with the serial one (history, τ_es, per-cell fields).
   >    Timing: `rt_backend = amrex` against the serial OpenMP code on the
   >    4-core VM at 64³ and 128³ (`tools/production/timing_table.py`),
   >    and a klone job script in `tools/hyak/` for 24 ranks × 8 threads
   >    at 256³ to compare with `docs/cluster.md` §6 (the user runs it).
   > 5. **GPU, last and optional:** add the CUDA target
   >    (`-DAMReX_GPU_BACKEND=CUDA`, nvcc ≥ 12.2, `--fmad=false`), rate
   >    tables in device memory, a team-level step-1 for source cells, and
   >    a klone `ckpt` job script (`spike/hyak/build_gpu.sh` is the start).
   >    Compile-only is acceptable here; the A100/H200 runs are the user's.
   >    Record the ratio against one node in docs/framework_decision.md §4
   >    (PLAN.md: ≥ 5× on H200 reopens the ACCESS question).
   >
   > Known traps: AMReX's `ParallelCopy`/`FillBoundary` need `operator+=`,
   > so struct FABs do not work (use component FABs); `ParallelFor` is
   > serial on CPU without MFIter tiling + OpenMP; particle precision is
   > build-wide (SINGLE, the original's `real(4)` for DM); the merge must
   > use the canonical order (cone, payload hash, bytes) or results depend
   > on the rank layout. Don't fix the AMReX multi-node hydro slowdown of
   > `docs/framework_decision.md` §3.3 here (Stage E), but note anything
   > you learn about it.
   >
   > Write `docs/stage_d.md` (design as built, validation tables,
   > timings, encoding errors, what is left for Stage E), update
   > docs/STATUS.md, docs/PLAN.md (decisions taken) and CLAUDE.md's layout
   > table, and open the PR.
7. ~~**Plane-parallel / RT-domain mode** (`docs/plane_parallel.md`).~~
   Done 2026-10-26 (above); open: the C1 ladder on klone (the local 64³
   rung and the T4 test are run here; since 2026-10-30 from C26's MUSIC
   ICs with recfast), the C26 Fig. 3 comparison needs the paper's E(k)
   points (`velocity_power.py --ref`); for C2 at 1024³ on the backend,
   `thermal_init = recfast` on the levels of `amrex_state = 1`.
8. Smaller: ~~the stored-RT-reference platform policy~~ decided
   2026-10-12 (skip on klone, label `platform_ref`); the 2 % growth
   deficit; ~~the unsplit open items (Sedov radius convergence, cold-gas
   time-step sensitivity at 128³)~~ done (`docs/hydro_unsplit.md` §6,
   both converge); the AMReX multi-node hydro anomaly
   (`docs/framework_decision.md` §3.3).

**Decisions needed from the user:** none open from the merge thread.
Decided 2026-10-11/12 (`docs/PLAN.md`): `hydro_scheme = unsplit` and
`redshift_per_distance = 1` for production; M1/OTVET for comparison only,
with our explicit OTVET kept as it is; the stored RT references that
differ on klone are skipped there (label `platform_ref`).

## Done 2026-11-28: the sources' first cell of travel in the moment RT, `moment_inject = 2` (branch `claude/great-hypatia-stoo2m`)

The user's decision after the question why the injection order matters for
the moments and not for the rays: treat the first cell analytically.
`docs/rt_moments.md` §10. (This section is here, not at the top, to stay
clear of PR #44's edits of the top of this file.)

- **New mode, default unchanged:** `moment_inject = 2` injects a
  substep's source photons spread over their first cell of travel, as the
  rays deposit theirs: 0.6107 in the source cell, the rest in its 26
  neighbours with an outward flux (`mk::first_cell_weights`,
  `mk::inject_first_cell`). Serial solver only at first; on
  `rt_backend = amrex` since the same evening (the section above).
- **Byte-identical to `main`** with the key at 0 or 1.
- **Measured against the rays** (`rt_driver`, 32³): Γ in the source cells
  1.00–1.16 of the rays' (1.5–1.8 with `moment_inject = 1`, 0.01–0.2 with
  0); the white floor of §7 at the grid scale 1.1–1.2 times the exact
  solution instead of 1.8; the global ionization that of `moment_inject =
  1` to 1 %.
- **Not fixed by it:** the cells just beyond (M1 0.7 of the rays' Γ in the
  edge neighbours, OTVET 1.2–1.4 times out to r ≈ 2.5), and a front 3–8 %
  ahead of the rays' while under 10 cells.
- **Tried and dropped:** moving what the absorption leaves to the sphere
  r = 1, and holding it one substep to spread it over the second cell
  (table in §10).
- **Next (klone):** the 256³ convergence pair (rays f = 120 against M1 and
  OTVET with `moment_inject = 2`) for P_Γ, then the suite if it helps.

## Done 2026-11-28 (evening): `moment_inject = 2` on `rt_backend = amrex` (branch `claude/great-hypatia-stoo2m`, restarted from `main` after PR #46)

Asked by the user: the klone runs use the AMReX backend, which refused
the mode. `docs/rt_moments.md` §10.1.

- **Slabs (`amrex_max_level = 0`): bitwise identical to the serial
  solver**, fields, statistics and `ray.log`, for any rank count, slab
  thickness and thread count. A rank adds only the shares of its own
  cells, going through its own sources and the other ranks' sources next
  to a box boundary in ascending cell index, so every cell takes its
  shares in the serial order. The boundary sources are gathered once per
  hydro step; nothing is exchanged per substep.
- **One change of the serial solver:** the injected total of
  `moment_inject = 2` is summed by the z plane of the receiving cell, then
  over the planes (a sum that a split over ranks can reproduce). The
  fields are unchanged bit for bit (the uniform-test tool reproduces this
  morning's output); the logged `injected` can differ from PR #46's in the
  last digits. Modes 0 and 1 are untouched.
- **Refined levels (`amrex_max_level > 0`):** each level injects its
  sources over its own cells; a share whose cell the level does not
  evolve (outside its grids, or under a finer level) stays in the source
  cell. Photons conserved exactly, rank-count independent. This is a
  choice, not the only possible one: handing those shares to the coarser
  or finer level would be closer to the uniform-grid scheme and is not
  done.
- **Tests** (run in a cloud container with AMReX 26.10 and OpenMPI; CI has
  no AMReX, so none of the `amrex_*` tests run there):
  - new `amrex_moment_{m1inj2,otvetinj2,m1recombinj2}_lognormal_16src_*`
    (14 configurations against the serial run): pass, bitwise;
  - by hand, 1477 sources in 32³ with columns of adjacent sources through
    every slab boundary, M1 and OTVET, 1–4 ranks, slabs of 2–16 planes:
    bitwise;
  - new `amrex_moment_amr_ranks_inject2` (9 sources at the faces and a
    corner of the refined box, `tests/problems_full/edge_sources`; 1, 2, 3
    ranks, checkpoints included): identical; the same by hand with two
    levels: identical; the photons added equal `injected` every substep;
  - the existing `amrex_moments` slab tests (`moment_inject` 0 and 1):
    88 of 88 pass;
  - the plain build: `test_moments` (extended: the per-plane sums, the kept
    share), the fast suite: 185 of 185 pass.
- **Not run here:** the stock `amrex_moment_amr_ranks_smoke*` and restart
  tests (over an hour each in this container, and one source), the GPU
  build, anything on klone. The first klone build should run
  `ctest -L amrex_moments`.
- **Still serial only:** `otvet_background = ga01` and `moment_order = 2`.
  So `reion512late_otvet_ga01_fc` cannot run on the AMReX backend whatever
  the injection; `reion512late_m1_fc` can.

## Done 2026-11-29: the second-order transport with the first-cell injection, uniform mean free path test (branch `claude/great-hypatia-stoo2m`)

Asked by the user, for the constant mean free path section of the paper's
appendix. `docs/rt_moments.md` §10.2.

- **No solver change:** `moment_order = 2` with `moment_inject = 2` already
  ran on the serial solver; it is now tested (`test_order2_first_cell`,
  `thread_rt_{m1,otvet}_order2_inject2_lognormal_16src`,
  `restart_smoke_{m1,otvet}_order2_inject2`; all pass).
- **`moment_transfer_exact.py --order 2`:** the linear solution of the
  second-order scheme with the limiter inactive, for the three injections;
  checked against a direct iteration (5 × 10⁻¹³). First-order output
  unchanged.
- **The uniform test, 32³–128³** (`docs/figures/moment_transfer_inject2_order2.txt`):
  - M1 follows its continuum solution to about twice the wavenumber and is
    1.6–2.4 times below the first-order run at kΔx = 0.3–0.8, so further
    from the exact solution (0.15–0.3 of it against 0.35–0.6). Second order
    at 128³ is closer to the closure than first order at 256³.
  - The grid scale is unchanged (the injection's): 1.14–1.17 times the
    exact solution in the last bin, M1 crossing it at kΔx ≈ 2.3.
  - OTVET at λ = L stays on its continuum solution to kΔx ≈ 1.5 and is
    therefore further above the exact one at high k than first order.
  - The code is above the limiter-off linear solution by up to 1.5–2.1
    (M1) at kΔx ≈ 0.6–0.8: the limiter acts on the white-noise sources.
    That solution is a lower bound here, not a prediction.
- **Not run:** 256³ (5 h and 20 h per run in the cloud container; a klone
  job if the paper wants it).
- The figure for the paper is on the `RT_closure` branch of the same name
  (`fig_app_convergence_inject2_o2`); the paper's text is not changed.
- **User decision (2026-11-29):** the default stays `moment_inject = 1`
  for AMReX (the code's one default is unchanged); this branch goes in as
  PR #48, after PR #47 (`inject2-suite-runs`, which shares its first
  commit).

## Done 2026-11-29: the late-end suite's M1 and OTVET with `moment_inject = 2` on klone (branch `inject2-suite-runs`, off 6906bc5)

Asked by the user, to decide whether `moment_inject = 2` becomes the
default of the paper's moment runs. `docs/rt_moments.md` §10.3 has the
tables and two figures.

- **Runs** (all finished): `reion512late_m1_fc` (12:16 h) and
  `reion512late_otvet_ga01_fc` (13:03 h), the suite's parameters with only
  `moment_inject = 2` (and `Luv` among the fields); 256³ siblings
  `rtconv_N256_rays_{m1,otvet}_inj2`. Both originals had run on the
  **serial solver** (one rank, 192 threads), M1 included, so the new runs
  do too; there is no AMReX production run here. The injection costs
  about 30 % more wall time (the serial loop over the sources).
- **Checks on klone before the runs:** fast suite 183 of 183;
  `ctest -L amrex_moments` 128 of 128, all the `inject2` tests among them;
  30 steps of each original reproduced bit for bit with the new
  executable; a 256³ full-loop pair with a real halo source list (M1,
  `moment_inject = 2`, 38 steps, serial RT against `rt_backend = amrex`
  slabs on 4 ranks) byte-identical in 161 of 162 files (`timing.txt`).
- **Open defect, found on the way, not fixed:** with `amrex_state = 0` on
  more than one MPI rank and a moving `c_reduced_schedule`,
  `update_sched_x` (`apps/radhydro.cpp`) does not broadcast the schedule's
  x_HII,V, so ranks ≥ 1 keep the first ĉ and the run drifts (1.8 % in
  x_HII,V after four steps at 256³). The pair check's reference therefore
  ran on one rank. Production runs (one rank, or state on the levels) are
  not affected. Proposed fix: broadcast whenever there is more than one
  rank, with a pair test that has the schedule.
- **What `moment_inject = 2` does** (512³; 256³ agrees):
  - the source cell itself is right: Γ over the rays' around the 2000
    brightest sources 1.67 → 1.02 (M1), 1.72 → 1.06 (OTVET), the face
    neighbours 0.34 → 0.86 and 0.56 → 1.04;
  - the grid-scale excess of P_Γ falls from 2.6–4.9 to 1.2–2.1 times the
    rays' at the Nyquist wavenumber;
  - the history moves by under 0.02 in z, towards the rays;
  - median Γ of the ionised gas, λ_mfp, the Γ PDF's tails and the τ_eff
    width change by a few per cent.
- **The user's four criteria:** history shift under 0.05 in z: yes for
  both. Γ in the source cells within 10 %: only partly (sums 7–13 % low
  for M1, within 7 % for OTVET before overlap; the 512³ medians 11–17 %
  low at z ≥ 5.7, because faint source cells show the surrounding field,
  which both closures have low). P_Γ at k of a few h/Mpc closer with r no
  lower: yes for OTVET, no for M1 (k = 5–8 goes from just above to just
  below the rays). Source cells no more neutral than with
  `moment_inject = 1`: no for both (about 40 % higher in the mean until
  overlap).
- **Tools:** `tools/analysis/moment_inject_src_cells.py`,
  `moment_inject_plots.py`; `rt_convergence_cmp.py` knows the
  `_m1_inj2`, `_otvet_inj0`, `_otvet_inj2` runs and has `--ref256-f120`.
- **Not done:** the refined pair (the user's instruction); the fix of the
  schedule broadcast; the default is unchanged (`moment_inject = 1`): the
  decision is the user's.
- **Decided by the user afterwards (2026-11-29, `docs/PLAN.md`):** the
  paper's fixed-mesh moment runs use `moment_inject = 2`; the screen and
  the no-blend cone are rerun with it (`reion512late_otvet_screen_fc`,
  `reion512late_otvet_conenb_fc`, jobs 43617921 and 43617923, about 13 h
  each); the refined pair keeps `moment_inject = 1`. Before the launch:
  `rt_driver` on `lognormal_16src` with the screen and the cone, Γ in the
  brightest cells over the rays' 1.60 → 1.06–1.07, as with the thin
  tensor. The code's default is unchanged.
- **The screen and the cone, done 2026-11-30 (`docs/rt_moments.md`
  §10.10, branch `inject2-screen-cone`):** both runs finished (12:36 h and
  12:19 h). Against injection 1: P_Γ over the rays' at k = 5–8 h/Mpc falls
  by 7–17 % (screen 2.9–3.5 → 2.6–3.0 at z ≥ 5.7, cone 2.0–2.3 → 1.9), so
  most of the thin-tensor excess there is not the source cells' own light;
  k ≤ 2 is unchanged within 5 %. The history moves by at most 0.009 in z
  and 0.0035 in x_HII,V, towards the rays; median Γ, λ_mfp and the τ_eff
  width change by a few per cent. The median source cell is within 9 % of
  the rays' (8–29 % high with injection 1); the source cells are about
  40 % more neutral than with injection 1, as for M1 and OTVET.
- **The paper's tests with injection 2 (§10.10):** the uniform test at
  32³–256³ (the injection-1 and -0 columns reproduce the paper's tables
  exactly; T at the grid scale 1.10–1.18 times exact against 1.71–1.85),
  the second-order transport with it at 32³–128³ (equal to §10.2), the
  I-front (M1 +4.9 % and OTVET +3.7 % at ĉt = 10 cells, against +3.0 and
  +1.6 %) and the shadow test (unchanged within 0.005).
- **Staged, not in the paper:** every figure and data file of the paper
  with the four fixed-mesh moment runs at injection 2, in
  `$R/inj2_suite/ana/paper_inj2/stage`.
- **Open:** the split run still has injection 1; the schedule broadcast
  defect (§10.3) is not fixed; the code's default is unchanged.

## Done 2026-11-30: the first-cell injection threaded on the serial solver (branch `claude/great-hypatia-stoo2m`, restarted from `main` after PR #48)

Asked by the user: the injection was a single-thread loop over the sources,
about 3 of the 12–13 hours of the 512³ `moment_inject = 2` runs.
`docs/rt_moments.md` §10.4.

- Each thread takes one receiving z plane and adds the shares that land in
  it, from the sources of the neighbouring planes in ascending cell order,
  so every cell takes its shares in the serial order. The scan for source
  cells is threaded too.
- **Bit for bit the previous result** on 1, 2, 3 and 4 threads: M1, OTVET,
  OTVET + `ga01`, the second-order transport, `moment_inject` 0, 1 and 2,
  `lognormal_16src` and a 1477-source stress problem (nine cases, every
  file and `ray.log`).
- **Not measured:** the speed-up at 512³; to be timed on klone. The AMReX
  level's injection is unchanged (one host loop per rank).

## 2026-11-23: assessment of the open PRs, the branches, the runs on klone and the next runs (branch `claude/great-hypatia-stoo2m`)

Asked by the user. No source changed outside the merged PRs. klone was
not reachable from this session: the run lists are from the documents, so check the sizes with
`du -sh $RUNS/* | sort -h` before deleting anything. The assessment of
the paper draft (private repository `astromcquinn/RT_closure`) went to the
user and is not recorded here.

* **Corrections (2026-11-24), from the klone follow-up (PR #44,
  `assess-followup`, which has the real sizes and the logs):**
  - The `_z570` reruns are four, not five (184 GB, of which about 170 GB
    can go).
  - The earlier suite `reion512_rays*` is 32 GB in all: its checkpoints
    and most of its fields were already gone.
  - `rtconv_N512_*` do not set `land_outputs`: they end after the step
    that passes z = 5. They did end normally. Their x_V at z = 5 is
    0.826, 0.863, 0.823; the 0.84, 0.87, 0.84 below are x_M.
  - The deletion candidates on `/gscratch/astro` add up to about 1.7 TB,
    with 1.7 TB free on 2026-11-23. Nothing has been deleted.
* **The four open PRs, merged on the user's instruction the same day:**
  - **#41** (`rt-convergence-runs`) by its own klone session (81d35f9),
    **#37** (`output-write-check`, bdb5600) and **#39**
    (`cone-blend-test`, 0af766f) from this session. Every new run should
    use a binary with #37 while `/gscratch/astro` is 96–99 % full (the
    truncated outputs of 2026-11-11).
  - **#40** (`moment-order2`): its base was `claude/dreamy-ride-nchi0z`,
    not `main`. Retargeted to `main`, and `main` merged into its branch
    (452f4c7). The one conflict was in `docs/rt_moments.md`, where both
    sides appended: §8.1–8.5 kept, then §9. Merged when its CI passed
    (833c16f).
  - **Checked:** `main` with the four PRs (and
    `gamma_profile.py`'s branch) builds and passes the fast suite in a
    cloud container, 181 of 181 (4 skipped for optional Python tools).
  - **Left open by #39:** its verdict keeps `otvet_cone_blend = 4` as the
    default, but the paper's figures use the cone without the blend since
    2026-11-20 (`reion512late_otvet_conenb`). Decide: change the default,
    or state the key wherever the cone is described.
  - **Left open by #40:** why the second order does not lower M1's excess
    in the reionization runs (§8.3; run B2 below).
* **Branches:** `claude/beautiful-archimedes-kcgsvx` (`gamma_profile.py`
  and its test, no PR, merges cleanly) needs a PR. `moment-amr-physctx` is
  merged and can be deleted, and so can `claude/dreamy-ride-nchi0z` now
  that #40 no longer has it as its base.
* **Missing from these documents:** the late-end suite `reion512late*`
  (the paper's suite since 2026-11-12: f6 = 0.10, P11, no SN heating,
  OTVET with `otvet_background = ga01`), its `_z570` reruns,
  `$RUNS/paper_view` and the no-blend cone run are described only in the
  paper repository's `figures/README.md`. `docs/PLAN.md` has no decision
  after 2026-11-10.
* **Runs that can go** (candidates; the paper's choices decide some):
  1. **The `_z570` reruns** (five, 46 GB each): bit-for-bit copies of
     their originals through step 85. `$RUNS/paper_view` reads only
     `run/step_0084` and `Gas/u_gas.z=05.69*` from them; the rest can go.
  2. **The earlier suite `reion512_rays*`** (f6 = 0.11; 1.40 TB with one
     checkpoint each on 2026-11-05, ≈ 0.75 TB without): the checkpoints
     now (they are at z = 5). The fields once the photon sink by density
     (`docs/absorbers_closures.md` §3) and the Γ cap test are redone on
     the late-end suite; the paper's earlier-suite tables are extracted.
  3. **October's 256³ sets:** `otvcl256{,_m1,_otvet*}` (fields deleted
     2026-11-11; the tensor dumps are superseded by `otvcl256r`'s, which
     have P11), `otvcl256B*` and `otvcl256_otvet_{ga01,now}` (results in
     `docs/otvet_background.md` §9), `abs256_*` (results in
     `docs/absorbers_closures.md` §6).
  4. **Superseded late-end runs:** `reion512late_amr` (stopped at
     z = 6.07; `_amr_r2` replaces it). The fields of
     `reion512late_otvet_cone` (the blended cone; its comparison with the
     no-blend cone is in `reion512late_figures/conenb/`) and of
     `reion512late_otvet` (equal to the `ga01` run to 10⁻⁵ in x_HII),
     once the paper's choice of cone and of OTVET is final.
  5. **The convergence set:** the checkpoints of `rtconv_N128*` and
     `rtconv_N256*`; the f = 8 run and the 128³ f = 15 run once the tables
     are final. Keep the `rtconv_N512*` checkpoints (C1 below) and the ICs
     (`rtconv_ics_N*`, `rt512cal256/ics`).
  6. **October's development runs**, each reported with its numbers here
     and reproducible in a few node-hours: `reion128*`, `reion256*`,
     `fesc256_b*`, `rt512cal256_f*` (not its `ics`), `rtm128_test*`,
     `multicell128*`, `m1_clumps`, `recomb_*`, `rr_onspot_test`, `hmf*`,
     `reion512_40mpc_f0.23`, `iotest_20261028`, `pm_*`, `hydro256`,
     `hydro_conv`.
  7. **To decide:** `reion1024_otvet_cone` (not used in the paper, user
     2026-11-05; it has no ray twin); `fesc512_b2.5*` (the refined pair
     before P11: keep the refined rays' fields until the late-end refined
     pair is analysed); what the failed attempt of 2026-11-20 left under
     `/gscratch/scrubbed`.
  - **Keep:** `reion512late{,_caseA,_m1,_otvet_ga01,_otvet_split,_otvet_screen,_otvet_conenb}`,
    `reion512late_amr_r2`, `reion512late_amr_m1`, `paper_view`,
    `reion512late_figures`, `reion512late_igm`, `rt_closure_paper`,
    `otvcl256r*` with `cone_blend_256`, `rtconv_post`.
* **Runs to make**, cheapest first:
  - **A. Analysis of existing outputs:**
    1. the mask / cap test of the Γ excess at k ≈ 5 h/Mpc on the late-end
       suite (`gamma_masked.py` of `$RUNS/cone_blend_256`);
    2. `gamma_profile.py` on the late-end suite (the proximity zones);
    3. the photon sink by density (`docs/absorbers_closures.md` §3) on the
       late-end suite and on `rtconv_N512*`, which is the 39 kpc/h test
       that §4 (b) there left unrun;
    4. Γ and λ_mfp of the refined pair (`reion512late_amr_r2`,
       `reion512late_amr_m1`) against their uniform twins, and the empty
       "cone, refined" column of `docs/moment_amr.md` §6;
    5. ~~the box size from existing runs~~ dropped (user, 2026-11-23: no
       box-size test, the paper is a relative comparison of methods);
    6. T_ΓL(k) of the 512³ runs against their own source field.
  - **B. Small runs** (a few node-hours each):
    1. the cone (`otvet_cone_blend = 0`) and the screen in the
       convergence configuration at 128³ and 256³ against the f = 120
       rays, then at 512³: the cone's parameters are fixed in cells and it
       has no resolution test;
    2. M1 with `moment_order = 2` and `moment_inject = 0` at 128³, to
       separate the injection floor from the scheme in §8.3;
    3. OTVET with `moment_inject = 0` at 256³ (no such reionization run
       exists in the late-end configuration);
    4. `nside_merge = 4` for the rays (needs a parameter key).
  - **C. Larger runs:**
    1. `rtconv_N512_{rays,rays_m1,rays_otvet}` continued past overlap from
       their checkpoints (they stop at x_V = 0.84–0.87 at z = 5), for the
       third after-overlap point of M1's large-scale deficit;
    2. ~~a box-size test at 80 Mpc/h~~ dropped (user, 2026-11-23, as A5).
  - **Asked for by the user (2026-11-23): A and B.** They need klone,
    which a cloud session cannot reach, so they are a thread prompt in
    `docs/PLAN.md` ("Assessment follow-up", 2026-11-23). A4 is already
    under way in the klone session "Reionization rerun for closure
    paper".
* **Why `rtconv_N512_{rays,rays_m1,rays_otvet}` stop before overlap**
  (user question; from the documents, to be confirmed from the logs by
  the klone thread): nothing failed. `rt_convergence.sh` gives every run
  the suite's outputs, `zdata1 = 15 … 5`, and `land_outputs = 1` ends a
  run on its last output, z = 5. At 512³ in 20 Mpc/h reionization is
  later (x_V = 0.84, 0.87, 0.84 at z = 5; `docs/rt_moments.md` §8.2),
  while the 128³ and 256³ runs overlap between z = 5.4 and 5.0: f6 = 0.10
  was tuned at the 256³ cell size, and the finer gas grid has more dense,
  absorbing gas. A continuation needs outputs below z = 5 and the runs'
  last checkpoints.

## Next

1. ~~Halo mass function at production resolution~~ Done at 128³
   (`docs/hmf_validation.md`); redo at 256³ before the production run.
2. ~~Abundance-matched sources~~ Done (`sfr_model = abundance`,
   `docs/abundance_matching.md`). **Open: recalibrate f_esc at 0.1c and
   256³** (`docs/production_run.md` §8, `calibrate_fesc.py`); the 0.01c
   value is 0.5.
3. ~~Production reionisation run and movie~~ **Done 2026-10-10**
   (`docs/production_256.md`: 256³, 0.1c, abundance-matched sources with
   f_esc = 0.2, `hydro_scheme = unsplit`, `ray_rotate = 3`; reionization
   ends at z = 5.6–5.7, τ_es = 0.057, 1.5 h on a whole node). The table
   below was the plan.

   | Setting | Value |
   |---|---|
   | Box | 10 Mpc/h |
   | c_reduced | 0.1 (0.01 delays reionisation by Δz ≈ 2–2.5, `docs/cluster.md` §7); convergence check with one 0.3c or 1c run at 128³ |
   | nray_max_factor | 16 |
   | Ngas = Ndm | 256³ (1.5 h at 0.1c with a movie on a whole node) |
   | Flags | legacy_rt = legacy_physics = 0, deterministic_parallel, rt_substep_carry, ray_rotate = 3 |
   | Sources | sfr_model = abundance, log ξ_ion = 25.38, f_esc = 0.2 (end of reionization at z ≈ 5.5, user decision) |
   | hydro_scheme | `unsplit` (production-256 thread; `make_production.py --hydro-scheme`) |
   | Before the run | 256³ HMF and f_esc |

4. **User's cluster: UW Hyak `klone`, account `astro`.**
   - Owned: about 1000 `cpu-g2` cores (about 5 nodes of AMD Genoa, 192 cores
     and 1.5 TB per node) with 7.8 TB of memory, a 64-core,
     1 TB `cpu-g2-mem2x` slice, and 40 `compute-bigmem` cores.
   - No owned GPUs: GPUs only via preemptible `ckpt` partitions. No time
     limits. See `docs/ROADMAP.md` (answers section).
   - Access: Claude Code installed in user space, `claude remote-control`
     inside tmux, batch jobs with restarts.
5. ~~B16 fix before any science run~~ Done behind `ray_rotate`
   (2026-10-10, see above): streaks, crosses and the 12-fold ring are gone.
   Production uses `ray_rotate = 3` (user decision 2026-10-10), set by
   `make_production.py`.
6. ~~Hydro fix for cold supersonic gas~~ Done (`hydro_scheme = unsplit`,
   PR #15; η₁/η₂ confirmed against the Enzo and Nyx
   papers). ~~Open: convergence check of the Sedov radius bias and the
   cold-gas time-step sensitivity at 128³~~ done 2026-10-10
   (`docs/hydro_unsplit.md` §6): Sedov +0.63 % at 256³ (first order);
   cold gas converged with the original step in the production box to
   z = 3 at 128³ and 256³. No obstacle to `unsplit` at 256³.
7. **Plane-parallel / RT-domain mode** (`docs/plane_parallel.md`).
8. After the production run, follow `docs/ROADMAP.md`:
   - ray compression study: done (`docs/ray_compression.md`); 64³
     production-configuration check done, 128³ job script ready for Hyak;
   - framework spike (AMReX vs Parthenon): done, AMReX recommended
     (`docs/framework_decision.md`), **approved 2026-10-10**; Hyak CPU and GPU
     benchmarks done (H200 ≈ 5 nodes on the RT; no ACCESS proposal yet);
   - ray data-structure rewrite: done (Stage D, `docs/stage_d.md`);
   - MPI: done through the AMReX backends (Stage E, `docs/stage_e_*.md`);
   - AMR for gas, then RT: built (Stage F1–F3, `docs/stage_f.md`); what
     is left is item 9;
   - multigrid/tree gravity (Stage G);
   - adaptive RT.
9. **Before AMR is ready for science** (2026-10-15, after PR #41):
   - ~~**Gravity on the refined levels (Stage G).**~~ Done 2026-10-22
     (`pm_level_solve = 1`, `docs/stage_g.md`, above): every refined
     level solves its own Poisson equation with MLMG at its own
     resolution; `pm_gas_levels` (the uniform mesh fed by the levels)
     stays as the comparison (klone profile done 2026-10-24); no composite solve (user decision 2026-10-23).
   - ~~**The refined levels' gravity on their own timescale.**~~ Done
     2026-10-31 (`pm_level_subcycle = 1`, `docs/stage_g.md` §6, above);
     the klone profile and phase 2 (CFL-chosen substep counts) open.
   - **Hydro validation with refinement (F2):** the pancake and KH cases,
     the full tier, and the composite of the finest data for comparisons
     at the matched finest resolution.
   - **RT validation with refinement (F3):** `uniform_8src` with a refined
     region, the Iliev tests with refinement, a 128³
     production-configuration run with two levels against uniform 128³
     and 256³ (x_HII(z), τ_es, T_M, front positions). Only the
     one-source I-front is done (`amrex_rt_amr_ifront`). Scripts for the
     128³ runs and a 512³ cost probe (0 vs 2 levels on 5 nodes) are
     ready, not yet run (`docs/stage_f.md` §3, "Next").
   - **pm_refine and the refined gas: done 2026-10-15** (`pm_gas_levels
     = 1`, default; `docs/stage_f.md` §4): the PM deposit takes the gas
     of the finest level covering each mesh cell and every level is
     kicked on its own cells, so with `pm_refine = 4` both levels of a
     512³ run get gravity at the 2048³ mesh. A 16³ run refined everywhere
     now matches the uniform 32³ run on the same mesh to 0.3 % (gas) and
     1e-4 cells (particles), against 9 % and 8e-3 with the level-0
     coupling. `make_production.py --ndm` allows 1024³ particles on the
     2048³ mesh. To measure on klone: the 2048³ mesh's cost and memory.
   - **Production:** the sink's production threshold (`sf_overdensity`,
     "a few thousand"), a first refined production run, profiling the
     flux-register and FillPatch overheads (`reflux`, `fill` timers), the
     distributed FoF and P(k) (rank 0 today, the bottleneck at 1024³
     particles).
   - **Limits:** only the AMReX backends refine; M1/OTVET run on the
     backend on z-slabs of level 0 only (`amrex_slab = 1`,
     `docs/stage_e_moments.md`; the refined levels are PR #31,
     `moment-amr`); the coarse substep lags the fine-level
     fronts (1.5 % with the whole box on level 1) and fails light-limited
     fronts at k = 4 (two levels at 0.1c, `docs/rt_multicell.md` §7–8).

## Open questions for the user

- **The unified RT-methods suite** (`docs/PLAN.md`, "Unified RT-methods
  suite", 2026-10-17): (a) ~~ĉ~~ decided 2026-10-17 and revised
  2026-10-18 (PR #46): 0.1c / 0.2c / 0.3c / 0.5c switched at x_HII,V =
  0.25, 0.5 and 0.75; (b) case B for the whole suite, or recombination radiation
  ported to the backend first; (c) the f_esc law once the 512³ run
  reports; (d) the uniform-grid suite before the moment methods have AMR;
  (e) FLD proper alone, or P1 as well; (f) the paper for the FLD limiter.

- ~~RT on AMR: mixture, pure time sub-cycling or a pure coarse substep;
  whether `photon_conserve = 1` (B17) becomes part of `legacy_physics = 0`.~~
  Decided 2026-10-14 (`docs/PLAN.md`, "Stage F decisions"): a pure coarse
  substep; B17 is part of `legacy_physics = 0`.

- Original `Halo/` catalogs, `sfr.txt`, or the Trac & Cen halo finder. These
  would pin down the original source model; it is reconstructed, see
  `docs/halos_and_sources.md`.
- Whether to keep the original's default `nray_max_factor = 64` in legacy
  mode. Production uses 16.

## Known limits

- **MPI only through the AMReX backends** (`rt_backend = amrex`, `pm_backend = amrex`; the hydro, halo finder and sources still run redundantly on every rank). GPU is pending. On one Genoa node the RT reaches 94× on 192 threads at 256³ and about 50× at 128³ (`docs/cluster.md` §6).
- **RT dominates the cost.** Hydro+PM take under 1%. At full c, z=12→6 at
  128³ would take days on one core, hence `c_reduced`.
- **Network access from cloud sessions.** arXiv, ADS and journal sites are
  unreachable.
