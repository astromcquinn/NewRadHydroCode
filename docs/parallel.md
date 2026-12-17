# OpenMP parallelisation (Phase 1d)

The C++ code runs its hot loops with OpenMP (CMake option `RADRAY_OPENMP`,
default ON; the thread count is `OMP_NUM_THREADS` or the parameter
`threads`). The requirement was: results bit-identical for any thread count,
the serial path bit-identical to the Fortran harnesses, and the original
semantics preserved wherever a parallel scheme would change them.

* **Everything except the ray tracing proper** (`ray_tracing_1`/`3`) is
  parallel in every mode and gives the same bits as the serial code for any
  thread count. All Fortran-vs-C++ references pass unchanged with 1, 2, 3 and
  4 threads.
* **The ray tracing** runs in parallel only with the new flag
  `deterministic_parallel = 1` (which requires `legacy_rt = 0`). It uses its
  own, fixed sweep order (8³-cell domains, colour by colour), so its results
  are bit-identical for any thread count but differ from the legacy order at
  the round-off level (section 3). With `deterministic_parallel = 0` (the
  default) the ray tracing runs on one thread in exactly the original order.

## 1. Rules

1. A parallel loop writes only what its iteration owns (a pencil, a plane,
   a cell, a domain of cells) or per-thread buffers.
2. Floating-point sums are never OpenMP reductions. The addends are recorded
   per iteration and added afterwards **serially, in the serial loop order,
   with the original expressions**, so every accumulator sees the same
   addends in the same order as the serial loop. Integer sums and max/min
   are combined from per-thread partials (order independent).
3. Small grids (< 32³ cells) skip the parallel regions: the RT does
   thousands of substeps, and the fork/join cost would dominate (results
   are the same either way, `par::worth`).

## 2. What runs in parallel, and how

| component | scheme | identical to serial? |
|---|---|---|
| hydro sweeps (`hydro_step`) | pencils (j,k) in parallel; per-thread sweep workspace and FFT descriptor (FFTW planner called serially); counters and `vmax` combined as integer sums / maxima | yes |
| transposes | planes of the untouched index | yes |
| `summarize_gas` | per-cell values (the `pow`/`exp`/`sqrt` work and the `u_gas`/`w_gas` clamps) in parallel per batch of k-planes; the 60 sums then serially in k,j,i order with the original expressions; `cmax` a maximum | yes (hydro.log identical to the Fortran with 3 threads) |
| PM `calc_drift`, `link_dm` rows, density init, k-space Green's function, `accelerate_gas` | independent particles / rows / cells | yes |
| PM CIC deposit (`cic_mass_assignment_all`) | thread t owns the target planes [k_a,k_b]; it walks the source cells in exactly the serial order (domains 1..8, k,j,i, chains), restricted to the planes that can reach its slab (±2), and adds only into its own planes. Every density cell receives the same addends in the same order as the serial loop (no atomics, no reduction buffers). | yes |
| PM kicks (`accelerate_dm`) | particles independent; `arms`/`vrms` addends recorded per plane and summed in plane order; `amax`/`vmax` maxima | yes |
| FoF (`find_halos`) | the existing OpenMP union-find (CAS on the smallest index), independent of thread order | yes |
| RT `prep_rt`, `calc_rt_1`, `calc_rt_f`, `htoc` sync, `ray_redshifting` | per cell / per ray slot | yes |
| `calc_ray_f` (ray.log PDFs) | per-thread integer histograms | yes |
| `radiative_physics` (`rt_step_2`) | k-planes in parallel in batches of 4×threads; each plane records its `rt_stat` addends (`RPSink`: accumulator id, addend) in order; the batch is replayed in plane order; `ngfill`/`nsfill` integer sums | yes |
| `calc_ray_1` (threshold histogram) | legacy: serial (the `ngam_avg` sum is in storage order). `deterministic_parallel`: per-thread integer histograms, `ngam_avg` (ray.log only) in exact 2⁻⁴⁰ fixed point | yes / thread-independent |
| `ray_tracing_1`, `ray_tracing_3` | legacy: one thread, the original 8 domains in order 1..8. `deterministic_parallel`: section 3 | yes / thread-independent |

## 3. Deterministic parallel ray tracing (`deterministic_parallel = 1`)

The original parallelises the two ray sweeps over cubic RT domains with a
27-colour lock (`domain_tools.f90`): a thread may take a domain when none of
its 26 neighbours is in progress. The order in which domains are processed
then depends on timing, and with it the order of the deposits into shared
cells, the order of the chains (which decides merge order) and the ray
storage slots: the original is not reproducible with more than one thread.

### The scheme

* **Domains.** Cubes of d³ cells, d = 8 (the smallest d ≥ 8 with Nrt/d even;
  N = 64: 512 domains, N = 128: 4096, N = 192: 13824). The domain size does
  **not** depend on the thread count.
* **Colours.** Domain (i,j,k) has colour (i mod 2) + 2 (j mod 2) + 4 (k mod 2).
  Two domains of one colour are at least d = 8 cells apart in some
  dimension.
* **Reach.** Everything a cell's ray work touches lies within 3 cells of it:
  split children land ≤ ~1 cell away and are cast (≤ 1 more cell, ≤ 4
  segments), merged rays sit inside the cell (photon-weighted mean of
  positions inside it) and are cast, `ray_cast_3` advances ≤ 1 cell. Every
  chain insertion is checked at run time against the limit d/2 − 1 = 3
  (`det_check_reach`, an exception otherwise; it has never fired). The
  footprints of two domains of one colour (domain ± 4 cells) are therefore
  disjoint: no shared cell, chain, ray or `rt_grid` element.
* **Order.** For colour 0..7: all domains of the colour in parallel (dynamic
  schedule), each swept k,j,i as in the original. Because same-colour
  domains are independent, the result equals that of the serial
  colour-major sweep, whatever the thread count and schedule.
* **Ray storage.** Per-thread free lists refilled from / spilled to a shared
  pool under a mutex (`RayState::det_take`, `det_give`). Which slot a ray
  gets depends on timing, but nothing depends on slots with
  `legacy_rt = 0`: chains are linked lists ordered by insertion, freed slots
  are zeroed (B1), the threshold histogram is integer, and the two
  storage-order sums are replaced by canonical ones (`ngam_rays_total`
  summed over the chains in cell order; `ngam_avg` in fixed point). The
  `Ray/` restart files are written renumbered in canonical chain order.
* **Counters** (`ncst1`, `nspl1`, …) per thread, folded as integer sums and
  maxima; `Nray` is the live count.

### Proof of thread-count independence

1. Within a colour, the domains' footprints are disjoint (reach check), so
   the parallel execution of a colour is equivalent to any serial order of
   its domains; all state a domain reads that another domain of the colour
   could write is outside its footprint.
2. Colours are separated by barriers and executed in a fixed order.
3. The only shared mutable objects are the ray pool (slot identity only,
   which no result depends on — above) and the per-thread counters (integer
   sums/maxima).
4. All other RT phases are bit-identical to serial for any thread count
   (section 2).

Hence every output is a function of the input alone. Tested by the CTests
`thread_rt_det_lognormal_16src` and `thread_rt_det_uniform_8src_smallbuf`
(N = 32, 64 domains, 8 per colour: every field file and every stat of every
step byte-identical for 1, 2 and 4 threads), `sanitize_thread_rt_det` (the
same under ASan/UBSan), `restart_smoke_det_movie`, and the production runs
(N = 64 and 128: identical outputs with 1 and 4 threads restarted from the
same checkpoint, `tools/production/speedup.sh`).

### Difference from the legacy order

`tools/production/compare_order.py` runs the RT problems with
`legacy_rt = legacy_physics = 0` in the legacy order and with
`deterministic_parallel = 1` (N = 32, 10 steps). Relative differences of the
global quantities, and per-cell differences:

| problem | ⟨x_HII⟩_V | ⟨x_HII⟩_M | ⟨T⟩_M | nray_active | ngam in rays | max \|Δx_HII\| per cell | rms Δx_HII | max \|ΔT/T\| (ionised cells) |
|---|---|---|---|---|---|---|---|---|
| uniform_8src | ≤ 3.3e-9 | ≤ 3.3e-9 | ≤ 5.6e-9 | 0 | ≤ 6.1e-9 | 1.8e-7 | 3.0e-9 | 2.8e-7 |
| lognormal_16src | ≤ 9.0e-10 | ≤ 1.4e-9 | ≤ 2.9e-9 | 0 | ≤ 3.8e-9 | 1.8e-7 | 4.8e-9 | 2.8e-7 |
| lognormal_16src_smallbuf (merges) | ≤ 7.7e-10 | ≤ 1.4e-9 | ≤ 2.9e-9 | 0 | ≤ 1.4e-9 | 2.4e-7 | 5.4e-9 | 2.7e-7 |

The differences are float32 round-off of the deposit order (one ulp of a
cell's x_HII is 6e-8); the ray counts, splits and merges are identical in
these problems. (In general a threshold decision can flip at a round-off
tie and change the ray population locally; the statistics are unaffected.)

## 4. Ray memory

* `Ray` is 88 B (was 96 B): the chain links are int32 instead of int64
  (`Config::make` refuses `Nray_max ≥ 2³¹`, i.e. more than 2.1·10⁹ rays,
  which needs ~190 GB anyway). `ray_index` and the free buffer are int32 as
  well. No result changes (all references pass).
* The pool is one `calloc` of `Nray_max + 1` rays: zero pages are mapped
  lazily, so the resident memory is that of the slots actually touched
  (the high-water mark), as before.
* The Fortran-emulating free buffer `ifree` (`Nray_max/4` entries) is only
  allocated when used (not with `deterministic_parallel`).
* Per ray actually used: 88 B (ray) + 4 B (`ray_index`, legacy pool only).

### 4.1 Pools of 2³¹ rays and more: `RADRAY_RAY_LINK64`

*2026-12-01, for the ray-pool test of the late-end 512³ suite
(`docs/rt_moments.md` §8): `nray_max_factor = 64` at 512³ is
8.6·10⁹ slots.*

* The slot of a ray is stored in the links, in `ray_index` and in the free
  lists. Their type is `RayLink` (`include/radray/rays.hpp`): **int32 by
  default**, as above, and `RayState::init` refuses `Nray_max ≥ 2³¹ − 1`
  with a message that names the option. Nothing changes in a default
  build: the same 88 B per ray, the same results.
* **`cmake -DRADRAY_RAY_LINK64=ON`** makes `RayLink` int64: 96 B per ray
  (the original's size) and no limit. No result depends on it: the chains
  hold the same rays in the same order. Everything else in the code already
  used int64 for the slots (the chain heads `htoc_ray`, every local index).
  Code built by hand against such a library (`g++ … libradray.a`) must
  define `RADRAY_RAY_LINK64` too; CMake targets get it from the library.
* **Checkpoints, version 14** (version 11 on the branch; renumbered on
  2026-12-17 when `main`, whose zoom runs had taken versions 11 to 13, was
  merged in): a build with int64 links always writes version 14, which is
  version 13's layout with the bytes of a link (8) before the rays; the
  rays' links, `ray_index`, `ifree` and the free pool have that width. It
  also reads the files with int32 links (versions ≤ 13) and widens them. A
  default build writes versions 10 to 13 exactly as before and refuses a
  file with int64 links with a message.
* **Memory:** per live ray 96 B instead of 88 B. The `calloc` of the pool
  is `Nray_max` × 96 B of address space (825 GB for f = 64 at 512³), of
  which only the touched slots are resident.
* **Test hook:** with the environment variable `RADRAY_RAY_SLOT_BASE = b`
  the deterministic pool hands out the storage slots b + 1 … b + `Nray_max`
  instead of 1 … `Nray_max`, so a small problem uses slots beyond 2³¹ while
  `Nray_max`, and with it every merge and split threshold, stays the same.
  The results must be those of the same run without it. The loops over the
  storage then pass b empty slots each substep and a checkpoint cannot be
  read back, so it is for tests only.

**Checks** (klone, gcc 13.2, 2026-12-01; `$RUNS/rayf64/step1_tests.sh`,
log `$RUNS/rayf64/logs/step1-43678444.out`):

| check | default build | `RADRAY_RAY_LINK64` |
|---|---|---|
| fast suite (stored and live references) | 188 / 188 | 188 / 188 |
| nightly label | 23 / 23 | 23 / 23 |
| `ray_link64_slot_base_smallbuf`: `lognormal_16src_smallbuf` (1682 merges and 5396 splits in its last step) with the slots shifted by 2.2·10⁹, against the same run unshifted | (not built) | identical, 144 s |
| restart from a checkpoint of the default build (`restart_check.py --restart-exe`, the smoke problem; deterministic pool, step 14, and legacy pool, step 13) | (the suite's restart tests) | identical: 38 and 44 files |
| restart from a version-10 checkpoint (the binary of 6532483) | identical | identical (both pools) |
| restart from a checkpoint of the 64-bit build | refused: "checkpoint has int64 ray links …" | (the suite's restart tests) |
| the paper's Rays reference `reion512late` (512³, 40 Mpc/h, `nray_max_factor = 15`, built from 6658086) rerun from z = 100 for 36 steps, to z = 10.12 with 7.7·10⁸ live rays and merging since step 30 (`$RUNS/rayf64/check15.sh`, jobs 43679155 and 43679156): `stats.txt` of the 37 steps, the seven cubes of step 23 (`compare.py --rtol 0 --atol-frac 0`), the 980 movie slabs and `frames.txt` | identical | identical |

The checks above were made on the branch as it was then, where every
build wrote the link width (version 11; a default build's checkpoint was 4
bytes longer than version 10, the smoke problem's 64-bit one 3.6 % longer).
After the renumbering a default build's checkpoint is unchanged, and the
cross-build restarts were rerun on the merged tree in the cloud container
on 2026-12-17 (gcc 13.3, no AMReX; the smoke problem,
`restart_check.py --restart-exe`):

| run that wrote the checkpoint | version written, default / 64-bit build | default writes, 64-bit build restarts | 64-bit build writes and restarts | 64-bit build writes, default restarts |
|---|---|---|---|---|
| legacy pool, restart at step 13 | 10 / 14 | identical, 44 files | identical, 44 files | refused: "checkpoint has int64 ray links …" |
| deterministic pool (`legacy_rt = 0`, `legacy_physics = 0`, `deterministic_parallel = 1`), restart at step 14 | 10 / 14 | identical, 27 files | identical, 27 files | refused |
| the same with `ray_lside_max = 14` | 12 / 14 | identical, 27 files | identical, 27 files | refused |

Not checked there: a 64-bit build reading a zoom run's checkpoint
(versions 11 and 13, the mass classes and the patch table). Those need
the AMReX backend, which neither that container nor the CI build has; the
block is read by the same lines in both builds and holds no ray links.

## 5. Speedups

See section 6 of `docs/production_run.md` for the measurements (4 cores,
N = 64 and 128), which were taken while another job shared the machine.
