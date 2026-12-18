# Cache, TLB and NUMA locality of the RT (2026-12-14 to 12-18, branch `rt-cache-locality`)

This branch makes performance-only changes to the ray-tracing RT of the
OpenMP backend. Every change had to leave every output byte unchanged, in
every flag combination and at every thread count, so none of them has a flag.
A change that altered an output would have been dropped; none did. A change
was kept only if a phase got faster by more than 5 % beyond the repeat
scatter at 96 or 192 threads and nothing got slower.

| # | change | result |
|---|---|---|
| 1a | parallel first touch of the RT and gas grid arrays | **dropped**: at 192 threads `radiative_physics` +8.8 % and the step output +12 % at 128³ (§3.1) |
| 1b | parallel first touch of the ray pool read from a checkpoint | **dropped**: at 256³ on 192 threads the step is −5.8 %, all of it in the serial output after the RT; at 128³ on 192 threads the output is +8.8 % and the step +1.7 %. Of the RT phases only `calc_ray_1` gains (§3.2) |
| 2 | `madvise(MADV_HUGEPAGE)` for the ray pool | **skipped**: THP is `always` on klone, and 94–97 % of the memory is already in huge pages (§2) |
| 3 | software prefetch of the next ray in the chain walks of `ray_tracing_1` and `ray_tracing_3` | **kept**: in two independent timings those two phases are 9–22 % faster, the RT 8–15 % and the step 5–9 % at 96 and 192 threads. Three small loops it does not touch are 0.016–0.06 s slower in some 192-thread cells, which is a judgment call against the rule (§3.2) |

All outputs are byte-identical to `main`'s at 1, 96 and 192 threads (§3.4).
The fast suite passes 195/195, including the live Fortran comparisons. The
branch's final code is `main` + the prefetch.
§4 has the AMReX `SumBoundary` measurement, §5 what the numbers say about the
next steps, §6 the recommendation.

## 1. Set-up

### 1.1 The node and the kernel

The timings ran on `cpu-g2` nodes:
- AMD EPYC 9654, 2 sockets × 96 cores.
- 2 NUMA nodes (NPS1: cpus 0–95 and 96–191), distance 10/32.
- 2 × 756 GB of memory.

The 1-thread runs and the tests ran on `cpu-g2-mem2x` node n3439, the same CPU with 2 × 1.5 TB.

Kernel 4.18.0-553 (Rocky 8). Every node used had these settings:

| setting | value |
|---|---|
| `/sys/kernel/mm/transparent_hugepage/enabled` | `[always] madvise never` |
| `/sys/kernel/mm/transparent_hugepage/defrag` | `always defer defer+madvise [madvise] never` |
| `/sys/kernel/mm/transparent_hugepage/khugepaged/defrag` | 1 |
| `/proc/sys/kernel/numa_balancing` | 1: automatic NUMA balancing is on |
| `/proc/sys/kernel/perf_event_paranoid` | 2 |

`numactl -H`:

```
available: 2 nodes (0-1)
node 0 cpus: 0-95                   (listed one by one)
node 0 size: 773790 MB
node 1 cpus: 96-191
node 1 size: 774059 MB
node distances:
node   0   1
  0:  10  32
  1:  32  10
```

With `OMP_PLACES=cores OMP_PROC_BIND=close`, as in every run here, 96
threads all sit on socket 0 and 192 threads fill both sockets. Placement
of pages across NUMA nodes can therefore only matter at 192 threads.

### 1.2 perf is not available, so there are no hardware counters

- There is no `perf` binary on the login or compute nodes.
- Lmod has no perf, likwid, PAPI, AMD uProf or VTune module; it has only valgrind.
- The kernel would allow user-space counting (`perf_event_paranoid = 2`), and the PMU devices are present (`amd_l3` among them).
- Installing a tool system-wide is not allowed.

So **no hardware counters were recorded**: there are no cache-miss, LLC-load-miss or dTLB-load-miss counts. These proxies were used instead:

* **The phase timers** in `timing.txt`.
* **The node's `/proc/vmstat` counters**, before and after each run (the node is exclusive):
  - `numa_hint_faults` and `numa_hint_faults_local`. Automatic NUMA balancing samples pages; an access from the page's own node counts as local, so local/all is the **local share**.
  - `numa_pages_migrated`, counted in 4 KB pages.
  - `numa_local` and `numa_other`.
  - `thp_fault_alloc`, `thp_fault_fallback` and `thp_collapse_alloc`.
* **A probe repeat r0** per run, not timed, sampling the process every 10 s:
  - `AnonHugePages` and `Rss` from `/proc/PID/smaps_rollup`;
  - the pages per node, summed over `/proc/PID/numa_maps`.

### 1.3 The checkpoints were regenerated

The two checkpoints of docs/cluster.md §6 (128³ step 24, 256³ step 30) are
gone. The 256³ run directory holds only its ICs, and the 128³ one only a
later checkpoint 28 written by an older binary. Both were **regenerated**
with `tools/production/make_production.py` and the `main` binary (c790d0fa),
run to `run_steps` 24 and 30 on 16 threads (job 44188069, node n3439):

```
make_production.py --N 128 --c-schedule none --c-reduced 0.01 --movie-dz 0 --restart-every 8 --restart-keep 1
make_production.py --N 256 --c-schedule none --c-reduced 0.01 --movie-dz 0 --restart-every 6 --restart-keep 1
```

`main` has changed since §6 was measured, so the states are not the same as
§6's:
- §6 had 128³ step 24 at z = 7.30 with 17.1 M rays.
- §6 had 256³ step 30 at z = 8.09 with 135.6 M rays.

The new ones:

| case | checkpoint | z | rays | restart step | to z | RT substeps | rays at the end |
|---|---|---|---|---|---|---|---|
| 128³ | step 24, 1.97 GB | 7.584 | 16.28 M | 25 | 6.991 | 19 | 18.49 M |
| 256³ | step 30, 16.06 GB | 8.337 | 133.97 M | 31 | 8.073 | 14 | 139.67 M |

They are kept in `/gscratch/astro/mcquinn/radhydro/runs/cache_locality/p{128,256}`.

### 1.4 The binaries

All were built with `tools/hyak/build_hyak.sh`, using the default flags:

| name | commit | content |
|---|---|---|
| main | c790d0fa | `main`, the baseline |
| c1a | bcc72f0b | + first touch of the grids |
| c1b | fc011117 | c1a + first touch of the ray pool read from the checkpoint |
| c3 | 291a2708 | `main` + the prefetch only (05dc91b8 cherry-picked onto c790d0fa; a local build commit, not pushed) |
| all | 05dc91b8 | c1a + c1b + c3 |
| pool | d9a7a795 | `main` + the pool first touch only (the branch with 1a dropped and 3 reverted; a local build commit, not pushed) |
| tip | d35977b5 | the branch tip at timing 2, with 1a dropped: pool first touch + prefetch |
| (final) | 94149825 | the branch with 1a and 1b dropped: the prefetch only. Its source tree is 291a2708's (`git diff` touches only the two `tools/hyak` scripts), so c3's builds, checks and timings are its own. Merged with `main` 34c93dd1 afterwards (99df5821, §3.5) |

### 1.5 The runs

`tools/hyak/cache_locality.slurm` (new) times one hydro step restarted from
each checkpoint.
- It uses `tools/production/speedup.sh`, the command of `scaling_test.slurm`, with `OMP_PLACES=cores OMP_PROC_BIND=close`.
- It passes `--set fields_every=1`, so the step's field files are written even when the step ends at no `zdata1` redshift. The 256³ step ends at z = 8.07, above zdata1 = 8, and would otherwise write only `stats.txt`.
- It runs every binary, both cases, 96 and 192 threads, and 3 repeats on one exclusive node.
- The runs are interleaved: repeat outermost, then case, binary and threads. Any drift of the node then falls on all binaries alike.
- The probe repeat r0 runs first and is not timed.
- `tools/hyak/cache_locality_table.py` makes the tables.
- The identity check is a `diff -r` of every output file of every run (logs included, `timing.txt` excluded) against the first run of `main`.

| what | job | node | when |
|---|---|---|---|
| checkpoints, builds, fast suites of 05dc91b8, 291a2708, fc011117 | 44188069 (interactive) | n3439 (cpu-g2-mem2x) | 12-14 |
| 1-thread runs of main, c1a, c1b, c3, all | 44194253 | n3439 | 12-14 |
| **timing 1**: main, c1a, c1b, c3, all | 44194251 | **n3467** (cpu-g2, exclusive) | 12-17 04:38–05:30 |
| AMReX, `amrex_max_grid_size` 32 and 64 | 44194252 | n3482 (cpu-g2, exclusive) | 12-17 04:29–04:36 |
| builds of pool and tip | 44291575 | n3443 | 12-17 |
| fast suite of the tip d35977b5 | 44291576 | n3439 | 12-17 |
| 1-thread runs of pool and tip | 44291588 | n3439 | 12-17 |
| **timing 2**: main, c3, pool, tip | 44291577 | **n3461** (cpu-g2, exclusive) | 12-18 03:12–04:34 |
| `compare.py` checks | 44196599, 44289617, 44291580, 44291589, 44332088 | n3439 | 12-14 to 12-18 |
| after merging `main` 34c93dd1: builds (int32 and 64-bit links), fast suite, 1- and 32-thread checks | 44332251 | n3443 (cpu-g2-mem2x) | 12-18 |

## 2. Baseline

### 2.1 Phase timers

These are `main` on n3467 (timing 1), the minimum and median of 3 repeats;
§3.1 has the full tables. The RT phases are summed over the substeps of the
step.

| phase | 128³, 96 thr | 128³, 192 thr | 256³, 96 thr | 256³, 192 thr |
|---|---|---|---|---|
| calc_ray_1 | 0.22 | 0.46 | 0.94 | 0.58 |
| ray_tracing_1 | 3.47 | 3.11 | 13.13 | 8.84 |
| radiative_physics | 1.27 | 0.95 | 7.49 | 5.82 |
| ray_tracing_3 | 3.00 | 2.70 | 11.46 | 7.69 |
| post_rt | 0.26 | 0.15 | 2.08 | 1.29 |
| prep + calc_rt_1 + sync | 0.05 | 0.09 | 0.26 | 0.27 |
| **RT total** | **8.26** | **7.49** | **35.33** | **24.55** |
| io (the step's output, serial) | 1.96 | 2.39 | 14.48 | 20.45 |
| **step** | **11.64** | **12.24** | **55.14** | **52.09** |

The 1-thread runs ran on n3439 with the five binaries at once on 6 cores.
They are comparable with one another, not with §6:

| phase [s] | 128³ main | 128³ c3 | 256³ main | 256³ c3 |
|---|---|---|---|---|
| ray_tracing_1 | 188.8 | 160.2 (−15 %) | 1102.3 | 924.2 (−16 %) |
| radiative_physics | 45.0 | 45.2 | 239.4 | 240.8 |
| ray_tracing_3 | 166.4 | 138.2 (−17 %) | 965.2 | 798.6 (−17 %) |
| post_rt | 20.7 | 20.8 | 157.0 | 156.0 |
| RT total | 432.4 | 375.7 (−13 %) | 2530.1 | 2185.6 (−14 %) |

`ray_tracing_1` and `ray_tracing_3` make up two thirds of the RT at every
thread count. `radiative_physics` scales worst:
- At 256³ it reaches about 32× on 96 threads and 41× on 192, against the shared-node 1-thread 239 s.
- At 128³, 96 → 192 threads gains only 1.3×.

### 2.2 Memory: huge pages and NUMA

* **Huge pages.** THP is `always`:
  - During the step, 94–97 % of the resident memory is in anonymous huge pages: 21–23 GB of 22–24 GB at 256³, and 2.5 GB of 2.6–3 GB at 128³.
  - `thp_fault_fallback` was 0 in every run.
  - So the ray pool and the grids already get 2 MB pages. Change 2 (`MADV_HUGEPAGE`) would change nothing and was skipped.
* **96 threads.** Everything is on node 0 (N1 share 0.00), and the local share of the sampled hint faults is 0.995–0.999.
* **192 threads, `main`.**
  - After the checkpoint read, 99 % of the pages are on node 0: the read fills the ray pool from the main thread.
  - Automatic NUMA balancing then moves them. During the step the node-1 share is 0.35, and the 256³ run migrates **2.65 M pages (10.1 GB) per step** (128³: 0.18 M, 0.7 GB).
  - The local share of the hint faults is 0.93 at 256³ and 0.95 at 128³.

Counters at 192 threads (median of 3 repeats):

| case | binary | numa_hint_faults | local share | numa_pages_migrated | N1 share after the checkpoint read → during the step |
|---|---|---|---|---|---|
| 128³ | main | 126 k | 0.949 | 184 k | (step too short for the sampler) |
| 128³ | c1a | 301 k | 0.973 | 283 k | |
| 128³ | c1b | 270 k | 0.986 | 284 k | |
| 128³ | c3 | 113 k | 0.920 | 187 k | |
| 256³ | main | 280 k | 0.926 | 2646 k | 0.01 → 0.35 |
| 256³ | c1a | 265 k | 0.917 | 2691 k | 0.06 → 0.37 |
| 256³ | c1b | 362 k | 0.961 | 1796 k | 0.29 → 0.37 |
| 256³ | c3 | 307 k | 0.931 | 2682 k | 0.01 → 0.36 |
| 256³ | all | 352 k | 0.949 | 1803 k | 0.36 → 0.36 |

## 3. The changes

### 3.1 Timing 1 (job 44194251, node n3467): main against c1a, c1b, c3 and all

The table cells give the minimum and median over 3 repeats in seconds; the
last columns are the change of the median against `main`. "main spread" is
(max − min) / median of `main`'s repeats. `io` is the step's output (serial
field writes and `stats.txt`); it is not an RT phase.

#### 128³, 96 threads: step to z = 6.9905, 19 RT substeps, 18.49 M live rays; 3 repeats

| phase | main min / med [s] | c1a min / med [s] | c1b min / med [s] | c3 min / med [s] | all min / med [s] | main spread [%] | c1a vs main [%] | c1b vs main [%] | c3 vs main [%] | all vs main [%] |
|---|---|---|---|---|---|---|---|---|---|---|
| prep | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 | 0.0 | +0.0 | +0.0 | +0.0 | +0.0 |
| calc_rt_1 | 0.03 / 0.03 | 0.03 / 0.03 | 0.03 / 0.03 | 0.03 / 0.03 | 0.03 / 0.03 | 3.2 | +6.5 | +3.2 | +6.5 | +6.5 |
| calc_ray_1 | 0.22 / 0.22 | 0.22 / 0.22 | 0.21 / 0.22 | 0.22 / 0.22 | 0.22 / 0.22 | 1.8 | +1.8 | -1.8 | +1.4 | +1.4 |
| ray_tracing_1 | 3.46 / 3.47 | 3.46 / 3.47 | 3.48 / 3.48 | 2.99 / 2.99 | 2.99 / 3.00 | 0.3 | +0.2 | +0.3 | -13.7 | -13.6 |
| radiative_physics | 1.25 / 1.27 | 1.25 / 1.26 | 1.26 / 1.26 | 1.25 / 1.25 | 1.26 / 1.26 | 1.7 | -0.9 | -0.7 | -1.2 | -0.3 |
| ray_tracing_3 | 3.00 / 3.00 | 2.98 / 2.98 | 3.00 / 3.00 | 2.63 / 2.63 | 2.63 / 2.63 | 0.2 | -0.5 | +0.0 | -12.2 | -12.1 |
| sync | 0.02 / 0.02 | 0.02 / 0.02 | 0.02 / 0.02 | 0.03 / 0.03 | 0.03 / 0.03 | 8.3 | +0.0 | +0.0 | +8.3 | +8.3 |
| post_rt | 0.25 / 0.26 | 0.26 / 0.26 | 0.25 / 0.25 | 0.25 / 0.25 | 0.25 / 0.25 | 1.6 | +0.8 | -0.4 | -0.8 | -0.4 |
| RT total | 8.26 / 8.26 | 8.24 / 8.26 | 8.25 / 8.26 | 7.41 / 7.42 | 7.41 / 7.43 | 0.2 | -0.0 | -0.0 | -10.2 | -10.0 |
| io (step output) | 1.95 / 1.96 | 1.95 / 1.96 | 1.94 / 1.94 | 1.94 / 1.95 | 1.94 / 1.94 | 0.5 | +0.2 | -0.8 | -0.5 | -0.6 |
| step | 11.62 / 11.64 | 11.60 / 11.62 | 11.62 / 11.63 | 10.78 / 10.78 | 10.79 / 10.80 | 0.3 | -0.1 | -0.1 | -7.3 | -7.2 |

#### 128³, 192 threads: step to z = 6.9905, 19 RT substeps, 18.49 M live rays; 3 repeats

| phase | main min / med [s] | c1a min / med [s] | c1b min / med [s] | c3 min / med [s] | all min / med [s] | main spread [%] | c1a vs main [%] | c1b vs main [%] | c3 vs main [%] | all vs main [%] |
|---|---|---|---|---|---|---|---|---|---|---|
| prep | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 | 0.0 | +0.0 | +0.0 | +0.0 | +100.0 |
| calc_rt_1 | 0.04 / 0.04 | 0.03 / 0.04 | 0.03 / 0.04 | 0.04 / 0.05 | 0.04 / 0.04 | 4.8 | -11.9 | -16.7 | +14.3 | -4.8 |
| calc_ray_1 | 0.45 / 0.46 | 0.36 / 0.37 | 0.34 / 0.34 | 0.47 / 0.53 | 0.38 / 0.38 | 12.8 | -19.7 | -25.4 | +14.8 | -16.7 |
| ray_tracing_1 | 3.08 / 3.11 | 3.06 / 3.07 | 3.08 / 3.08 | 2.56 / 2.60 | 2.54 / 2.55 | 1.5 | -1.3 | -1.0 | -16.6 | -18.0 |
| radiative_physics | 0.95 / 0.95 | 0.99 / 1.04 | 1.00 / 1.02 | 0.94 / 0.95 | 0.96 / 1.03 | 0.9 | +8.8 | +6.7 | -0.4 | +8.2 |
| ray_tracing_3 | 2.68 / 2.70 | 2.65 / 2.66 | 2.67 / 2.68 | 2.10 / 2.11 | 2.10 / 2.12 | 0.7 | -1.4 | -0.8 | -21.9 | -21.2 |
| sync | 0.04 / 0.05 | 0.04 / 0.04 | 0.04 / 0.05 | 0.04 / 0.05 | 0.04 / 0.05 | 27.8 | -22.2 | -14.8 | -13.0 | -5.6 |
| post_rt | 0.15 / 0.15 | 0.14 / 0.15 | 0.15 / 0.15 | 0.15 / 0.16 | 0.14 / 0.14 | 3.3 | -2.7 | -1.3 | +4.0 | -4.0 |
| RT total | 7.41 / 7.49 | 7.35 / 7.37 | 7.35 / 7.38 | 6.37 / 6.39 | 6.34 / 6.34 | 1.9 | -1.5 | -1.4 | -14.7 | -15.3 |
| io (step output) | 2.34 / 2.39 | 2.68 / 2.69 | 2.35 / 2.43 | 2.30 / 2.39 | 2.43 / 2.69 | 3.7 | +12.4 | +1.5 | -0.2 | +12.4 |
| step | 12.13 / 12.24 | 12.39 / 12.40 | 12.08 / 12.22 | 11.05 / 11.24 | 11.15 / 11.42 | 1.8 | +1.3 | -0.2 | -8.2 | -6.8 |

#### 256³, 96 threads: step to z = 8.0734, 14 RT substeps, 139.67 M live rays; 3 repeats

| phase | main min / med [s] | c1a min / med [s] | c1b min / med [s] | c3 min / med [s] | all min / med [s] | main spread [%] | c1a vs main [%] | c1b vs main [%] | c3 vs main [%] | all vs main [%] |
|---|---|---|---|---|---|---|---|---|---|---|
| prep | 0.01 / 0.01 | 0.01 / 0.01 | 0.01 / 0.01 | 0.01 / 0.01 | 0.01 / 0.01 | 0.0 | +0.0 | +0.0 | +0.0 | +0.0 |
| calc_rt_1 | 0.17 / 0.17 | 0.17 / 0.17 | 0.17 / 0.17 | 0.17 / 0.17 | 0.17 / 0.17 | 1.7 | -0.6 | +0.0 | +0.0 | +0.0 |
| calc_ray_1 | 0.93 / 0.94 | 0.92 / 0.93 | 0.89 / 0.90 | 0.92 / 0.93 | 0.89 / 0.90 | 5.1 | -1.7 | -4.8 | -1.2 | -4.1 |
| ray_tracing_1 | 13.12 / 13.13 | 13.12 / 13.14 | 13.14 / 13.15 | 11.45 / 11.47 | 11.48 / 11.48 | 0.1 | +0.1 | +0.1 | -12.7 | -12.6 |
| radiative_physics | 7.46 / 7.49 | 7.30 / 7.36 | 7.26 / 7.31 | 7.48 / 7.50 | 7.32 / 7.35 | 0.8 | -1.7 | -2.4 | +0.1 | -1.8 |
| ray_tracing_3 | 11.43 / 11.46 | 11.41 / 11.42 | 11.44 / 11.44 | 10.32 / 10.34 | 10.33 / 10.33 | 0.3 | -0.4 | -0.2 | -9.8 | -9.9 |
| sync | 0.07 / 0.08 | 0.08 / 0.08 | 0.08 / 0.08 | 0.08 / 0.08 | 0.09 / 0.09 | 12.2 | +1.2 | -1.2 | +0.0 | +4.9 |
| post_rt | 2.04 / 2.08 | 2.02 / 2.03 | 2.04 / 2.04 | 2.04 / 2.05 | 2.04 / 2.04 | 2.1 | -2.0 | -1.7 | -1.1 | -1.7 |
| RT total | 35.33 / 35.33 | 35.10 / 35.16 | 35.04 / 35.10 | 32.54 / 32.57 | 32.35 / 32.38 | 0.1 | -0.5 | -0.7 | -7.8 | -8.4 |
| io (step output) | 14.45 / 14.48 | 14.48 / 14.51 | 14.44 / 14.45 | 14.36 / 14.43 | 14.36 / 14.45 | 0.4 | +0.2 | -0.2 | -0.4 | -0.2 |
| step | 55.14 / 55.14 | 54.92 / 55.00 | 54.85 / 54.95 | 52.28 / 52.31 | 52.09 / 52.18 | 0.0 | -0.3 | -0.4 | -5.1 | -5.4 |

#### 256³, 192 threads: step to z = 8.0734, 14 RT substeps, 139.67 M live rays; 3 repeats

| phase | main min / med [s] | c1a min / med [s] | c1b min / med [s] | c3 min / med [s] | all min / med [s] | main spread [%] | c1a vs main [%] | c1b vs main [%] | c3 vs main [%] | all vs main [%] |
|---|---|---|---|---|---|---|---|---|---|---|
| prep | 0.01 / 0.01 | 0.00 / 0.01 | 0.01 / 0.01 | 0.01 / 0.01 | 0.01 / 0.01 | 14.3 | -14.3 | -14.3 | -14.3 | -14.3 |
| calc_rt_1 | 0.14 / 0.14 | 0.11 / 0.12 | 0.11 / 0.11 | 0.14 / 0.14 | 0.11 / 0.11 | 8.4 | -19.6 | -23.1 | +0.0 | -23.1 |
| calc_ray_1 | 0.57 / 0.58 | 0.58 / 0.58 | 0.52 / 0.53 | 0.58 / 0.58 | 0.52 / 0.52 | 3.8 | +0.7 | -9.1 | +0.5 | -10.0 |
| ray_tracing_1 | 8.80 / 8.84 | 8.82 / 8.84 | 8.85 / 8.85 | 7.32 / 7.36 | 7.30 / 7.33 | 0.7 | +0.0 | +0.2 | -16.7 | -17.1 |
| radiative_physics | 5.61 / 5.82 | 5.72 / 5.89 | 5.58 / 5.61 | 5.70 / 5.74 | 5.90 / 5.94 | 5.0 | +1.1 | -3.7 | -1.5 | +1.9 |
| ray_tracing_3 | 7.67 / 7.69 | 7.69 / 7.74 | 7.69 / 7.71 | 6.43 / 6.47 | 6.45 / 6.49 | 0.7 | +0.7 | +0.2 | -15.9 | -15.6 |
| sync | 0.12 / 0.12 | 0.10 / 0.12 | 0.10 / 0.11 | 0.11 / 0.14 | 0.12 / 0.12 | 5.7 | -4.1 | -13.1 | +16.4 | +1.6 |
| post_rt | 1.25 / 1.29 | 1.17 / 1.22 | 1.19 / 1.20 | 1.22 / 1.22 | 1.20 / 1.22 | 88.6 | -4.8 | -6.6 | -4.8 | -5.1 |
| RT total | 24.32 / 24.55 | 24.49 / 24.56 | 24.07 / 24.25 | 21.63 / 21.66 | 21.66 / 21.78 | 5.0 | +0.0 | -1.2 | -11.8 | -11.3 |
| io (step output) | 20.43 / 20.45 | 18.06 / 20.37 | 16.84 / 17.04 | 20.30 / 20.37 | 16.64 / 16.91 | 0.1 | -0.4 | -16.7 | -0.4 | -17.3 |
| step | 51.85 / 52.09 | 49.71 / 52.00 | 48.01 / 48.58 | 49.08 / 49.09 | 45.55 / 45.78 | 2.3 | -0.2 | -6.8 | -5.8 | -12.1 |

To tell real changes from noise when timers are small, each binary's
min–max range was compared with `main`'s. Non-overlapping ranges count as a
change. The results:

* **c3, the prefetch: faster** where expected, with no overlap:
  - `ray_tracing_1`: −12.7 to −16.7 %; `ray_tracing_3`: −9.8 to −21.9 %.
  - RT total: −7.8 to −14.7 %; step: −5.1 to −8.2 %. That is at both sizes and both thread counts, with `main`'s spread at most 1.5 % on these timers.
  - The only non-overlapping slowdown is `sync` at 128³/96 threads: 0.026 s against 0.023–0.025 s, i.e. 1–2 ms in an 11.6 s step, in a loop the change does not touch. This is the resolution of the timer, not a slowdown.
* **c1a, the grid first touch: dropped.**
  - At 96 threads it does nothing, which is expected: all threads are on node 0, so first touch puts every page there, as `main` does.
  - At 192 threads it saves milliseconds in `calc_rt_1` (−20 % at 256³, 0.03 s) and `calc_ray_1` (−20 % at 128³, 0.09 s).
  - But at 128³ it makes **`radiative_physics` +8.8 %** (0.99–1.06 s against 0.95–0.96 s) and **`io` +12.4 %** (2.68–2.71 s against 2.34–2.43 s), both beyond the scatter. The step is +1.3 %.
  - Under the rule this is a drop. It was reverted in d35977b5.
  - No mechanism is established without counters. Two facts bear on it. `radiative_physics` takes its planes dynamically, so a plane's thread is unrelated to the owner first touch gave it. And at 128³ a static schedule over 128 planes on 192 threads puts 96 planes on node 0 and 32 on node 1.
* **c1b (c1a + the ray-pool first touch):**
  - It inherits c1a's `radiative_physics` slowdown at 128³/192 (+6.7 %).
  - At 256³/192 its step is **−6.8 %** (48.0–48.6 s against 51.9–53.1 s). Almost all of that is `io`: 16.8–17.2 s against 20.4–20.5 s, in all three repeats. c1a's `io` is unchanged (−0.4 %).
  - The pool's own effect is therefore in the serial output phase that follows the RT. It is not in the RT phases, which change by less than the scatter.
  - It comes with 0.85 M fewer migrated pages per step (1.80 M against 2.65 M, i.e. 3.3 GB less copied by the kernel). The pool already starts on both nodes (N1 share 0.29 after the read, against 0.01).
  - A likely reading, not proven without counters: the kernel's NUMA balancing, which in `main` moves the restarted pool towards node 1 during the step, costs the main thread time in the serial phase.
  - Because c1b contains c1a, the pool first touch alone was measured again in timing 2.

### 3.2 Timing 2 (job 44291577, node n3461): main against c3, pool and tip

#### 128³, 96 threads: step to z = 6.9905, 19 RT substeps, 18.49 M live rays; 3 repeats

| phase | main min / med [s] | c3 min / med [s] | pool min / med [s] | tip min / med [s] | main spread [%] | c3 vs main [%] | pool vs main [%] | tip vs main [%] |
|---|---|---|---|---|---|---|---|---|
| prep | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 | 0.0 | +0.0 | +0.0 | +0.0 |
| calc_rt_1 | 0.04 / 0.04 | 0.04 / 0.04 | 0.04 / 0.04 | 0.04 / 0.04 | 0.0 | -2.8 | +0.0 | +5.6 |
| calc_ray_1 | 0.22 / 0.22 | 0.22 / 0.22 | 0.23 / 0.23 | 0.22 / 0.23 | 1.3 | +0.4 | +1.3 | +0.9 |
| ray_tracing_1 | 3.46 / 3.46 | 2.98 / 2.98 | 3.47 / 3.48 | 2.98 / 2.99 | 0.2 | -14.0 | +0.3 | -13.7 |
| radiative_physics | 1.24 / 1.24 | 1.24 / 1.24 | 1.24 / 1.24 | 1.23 / 1.24 | 0.1 | +0.2 | +0.1 | +0.0 |
| ray_tracing_3 | 3.00 / 3.00 | 2.63 / 2.63 | 3.00 / 3.00 | 2.62 / 2.63 | 0.4 | -12.4 | -0.1 | -12.6 |
| sync | 0.03 / 0.03 | 0.03 / 0.03 | 0.03 / 0.03 | 0.03 / 0.03 | 23.1 | +3.8 | +0.0 | +3.8 |
| post_rt | 0.25 / 0.25 | 0.25 / 0.25 | 0.25 / 0.26 | 0.25 / 0.25 | 1.2 | +0.0 | +3.2 | +0.0 |
| RT total | 8.25 / 8.25 | 7.39 / 7.40 | 8.25 / 8.26 | 7.39 / 7.40 | 0.1 | -10.3 | +0.1 | -10.4 |
| io (step output) | 1.93 / 1.94 | 1.93 / 1.94 | 1.94 / 1.94 | 1.92 / 1.94 | 1.1 | -0.3 | -0.1 | -0.2 |
| step | 11.54 / 11.55 | 10.68 / 10.69 | 11.55 / 11.55 | 10.66 / 10.67 | 0.2 | -7.4 | -0.0 | -7.6 |

#### 128³, 192 threads: step to z = 6.9905, 19 RT substeps, 18.49 M live rays; 3 repeats

| phase | main min / med [s] | c3 min / med [s] | pool min / med [s] | tip min / med [s] | main spread [%] | c3 vs main [%] | pool vs main [%] | tip vs main [%] |
|---|---|---|---|---|---|---|---|---|
| prep | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 | 0.00 / 0.00 | 0.0 | +0.0 | +0.0 | +0.0 |
| calc_rt_1 | 0.05 / 0.05 | 0.04 / 0.04 | 0.04 / 0.04 | 0.04 / 0.05 | 17.0 | -17.0 | -17.0 | -5.7 |
| calc_ray_1 | 0.45 / 0.45 | 0.49 / 0.51 | 0.36 / 0.37 | 0.41 / 0.45 | 0.9 | +12.9 | -17.1 | -0.2 |
| ray_tracing_1 | 3.08 / 3.08 | 2.57 / 2.59 | 3.10 / 3.10 | 2.56 / 2.57 | 2.0 | -16.0 | +0.6 | -16.6 |
| radiative_physics | 0.95 / 0.95 | 0.96 / 0.97 | 0.96 / 0.97 | 0.95 / 0.96 | 0.5 | +1.7 | +1.4 | +0.3 |
| ray_tracing_3 | 2.67 / 2.67 | 2.12 / 2.15 | 2.66 / 2.66 | 2.11 / 2.11 | 0.3 | -19.7 | -0.5 | -20.9 |
| sync | 0.04 / 0.04 | 0.06 / 0.07 | 0.03 / 0.05 | 0.04 / 0.04 | 10.3 | +66.7 | +23.1 | +12.8 |
| post_rt | 0.15 / 0.15 | 0.15 / 0.15 | 0.14 / 0.15 | 0.14 / 0.14 | 3.3 | -2.0 | -2.0 | -3.3 |
| RT total | 7.40 / 7.40 | 6.43 / 6.48 | 7.33 / 7.33 | 6.32 / 6.32 | 0.8 | -12.5 | -1.0 | -14.7 |
| io (step output) | 2.29 / 2.36 | 2.23 / 2.31 | 2.54 / 2.57 | 2.45 / 2.49 | 4.1 | -1.9 | +8.8 | +5.4 |
| step | 11.91 / 11.99 | 10.90 / 10.96 | 12.07 / 12.20 | 10.94 / 11.10 | 0.9 | -8.6 | +1.7 | -7.5 |

#### 256³, 96 threads: step to z = 8.0734, 14 RT substeps, 139.67 M live rays; 3 repeats

| phase | main min / med [s] | c3 min / med [s] | pool min / med [s] | tip min / med [s] | main spread [%] | c3 vs main [%] | pool vs main [%] | tip vs main [%] |
|---|---|---|---|---|---|---|---|---|
| prep | 0.01 / 0.01 | 0.01 / 0.01 | 0.01 / 0.01 | 0.01 / 0.01 | 0.0 | +0.0 | +0.0 | +0.0 |
| calc_rt_1 | 0.17 / 0.17 | 0.17 / 0.17 | 0.17 / 0.17 | 0.17 / 0.17 | 1.1 | +0.0 | -1.7 | -0.6 |
| calc_ray_1 | 0.90 / 0.90 | 0.89 / 0.90 | 0.89 / 0.90 | 0.88 / 0.91 | 0.6 | +0.2 | +0.0 | +1.1 |
| ray_tracing_1 | 12.92 / 12.93 | 11.19 / 11.21 | 12.95 / 12.95 | 11.21 / 11.22 | 0.1 | -13.4 | +0.1 | -13.2 |
| radiative_physics | 7.21 / 7.21 | 7.26 / 7.27 | 7.28 / 7.30 | 7.20 / 7.28 | 1.4 | +0.7 | +1.2 | +1.0 |
| ray_tracing_3 | 11.20 / 11.20 | 10.17 / 10.19 | 11.19 / 11.20 | 10.13 / 10.15 | 0.4 | -9.0 | -0.0 | -9.4 |
| sync | 0.08 / 0.08 | 0.08 / 0.08 | 0.09 / 0.09 | 0.08 / 0.08 | 1.3 | -1.2 | +6.2 | +0.0 |
| post_rt | 1.98 / 1.99 | 1.98 / 1.99 | 1.98 / 1.99 | 1.98 / 1.99 | 1.2 | +0.4 | +0.4 | +0.1 |
| RT total | 34.51 / 34.52 | 31.78 / 31.85 | 34.59 / 34.60 | 31.69 / 31.80 | 0.2 | -7.7 | +0.2 | -7.9 |
| io (step output) | 14.40 / 14.46 | 14.43 / 14.45 | 14.49 / 14.49 | 14.43 / 14.49 | 0.5 | -0.1 | +0.2 | +0.2 |
| step | 54.04 / 54.11 | 51.30 / 51.45 | 54.21 / 54.24 | 51.21 / 51.39 | 0.3 | -4.9 | +0.2 | -5.0 |

#### 256³, 192 threads: step to z = 8.0734, 14 RT substeps, 139.67 M live rays; 3 repeats

| phase | main min / med [s] | c3 min / med [s] | pool min / med [s] | tip min / med [s] | main spread [%] | c3 vs main [%] | pool vs main [%] | tip vs main [%] |
|---|---|---|---|---|---|---|---|---|
| prep | 0.01 / 0.01 | 0.01 / 0.01 | 0.01 / 0.01 | 0.01 / 0.01 | 0.0 | +14.3 | +14.3 | +0.0 |
| calc_rt_1 | 0.14 / 0.14 | 0.15 / 0.16 | 0.14 / 0.15 | 0.13 / 0.15 | 10.4 | +9.0 | +2.8 | +4.2 |
| calc_ray_1 | 0.56 / 0.57 | 0.56 / 0.56 | 0.53 / 0.54 | 0.53 / 0.54 | 1.4 | -1.6 | -6.1 | -5.8 |
| ray_tracing_1 | 8.81 / 8.84 | 7.25 / 7.26 | 8.85 / 8.86 | 7.22 / 7.25 | 0.5 | -17.8 | +0.2 | -18.0 |
| radiative_physics | 5.40 / 5.41 | 5.42 / 5.42 | 5.46 / 5.50 | 5.39 / 5.66 | 1.9 | +0.2 | +1.5 | +4.5 |
| ray_tracing_3 | 7.70 / 7.74 | 6.39 / 6.42 | 7.71 / 7.71 | 6.42 / 6.43 | 0.7 | -17.0 | -0.3 | -17.0 |
| sync | 0.11 / 0.12 | 0.14 / 0.17 | 0.13 / 0.15 | 0.14 / 0.16 | 8.2 | +42.6 | +21.3 | +33.6 |
| post_rt | 1.19 / 1.20 | 1.21 / 1.24 | 1.18 / 1.20 | 1.19 / 1.20 | 3.6 | +3.2 | -0.3 | +0.1 |
| RT total | 24.00 / 24.02 | 21.19 / 21.22 | 24.02 / 24.16 | 21.14 / 21.34 | 0.5 | -11.6 | +0.6 | -11.2 |
| io (step output) | 20.33 / 20.41 | 20.30 / 20.35 | 17.26 / 17.42 | 17.18 / 17.36 | 0.4 | -0.3 | -14.6 | -15.0 |
| step | 51.15 / 51.21 | 48.26 / 48.35 | 48.18 / 48.23 | 45.26 / 45.54 | 0.3 | -5.6 | -5.8 | -11.1 |

Here `pool` is `main` + the pool first touch alone (d9a7a795), and `tip` is
the branch as it stood then (d35977b5): pool first touch + prefetch. Per-run
min–max ranges, compared as in §3.1:

* **c3 reproduces timing 1.** Over both jobs, all at 96 and 192 threads with no overlap:
  - `ray_tracing_1`: −12.7 to −17.8 %; `ray_tracing_3`: −9.0 to −21.9 %.
  - RT total: −7.7 to −14.7 %; step: −4.9 to −8.6 %.
* **c3: what got slower.** Timing 2 shows three non-overlapping slowdowns, all at 192 threads and all in loops the change does not touch:
  - `sync` (the streaming copy `htoc(1:2) = htoc(3:4)` after each trace, plus `accumulate_rt_stats`):
    - 128³: 0.056–0.072 s against 0.037–0.041 s.
    - 256³: 0.141–0.176 s against 0.114–0.124 s.
    - In timing 1 the 192-thread ranges overlapped (−13 % and +16 %).
  - `calc_ray_1` at 128³: 0.495–0.522 s against 0.449–0.453 s (+0.06 s). In timing 1 it was +14.8 %, but inside `main`'s 12.8 % spread. At 256³ and at 96 threads it is unchanged.
  - `radiative_physics` at 128³: 0.961–0.978 s against 0.951–0.956 s (+1.7 %, 0.016 s). In timing 1 it was −0.4 %.
  - Together these cost at most 0.08 s per step (128³/192), against 1.0 s (128³) and 2.9 s (256³) saved in the two trace phases of the same runs. RT total and step are faster in every cell of both jobs.
  - Taken literally, "nothing gets slower" would drop c3 on these. **c3 is kept, and this is flagged as a judgment call for review.** The slowdowns are well under 1 % of the step, are in untouched loops, and appear in only one of the two jobs (except `sync`, which is under 0.1 s).
  - A likely reading, not provable without counters: at 192 threads these grid sweeps run at the speed of wherever the kernel's NUMA balancing has put the grid pages. A faster trace changes which pages are sampled during the substep.
* **pool, the pool first touch alone:**
  - RT phases: only `calc_ray_1` at 192 threads gains beyond the scatter.
    - 128³: −17.1 % (0.357–0.390 s against 0.449–0.453 s).
    - 256³: −6.1 % (0.533–0.540 s against 0.565–0.573 s).
    - Every other RT phase is within ±1.5 %, and RT total is −1.0 % and +0.6 %.
  - At 256³/192 it reproduces c1b's gain:
    - `io`: −14.6 % (17.26–17.45 s against 20.33–20.42 s).
    - step: −5.8 % (48.18–48.79 s against 51.15–51.28 s).
  - At 128³/192 it is slower, all with no overlap:
    - `io`: +8.8 % (2.54–2.71 s against 2.29–2.39 s).
    - step: +1.7 % (12.07–12.20 s against 11.91–12.02 s).
    - `radiative_physics`: +1.4 %; in timing 1, c1b's was +6.7 %.
  - At 96 threads it changes nothing beyond 0.2 % (a few non-overlapping +0.1–0.3 % cells).
  - **Dropped** under the rule (commit 94149825). Its one large gain is in the serial output phase, not the RT, and at 128³ the same phase and the step get slower.
* **tip (pool + prefetch)** is the sum of the two:
  - 256³/192: step −11.1 % (45.26–45.59 s; c3 alone 48.26–48.70 s).
  - 128³/192: `io` +5.4 % against `main` and +7 % against c3 alone.

Counters at 192 threads (timing 2, median of the 3 timed repeats):

| case | binary | numa_hint_faults | local share | numa_pages_migrated | N1 share after the read → during the step |
|---|---|---|---|---|---|
| 128³ | main | 122 k | 0.934 | 171 k | 0.00 → 0.00 (sampler: 2 samples) |
| 128³ | c3 | 88 k | 0.917 | 174 k | |
| 128³ | pool | 180 k | 0.966 | 272 k | 0.36 → 0.36 |
| 128³ | tip | 130 k | 0.946 | 171 k | 0.36 → 0.36 |
| 256³ | main | 250 k | 0.914 | 2696 k | 0.34 → 0.34 |
| 256³ | c3 | 182 k | 0.903 | 2544 k | 0.33 → 0.35 |
| 256³ | pool | 278 k | 0.945 | 1893 k | 0.33 → 0.34 |
| 256³ | tip | 262 k | 0.970 | 1883 k | 0.27 → 0.34 |

The pool first touch cuts the 256³ migrations by 30 % (2.70 M → 1.89 M
pages), as in timing 1. At 128³ it raises them (171 k → 272 k). A static
spread over the slots does not match the threads that walk the chains:
which cells' rays sit in which slots has nothing to do with the planes a
thread traces, so the kernel moves the pages again. At 96 threads all four
binaries keep 99.4–100 % of the hint faults local and migrate at most
1.1 k pages.

(With 10 s sampling the 128³ probe saw only 2–3 samples, all at about the
read, so its NUMA columns say little. At 256³, timing 2's first sample after
the read already shows 0.27–0.34 for every binary, where timing 1 saw 0.01
for `main`. With 10 s sampling the "after the read" column depends on where
the sample falls, so timing 1's column is the better of the two.)

### 3.3 The changes in the code

* **First touch of the pool (dropped):** `include/radray/first_touch.hpp`, `par::first_touch_overwrite`.
  - It is called in `read_checkpoint` (`src/checkpoint.cpp`) before the serial read fills `R.ray[1..hwm]`.
  - It releases the slots' whole pages (`madvise(MADV_DONTNEED)`) and writes them again from an `omp parallel for schedule(static)` over the slots, so the pages land on both nodes. Then the read overwrites them.
  - It is skipped for one thread and for small pools (`par::worth`).
  - Only after a restart does the pool start on one node: in a run from ICs its pages are first touched by the ray threads as rays are created.
  - Dropped (§3.2): it is in the branch history as fc011117 (with c1a) and in d35977b5, and was removed in 94149825.
* **The dropped grid first touch:** `par::first_touch_zero` after the `assign` of every array in `RTGrid::allocate`, `GasGrid::allocate`, `HydroState::allocate`, `init_unsplit_state` and the checkpoint read of `gas.e`. Its values are unchanged (zeros). It is commit bcc72f0b on the branch, reverted by d35977b5.
* **Prefetch:** `src/ray_tracing.cpp`, in both `ray_tracing_1` and `ray_tracing_3`:
  - `prefetch_ray(R, next)` is issued as soon as a ray's `next` link is read, so the following ray of the cell's chain is in flight while the current one is cast.
  - `prefetch_next_head` fetches the head ray of the next cell in the domain's i-row (`htoc_ray(1, c + 1)`) before the current cell is walked.
  - Each prefetch covers both cache lines of the 88-byte `Ray` (`__builtin_prefetch(p, 1, 3)` on its first and last byte).
  - The destination cell's data (`ray_cast_3`, `ray_insert_tail`) is not prefetched: its address is known only once `cast_3` has computed the new position, too late to help.
  - A prefetch never changes a value. The order of the walk, the free lists and every arithmetic operation are untouched.
* **Huge pages:** none in the code (§2.2).

### 3.4 Bitwise checks

All of these hold, with 15 output files per run at 128³ (the data-1 output
at z = 7: DM, gas, RT grid, P(k); the six step fields and `stats.txt`; the
hydro and ray logs) and 9 at 256³ (six step fields, `stats.txt`, two logs).
`timing.txt` is excluded throughout.

* **1 thread:** c1a, c1b, c3, all, pool and tip against `main`.
  - `diff -r` finds no differing file.
  - `tools/compare/compare.py REF NEW --rtol 0 --atol-frac 0` passes with worst max_rel 0 (jobs 44196599, 44291589).
* **96 and 192 threads, timing 1:**
  - All 78 runs (5 binaries × 2 thread counts × 4 repeats per case, the probe included) are identical to the first `main` run (`identical.txt`).
  - Repeat 1 of every binary and thread count passes `compare.py --rtol 0 --atol-frac 0` against the 1-thread `main` (job 44291580).
* **96 and 192 threads, timing 2:** All 62 runs (4 binaries × 2 thread counts × 4 repeats per case, less the reference) are identical to the job's first `main` run (`identical.txt`). Repeat 1 of every binary and thread count passes `compare.py --rtol 0 --atol-frac 0` against the 1-thread `main` with no differing file (job 44332088).
* **Fast suite** (`ctest -LE "long|nightly|platform_ref"`, as `build_hyak.sh`): 195/195 passed for 05dc91b8 (all), 291a2708 (c3), fc011117 (c1b) and d35977b5 (pool + prefetch, job 44291576). The final code before the merge, 94149825, has 291a2708's source tree; the merged branch 99df5821 passed again (§3.5). Every run included the live Fortran comparisons (`fortran_semantics`, `hydro_vs_fortran_live`, the seven `full_vs_fortran_live_smoke_*`).

### 3.5 After merging `main`

`main` moved during the study. Its merges included `RADRAY_RAY_LINK64`
(PR #51), which makes the ray slot 96 B with 64-bit links. The branch was
merged with `main` 34c93dd1 and checked again in job 44332251:
- `main` and the merged branch were built with the default 32-bit links
  and with `-DRADRAY_RAY_LINK64=ON`.
- The fast suite ran on the merged branch.
- The 128³ restart step ran at 1 and 32 threads, and the 256³ step at 32
  threads. Each pair was compared with `diff -r` and
  `compare.py --rtol 0 --atol-frac 0`.

Results, all with 0 differing files and `compare.py` worst max_rel 0:
- **Fast suite** of the merged branch 99df5821: 195/195, with the live Fortran comparisons.
- **1 thread, 128³:**
  - merged `main` against the merged branch, with 32-bit links and with 64-bit links;
  - merged `main` with 32-bit against 64-bit links;
  - `main` c790d0fa against merged `main`. So `main`'s new merges do not change this step, and the outputs of §3.4 stand for the merged code.
- **32 threads:** at 128³, all four binaries against the 1-thread merged `main`. At 256³, the three others against merged `main`, and merged `main` against the 1-thread c790d0fa `main`.

The 32-thread runs were single runs on a shared node, so their timers are only indicative. At 128³ the prefetch made `ray_tracing_1` and `ray_tracing_3` 14 % and 11 % faster with 32-bit links, and 14 % and 10 % with the 96-byte slots of 64-bit links. At 256³ the figures were 15 % and 12 % (32-bit), and 15 % and 12 % (64-bit).

The timings above are of the branch before the merge, against `main`
c790d0fa. With the default 32-bit links the merge leaves the walks the
prefetch sits in unchanged (`main`'s change retypes the links and the free
lists), so they carry over. A build with 64-bit links was checked for its
bytes but not timed.

## 4. The AMReX backend: SumBoundary (job 44194252, node n3482)

The `main` build of the AMReX backend (`tools/hyak/build_amrex.sh`) ran with
`tools/hyak/amrex_scaling.slurm`: 24 ranks × 8 threads on one exclusive
node, the same restart step and `fields_every = 1`. The timers come from the
"AMReX RT timers" line:

| case | `amrex_max_grid_size` | boxes | step [s] | RT [s] | SumBoundary [s] | share of the RT | FillBoundary [s] | migrate [s] | sort [s] |
|---|---|---|---|---|---|---|---|---|---|
| 128³ | 32 | 64 | 9.46 | 7.64 | 0.97 | **12.7 %** | 0.18 | 0.91 | 0.55 |
| 128³ | 64 | 8 | 19.52 | 17.78 | 2.43 | 13.6 % | 0.47 | 3.09 | 1.08 |
| 256³ | 32 | 512 | 54.69 | 41.18 | 7.32 | **17.8 %** | 1.05 | 4.02 | 2.35 |
| 256³ | 64 | 64 | 61.93 | 48.63 | 5.43 | 11.2 % | 0.40 | 5.71 | 3.69 |

* **Box size does not change the result:**
  - Box sizes 32 and 64 give identical output files at both sizes: the step fields, `stats.txt`, the data-1 output, and the hydro and ray logs, all compared with `diff -r`.
  - `compare.py --rtol 0 --atol-frac 0` passes on both pairs (job 44289617).
  - This confirms the documented box-size independence.
  - (Against the OpenMP backend the AMReX one agrees to round-off, not bitwise. docs/stage_d.md says so, and it was not tested here.)
* **SumBoundary is the largest exchange:**
  - It is the deposit exchange of the ray tracing.
  - At box size 32 it takes 12.7 % of the RT at 128³ and **17.8 % at 256³**. That is more than the 7 % of docs/stage_d.md §4.4 for 256³ on one node, a different state and build.
  - With FillBoundary it is 15–20 % of the RT.
* **Box size 64 trades exchange for imbalance:**
  - At 256³ it has 8× fewer boxes and 26 % less SumBoundary, but a slower RT overall (+18 %): 64 boxes on 24 ranks balance worse, and migrate and sort grow.
  - At 128³ box size 64 leaves 16 of 24 ranks without a box, so that row measures idle ranks.
* **Comparison with OpenMP:** on the same node the OpenMP backend's RT is 24.5 s at 256³ on 192 threads (21.7 s with the prefetch), against 41.2 s for AMReX.

## 5. What the measurements say about the next steps

These are not implemented here; they are what the numbers suggest.

* **Ray-tracing phases.** `ray_tracing_1` and `ray_tracing_3` are two thirds of the RT. A prefetch of only the next ray made them 10–22 % faster, so they wait on the latency of the chain walk through the pool, not on bandwidth.
  - Next measures: prefetch two rays ahead, or put each cell's chain contiguously in the pool. The AMReX backend sorts its rays per box; the OpenMP backend could compact the pool into chain order every few substeps. Under `deterministic_parallel` results do not depend on slots, but that has to be checked byte for byte like everything here.
  - The restart test may understate the gain. Right after a checkpoint read the pool is in the order it was written; over a long run the free lists scatter the chains further, which would make both the prefetch and a chain-order compaction worth more.
* **`radiative_physics`** is 23 % of the RT at 256³ on 192 threads, and goes only 1.3× faster from 96 to 192 threads at either size.
  - Its unit of work is a k-plane. Batches of `min(N, 4·nt)` planes use `schedule(dynamic, 1)`, and the `rt_stat` addends are replayed in plane order (`RPSink`).
  - At 128³ on 192 threads there are 128 planes for 192 threads: 64 threads idle. At 256³ there are 256 planes for 192 threads: at best 67 % busy.
  - Work units of (k, j) rows, each with its own sink and replayed in (k, j) order, give the same summation order as the serial loop, so they are bit-identical by construction. They would remove this limit.
  - This is the first thing to do before any layout change of the grid fields.
* **Packing the grid fields** (one record per cell instead of separate arrays):
  - The grid-only phases (`prep`, `calc_rt_1`, `sync`, `post_rt`) are 6 % of the RT at 256³ on 192 threads and 3 % at 128³; `calc_ray_1` adds 2–6 %. Grid placement (c1a) gained nothing measurable, and only lost in `radiative_physics`.
  - So the grid sweeps are not limited by memory placement at these sizes, and packing can save at most a few percent of the RT outside `radiative_physics`.
  - In `radiative_physics` it could matter only once the granularity limit is gone. Measure again after that.
* **Fusing the grid passes:** the same bound applies. `prep + calc_rt_1 + calc_ray_1 + sync + post_rt` total 2.1 s of 24.5 s (9 %) at 256³ on 192 threads, and 0.7 s of 7.5 s at 128³. Fusing can only save part of that. Low priority.
* **Changing the deposit exchange:**
  - On the AMReX backend `SumBoundary` is the largest exchange: 13–18 % of the RT on one node at box size 32, and 25 % at 512³ (stage_d §4.4).
  - Coarser boxes cut it but cost more in imbalance (§4).
  - This is where an exchange change would pay, e.g. fewer, larger messages or overlapping the exchange with the next sweep, on the AMReX backend. The OpenMP backend has no exchange.
* **NUMA after a restart.** In `main` the kernel's balancing moves 10 GB of the restarted pool per 256³ step on 192 threads. Spreading the pool's pages at the read (c1b, pool) cut that by 30 % and saved 3 s of the step's output at 256³. But it made the 128³ step slower, because a static spread over slots does not match which threads walk which chains (§3.2). A placement that follows the work needs the pool in chain order first (the first point above). Then a read that places each cell's chain on the node of the thread that traces its plane gives the same bytes with local pages.

## 6. Recommendation

1. **Merge the prefetch** (`src/ray_tracing.cpp`, +20 lines, no flag).
   - It saves 8–15 % of the RT and 5–9 % of the step at 96 and 192 threads, and 13–14 % of the RT on one thread.
   - It is byte-identical everywhere it was tested.
   - The open point for review is §3.2's: three small untouched phases are 0.016–0.06 s slower in some 192-thread cells.
2. **Next: the granularity of `radiative_physics`.**
   - Use (k, j) rows as the unit of work, replayed in (k, j) order. This is bit-identical by construction.
   - It is the clearest scaling limit left at 192 threads: 1.3× from 96 to 192 threads, 23 % of the RT at 256³. It needs no layout change.
3. **Then the ray pool layout:**
   - Put each cell's chain contiguously (chain-order compaction every few substeps, or at the checkpoint write and read).
   - Then retry prefetching further ahead, and a pool placement that follows the domains (§5).
   - Measure it in a state from a long run, not only right after a restart.
   - Use `tools/hyak/cache_locality.slurm`, which takes any list of binaries and checks the bytes of every run.
4. **Outside the RT, the step's serial output is the biggest single cost left.**
   - At 256³ it takes 14.5 s on 96 threads and 20.4 s on 192, against an RT of 24 s on 192 threads. On one thread it is 17 s.
   - Parallel or asynchronous field writes would gain more per step than any locality change measured here, with the same bytes.
   - The 3 s the pool first touch saved at 256³/192 came out of this phase.
   - It is a task of its own; it was not started here.
5. **Leave alone for now:**
   - Packing the grid fields and fusing the grid passes: at most 9 % of the RT, with no sign that it is placement-bound.
   - On the AMReX backend the deposit exchange (`SumBoundary`, 13–18 % of the RT at box size 32) is the target, not the RT kernels.
6. **Counters.** `perf_event_paranoid = 2` allows user-space counting, so a `perf` built in the group's conda environment (not tried here) would give the cache and TLB miss counts this study could not record.
