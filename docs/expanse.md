# Running on SDSC Expanse (ACCESS)

**State (2026-12-11): written on klone from the Expanse user guide; nothing
here has been run on Expanse yet.** The first login should go through §3 in
order and correct this page.

The zoom programme's larger rungs (Z2, Z3; `docs/zoom_turbulence.md`) go to
the ACCESS award (1.5 M core-hours; user decision 2026-12-10: Expanse).
`tools/expanse` mirrors the three `tools/hyak` scripts a run needs.

## 1. The machine against klone

| | klone cpu-g2 | Expanse `compute` |
|---|---|---|
| node | 192 cores, ~1.5 TB | 128 cores (2 × EPYC 7742), 256 GB (`--mem` ≤ 249208M) |
| memory per core | ~8 GB | 1.9 GB |
| job limit | the group's 992 cores | 32 nodes (4096 cores), 48 h |
| longer | 4-day legs | `preempt`: 7 days, 0.8 of the charge, preemptible; one-week limits on request |
| large memory | every node | `large-shared`: 4 nodes of 2 TB, one node per job, charged by memory (a whole node for an hour is 1024 SU, 8× a standard node) |
| charge | none | 1 SU per core-hour; `compute` charges the whole node (128 SU per hour) |

Other rules from the guide: every job names an account (`-A`) and its
memory; jobs that touch Lustre need `--constraint=lustre`; a job is requeued
at most 5 times; at most 2 million files per user on Lustre scratch, and
scratch files are purged 90 days after creation; project space
(`/expanse/lustre/projects/<project>/$USER`) lasts until 90 days after the
allocation ends and is not backed up. `expanse-client user -r expanse` shows
the balance.

## 2. What the port has to solve: memory per core

The refined 512³ runs on klone use about 5 GB per core in the 24 ranks × 8
threads layout, and rank 0 holds more than the others (the host mirror, the
checkpoint read; `docs/stage_e_state.md` §4). Expanse has 1.9 GB per core.
Three ways through, in the order to try them:

1. **More nodes for the same problem.** 16 ranks × 8 threads per node gives
   15.5 GB per rank; a run that fits two klone nodes at 700 GB needs about
   four Expanse nodes if the memory spreads evenly. Rank 0 is the risk.
2. **Finish the rank-memory work (thread E)** so rank 0 no longer holds
   box-sized host arrays. This is needed before Z2 in any case.
3. **`large-shared`** for a run that fits one node: 2 TB and 128 cores, at
   8× the charge of a standard node for a full-memory request, and only 4
   such nodes exist.

## 3. First login: the order of work

1. `module spider gcc openmpi` and put the versions into `EXPANSE_MODULES`
   if the defaults are not gcc ≥ 9 with a matching OpenMPI
   (`tools/expanse/env.sh`). `srun --mpi=list` to see whether the launcher
   is `pmi2` (the guide's example) or `pmix`.
2. Clone the repository into project space, then
   `sbatch -A <project> --export=ALL tools/expanse/setup_sw.sh`: FFTW
   (SSE2-only, as on klone, so that the stored references reproduce),
   Miniforge with CMake and numpy, AMReX 26.10, the build and the `amrex`
   test labels. If compute nodes cannot download, fetch the three marked
   files on a login node first.
3. The stored-reference fast suite (`ctest -LE "long|nightly"`) in a
   `shared` job: the references were made with gfortran/gcc 13 on other hardware;
   byte-identity with gcc 10 on Zen 2 is expected (no fast-math, no
   contraction, SSE2 FFTW) but has to be seen once.
4. A scaling test before any production run: the 256³ AMReX problem of
   `tools/hyak/amrex_scaling.slurm` on 1, 2 and 4 nodes, with and without
   `RADRAY_UCX_EAGER=1` (on klone the eager threshold removed a 10× slowdown
   of FillBoundary across nodes; it is off by default here until measured).
5. The memory of rank 0 at 512³ on 4 nodes (peak RSS per rank is printed at
   the end of a run), which decides between the three options of §2.

## 4. Submitting a run

```
export RADRAY_PROJECT=<allocation>
sbatch -A $RADRAY_PROJECT --nodes=4 \
       --export=ALL,PROB=/expanse/lustre/projects/$RADRAY_PROJECT/$USER/runs/<run> \
       tools/expanse/reion_production.slurm
```

The script restarts from `$RUN/restart` as on klone; chain 48 h legs with
`--dependency=afterany:<job>`. Initial conditions and checkpoints go to
project space, not to scratch (the 90-day purge); move finished outputs off
with Globus (`/expanse/lustre/projects` appears as `/projects/...`).
