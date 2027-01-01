# Moment RT: M1 and OTVET as alternatives to the ray tracing

*Written 2026-10-10 (branch `claude/elegant-bell-rqd3l1`, merged into `main`
the same day). New methods, not
in the original code. The default, `rt_method = rays`, is unchanged and stays
bit-identical to the Fortran: the full fast suite (93 tests, including the
live gfortran comparisons) passes unchanged.*

## 1. Usage

```
rt_driver  <problem> <out> --set rt_method=m1        # or otvet
radhydro   <problem> <out> --set rt_method=otvet
```

| Parameter | Values | Meaning |
|---|---|---|
| `rt_method` | `rays` (default), `m1`, `otvet` | radiative transfer method |
| `moment_nsub` | integer ≥ 3, default 4 | transport subcycles per RT substep (Courant number 1/`moment_nsub`) |
| `otvet_tensor` | `auto` (default), `direct`, `fft` | how the OTVET tensor is summed over the sources |
| `moment_order` | `1` (default), `2` | transport scheme: 1 = first-order GLF; 2 = MC-limited linear reconstruction, GLF flux of the face states, two-stage step; needs `moment_nsub ≥ 6`, uniform grid only (§9) |
| `moment_inject` | `1` (default since 2026-11-10), `0` | when a substep's source and recombination photons enter the moments: 1 after the transport, so they are absorbed in their own cell first; 0 before it (the first implementation, which leaves dense source cells neutral) (§5a) |

All other parameters keep their meaning. `c_reduced` sets the light speed of
the moment solver too. `legacy_physics` selects the atomic physics, as with
the rays. `legacy_rt` and `deterministic_parallel` only concern the ray
bookkeeping and have no effect on the moment methods, which always behave as
the fixed path: the direction field is reset, and τ is updated in every cell.
They need not be set. The ray-only options (`ray_dump_*`, `ray_quant_*`, the
ray pool) do nothing with the moment methods.

## 2. What it does

`src/rt_moments.cpp` (`include/radray/rt_moments.hpp`) replaces the ray
casting of each RT substep (`ray_tracing_1` and `ray_tracing_3`). It solves
the two-moment equations for the photon number density N and the flux F of
each of the 5 frequency groups, on the RT grid, at the reduced speed of light
ĉ:

```
dN/dt + ĉ div F        = S − absorption
dF/dt + ĉ² div (D N)   =   − absorption
```

**Closures.** The two methods differ only in the Eddington tensor D:

- **M1** (Levermore 1984): D is local. With f = |F|/(ĉN),
  χ = (3 + 4f²)/(5 + 2√(4 − 3f²)) and D = (1−χ)/2 I + (3χ−1)/2 u uᵀ, where
  u = F/|F|. This is the closure of RAMSES-RT (Rosdahl et al. 2013) and
  ATON (Aubert & Teyssier 2008).
- **OTVET** (Gnedin & Abel 2001): D = h, the optically thin variable
  Eddington tensor. It is h = P / tr P, with P(x) = Σₛ Lₛ d dᵀ / |d|⁴ summed
  over the source cells; d is the minimum-image separation in cells, and Lₛ
  is the cell's Luv. The source cell itself gets an isotropic Lₛ·4/3, the
  self-weight of a radius of half a cell. Off-diagonal terms with a
  component at exactly N/2 vanish, since the two periodic images average
  out. h is recomputed every hydro step, when the sources change.
  - `direct` sums in double precision.
  - `fft` is a periodic convolution with single-precision FFTW
    (`src/rt_moments_fft.cpp`). It agrees with `direct` to 3·10⁻⁷ in h
    (`test_moments`).
  - `auto` uses `direct` while N_src·N_cell ≤ 2.7·10⁸, and `fft` otherwise.

**Transport.** The scheme is the first-order Global Lax–Friedrichs (Rusanov)
flux with wave speed ĉ, unsplit, on the periodic box, as in RAMSES-RT. One RT
substep is one cell of light travel (calc_timestep), so `moment_nsub`
subcycles give a Courant number of C = 1/`moment_nsub`.

- Each cell's state splits into right- and left-going parts (N ± F_d)/2 ≥ 0,
  so the update is a positive combination for C ≤ 1/3. After every subcycle,
  N ≥ 0 and |F| ≤ N are enforced; this is the realizability of M1.
- **C = 1/3 exactly gives the centre cell zero weight.** Odd and even cells
  then decouple: a source cell is emptied every third subcycle, and
  `photo_source` skips it. The default is therefore 4 (C = 0.25, 0.75 of the
  limit, like RAMSES-RT's 0.8).
- The photon-weighted group energy E = ν N moves with the photons (flux
  E F_d / N), so each group's mean frequency is carried. That mean is what
  the rays carry per ray, and what `photo_cell` reads.

**Coupling to the physics: unchanged.**

- Sources inject fResc·pop2_init·Luv·dtsec_rt photons per substep into their
  cell, isotropically (F = 0). That is the number `ray_source` emits.
- After transport, N is deposited in `rt_grid%ngam`, E in `rt_grid%nu` and
  Σ_g F in `rt_grid%dx`.
- `radiative_physics` (`photo_cell`) is then called unchanged. N, in units
  of ⟨n_H⟩, is the photon density in the cell during the substep: exactly
  what the rays deposit, with Γ = ĉ n_γ σ, the photon limiter and the
  rho_source consumption.
- After `photo_cell`, N, F and E are scaled by the surviving photon fraction
  `rt_grid%fgam`. This is the absorption term above, with the same κ for
  both moments. As with the rays, photons below `ngam_min` in a cell are
  dropped (absorbed).

**Redshift.** In `post_rt`, each cell's 5-group spectrum gets exactly the
rays' `redshift_ray`. The code is factored out of `ray_redshifting` as
`redshift_spectrum`, with unchanged arithmetic: every stored ray reference
still passes. F is moved between groups with the photons, using the same
keep and move-down fractions.

**Photon budget.** `ray.log` gets one line per hydro step:
`Moments : in flight … injected … absorbed … lost …`, in photons per H atom
of the box. Photons are conserved to float precision: injected − absorbed −
lost = in flight to 6 digits in every run. "Lost" is the redshift out of the
lowest group plus groups below `ngam_min`. `stats.txt`
`ngam_rays_total` holds the moment photons in flight.

**Determinism and restarts.**
- Every loop writes only its own cells (the transport is a Jacobi stencil),
  and every sum is taken in a fixed order. The results are byte-identical
  for any thread count (`thread_rt_m1_*`, `thread_rt_otvet_*`, 1/2/4
  threads).
- Checkpoint version 3 holds N, F, E and the budget, and restarts are
  bit-identical (`restart_smoke_m1`, `restart_smoke_otvet`).
- Versions 1–2 still read as ray runs. A checkpoint can't be restarted with
  a different `rt_method`.

**Memory.** 20 floats per cell for the state (5 groups × N, F, E), plus 14
of scratch, plus 6 for the OTVET tensor: about 140–160 B per cell, against
88 B per ray for the rays, of which there are up to 64 per cell.

## 3. Tests

Run with `ctest -L moments`, about 40 s.

| Test | What |
|---|---|
| `moments` (`tests/test_moments.cpp`) | photon and energy conservation of the transport, realizability, light-cone spread of a pulse, an M1 plane beam moving exactly 1 cell per substep with no sideways spread, the OTVET tensor (single source: rank 1, trace 1, the N/2 images; random sources: direct vs FFT), thread independence of the transport, redshift (photons, F following, frequency range) |
| `ifront_rsla_m1`, `ifront_rsla_otvet` | the I-front against the finite-c solution (as `ifront_rsla`), checked from R = 5 cells (`--rmin 5`) |
| `thread_rt_m1_lognormal_16src`, `thread_rt_otvet_lognormal_16src` | byte-identical outputs for 1, 2 and 4 threads |
| `restart_smoke_m1`, `restart_smoke_otvet` | bit-identical restart of the full loop |
| `restart_smoke_m1_order2`, `restart_smoke_otvet_order2` | the same with `moment_order = 2` (§9; its unit tests are in `moments`) |

## 4. Comparison with the rays

Produced by `tools/analysis/rt_methods.py build/rt_driver WORKDIR --threads 4`,
which writes `docs/figures/rt_methods_ifront.png`, `rt_methods_maps.png` and
`rt_methods.txt`. All runs use N = 32, c_reduced = 0.1 and
legacy_rt = legacy_physics = 0 (with B17 `photon_conserve` and P11
`photon_consume_dense`). The moment methods use the default
`moment_inject = 1` (§5a).

*Rerun 2026-11-10 with three changes:*
1. **The rays rotate their HEALPix frame** for every source and RT substep,
   `ray_rotate = 3`, as every production run since 2026-10-10 does (the
   B16 fix, `docs/port_notes.md`). The rays with the original fixed frame
   (`ray_rotate = 0`) are kept as a fourth column, "rays, fixed frame"
   (`rays0` in `rt_methods.txt`).
2. **The moments inject after the transport,** `moment_inject = 1`, the
   default since 2026-11-10. The numbers with the old order, 0, are quoted
   below as "inject 0".
3. **B17 and P11.** Since the first version of this section (2026-10-10),
   `legacy_physics = 0` has gained B17 and P11, which changes every
   method's numbers.
   - With `photon_conserve = 0 photon_consume_dense = 0` (and
     `moment_inject = 0`) the script's runs reproduce the old table exactly
     (the box at step 60: M1 0.5692, the fixed-frame rays 0.5252).
   - Together B17 and P11 lower the box's x_HII at step 60 from 0.525 to
     0.468 for the rays and from 0.569 to 0.545 for M1 with inject 0. For
     that M1 run alone: B17 gives 0.553, P11 0.560.

![I-front](figures/rt_methods_ifront.png)

**I-front in a uniform medium** (one source of Luv = 8e28, z = 10):

| Method | Error at ĉt = 2 cells | at 6 cells | at 10 cells | at 30 cells |
|---|---|---|---|---|
| rays | +1.9% | +3.8% | +1.7% | +0.2% |
| rays, fixed frame | −1.2% | +3.1% | +1.4% | +0.1% |
| M1 | +36% | +6.5% | +3.0% | +0.3% |
| OTVET | +36% | +4.6% | +1.6% | −0.6% |
| M1, inject 0 | +61% | +15% | +7.4% | +1.7% |
| OTVET, inject 0 | +61% | +14% | +6.0% | +0.8% |

The rotation hardly changes the rays' mean radius, but it halves the
spread of the front over directions: the radius of the partly ionised cells
at ĉt = 30 is 7.99 ± 0.17 cells with the rotation and 8.03 ± 0.32 without
(M1 7.95 ± 0.21, OTVET 7.84 ± 0.29).

**Why the moment fronts run ahead early.** The radius is taken from the
ionised volume. While the recombinations are negligible, that volume
counts the photons absorbed, which are the photons emitted minus those still
in flight. Fewer photons in flight than with the rays means a larger volume
(`rt_methods.txt`, "I-front ahead of the finite-c solution"):

| ĉt [cells] | photons in flight, M1 / OTVET (rays = 1) | inject 0 | ionised volume beyond r = ĉt + 0.87, M1 / OTVET | inject 0 |
|---|---|---|---|---|
| 2 | 0.65 / 0.67 | 0.42 / 0.43 | 11% / 13% | 17% / 19% |
| 4 | 0.88 / 0.89 | 0.66 / 0.69 | 0.5% / 0.6% | 1.8% / 2.2% |
| 6 | 0.87 / 0.91 | 0.66 / 0.70 | 0.0% / 0.0% | 0.0% / 0.1% |
| 10 | 0.90 / 0.96 | 0.74 / 0.79 | 0 | 0 |
| 30 | 0.95 / 1.03 | 0.83 / 0.91 | 0 | 0 |

Two things put the moment photons into neutral gas early.
- **The injection order** (§5a). With inject 0 the source's photons are
  transported 4 subcycles before anything absorbs them. The source cell
  itself barely absorbs, and the photons start spread over the
  neighbouring cells. Injecting after the transport removes about half of
  the early lead.
- **The first-order scheme's numerical diffusion** (upwind at C = 1/4:
  σ ≈ 2 cells after 6 substeps), which remains with inject 1:
  - In the first substeps photons move faster than light. The
    `moment_nsub` = 4 subcycles of a substep reach 4 cells while light
    travels 1, and at ĉt = 2 a tenth of the ionised volume lies outside
    the light cone.
  - Later nothing is ionised outside the light cone, but the front is
    thicker: about 1.5× as many cells with 0.3 < x_HII < 0.7 at ĉt = 30.

The excess volume becomes a smaller fraction of the volume as R grows, and
the moment fronts converge to the finite-c solution and to the rays. The
photon budget is exact (§2), so the ionised volume is right once the front
is resolved.

![maps](figures/rt_methods_maps.png)

Maps of x_HII in the plane through the sources, after 15 steps:

- **Shadow.** A 3× brighter source, and a clump of radius 2 cells at 50× the
  mean density, 4 cells away. This is a point-source test of our own, not
  Iliev et al. 2006 Test 3 (§5).
  - Every method casts a shadow. The mean x_HII on the axis behind the
    clump is 0.000 for the rays (with or without the rotation), 0.044 for
    M1 and 0.004 for OTVET (inject 0: 0.054 and 0.005).
  - At the same distance beside the clump it is 0.40 (rays), 0.50 (fixed
    frame), 0.34 (M1) and 0.25 (OTVET). These cells are at the edge of the
    front, 9–12 cells from the source, so the number mostly measures how
    the front's edge falls on them.
  - OTVET's radial tensor keeps the shadow sharpest. M1 fills it in a little:
    its flux direction relaxes towards isotropy behind the obstacle.
  - **Holes.** With the fixed frame the rays leave neutral holes inside the
    front, in the gaps between the 192 HEALPix directions (B16): 33 of the
    2385 cells at r < R − 2 outside the clump's shadow are neutral
    (x_HII < 0.5). With `ray_rotate = 3` there are none, as for M1 and
    OTVET.
- **Two sources** 12 cells apart. The width of the ionised region through
  the midpoint is 7 cells for the rays, M1 and OTVET (5 with the fixed
  frame), and through a source 13 cells for all three (OTVET 15 with
  inject 0). The classic M1 failure, where crossing beams merge, needs
  beams that cross; two isotropic point sources do not provoke it at this
  resolution.
- **16 sources in a lognormal field** (`tests/problems/lognormal_16src`,
  60 steps):

| step | x_HII (volume): rays / M1 / OTVET | x_HII (mass) | partly ionised cells | cells off by > 0.1 vs rays: fixed frame / M1 / OTVET |
|---|---|---|---|---|
| 10 | 0.014 / 0.029 / 0.029 | 0.068 / 0.072 / 0.071 | 2% / 5% / 5% | 0.7% / 4.0% / 4.0% |
| 20 | 0.078 / 0.098 / 0.095 | 0.131 / 0.141 / 0.140 | 5% / 10% / 10% | 2.6% / 7.1% / 7.0% |
| 40 | 0.266 / 0.290 / 0.281 | 0.259 / 0.274 / 0.270 | 11% / 19% / 19% | 5.1% / 14% / 14% |
| 60 | 0.468 / 0.496 / 0.482 | 0.391 / 0.410 / 0.404 | 15% / 24% / 23% | 6.2% / 19% / 18% |

  The frame rotation leaves the global fractions unchanged (the fixed frame
  gives x_HII = 0.468 at step 60 as well), but moves 6% of the cells by more
  than 0.1. That is the rays' own sampling noise, the floor against which
  the moment methods' 18–19% should be read.

  The moment methods start ahead, while the fronts are a few cells across,
  as in the I-front test. At step 60 they are 6% (M1) and 3% (OTVET) above
  the rays in x_HII.
  - With inject 0 they were 16% and 11% above, with 23% and 20% of the
    cells off by more than 0.1.
  - With inject 0 and B17 and P11 off they were 8% and 5% above.
  - The moment fronts are thicker: 1.6× as many partly ionised cells.
  - The median temperature at step 60 is 13 900 K for the rays, 15 100 K
    for M1 and 14 600 K for OTVET. With x_HII ≈ 0.5 the median sits at the
    edge of the ionised gas and follows the ionised fraction.
  - OTVET is the closer of the two to the rays everywhere.

**Cost** (the box, 60 steps of one RT substep each, whole run including
output; 4-core container; measured 2026-10-10, before B17 and P11 and with
the fixed frame; the frame rotation costs nothing measurable,
`rt_methods.txt`):

| | 1 thread | 4 threads |
|---|---|---|
| rays (`deterministic_parallel = 1`) | 25.5 s | 11.0 s |
| M1 | 3.9 s | 2.1 s |
| OTVET | 4.6 s | 2.1 s |

The moment transport costs about 0.7 µs per cell per substep with one
thread (5 groups × 4 subcycles). It does not depend on the number of
sources or rays. Most of the rays' time here is `post_rt` (redshifting every
ray, every hydro step) and the ray casting. In a production run with many
substeps per hydro step and up to 64 rays per cell the ratio will differ:
measure it on the cluster. Cells whose stencil holds no photons are skipped.

## 5a. Injection order: neutral source cells (`moment_inject`)

*Found 2026-10-12 while asking why M1 has so many neutral absorbers after
overlap (`docs/rt_methods_512.md` §6b).* Each RT substep injects the source
photons (and, with `recomb_rad = 1`, the recombination photons) into the
moments, transports them `moment_nsub` times, and only then lets
`photo_cell` absorb. The first GLF subcycle already moves 3C = 3/4 of a
cell's isotropic photons to its 6 neighbours, so a source's own cell sees
only a small part of its photons before they leave. A dense source cell
whose recombinations exceed that part stays neutral, however bright the
source; the rays absorb a source's photons starting in its own cell. The
recombination photons leak out of dense cells the same way, which is the
moment-method form of the rays' block-emission artifact (`docs/rt_methods_512.md`
§6c).

At 512³ (z = 5.44) M1 leaves 21 % of the cells at 100–500 ρ̄ neutral
(rays 1.2 %, OTVET 2.3 %); their Γ is 500× below their surroundings, while
the rays and OTVET ionise the same cells with Γ about 2× *above* them. At
128³ (`$RUNS/m1_clumps/m1`, with `Luv` written) 71 % of M1's HI at
z = 5.39 sits in 25 source cells, the brightest ones (median L ten times
that of all sources); the rays and OTVET have x_HI ≈ 10⁻⁴ there.

`moment_inject = 1` injects after the transport, so the photons are
absorbed in the cell that emitted them before they move on (128³,
`$RUNS/m1_clumps/{m1_inj,otvet_inj}`, `compare.txt`):

| z | x_HI,M: rays (A+RR) / rays B / M1 / **M1 inject** / OTVET / **OTVET inject** | Γ_max/⟨Γ⟩: rays / M1 / **M1 inject** / OTVET / **OTVET inject** |
|---|---|---|
| 6.43 | 0.184 / 0.196 / 0.161 / **0.170** / 0.165 / **0.171** | 952 / 86 / **1860** / 263 / **2033** |
| 5.68 | 5.6e-4 / 1.0e-4 / 1.8e-3 / **1.1e-4** / 7.1e-5 / **7.2e-5** | 377 / 31 / **660** / 256 / **893** |
| 5.39 | 4.8e-4 / 4.0e-5 / 1.8e-3 / **6.0e-5** / 4.3e-5 / **4.3e-5** | 151 / 12 / **428** / 235 / **657** |
| 4.90 | 8.2e-5 / 2.0e-5 / 2.0e-3 / **3.2e-5** / 2.1e-5 / **2.1e-5** | 96 / 8 / **164** / 131 / **287** |

- M1's neutral HI after overlap falls 30–60× to the level of OTVET and the
  case B rays (the case A + RR rays still carry the block-emission artifact,
  fixed since by `recomb_rad_cell_onspot`); it has no cells with
  x_HI > 0.01 left by z = 5.4.
- The proximity peaks come back: the source cells now hold their
  photons for one absorption, and Γ_max is now 2–3× the rays'.
- During reionization the moment runs move slightly toward the rays
  (x_V at z = 6.43: M1 0.841 → 0.829, OTVET 0.827 → 0.819, rays 0.815), and
  ⟨Γ⟩ after overlap drops 1–4 %.
- The diffuse Γ distribution after overlap does not change (M1 16–84 %:
  0.98–1.01 ⟨Γ⟩; OTVET 0.62–1.21): that part is the closure.
- OTVET's HI hardly changes: its tensor already points away from the
  source, and its neutral source cells at z ≈ 6.9 ionised before overlap.

**The default is 1 since 2026-11-10** (user decision, `docs/PLAN.md`). Until
then it was 0, the first implementation; `make_production.py` wrote 1, and
the 512³ suite (`docs/rt_suite_512.md`) and the plane-parallel C1/T4 runs
used it. The moment RT is new code, so ground rule 3 (defaults keep the
original) does not bind it, and `moment_inject = 0` stays available.
- The 512³ M1 and OTVET runs of `docs/rt_methods_512.md`, the 256³ runs
  of §6, and the `rt_driver` comparisons of §4 before 2026-11-10 used 0.
  They are not rerun.
- Checkpoints do not store the key. A run started with the old default
  and restarted from its `params.txt` with the new binary changes order at
  the restart unless `moment_inject = 0` is added.
- `make_production.py` now writes the key explicitly
  (`--moment-inject 0|1`, default 1).

## 5. Caveats and open questions

- **First-order diffusion.** Fronts are thick (about 2–3 cells), and small
  fronts run ahead (§4). A second-order (MUSCL + RK2) transport would reduce
  this, but needs realizability-preserving limiting. Not done.
- **M1 with crossing beams** (Rosdahl et al. 2013, Fig. 3; Aubert & Teyssier
  2008) is not tested here. The point-source problems above do not
  provoke it.
- **OTVET formulation.** This is the time-dependent two-moment system with
  the OTVET tensor, solved explicitly with the same GLF machinery as M1.
  Published OTVET implementations differ:
  - Gnedin & Abel 2001 combine the moment equations differently;
  - Petkova & Springel 2009 drop ∂F/∂t and solve the resulting diffusion
    equation implicitly.

  The papers could not be consulted (no network access to journals), so
  these remarks are from memory and should be checked. The tensor itself
  (1/r² weighted, optically thin) is the defining OTVET ingredient.
  `kSelfWeight` (the source cell's own weight, 4) is a choice; it only
  matters where several sources compete within a few cells.
  The user keeps this explicit formulation (2026-10-12, `docs/PLAN.md`):
  the moment methods are for comparison only.
- **No recombination radiation** (as with the rays, where it is off).
- **Not validated against the Iliev et al. 2006/2009 tests** quantitatively.
  That would be the next step, with plane-parallel sources for the shadow
  test (Test 3). The shadow test of §4 is our own point-source set-up and
  has no published counterpart. The published shadow problems with M1 and
  OTVET results are, *from memory and unchecked (no journal access)*:
  - Iliev et al. 2006, Test 3: a plane-parallel flux on a dense uniform
    clump, I-front trapping and the shadow, with Gnedin's OTVET among the
    codes compared;
  - Iliev et al. 2009, Test 7: the same clump with hydrodynamics
    (photoevaporation);
  - for M1, Test 3 in RAMSES-RT (Rosdahl et al. 2013) and the shadow tests
    of González, Audit & Huynh 2007 (HERACLES) and Aubert & Teyssier 2008
    (ATON);
  - for OTVET in SPH, the point-source shadow of Petkova & Springel 2009.

  The moment RT has no plane-parallel sources yet: `docs/plane_parallel.md`
  is a ray mode, and the OTVET tensor is built from point sources.
- **AMR, MPI and GPU** (ROADMAP): the moment solver is a 7-point stencil on
  the grid, with a ghost layer of one cell per subcycle. It is a natural fit
  for every one of them, and for the "moment hand-over in transparent
  regions" of ROADMAP §4.5.

## 6. Production comparison on Hyak (256³)

*Run on klone 2026-10-09/10 (branch `claude/elegant-bell-rqd3l1`, one
whole cpu-g2 node, 192 threads per run).* Two sets, each with three runs that
share the ICs and every parameter except `rt_method`:
- `reion256_c01`: c_reduced = 0.1.
- `reion256`: c_reduced = 0.01.

The ray runs are the existing production runs (`docs/cluster.md` §4–§7).
Every run uses `legacy_rt = legacy_physics = 0`, 10 Mpc/h, 256³, on-the-fly
sources, and goes from z = 100 to z = 5.4.

### 6.1 Reproduce

```
# on klone, repository at this branch (or main after the merge)
sbatch tools/hyak/build_hyak.sh                     # build/ + fast suite
export RUNS=/gscratch/astro/$USER/radhydro/runs
tools/hyak/rt_methods_runs.sh                       # DRYRUN=1 to only print
#  -> $RUNS/reion256_c01_{m1,otvet}, $RUNS/reion256_{m1,otvet}: params.txt +
#     rt_method, ics -> the base ICs; one whole-node job each
#     (reion_production.slurm: auto-restart, DONE, reion.py, movie)
sbatch --dependency=afterany:<the four jobs> tools/hyak/rt_methods_post.slurm
#  -> $RUNS/rt_methods_{c01,c001}/: compare.txt, history.png, maps_z*.png,
#     compare.mp4 + compare_stills/ (tools/movies/compare_movie.py)
```

- The fast suite on klone: 90 of 100 pass. The 10 failures are the known
  1-ulp platform differences of the stored RT references (`docs/cluster.md`
  §3): its 8, plus `ray_dump_{legacy,fixed}_lognormal_16src_smallbuf`, which
  compare with the same `lognormal_16src_smallbuf` references and show the
  same mismatches. Every `moments`, restart and thread test passes.
- `rt_methods_runs.py` compares the fields at the **movie frames** nearest
  to the reference's zdata1 redshifts. The zdata1 outputs themselves drift
  apart once the Courant step feels the different temperatures: by up to
  Δz = 0.1 after z ≈ 11 at 0.01c.
  - The movie frames are written at the same `movie_dz` redshifts from
    inside the RT substeps. They agree to Δz ≤ 0.003 at 0.1c, and to within
    one RT substep (Δz ≤ 0.05) at 0.01c. The `z_run` column of
    `compare.txt` gives each run's frame.
  - ⟨x⟩_M comes from `frames.txt`, since the frames carry no `rhog`.

Full tables: [`figures/rt_methods_256_c01.txt`](figures/rt_methods_256_c01.txt),
[`figures/rt_methods_256_c001.txt`](figures/rt_methods_256_c001.txt).

### 6.2 Movies

Side by side (rays | M1 | OTVET), with slices of x_HII and T at the box
centre and x_HII,V(z) of all three runs:
- [`movies/rt_methods_256_c01.mp4`](movies/rt_methods_256_c01.mp4)
  (0.1c, 173 frames, 2.6 MB);
- [`movies/rt_methods_256_c001.mp4`](movies/rt_methods_256_c001.mp4)
  (0.01c, 171 frames, 3.1 MB).

Each run's own movie (x_HII, T, ρ and τ_es) is
`$RUNS/<run>/run/movie/cosmo.mp4`.

![0.1c, z = 10.35](figures/rt_methods_256_c01_z10.35.png)

*0.1c at z = 10.35, x_HII,V ≈ 0.51.*

![0.01c, z = 8.94](figures/rt_methods_256_c001_z8.94.png)

*0.01c at z = 8.94, x_HII,V ≈ 0.50.*

### 6.3 Reionization history

![history 0.1c](figures/rt_methods_256_c01_history.png)

*0.1c: x_HII (left) and the difference from the rays in x_HII,V (right).*

![history 0.01c](figures/rt_methods_256_c001_history.png)

*Same for 0.01c.*

| set | run | z(x_V = 0.1) | 0.5 | 0.9 | 0.99 | z(x_M = 0.5) | τ_es |
|---|---|---|---|---|---|---|---|
| 0.1c | rays | 12.639 | 10.379 | 9.248 | 8.826 | 10.565 | 0.0904 |
| | M1 | 12.645 | 10.373 | 9.262 | 8.909 | 10.573 | 0.0905 |
| | OTVET | 12.624 | 10.367 | 9.282 | 8.897 | 10.577 | 0.0906 |
| 0.01c | rays | 11.645 | 8.960 | 7.291 | 6.494 | 9.352 | 0.0761 |
| | M1 | 11.710 | 9.029 | 7.309 | 6.517 | 9.416 | 0.0768 |
| | OTVET | 11.679 | 8.934 | 7.217 | 6.373 | 9.373 | 0.0764 |

- **The global history is the same to |Δx_HII,V| ≤ 0.018 at every z.**
  - At 0.1c: up to x_V = 0.9, z agrees to 0.04, and τ_es to 0.2%. The
    largest differences, ±0.012, come in the last stage of overlap
    (z ≈ 9–10). The end of reionization (x_V = 0.99) is Δz = 0.07–0.08
    later with the moment methods.
  - At 0.01c: M1 runs ahead by up to +0.018 (z ≈ 8.4), and OTVET falls
    behind by up to −0.015 (z ≈ 7.8). τ_es agrees to 1%. OTVET finishes
    Δz = 0.12 earlier at x_V = 0.99.
- **Small early fronts (§4) show at 0.01c only.** At z = 13.12 the moment
  runs have 17–20% more ionised volume (x_V = 0.0199 and 0.0195 against
  0.0166). They also have 1.4–1.5× the x_HII power at k = 2, and the median T
  of their ionised gas is 13% lower (15 100–15 200 K against 17 400 K).
  - The difference shrinks to 2–5% by z = 11.5.
  - At 0.1c the fronts are already larger at that redshift (x_V = 0.057),
    and the three runs agree to 2%.

### 6.4 Morphology and temperature

| set | z | x_V (rays) | cells with \|Δx\| > 0.1: M1 / OTVET | corr(log T): M1 / OTVET | partly ionised: rays / M1 / OTVET |
|---|---|---|---|---|---|
| 0.1c | 12.30 | 0.137 | 5.1% / 2.5% | 0.902 / 0.977 | 1.5 / 2.5 / 2.3% |
| | 10.90 | 0.364 | 13.3% / 5.9% | 0.818 / 0.959 | 4.4 / 5.3 / 4.6% |
| | 9.80 | 0.700 | 19.9% / 7.9% | 0.597 / 0.912 | 5.4 / 5.0 / 4.8% |
| | 9.00 | 0.965 | 6.0% / 2.2% | 0.083 / 0.796 | 1.0 / 0.9 / 0.8% |
| | 6.80 | 1.000 | – | 0.934 / 0.989 | – |
| 0.01c | 11.54 | 0.108 | 2.9% / 2.6% | 0.962 / 0.976 | 2.2 / 3.1 / 2.9% |
| | 8.99 | 0.494 | 10.3% / 7.0% | 0.889 / 0.951 | 4.2 / 5.9 / 5.3% |
| | 7.44 | 0.870 | 9.9% / 5.8% | 0.674 / 0.893 | 3.5 / 3.5 / 3.5% |
| | 6.85 | 0.966 | 4.2% / 2.4% | 0.541 / 0.867 | 1.4 / 1.5 / 1.5% |

- **OTVET matches the rays' ionisation and temperature morphology much better
  than M1.**
  - It has 2–2.5× fewer cells off by more than 0.1 in x_HII during the
    middle of reionization.
  - Its log T correlates with the rays' at 0.91–0.99 at 0.1c and 0.87–0.98
    at 0.01c.
  - For M1 the correlation drops through overlap (0.60 at x_V = 0.7, at
    0.1c).
  - This is consistent with the known weakness of M1 where radiation from
    many sources crosses: the local closure gives a single flux direction
    per cell. That is an interpretation, not tested here.
- **The last neutral islands are in different places** (0.1c, z = 9.0,
  x_V = 0.965–0.977, below). In the M1 run they have moved so far that its
  log T correlates with the rays' at only 0.08. OTVET's are closer: 0.80.
  - Tests that depend on where the islands survive late, such as the
    Lyα forest after overlap, are therefore sensitive to the RT method at
    this level.
- **Fronts.** The moment fronts are smooth, while the rays' are ragged:
  - the rays' HEALPix sampling leaves holes at large radius, worst at 0.01c
    (§4). These ray runs (2026-10-09) predate `ray_rotate`: they use the
    fixed frame, and the holes are B16. With `ray_rotate = 3`, the
    production setting since 2026-10-10, they are gone (§4, the shadow
    holes; `docs/rt_methods_512.md` and `docs/rt_suite_512.md` use it);
  - the moment methods have up to 1.4× as many partly ionised cells
    (5.9% against 4.2%) while the bubbles grow;
  - at overlap the fraction of partly ionised cells is the same for all
    three methods.
- **The temperature of ionised gas agrees to 1–2%** from z ≈ 11 on. Medians
  for rays / M1 / OTVET:
  - 0.1c, z = 6.80: 6194 / 6290 / 6225 K;
  - 0.1c, z = 5.45: 5042 / 5123 / 5099 K;
  - 0.01c, z = 7.44: 9584 / 9473 / 9648 K.

  The moment runs are slightly hotter after overlap at 0.1c.
- **x_HII power after overlap.** At 0.1c, M1's residual neutral-fraction
  power is 0.82–1.09 of the rays' at k = 2–16, and OTVET's is 0.58–0.89.
  OTVET's residual x_HI fluctuations are smoother. With x_V > 0.999 (0.01c,
  z ≤ 5.9) the ratio only says whether a last patch survives in the box,
  and is meaningless.

![last islands, 0.1c](figures/rt_methods_256_c01_maps_z9.0.png)

*0.1c at z = 9.0: the last neutral regions (dark) in the middle plane.*

### 6.5 Cost

Whole node, 192 threads. The RT time is the sum of the RT timers in
`run.log`. Wall time is the whole run, including hydro, PM, FoF and output.

| set | run | substeps | wall | RT | transport | photo-chemistry | other RT | peak RSS |
|---|---|---|---|---|---|---|---|---|
| 0.1c | rays | 4064 | 1:32:42 | 5032 s | 3552 s | 1382 s | 98 s | 27.0 GB |
| | M1 | 4037 | 49:35 | 2823 s | 1206 s | 1549 s | 68 s | 13.5 GB |
| | OTVET | 4035 | 51:39 | 2952 s | 1229 s | 1553 s | 170 s | 14.3 GB |
| 0.01c | rays | 404 | 26:17 | 882 s | 641 s | 181 s | 60 s | 23.1 GB |
| | M1 | 403 | 6:50 | 265 s | 116 s | 136 s | 13 s | 14.2 GB |
| | OTVET | 401 | 8:28 | 366 s | 116 s | 132 s | 118 s | 14.4 GB |

What the columns contain:
- **transport:** for the rays, `calc_ray_1 + ray_tracing_1 + ray_tracing_3`.
  For the moment methods, `ray_tracing_1` (the GLF subcycles and the
  deposit) plus `ray_tracing_3` (scaling by the surviving fraction).
- **photo-chemistry:** `radiative_physics`.
- **other RT:** `prep`, `calc_rt_1`, `sync` and `post_rt`. OTVET's `prep`
  is the FFT tensor, 106 s in all for the hydro steps with sources.

Findings:
- **Speed-up over the rays: 1.8× in RT time at 0.1c** (1.9× wall for M1,
  1.8× for OTVET), and 2.4–3.3× at 0.01c (3.1–3.9× wall).
- **Memory:** about half the rays' at 0.1c.
- **The transport met the estimate; the total did not.** The moment
  transport costs 0.29–0.30 s per substep at both light speeds (0.26–0.27 s
  of it in `ray_tracing_1`). That is inside the 0.15–0.3 s expected from
  the 32³ timings, and 2.9× cheaper than the ray tracing per substep at
  0.1c.
  - It is 3.1 µs of thread time per cell per substep, against 0.7 µs on
    one thread at 32³: the 192 threads give a 44× speed-up, at the low end
    of the 40–80× guessed for memory-bound scaling.
  - The 10–20 min estimate counted only the transport, though.
    `radiative_physics` (`photo_cell`, unchanged) costs as much as with the
    rays (0.33–0.45 s per substep) and is now **51–55% of the moment RT
    time**.
  - A faster RT now needs faster photo-chemistry. Its cost does not depend
    on the RT method.
- **Time per substep follows the ionised volume, not the number of sources**
  (wall time per hydro step ÷ substeps, 0.1c):

  | z | 11.6 | 9.8 | 8.6 | 7.8 | 6.8 | 5.5 |
  |---|---|---|---|---|---|---|
  | x_V (rays) | 0.24 | 0.70 | 1.00 | 1.00 | 1.00 | 1.00 |
  | N_source | 278 | 1020 | 2140 | 3200 | 4500 | 5300 |
  | rays [s] | 1.15 | 1.42 | 1.56 | 1.56 | 1.45 | 1.55 |
  | M1 [s] | 0.39 | 0.70 | 0.86 | 0.88 | 0.88 | 0.88 |
  | OTVET [s] | 0.40 | 0.71 | 0.90 | 0.92 | 0.92 | 0.95 |

  - The moment cost per substep doubles between x_V = 0.24 and overlap,
    then stays flat while N_source grows 2.5×.
  - The transport skips cells whose stencil holds no photons (§4). The
    rise is consistent with more cells holding photons, for the transport
    and the photo-chemistry, until photons fill the box at overlap. Not
    checked with per-step timers.
  - OTVET's tensor grows only with the source count (`auto` → FFT here, a
    fixed cost per hydro step).
- **Photon budget** (M1, 0.1c, `ray.log` at the end): injected 11.38,
  absorbed 2.54, lost 2.47 and in flight 6.36 photons per H atom. That
  closes to the printed digits.

### 6.6 Conclusions

- At 256³ in a 10 Mpc/h box, both moment methods reproduce the rays'
  reionization history to |Δx_V| ≤ 0.02 and τ_es to 1%. They take
  roughly half the RT time and half the memory at 0.1c.
- **OTVET is the better match** for morphology and temperature: 2–3× fewer
  discrepant cells than M1, and corr(log T) ≥ 0.87 throughout.
  - M1's last neutral islands and its temperature structure near overlap
    differ substantially from the rays'.
  - OTVET costs 5% more than M1 at 0.1c (the FFT tensor). At 0.01c, with
    few substeps per hydro step, it costs 38% more.
- **Next for speed:** `radiative_physics`. Beyond that, a second-order
  transport would sharpen the fronts (§5).

## 7. Constant-opacity transfer function, and Gnedin 2025

*Written 2026-11-20 (branch `claude/dreamy-ride-nchi0z`), on the user's
question whether the Γ fluctuations of §6 and `docs/rt_suite_512.md` §6
contradict Gnedin 2025 (arXiv:2504.10571), where M1 and OTVET both follow
T_ΓL(k) = (P_Γ/P_L)^½ = arctan(kλ)/(kλ).*

**Test.** `tools/analysis/moment_transfer.cpp` runs the solver's own
transport (`mk::flux_cell`, `mk::glf_cell`, `otvet_fft_convolve`,
`moment_nsub` = 4, `moment_inject` = 1) to the steady state in a medium of
uniform mean free path λ: each substep ends with N, F *= exp(−Δx/λ) instead
of `photo_cell`. `moment_transfer.py` compares T(k) = (P_N/P_L)^½ with:
- exact: arctan(kλ)/(kλ) (Gnedin 2025, eq. 2);
- M1 linearised (D = I/3): 1/(1 + k²λ²/3);
- OTVET linearised: (1 + 2π²kλ²/(3L_O))/(1 + k²λ²/3), L_O = 7.66 L for the
  minimum-image cube (Wu, McQuinn & Eisenstein 2021, eqs. 5.14–5.15 without
  the opacity response; rederived here);
- the same two with the scheme's numerical diffusion. Per unit ĉ/Δx the
  first-order GLF flux adds ½∇² to both moment equations, which replaces κ
  by q = κ + ½|k|²Δx (discretely κ − ½Σ(2cos k_d − 2)) in the flux equation
  and in the loss term: T_M1 = κ/(q + |s|²/3q), s_d = sin k_d.

![transfer](figures/moment_transfer.png)

*T(k) for λ = L/8 (top; 128³) and λ = 2.5 L (bottom; 64³, the λ/L of the
512³ runs at z ≈ 5.4), with 20–30 sources (left) and every cell a source
(right). Grey line: 1 − exp(−Δx/λ), the photons a source injected in the
current substep. All cases (also λ = L and 2000–3000 sources):
[`figures/moment_transfer.txt`](figures/moment_transfer.txt).*

**Results.**
- **The implementation solves the equations it claims.** With every cell a
  source M1 equals the isotropic closure to 4 digits, and both closures
  follow their linear theory with the GLF term: to 3–10 % for kλ ≤ 5 at
  λ = L/8, to 10–25 % at λ ≥ L for M1 (above it), and to 5–10 % for OTVET
  at k ≥ 3 fundamentals. `ctest -L moments`: 26 of 26 pass.
- **λ ≪ L (Gnedin's regime: his fitted λ is 0.3–1 cMpc/h in a 20 cMpc/h
  box, read off his Fig. 5, at x_HI = 0.99–0.17).** Two cases, with
  different reasons for the agreement with arctan(kλ)/(kλ) at kλ = 2–20:
  - *30 sources (0.06 per λ³):* T/T_exact = 0.89–1.05 (M1) and 0.96–1.28
    (OTVET). One beam per cell is M1's exact case. At kλ = 10 M1 is 1.7×
    its linear theory with the GLF term, so this is not the scheme.
  - *Every cell a source (4096 per λ³):* 0.74–0.95 (M1) and 0.88–1.03
    (OTVET), **but through the numerical diffusion.** The continuum linear
    M1 is 0.2 of exact at kλ = 10 (0.030 against 0.148); the GLF term
    lifts it for kλ > (2λ/Δx)^½ = 5.7. A resolution artifact, not evidence
    that M1 follows the exact form.

  Which of these (or the shared ionized/neutral pattern, which dominates
  P_Γ during reionization) makes his Fig. 5 and 7 and our 512³ runs agree
  is **not established**.
- **λ ≳ L (our runs after overlap).** M1 is 0.42× (λ = L) and 0.24×
  (λ = 2.5 L) the exact T at the box scale; OTVET is 1.6–2.3× and 3.4–5×.
  In power: M1 0.17 and 0.06, OTVET 3–5 and 11–26. The 512³ suite at
  z = 4.99 has M1 0.04–0.07 and OTVET 11.6–14 times the rays' P_Γ at
  k ≤ 2 h/Mpc: **the production numbers are those of the closures at
  λ ≈ 2.5 L, not a bug.** Gnedin 2025 shows no ALTAIR run in this regime.
- **During reionization the 512³ runs agree with each other as his do.**
  From `figures/rt_suite_512_pk.txt`, T_M1/T_OTVET = 0.73–1.15 at
  x_V = 0.49 and 0.79 over k = 0.16–47 h/Mpc, and both are 0.8–1.3× the
  rays' at k ≤ 4 h/Mpc. It is 0.5–0.7 at x_V = 0.97 and 0.05–0.16 after
  overlap.

**Two numerical effects** (the first is also what lifts the dense case at λ = L/8):
- **M1's small-scale T is set by the GLF diffusion, not by the closure.**
  For k > (2/λΔx)^½ the flux equation is damped by the numerical term, and
  T flattens near 1.5 Δx/λ instead of falling as 3/(kλ)². At λ = 2.5 L on
  64³ this is 5–100× the continuum M1 value. A less diffusive flux (HLL,
  second order) would lower M1's P_Γ further, and the plateau moves with
  resolution.
- **The injection floor.** With `moment_inject = 1` the photons of the
  current substep sit in the source cell: a white term T = 1 − exp(−Δx/λ),
  which exceeds the exact T for kΔx ≳ 1.5 (the flat last bins of
  `rt_suite_512_pk.txt`).

Both give a plateau in T(k) at high k. Thesan's unexplained plateau in
Gnedin's Fig. 4–5 has that shape, but it starts at scales far above the
cell: not tested, a guess only.

**Resolution test (2026-11-20, on the user's remark that M1 has more Γ
power than the rays at high k, against Wu et al. 2021, Fig. 4).** Every
cell a source, λ = L, `moment_inject = 1`, at 32³, 64³ and 128³ (the last
blocks of `figures/moment_transfer.txt`):

| | 32³ | 64³ | 128³ | 256³ |
|---|---|---|---|---|
| M1 = exact at kΔx | 1.30 | 1.3 | 1.3–1.4 | 1.3 |
| the same in kλ | 42 | 84 | 180 | 335 |
| T_M1/T_exact at kλ ≈ 14 (linear M1: 0.13) | 0.59 | 0.39 | 0.27 | 0.20 |

(256³ added 2026-11-23.)

- **The crossing is fixed in kΔx, not in kλ: numerical.** The 512³ suite
  after overlap has M1 overtaking the rays at kΔx ≈ 1.4 (k ≈ 17.6 h/Mpc).
- **With `moment_inject = 0` (64³) there is no crossing**: T_M1/T_exact is
  0.24–0.27 for kΔx = 0.2–1 and falls to 0.03 at the Nyquist corner. The
  excess over exact is the source cells' own-substep photons.
- **M1 is not converged at any k > 1/λ**: at fixed kλ its T falls toward
  the linear solution with resolution. The suite's M1 deficit at
  k ≤ 2 h/Mpc is likely smaller than a converged M1 solver's.
- Not tested: a less diffusive flux; the rays' own high-k power against the
  64-rays-per-cell cap (Wu et al. 2021, §5.2.3).

![convergence](figures/moment_transfer_convergence.png)

*The same test for both closures (λ = L, every cell a source,
`moment_inject = 1`). Left: M1 at 32³, 64³ and 128³, and 64³ with
`moment_inject = 0`. Middle: OTVET. Right: the linear theory with the GLF
term over the continuum one, for k along the diagonal. Data:
[`figures/moment_transfer_convergence.txt`](figures/moment_transfer_convergence.txt).*

- **OTVET is converged in this test, M1 is not.** OTVET's T at kλ ≈ 14
  and 30 is 1.77–1.93 of exact at all three resolutions and 0.97–1.12 of
  its continuum linear theory. M1's is 0.59 / 0.39 / 0.26 of exact at
  kλ ≈ 14 (4.4 / 2.9 / 1.9 of its continuum theory) and 0.88 / 0.59 / 0.32
  at kλ ≈ 30.

### 7.1 The exact linear solution of the discrete scheme

*2026-11-23.* `tools/analysis/moment_transfer_exact.py` solves the test of
this section for small perturbations with no further approximation: the
first-order scheme as coded (GLF flux, `moment_nsub` subcycles, the
injection after or before them, the absorption once per substep and, for
OTVET, the Fourier response of the code's tensor kernel), linearised about
the uniform state, mode by mode on the code's grid and averaged over the
shells of `moment_transfer.py`. The formulas are in the script's header.
The "linear theory with the GLF term" used above treats the subcycles and
the injection as continuous in time and is replaced by this where the two
differ.

- **The code equals this solution to 3 % in every bin**: T(code)/T(exact
  linear) = 0.969–1.023 over M1 and OTVET, `moment_inject` = 1 and 0,
  32³–256³, λ = L/4 and L, every cell a source
  ([`figures/moment_transfer_exact.txt`](figures/moment_transfer_exact.txt),
  the `code/` columns).
- So in this test every departure of T from the continuum closures (the
  plateau at high k, the crossing at kΔx ≈ 1.3, the resolution dependence
  at fixed kλ) is a property of the linearised discrete scheme; nothing
  nonlinear enters.
- Reproduce: `moment_transfer.py N λ <prefixes> > code.txt`, then
  `moment_transfer_exact.py N N/λ --code code.txt`.
- `moment_order = 2`: `--order 2`, with the limiter inactive (§10.2).

## 8. Convergence runs for the Γ fluctuations

*2026-11-20, asked by the user.* `tools/hyak/rt_convergence.sh` (klone;
`all` chains everything with job dependencies, or the phases `ics`, `res`,
`rays`, `post` one by one; `DRYRUN=1` prints the jobs). Both
series use the 512³ suite's `make_production.py` arguments in a 20 Mpc/h
box.

- **Why M1 first.** Linear theory with the GLF term at λ = L (formulas of
  §7): the scheme raises M1's T by 1.2 / 1.9 / 4.5 at kλ = 14 / 30 / 60 at
  512³ (3.4 / 9 / 20 at 32³) and changes OTVET's by ≤ 6 % (512³; 0.6–1.07
  at 32³–128³). The screen and cone were not put through the test.
- **`res`: the gas / RT grid N = 128, 256, 512 at fixed dark matter.**
  512³ particles on the 512³ PM mesh in every run (`pm_refine` = 4, 2, 1);
  `make_ics.py --Ndm 512 --phases-from-ndm 256` gives a byte-identical
  `xv_dm.init` for every `--Ngas` (checked at Ndm = 32, Ngas = 8, 16, 32),
  so the halos and sources match up to the gas's gravity. Rays, M1 and
  M1 with `moment_inject = 0` at each N (`rtconv_N<N>_rays`, `..._rays_m1`,
  `..._rays_m1_inj0`; the last added on the user's request, to measure the
  white injection term of §7 in full runs). Measure P_Γ(M1)/P_Γ(rays) at
  fixed k against N. Prediction of §7: the ratio falls with N at
  k ≳ 1 h/Mpc after overlap, and M1 overtakes the rays at kΔx ≈ 1.3 at
  every N. Confound: the gas resolution changes the absorbers and λ, so
  compare at matched x_V and quote λ.
- **`rays`: the ray budget at N = 256**, `nray_max_factor` = 8, 32, 64,
  120 beside the suite's 15 (`rtconv_N256_rays_f<F>`), reference f120.
  Rays outside the brightest quarter of the pool merge into the 48 cones
  of `nside_merge` = 2 per cell and only the brightest half may split
  (`calc_ngam_ray`), so the live rays per cell are a fraction of
  `nray_max_factor`: **the suite's 15 is well below the 64 per cell that
  Wu et al. 2021 §5.2.3 take for this code** (ℓ ≈ 8, converged for
  k ≲ ℓ/λ). `nray_max_factor`·N³ < 2³¹ caps the 512³ suite at 15.
  `nside_merge` was not varied here; it has a params.txt key since
  2026-11-23 (1, 2 or 4; default 2, the original's; `Config::nside_merge`,
  ctest `nside_merge_key`).
- Checked here: every phase with `DRYRUN=1`; `radhydro` runs 3 steps of
  the new N = Ndm/4, `pm_refine` = 4 combination (N = 8, Ndm = 32).
- **Run 2026-11-20 to 23 on klone; results in §8.1–8.5.** Added while the
  series ran: plain OTVET at every N (`otvet` phase), the rays at
  `nray_max_factor` = 120 at 128³ (the reference there, §8.1), and M1 and
  OTVET with `moment_order = 2` at 128³ and 256³ (submitted by hand with an
  executable of the branch `moment-order2`, PR #40).

**Injection order at three resolutions (2026-11-20, added to §7's test).**
`moment_inject = 0` at 32³, 64³, 128³ (λ = L, every cell a source):
- **T(inject 1) − T(inject 0) = 1 − exp(−Δx/λ) to 1–4 % at every k and
  resolution.** `moment_inject = 1` is the inject-0 field plus a white
  term, the photons of the current substep in their source cell.
- T/T(continuum linear M1) at kλ ≈ 11 / 14 / 30 / 57: inject 0 gives
  1.2 / 1.4 / 2.6 / 6.7 at 128³ (inject 1: 1.5 / 1.9 / 4.6 / 15), and
  1.7 / 2.2 / 4.1 / – at 32³ (2.9 / 4.4 / 15 / –). Inject 0 is nearer
  the continuum M1 but not converged either: what remains is the GLF term.
- Above kΔx ≈ 1 inject 0 falls to 0.03–0.08 of exact: its source photons
  are spread over ~2 cells by the 4 subcycles before Γ is evaluated. That
  is the smoothing behind the neutral source cells of §5a, not M1.

**The same series at λ = L/4 (2026-11-20; the user: λ = L is a strange
case).** λ = L was chosen to mimic the suite after overlap, but there the
lowest mode is already at kλ = 6.3 and OTVET's box-normalised tensor term
dominates. At λ = L/4 (32³–256³, λ = 8–64 cells) the series starts at
kλ = 1.6, where every run agrees with the theory:

![convergence, lambda = L/4](figures/moment_transfer_convergence_l4.png)

*M1 with `moment_inject = 1` (left) and 0 (middle), OTVET (right). Table:
[`figures/moment_transfer_convergence_l4.txt`](figures/moment_transfer_convergence_l4.txt).*

- **kλ ≲ 2: converged and correct.** M1 is within 2–13 % of its continuum
  theory at every N, OTVET within 6 %.
- **M1, inject 1:** T/T(continuum) at kλ ≈ 10 is 5.1 / 3.5 / 2.4 / 1.8 at
  32³ / 64³ / 128³ / 256³, at kλ ≈ 20: 17 / 9.6 / 7.7 / 4.6. Roughly first
  order in Δx; it equals the exact T at kΔx ≈ 1.25 at every N.
- **M1, inject 0:** within 15 % of the continuum for kλ ≤ 5 at every N
  and 1.1–1.7 at kλ ≈ 10; then the source smoothing cuts it off.
- **OTVET is not converged here either**, unlike at λ = L: T/T(continuum)
  at kλ ≈ 10 is 1.8 / 1.6 / 1.4 / 1.2 and at kλ ≈ 20: 3.1 / 2.2 / 2.0 / 1.6.
  With λ < L its tensor term is small (it grows as λ/L), so its mid-k
  solution is M1-like and is lifted by the same two terms. The lift brings
  it to within 0.77–1.15 of the *exact* T at these resolutions, by
  accident. "OTVET is converged" above holds for λ ≳ L only.

### 8.1 Results: the ray budget

*Runs of 2026-11-20 to 23 (klone). Figures and tables by
`tools/analysis/rt_convergence_cmp.py` and `rt_convergence_fig.py`
(`rt_convergence.sh post`).*

![ray budget](figures/rt_convergence_rays.png)

*256³, `nray_max_factor` f = 8, 15, 32, 64 against f = 120: P(k) ratio and
1 − r(k) for δ_Γ (rows 1–2) and x_HII (rows 3–4) at four epochs. Table:
[`figures/rt_convergence_rays.txt`](figures/rt_convergence_rays.txt).*

- **During reionization the suite's f = 15 is converged in P_Γ.** At
  x_V = 0.57, 0.79 and 0.92, P_Γ(f)/P_Γ(120) is within 10 % of 1 for every
  f ≥ 8 at every k up to the Nyquist frequency (at k ≤ 2 h/Mpc: within
  5.4 % for f = 8 and 4.6 % for f = 15), and 1 − r_Γ ≤ 0.03. The histories
  x_V(z) agree to 0.001.
- **After overlap (z = 4.96) it is not at the box scale.** f = 15 has 1.20
  of the reference power at k = 0.3 h/Mpc and is within 10 % at k ≥ 0.5;
  f = 32 and 64 have 1.13 and 1.06 at k = 0.3. f = 8 has 1.3–1.4 at
  k ≥ 1 h/Mpc, a 14 % lower median Γ and a 21 % shorter λ.
- **x_HII at small scales depends on f at every epoch**:
  P_x(15)/P_x(120) > 1.1 for k ≳ 30 h/Mpc and 1 − r_x = 0.1 at
  k ≈ 20 h/Mpc.
- **At 128³ f = 15 fails after overlap.** The pool guard forces merges
  (767 substeps limited, 900 forced) and the run ends with
  ⟨Γ⟩_V = 8.5 × 10⁻¹⁴ s⁻¹ and λ = 5.7 pMpc against 4.8 × 10⁻¹³ and 38 pMpc
  at f = 120 (12–43 times the reference P_Γ). Up to x_V = 0.75 the two
  agree to 1 % in P_Γ. The 128³ rows below use f = 120 as the reference. The
  budget is global, `nray_max_factor`·N³, while the rays needed after
  overlap scale with the sources and λ, so a coarse grid needs a larger
  factor.
- Not varied: `nside_merge`.

### 8.2 Results: the resolution series

![resolution](figures/rt_convergence_res.png)

*Columns: epochs matched in x_HII,V (the last in z). Rows: P_Γ of each
moment run over the rays' of the same N; r(k) with the rays; Δ²_Γ of the
ray runs; Δ²_Γ of the M1 runs. Table, with ⟨Γ⟩, λ and the dense-cell
statistics: [`figures/rt_convergence_res.txt`](figures/rt_convergence_res.txt).*

P_Γ/P_Γ(rays) at k = 1, 2, 4, 8, 16 h/Mpc, x_V ≈ 0.57–0.59:

| | 128³ | 256³ | 512³ |
|---|---|---|---|
| M1 | 0.91 0.93 1.12 1.47 3.05 | 0.91 0.96 0.99 1.10 1.36 | 0.78 0.78 0.87 0.99 1.05 |
| M1, `moment_inject = 0` | 0.76 0.60 0.38 0.09 0.01 | 0.79 0.74 0.54 0.31 0.08 | 0.69 0.62 0.53 0.50 0.31 |
| OTVET | 1.20 1.50 2.08 2.56 3.64 | 1.06 1.27 1.50 1.96 2.47 | 0.86 0.99 1.18 1.73 2.14 |
| M1, `moment_order = 2` | 0.94 1.14 1.47 1.91 3.29 | 1.00 1.18 1.40 1.56 1.90 | – |
| OTVET, `moment_order = 2` | 1.04 1.21 1.64 2.47 4.19 | 1.08 1.33 1.72 2.38 3.07 | – |

After overlap (z ≈ 4.95; λ = 38 pMpc at 128³ and 15 pMpc at 256³, 7.7 and
3.2 box lengths):

| | 128³ | 256³ |
|---|---|---|
| M1 | 0.12 0.33 0.71 1.11 2.47 | 0.16 0.35 0.60 0.74 0.98 |
| M1, `moment_inject = 0` | 0.06 0.13 0.17 0.05 0.01 | 0.07 0.16 0.24 0.17 0.05 |
| OTVET | 35 34 26 12 3.7 | 9.2 9.2 8.4 7.3 4.6 |
| M1, `moment_order = 2` | 0.15 0.33 0.65 1.35 2.95 | 0.30 0.55 0.83 1.07 1.41 |
| OTVET, `moment_order = 2` | 36 36 34 24 7.0 | 9.0 9.0 8.2 7.7 6.4 |

- **The prediction of §7 holds after overlap**: M1 overtakes the rays at
  kΔx = 1.08 (128³) and 1.28 (256³), and its ratio to the rays at fixed
  k ≥ 4 h/Mpc falls with N. Its deficit at k ≤ 2 h/Mpc changes little
  (0.12–0.33 against 0.16–0.35), but λ/L differs by 2.4 between the two
  runs, so this is not a clean resolution test.
- **During reionization M1's small-scale excess over the rays falls with
  N**: 3.05, 1.36, 1.05 at k = 16 h/Mpc. The crossing is then not at fixed
  kΔx (0.43, 0.24, 0.21 at x_V ≈ 0.58). At k = 1–2 h/Mpc M1 is 0.9–0.96 of
  the rays at 128³ and 256³ and 0.78 at 512³.
- **OTVET's excess falls with N at every k**, during reionization (at
  k = 4 h/Mpc: 2.08, 1.50, 1.18) and after overlap (35 to 9 at
  k = 1 h/Mpc, with the same λ/L caveat).
- **The rays' own P_Γ is not converged in N at fixed x_V**: the 512³ run
  has 1.8–2.7 times the 256³ power at k = 1–16 h/Mpc at x_V ≈ 0.58
  (z = 5.68 against 6.40); 128³ and 256³ agree to 0.78–1.02. The gas grid
  changes the absorbers: the 512³ runs reionize later (at z = 5 x_V = 0.83
  for the rays, 0.86 M1, 0.82 OTVET; x_M = 0.84, 0.88, 0.85; corrected
  2026-11-23, the numbers here were x_M), while the 128³ and 256³ runs
  overlap between z = 5.4 and 5.0.
- The 512³ runs have no epoch after overlap.

### 8.3 Results: `moment_inject = 0` and `moment_order = 2` in the runs

- **`moment_inject = 0` removes M1's small-scale excess and overshoots.**
  Its P_Γ is below the rays' at every k ≥ 1 h/Mpc and every N, and at
  fixed k it rises toward the rays with N (k = 8 h/Mpc: 0.09, 0.31, 0.50;
  k = 16 h/Mpc: 0.01, 0.08, 0.31). At 512³ its r_Γ with the rays is
  0.83–0.92 at k = 1–8 h/Mpc (default M1: 0.80–0.93) and falls to 0 at the
  Nyquist frequency.
- **It reionizes earlier**: at 512³ x_V = 0.954 at z = 4.98 against 0.865
  (default M1) and 0.837 (rays); the median Γ of the ionised cells at z = 5
  is 1.5 times the default's and 1.8 times the rays'.
- **Dense cells** (above 100 times the mean density, 256³, z = 4.96): the
  mass-weighted x_HI is 0.31 against 0.18 (default M1), 0.11 (rays) and
  0.02 (OTVET), and their mean Γ is 7 × 10⁻¹³ s⁻¹ against 4.5 × 10⁻¹²
  (default) and 3.6 × 10⁻¹² (rays): the neutral source cells of §5a. Not
  computed for the 512³ run.
- **`moment_order = 2` does not reduce M1's excess over the rays in these
  runs**, unlike in the uniform test (PR #40). At x_V ≈ 0.58 it raises
  P_Γ/P_Γ(rays) at k = 2–16 h/Mpc at both N (256³: 1.18, 1.40, 1.56, 1.90
  against 0.96, 0.99, 1.10, 1.36) and lowers r_Γ at k = 1–4 h/Mpc from
  0.86–0.95 to 0.75–0.84 (256³). After overlap at 256³ it has more power
  at every k (0.30 of the rays at k = 1 h/Mpc against 0.16), again with
  lower r. **The cause is not known.** (2026-12-01: beams along the grid
  axes around isolated sources, §10.5.)
- **`moment_order = 2` with OTVET does not reduce its excess either.**
  During reionization it lowers the excess at k ≤ 8 h/Mpc at 128³ and
  raises it at k = 16 h/Mpc; at 256³ it raises it at every k ≥ 1 h/Mpc
  (k = 2–16 h/Mpc: 1.33, 1.72, 2.38, 3.07 against 1.27, 1.50, 1.96, 2.47). After
  overlap it raises it at k = 4–16 h/Mpc at 128³ (34, 24, 7.0 against 26,
  12, 3.7) and at k = 8–16 h/Mpc at 256³ (7.7, 6.4 against 7.3, 4.6).
  At the two epochs of the tables r_Γ with the rays is unchanged to 0.01
  at both N, unlike for M1.

### 8.4 The uniform test of §7 with the rays

`tools/analysis/ray_transfer.cpp` puts the ray tracer through the test of
§7: the solver's own `rt_step_1` and `rt_step_3` with `legacy_rt = 0`, and
every cell transmitting exp(−Δx/λ) in place of the photochemistry.
`tools/hyak/ray_transfer.sh` runs it. 128³, λ = L/4 and L, sources in one
cell in 512 (192 rays per source cell and substep do not fit the pool with
every cell a source), `nray_max_factor` = 8, 15, 64, 120. Tables (T and,
in brackets, the correlation coefficient r with the sources; `_avg` is the
mean over the last 16 substeps; M1 and OTVET with the same sources):
[`figures/ray_transfer_N128_l4.txt`](figures/ray_transfer_N128_l4.txt),
[`figures/ray_transfer_N128_l1.txt`](figures/ray_transfer_N128_l1.txt).

| `nray_max_factor` | 8 | 15 | 64 | 120 |
|---|---|---|---|---|
| live rays per cell, λ = L/4 / L | 6.7 / 6.7 | 12.6 / 12.6 | 39 / 31 | 63 / 52 |
| substeps the pool guard limited (forced), λ = L/4 | 318 (314) | 631 (0) | 12 (0) | 0 |
| rms noise per cell σ | 0.38 | 0.27 | 0.14–0.18 | 0.11–0.14 |

- **The part of the field correlated with the sources is the exact
  solution**: r·T/T_exact = 0.95–1.05 in every bin for λ = L/4 and
  0.87–1.09 for λ = L, at every budget, with no plateau at high k and with
  the injection term (the photons of the current substep in the source
  cell) at its true size.
- **The rest is white noise** of rms σ ≈ 0.95 n_ray^−½ per cell and
  substep (0.86–1.01 over the eight runs), n_ray the live rays per cell:
  T√(1 − r²) is flat in k at σ/√512. It adds σ²Δx³ to P_N/N̄², or
  Δ² = σ²(kΔx)³/2π², 0.11 at the Nyquist frequency for the suite's
  σ = 0.27. Its height in T depends on the source field, so it does not
  carry over to the runs as a number.
- Averaging 16 substeps lowers σ by 1.5 (λ = L/4) to 2.5 (λ = L), not 4:
  the rays persist between substeps.
- M1 and OTVET with these sparse sources have the T of the every-cell
  case to 4 % (λ = L/4) and 1 % (λ = L).
- Not varied: the source density, the mean photon count per cell (0.1 per
  H atom), `nside_merge`.

### 8.5 Cost

Total wall time of the resolution series to z = 5 on 192 cores (cpu-g2),
from the runs' timers:

| | 128³ | 256³ | 512³ |
|---|---|---|---|
| rays [s] | 2370 | 9003 | 60537 |
| M1 [s] | 571 | 3562 | 32123 |
| OTVET [s] | 572 | 3606 | 32247 |
| rays / M1 | 4.1 | 2.5 | 1.9 |
| ray transport / M1 transport | 10.1 | 3.5 | 2.5 |
| photochemistry, share of the rays' RT | 5 % | 16 % | 22 % |
| mean live rays per cell | 9.3 | 7.8 | 5.0 |
| peak memory, rays / M1 [GB] | 32 / 30 | 60 / 48 | 196 / 130 |

- The rays' cost follows their number, which the sources and the merging
  set and not the grid (33 000–41 000 source cells at every N), while the
  moment transport and the photochemistry scale with N³. The ratio
  therefore falls with N **at a fixed box and source population**; it is
  not a trend with problem size.

### 8.6 The 2026-11-23 follow-up: what was asked and the tools

*Asked by the user on 2026-11-23 (the "Runs to make" A and B of the
assessment in `docs/STATUS.md`). Outputs on klone under
`$RUNS/assess_2026-11-23/`; the B runs as `$RUNS/rtconv_N<N>_rays_<name>`.*

- **A. Analysis of existing outputs** of the late-end 512³ suite (40 Mpc/h,
  78 kpc/h cells, P11, case B; `$RUNS/reion512late{,_caseA,_m1}` and the
  OTVET-type runs through `$RUNS/paper_view`, as the paper's figures):
  A1 the mask/cap test of the Γ excess at k ≈ 5 h/Mpc (§8.7), A2 stacked
  Γ profiles around the sources (§8.8), A3 the photon sink by density on the
  suite and the 39 against 78 kpc/h test (§8.9), A4 T_ΓL(k) against the
  runs' own source field (§8.10).
- **B. Small runs** in the configuration of `rt_convergence.sh` (§8.11).
  New phases of `tools/hyak/rt_convergence.sh`: `cone`
  (`otvet_cone_blend = 0`, the paper's cone), `screen`, `m1o2i0`
  (`moment_order = 2`, `moment_nsub = 6`, `moment_inject = 0`), `otvi0`
  (OTVET, `moment_inject = 0`), and `merge4` (the rays with
  `nside_merge = 4`, the key of PR #43). `rt_convergence_cmp.py` knows the
  new runs; `--ref-f120` makes the f = 120 rays the reference at 256³ as
  at 128³.
- **New tools:** `tools/analysis/gamma_mask_cap.py` (A1) and
  `tools/analysis/gamma_source_transfer.py` (A4);
  `tools/analysis/gamma_profile.py` (A2) is PR #42.
- **No source list exists for these runs.** The snapshots have no
  `Luv.bin` and no `sources.txt`, and the checkpoints that held the halos
  are gone (the scrubbed `restart` directories are empty). The run.log's
  `Nsource` counts source *halos* (`halo_sources.cpp`), 0.52–0.55 million,
  more than the 0.33 million local density maxima of the whole 512³ box,
  so no density threshold reproduces the source cells. A1, A2 and A4 use
  stand-ins, named in each section. A source list would need a rerun with
  `fields = ...,Luv`.

### 8.7 A1: the Γ excess at k ≈ 5 h/Mpc: source cells, proximity zones?

`gamma_mask_cap.py` at the paper's four epochs (the rays' steps 69, 84,
93, 99: z = 6.48, 5.70, 5.24, 4.99, x_V = 0.54, 0.80, 0.96, 1.00), P_Γ of
δ_Γ = Γ/⟨Γ⟩_V − 1 of `gammaHI_avg` with the binning of the paper's figure,
four ways, each applied to every run including the rays:

- **as is**;
- **spike**: every single-cell maximum of the run's own Γ above twice the
  mean of its 6 face neighbours replaced by that mean. This removes the
  injection floor of the moment methods (§7: the current substep's photons
  in the source cell) and any other one-cell spike. 71 000 (rays), 95 000
  (M1) and 83 000–91 000 (OTVET, screen, cone) cells at z = 5.70, with a
  median contrast of 4.0 (rays) and 4.8–6.0 (moments), holding 0.5–1.1 %
  of ΣΓ; 12 000–24 000 cells at z = 4.99;
- **peaks**: the density maxima above 10 times the mean (29 000–39 000, the
  halo centres' stand-in) replaced by the mean of their neighbours;
- **cap**: Γ ≤ 3⟨Γ⟩_V (`rt_suite_figures.py --clip 3`): 10 % of the volume
  (17 % of ΣΓ) at z = 6.48, 2–3 % at 5.70, under 0.5 % after.

P_Γ(method)/P_Γ(rays) at k = 4.9 h/Mpc
([`$RUNS/assess_2026-11-23/gamma_mask_cap/gamma_mask_cap.txt`]):

| z | variant | M1 | OTVET | screen | cone |
|---|---|---|---|---|---|
| 6.48 | as is | 1.00 | 1.51 | 2.93 | 2.02 |
| | spike | 0.73 | 1.10 | 2.60 | 1.77 |
| | peaks | 0.97 | 1.47 | 2.86 | 1.98 |
| | cap | 1.04 | 0.89 | 1.22 | 1.05 |
| 5.70 | as is | 1.07 | 1.60 | 3.23 | 2.12 |
| | spike | 0.76 | 1.15 | 2.80 | 1.85 |
| | peaks | 1.00 | 1.52 | 3.15 | 2.08 |
| | cap | 0.97 | 0.94 | 1.80 | 1.44 |
| 5.24 | as is | 0.85 | 1.92 | 2.43 | 2.01 |
| | spike | 0.59 | 1.58 | 2.15 | 1.78 |
| | cap | 0.74 | 1.27 | 1.74 | 1.64 |
| 4.99 | as is | 0.60 | 3.80 | 2.07 | 1.92 |
| | spike | 0.38 | 3.75 | 1.85 | 1.70 |
| | cap | 0.43 | 2.10 | 1.59 | 1.68 |

(peaks at z = 5.24 and 4.99 within 0.06 of "as is".)

- **The single-cell spikes are part of it, not most of it.** Removing them
  lowers the closures' ratio at k ≈ 5 by 0.2–0.45 before overlap (OTVET
  to 1.10–1.58, the screen to 2.15–2.80, the cone to 1.77–1.85) and M1 to
  0.59–0.76 of the rays (0.38 at z = 4.99): M1's ratio of ≈ 1 at k ≈ 5 is
  its injection floor. At k ≈ 10 the spikes matter more (OTVET 2.2 → 1.3, M1 1.2 → 0.5
  at z = 5.70).
- **The proximity zones carry most of it before overlap.** Capping Γ at
  3⟨Γ⟩_V brings OTVET to 0.9 and the cone to 1.05–1.44 at z = 6.48–5.70;
  the screen keeps 1.2–1.8. The cap also lowers r(k) with the rays at
  k ≈ 5 from 0.95 to 0.44–0.81: the capped cells are where the rays' and
  the closures' small-scale fields agree in phase, so the cap removes the
  shared structure as well as the excess. §8.8 shows the closures' excess
  Γ in the 1–3 cells around dense peaks.
- **The density peaks (halo stand-ins) carry none of it** (≤ 0.07 change):
  the source cells cannot be isolated this way (§8.6).
- **After overlap the excess is not local.** At z = 4.99 OTVET keeps
  3.75× after the spike mask and 2.1× after the cap; its excess is the
  box-scale tensor term of §7 (λ ≈ 2 L).
- **The ranking at k ≤ 2 h/Mpc** (as is, at k = 1.1 h/Mpc: z = 5.70 M1
  0.79, OTVET 1.04, cone 1.41, screen 2.24) survives the spike and peaks
  masks at every epoch (changes ≤ 0.1). With the cap it changes before
  overlap: M1 rises to 1.22–1.28 (the highest at z = 6.48, equal to the
  cone at 5.70) and OTVET becomes the lowest (0.75–0.99), because the rays
  lose more power to the cap than M1 does. At z = 5.24 (screen > OTVET >
  cone > M1) and 4.99 (OTVET > screen > cone > M1, M1 0.08) the ranking
  survives the cap.

### 8.8 A2: stacked Γ profiles around the sources

`gamma_profile.py` (PR #42) at z = 5.97, 5.48 and 4.99 for the six runs
(the rays, rays with case A + RR, M1, OTVET, screen, cone), sources =
density maxima above 100 times the mean (1729–3466 of them; and above 3
times, 123 000–130 000, as a check), Γ(r)/⟨Γ⟩_ion stacked in spherical
shells. Output: `$RUNS/assess_2026-11-23/gamma_profile/{rho100,rho3}`.

Ratio to the rays' profile, group "all", density maxima > 100 (the shells
nearest 1, 2, 3 and 10 cells have mean radii 1.28, 2.23, 3.13, 8.61; src
is the peak cell), and the slope d ln(Γ/⟨Γ⟩_ion − 1)/d ln r over
r = 2.2–8.6 cells:

| z | | src | 1 | 2 | 3 | 10 | slope |
|---|---|---|---|---|---|---|---|
| 5.97 | rays (Γ/⟨Γ⟩_ion) | 80.8 | 14.3 | 6.13 | 4.19 | 2.21 | −1.05 |
| | M1 | 1.81 | 0.94 | 0.97 | 0.92 | 0.84 | −1.30 |
| | OTVET | 2.19 | 1.34 | 1.28 | 1.15 | 1.00 | −1.26 |
| | screen | 2.36 | 1.89 | 1.93 | 1.71 | 1.25 | −1.34 |
| | cone | 1.87 | 1.51 | 1.57 | 1.42 | 1.11 | −1.30 |
| 5.48 | rays | 49.7 | 9.33 | 4.28 | 3.21 | 1.93 | −0.93 |
| | M1 | 1.76 | 0.91 | 0.89 | 0.85 | 0.79 | −1.26 |
| | OTVET | 2.04 | 1.34 | 1.31 | 1.21 | 1.06 | −1.09 |
| | screen | 2.24 | 1.82 | 1.86 | 1.66 | 1.26 | −1.17 |
| | cone | 1.83 | 1.49 | 1.54 | 1.40 | 1.13 | −1.15 |
| 4.99 | rays | 16.1 | 3.63 | 2.09 | 1.77 | 1.32 | −0.90 |
| | M1 | 1.47 | 0.75 | 0.78 | 0.76 | 0.80 | −1.71 |
| | OTVET | 1.86 | 1.76 | 1.79 | 1.61 | 1.32 | −0.97 |
| | screen | 1.68 | 1.39 | 1.41 | 1.28 | 1.12 | −1.04 |
| | cone | 1.64 | 1.32 | 1.32 | 1.19 | 1.05 | −1.13 |

Case A + RR is within 3 % of the rays everywhere.

- **Every moment method has 1.5–2.4 times the rays' Γ in the peak cell**
  (the injection floor, or the photons of nearby sources pooled there).
- **The thin-tensor closures' proximity zones are brighter than the rays'**:
  OTVET 1.15–1.8, the screen 1.3–1.9, the cone 1.2–1.6 times the rays at
  1–3 cells, still 1.0–1.3 at 9 cells; the excess falls as r^−1 to
  r^−1.3, close to the rays' r^−0.9 to r^−1.05, not as 1/r².
- **M1's proximity zones are fainter** (0.75–0.97 at 1–3 cells) and fall
  more steeply (r^−1.3 to r^−1.7).
- With this and §8.7, the closures' excess at k ≈ 5 h/Mpc is mostly the
  extra Γ within a few cells of the dense peaks; the peak cells themselves
  (one cell each) add white power that matters at k ≳ 10 h/Mpc.
- The density maxima > 3 (123 000–130 000) include many peaks outside the
  ionised gas; their excess over ⟨Γ⟩_ion is negative at r ≥ 2 cells at
  z = 5.97, so the slopes there are not defined. Their ratios to the rays
  at z = 5.48–4.99 are smaller (M1 0.93–0.96, the closures 1.01–1.28 at
  1–10 cells) with the same order of the methods.

### 8.9 A3: the photon sink by density

`tools/analysis/absorber_budget.py` (`docs/absorbers_closures.md` §3),
with exact bins δ < 10, 10–50, 50–100, 100–1000, > 1000 (a wrapper,
`$RUNS/assess_2026-11-23/absorber_budget/scripts/`). With P11 on, every
photoionisation removes its photon, so the tool's "removed" equals the
photoionisations P = Γ n_HI V; but P from `gammaHI_avg` times the
instantaneous n_HI over-counts in dense cells that cycle within a step
(it exceeds the emission at 39 kpc/h), so **only the recombinations R are
quoted**.

**The late-end suite** (z = 5.97, 5.48, 5.24, 4.99):

| | R(δ > 100)/rays | R total/rays | x_HI,M(δ > 100) |
|---|---|---|---|
| rays | 1 | 1 | 0.149, 0.135, 0.121, 0.098 |
| M1 | 0.81, 0.83, 0.84, 0.86 | 0.96–0.97 | 0.250, 0.233, 0.214, 0.185 |
| OTVET | 0.87, 0.91, 0.96, 0.98 | 0.98–0.99 | 0.210, 0.171, 0.122, 0.053 |
| cone | 0.94, 0.97, 0.96, 0.96 | 0.97–0.98 | 0.140, 0.111, 0.095, 0.075 |

- The gas above 100 times the mean (0.003–0.008 % of the volume) holds
  22 % (z = 5.97) to 37 % (z = 4.99) of the rays' recombinations.
- **M1 leaves the dense gas more neutral and recombines 14–19 % less
  there**; OTVET and the cone 2–13 % and 3–6 % less. The box totals differ
  by 1–4 %. The same sign as in the refined 128³ budget runs (M1 delivers
  fewer photons to the densest cells than the rays).
- The in-flight reservoir grows from 1.1–1.4 steps' emission at z = 5.97
  to 5.2–5.6 at z = 4.99 for every method, as in §3.1 of that document.

**39 against 78 kpc/h** (`rtconv_N512_*` against `rtconv_N256_*`,
20 Mpc/h; §4 (b) of `docs/absorbers_closures.md`, run now). Matched in
x_V (0.53–0.84 at 512³, z = 5.99–4.97; 0.57–0.79 at 256³, z = 6.40–5.74):

| | 256³ | 512³ |
|---|---|---|
| rays: R(δ > 100)/ṅ | 0.07–0.11 | 0.32–0.38 |
| rays: R(δ > 100)/R | 0.17–0.23 | 0.44–0.55 |
| rays: x_HI,M(δ > 100) | 0.17–0.20 | 0.29–0.34 |
| M1: R(δ > 100)/rays | 0.77–0.83 | 0.87–0.90 |
| OTVET: R(δ > 100)/rays | 0.86–0.91 | 0.89–0.94 |
| M1: x_HI,M(δ > 100) | 0.27–0.29 | 0.33–0.39 |

- **Halving the cell size multiplies the dense-gas sink by 3.5–4.4 for
  every method**: half of the rays' recombinations are in gas above 100 times the
  mean at 39 kpc/h, a fifth at 78 kpc/h. This is why the 512³ runs reionize
  later (§8.2).
- **The moment methods' deficit in the dense sink shrinks with
  resolution**, from 17–23 % (M1) and 9–14 % (OTVET) to 10–13 % and
  6–11 %. It does not grow, as Wu et al. 2021's mechanism (M1 ionizing
  resolved absorbers more easily) would make it.
- Tables: `$RUNS/assess_2026-11-23/absorber_budget/{late512,rtconv256,rtconv512}/summary.txt`
  and `rtconv_pair.txt`.

### 8.10 A4: T_ΓL(k) against the runs' own source field

`gamma_source_transfer.py` for the rays, M1 and OTVET at the paper's four
epochs: T = (P_Γ/P_L)^½ with δ_L of a stand-in source field, against
arctan(kλ)/(kλ) for each snapshot's λ_mfp (`igm_stats.py`, sight lines
from ionised cells: 4.6, 9.2, 28–34 and 74–92 cMpc/h at the four epochs).

**How the source field was built:** the local maxima (3³, periodic) of
the run's own gas density above 10 times the mean (29 000–40 000 cells),
each weighted by the gas mass of its 3³ neighbourhood (a proxy for the halo
mass that the abundance-matched luminosity rises with; an unweighted
version is in the table file). Not the code's sources (§8.6): its errors
enter P_L and the cross spectrum, and r(Γ, L) measures how well Γ follows
it.

T(k)/T(k_min) (k_min = 0.157 h/Mpc) against the same ratio of
arctan(kλ)/(kλ), and r(Γ, L):

| z | k [h/Mpc] | rays | M1 | OTVET | exact | r: rays, M1, OTVET |
|---|---|---|---|---|---|---|
| 6.48 | 0.49 | 0.25 | 0.19 | 0.23 | 0.59 | 0.85, 0.76, 0.86 |
| | 1.07 | 0.11 | 0.09 | 0.11 | 0.32 | 0.80, 0.55, 0.77 |
| | 4.9 | 0.038 | 0.037 | 0.048 | 0.077 | 0.71, 0.69, 0.72 |
| 5.70 | 0.49 | 0.18 | 0.15 | 0.18 | 0.45 | 0.88, 0.59, 0.90 |
| | 1.07 | 0.081 | 0.074 | 0.092 | 0.22 | 0.75, 0.43, 0.80 |
| | 4.9 | 0.029 | 0.031 | 0.041 | 0.051 | 0.70, 0.68, 0.74 |
| 5.24 | 0.49 | 0.18 | 0.19 | 0.28 | 0.35 | 0.81, 0.22, 0.91 |
| | 1.07 | 0.084 | 0.093 | 0.14 | 0.17 | 0.75, 0.33, 0.87 |
| 4.99 | 0.49 | 0.36 | 0.33 | 0.41 | 0.33 | 0.80, 0.31, 0.96 |
| | 1.07 | 0.17 | 0.089 | 0.20 | 0.15 | 0.81, 0.57, 0.93 |
| | 4.9 | 0.059 | 0.078 | 0.070 | 0.034 | 0.75, 0.71, 0.84 |

- **During reionization (z = 6.48, 5.70) T falls 2–3 times faster than
  arctan(kλ)/(kλ) for every method** at k = 0.5–1 h/Mpc: the Γ field there
  is the ionised/neutral pattern, not the linear response to the sources
  in a medium of one λ. The three methods agree with each other to
  10–25 % in T.
- **After overlap the rays follow the exact form** (λ ≈ 1.8 L, kλ > 10:
  T ∝ 1/k, the normalised T within 7–23 % of it at k = 0.5–2 h/Mpc),
  **OTVET follows it with a higher amplitude** (T 1.9–2.0 times the
  rays', r = 0.91–0.96) and **M1 falls below it** (T 0.3–0.4 of the rays'
  at k = 1–2 h/Mpc) and
  decorrelates from the sources (r = 0.2–0.6 at k ≤ 1 h/Mpc). The same
  as the uniform test of §7 at λ ≈ 2.5 L.
- At k ≳ 5 h/Mpc T flattens above the exact form for every method (the
  stand-in's shot noise and the proximity zones).
- Table: `$RUNS/assess_2026-11-23/gamma_source_transfer/gamma_source_transfer.txt`.

### 8.11 B: small runs

*Run on klone 2026-11-23/25 (`ckpt-g2`, as the group's `cpu-g2` cores
were taken). The binary is `main` at 833c16f (with #37 and #40); the
`nside_merge = 4` runs use the binary of PR #43. Same ICs, sources and
outputs as the series of §8.1–8.2 (`tools/hyak/rt_convergence.sh`, phases
`cone`, `screen`, `m1o2i0`, `otvi0`, `merge4`).*

| run | what | N | state |
|---|---|---|---|
| `rtconv_N<N>_rays_cone` | the paper's cone, `otvet_cone_blend = 0` | 128, 256, 512 | done (512³ to z = 4.99, as far as the 512³ series) |
| `rtconv_N<N>_rays_screen` | the screen | 128, 256, 512 | done (likewise) |
| `rtconv_N<N>_rays_m1_o2_inj0` | M1, `moment_order = 2`, `moment_inject = 0` | 128, 256 | done |
| `rtconv_N<N>_rays_otvet_inj0` | OTVET, `moment_inject = 0` | 128, 256 | done |
| `rtconv_N256_rays_f64_m4` | the rays with `nside_merge = 4`, f = 64 | 256 | done |
| `rtconv_N256_rays_f15_m4` | likewise, f = 15 | 256 | failed during step 48 (the last is 49): ray pool overflow (`Nray_max = 251658240`, 15 × 256³); not rerun |

The comparison (`rt_convergence_cmp.py --runs $RUNS --res 128,256
--ref-f120 --merge4`, and `--res 512` for the 512³ group, then
`rt_convergence_fig.py`; job `$RUNS/assess_2026-11-23/rtconv_B/cmp2.sh`,
output in `fig2/` and `fig512/` there) takes the f = 120 rays of the same N
as the reference at both N and pairs snapshots in x_HII,V (after overlap
in z), as in §8.2. Full table, every run and the histories:
[`figures/rt_convergence_B.txt`](figures/rt_convergence_B.txt).

**P_Γ(run)/P_Γ(rays f = 120) at k = 1, 2, 4, 8 h/Mpc, 256³** (r(k) is
0.94–1.00 for every OTVET-type run at every k ≤ 8 and epoch; the
reference x_V is 0.571, 0.787, 0.918, then z = 4.96):

| run | x_V ≈ 0.57 | ≈ 0.79 | ≈ 0.92 | after overlap |
|---|---|---|---|---|
| OTVET (§8.2) | 1.06 1.28 1.50 1.95 | 1.17 1.33 1.61 2.09 | 1.66 1.98 2.14 2.64 | 9.90 9.42 8.51 7.40 |
| OTVET inject 0 | 0.94 1.00 0.92 0.78 | 1.00 0.98 0.95 0.83 | 1.42 1.54 1.38 1.16 | 9.54 8.73 7.24 5.39 |
| cone (blend 0) | 1.14 1.35 1.74 2.19 | 1.09 1.25 1.65 2.12 | 1.28 1.42 1.77 2.30 | 1.27 1.42 1.75 2.26 |
| screen | 1.22 1.76 2.27 2.77 | 1.35 1.86 2.35 2.90 | 1.56 2.29 2.64 3.24 | 1.85 2.13 2.26 2.44 |
| M1 (§8.2) | 0.90 0.96 0.99 1.10 | 0.71 0.80 0.94 1.03 | 0.79 0.94 1.06 1.16 | 0.17 0.36 0.60 0.75 |
| M1 order 2 (§9) | 1.00 1.18 1.40 1.56 | 0.80 1.06 1.36 1.55 | 0.85 1.24 1.55 1.76 | 0.32 0.56 0.84 1.09 |
| M1 inject 0 (§8.2) | 0.79 0.74 0.54 0.31 | 0.55 0.53 0.48 0.29 | – | 0.08 0.16 0.24 0.18 |
| M1 order 2, inject 0 | 0.92 1.03 1.00 0.72 | 0.72 0.87 0.95 0.73 | 0.76 0.99 1.06 0.81 | 0.23 0.41 0.52 0.46 |

(–: no snapshot of the run near that x_V.) r(k) at k = 1, 2, 4 h/Mpc of
the M1 runs at 256³ before overlap: M1 0.81–0.86, 0.85–0.87, 0.95–0.96;
order 2 0.79–0.84, 0.74–0.77, 0.82–0.85; inject 0 0.83, 0.81–0.82,
0.91–0.93; order 2 with inject 0 0.76–0.82, 0.67–0.71, 0.72–0.77 (after
overlap 0.76, 0.66, 0.76).

**128³, the same k** (reference x_V 0.578, 0.751, 0.855, then z = 4.93):

| run | x_V ≈ 0.58 | ≈ 0.75 | ≈ 0.86 | after overlap |
|---|---|---|---|---|
| OTVET | 1.20 1.50 2.08 2.56 | 1.43 1.78 2.32 2.71 | 1.79 2.20 2.82 2.93 | 35.4 34.1 26.3 11.9 |
| OTVET inject 0 | 1.03 1.05 0.98 0.43 | 1.23 1.22 1.00 0.47 | 1.55 1.58 1.40 0.58 | 34.2 31.8 22.2 7.02 |
| cone (blend 0) | 1.32 1.73 2.44 2.59 | 1.38 1.80 2.42 2.51 | 1.49 1.98 2.70 2.58 | 1.42 2.00 2.53 2.29 |
| screen | 1.34 1.93 2.80 3.20 | 1.52 2.16 2.91 3.25 | 1.73 2.48 3.37 3.45 | 1.93 2.44 2.68 2.41 |
| M1 | 0.91 0.93 1.12 1.47 | 0.83 0.84 1.09 1.41 | 0.83 0.92 1.22 1.57 | 0.12 0.33 0.71 1.11 |
| M1 order 2 | 0.94 1.14 1.47 1.91 | 0.83 1.02 1.19 1.78 | 0.93 1.20 1.69 2.13 | 0.15 0.33 0.65 1.35 |
| M1 inject 0 | 0.76 0.60 0.38 0.09 | 0.68 0.51 0.32 0.09 | 0.70 0.58 0.39 0.10 | 0.06 0.13 0.17 0.05 |
| M1 order 2, inject 0 | 0.83 0.88 0.77 0.33 | 0.73 0.80 0.75 0.32 | 0.81 0.93 0.87 0.36 | 0.11 0.20 0.22 0.16 |

r(k) at k = 1, 2, 4 h/Mpc of the M1 runs at 128³: M1 0.86–0.89, 0.89–0.93,
0.97–0.98; order 2 0.75–0.79, 0.70–0.76, 0.86–0.87; order 2 with inject 0
0.71–0.74, 0.58–0.65, 0.72–0.78 before overlap (after overlap 0.65, 0.51,
0.59).

**512³, the same k, against the 512³ rays (f = 15, the largest budget at
512³; at 256³ f = 15 is within 2 % of f = 120 at k ≤ 2 h/Mpc up to
x ≈ 0.8 and 5 % at x ≈ 0.92, §8.2).** The
512³ series stops at z ≈ 4.97 before overlap (the rays at x_V = 0.837).
The cone and screen are behind the rays and OTVET there (x_V = 0.799 and
0.793 at z = 4.99, OTVET 0.838), so the pairing in x_V is loose: the run's
x_V is given beside each row.

| run | x_V ≈ 0.59 (rays, z = 5.68) | ≈ 0.75 (z = 5.19) | ≈ 0.84 (z = 4.97) |
|---|---|---|---|
| OTVET | 0.86 0.99 1.18 1.73 (0.568) | 1.02 1.12 1.26 1.69 (0.727) | 0.97 1.05 1.24 1.63 (0.838) |
| cone (blend 0) | 0.77 0.92 1.06 1.58 (0.615) | 1.10 1.27 1.44 1.90 (0.702) | 1.19 1.31 1.54 2.08 (0.799) |
| screen | 0.91 1.23 1.51 2.12 (0.609) | – | 1.72 2.16 2.51 3.32 (0.793) |
| M1 | 0.78 0.78 0.87 0.99 (0.598) | 0.64 0.71 0.77 0.80 (0.774) | 0.61 0.69 0.74 0.77 (0.865) |

r(k) at k ≤ 4 is 0.95–0.99 for OTVET, the cone and the screen.

*B1, the cone without the blend and the screen.*
- The cone has 1.1–1.4× the rays' power at k = 1–2 and 1.7–2.3× at
  k = 4–8 at 256³, and about the same at every epoch, after overlap
  included (r ≥ 0.96). Before overlap that is OTVET's level at k ≤ 2
  (higher at x ≈ 0.57, lower at x ≈ 0.92); after overlap OTVET is 7–10×
  and the cone stays at 1.3–2.3×.
- The screen is above the cone everywhere: 1.2–2.3× at k = 1–2 and
  2.3–3.2× at k = 4–8 (256³). Ranking at k ≤ 2, closest to the rays first:
  before overlap cone ≈ OTVET < screen; after overlap cone < screen ≪
  OTVET. The late-end 512³ suite (40 Mpc/h, §8.7, k = 1.1 h/Mpc) has the
  same order after overlap and OTVET < cone < screen before it.
- From 128³ to 256³ both come down, more at large k before overlap (cone
  at k = 4: 2.4–2.7 → 1.7–1.8; screen 2.8–3.4 → 2.3–2.6) and at k = 1–2
  after overlap (cone 1.42/2.00 → 1.27/1.42).
- At 512³ (before overlap only) the cone's excess keeps falling at
  k = 4–8 (1.1–1.5 and 1.6–2.1, from 1.7–1.8 and 2.1–2.3 at 256³) and is
  1.1–1.3× at k = 1–2 from x ≈ 0.70, as at 256³; at x ≈ 0.6 it is 0.8–0.9×.
  The screen falls at x ≈ 0.6 (0.9–2.1×), but at x ≈ 0.8 it is 1.7–3.3×,
  no lower than at 256³ (1.4–2.9× at x ≈ 0.79, 1.6–3.2× at 0.92). At
  k ≤ 2 the cone is at or below OTVET at x ≈ 0.6 and above it from
  x ≈ 0.7, and the screen is highest: OTVET < cone < screen from x ≈ 0.7,
  as in the late-end 512³ suite before overlap. The 512³ runs have no after-overlap
  snapshot, so the after-overlap ratios are known only at 128³ and 256³.

*B2, M1 with `moment_order = 2` and `moment_inject = 0`.* The two changes do not cancel each other's faults. Injection
after transport removes M1's small-scale excess as it does at first
order (k = 8: 0.32–0.36, k = 16: 0.04–0.05 of the rays), and order 2
lifts k = 1–4 from M1 inject 0's 0.32–0.76 to 0.73–0.93. But the
correlation with the rays is the lowest of any run (r = 0.58–0.65 at
k = 2 before overlap, 0.51 after), lower than either change alone, and
after overlap the large-scale deficit of every M1 run stays
(0.11–0.22 at k = 1–4). 256³ says the same: before overlap k = 1–4 is
0.72–1.06 (order 2 alone 0.80–1.55, inject 0 alone 0.48–0.79) and
k = 8 is 0.72–0.81 (order 2 1.55–1.76, inject 0 0.29–0.31), the closest
amplitudes of the M1 runs; but r = 0.67–0.71 at k = 2 is again the lowest
(M1 0.85–0.87), and after overlap it has 0.23–0.52 of the rays' power at
k = 1–4 (M1 0.17–0.60).

*B3, OTVET with `moment_inject = 0`.* Before overlap it removes OTVET's
excess at k ≥ 2: at 256³, 0.92–1.00 at k = 2–4 and 0.78–0.83 at k = 8 at
x ≈ 0.57–0.79 (OTVET 1.28–1.61, 1.95–2.09), and the k = 1–2 power falls to
the rays' level (0.94–1.00). So OTVET's small-scale excess before overlap
is made by the injection into the source cells and their neighbours, not
by the closure. That fits A1 (§8.7), where masking the single-cell
spikes removed only part of the excess: the injection also raises the
source cells' neighbours. Near overlap (x ≈ 0.92) it keeps 1.4–1.5× at
k = 1–2. After overlap it changes little at k = 1–2 (8.7–9.5× against
9.4–9.9×) and lowers k = 4–8 from 7.4–8.5× to 5.4–7.2×: OTVET's
box-scale excess there is the closure's. r(k) is unchanged (≥ 0.94). At 128³ it falls far below the rays at k ≥ 8
(0.43–0.58 at k = 8, 0.01–0.03 at k = 16), as M1 inject 0 does.

*B4, the rays with `nside_merge = 4`.* Only f = 64 finished. Before
overlap it agrees with the f = 120 rays to 1–3 % in P_Γ at k ≤ 2 h/Mpc
(8 % at k = 0.5 at x ≈ 0.92; r = 1.00), a little worse than f = 64
without it (0.4–1.5 %).
After overlap it loses large-scale power: 0.61, 0.77, 0.91 of the
reference's P_Γ at k = 0.3, 0.5, 1 h/Mpc (f = 64 without it: 1.06, 0.99,
1.02), r = 0.97–0.99, median Γ of the ionised cells within 1 %. It keeps
more rays, not fewer: 6.7e8 active at the peak against 4.5e8 for f = 64
(1.5×). That is why f = 15 overflowed its pool (2.4e8 of 15 × 256³ =
2.5e8 during step 48). To finish, it would need a larger pool,
`nray_max_factor` ≈ 20 for some margin: 1.5 × the peak of the f = 15 run
without it (1.7e8) is 15.2 × 256³. The
f = 64 run took 3.3 h against 5.1 h for f = 64 without it, on `ckpt-g2`
nodes of different types and with restarts, so that is not a timing
comparison. As run here, `nside_merge = 4` buys no accuracy, costs memory
and changes the after-overlap large-scale Γ by 10–40 %.

### 8.12 The ray pool in the paper's box: `reion512late` with `nray_max_factor = 64`

*Asked by the user on 2026-12-01. The paper's Rays reference,
`$RUNS/reion512late` (512³, 40 Mpc/h, case B, f6 = 0.10, binary
`$RUNS/rt_late512_bin2` of 6658086), has a pool of 15 rays per cell; the
original code's is 64. §8.1 found, at 256³ in a 20 Mpc/h box, that the
pool matters only after overlap (1.20 of the reference P_Γ at
k = 0.3 h/Mpc for f = 15, within 10 % at k ≥ 0.5). This subsection tests
that in the paper's own box: the same run with `nray_max_factor = 64` and
nothing else changed. Scripts, logs and frozen binaries:
`$RUNS/rayf64/`. **State: done 2026-12-03.** Data:
`docs/figures/ray_pool_f64_512.txt`.*

**Result.** In the paper's box the pool does not matter at the level of
anything the paper compares. With 64 rays per cell instead of 15:

- the history moves by Δz = −0.001 at every x_V from 0.1 to 0.999 (the
  closures: +0.01 to +0.13), max |Δx_V| = 0.0005;
- P_Γ is within 4 % and r(k) ≥ 0.988 at all four epochs for k = 0.16–10
  h/Mpc (the closures: 0.12–7.4 times the Rays' power);
- the median Γ of the ionised cells is within 2 %, the mean free path
  within 2.5 % before overlap and 3–4 % longer after it, the 84–16 %
  width of τ_eff within 1 %, the low tail of the Γ PDF at z = 4.99 within
  1 % and the neutral volume fraction there within 3 %.

**The paper's footnote** ("it affects the Γ_HI power spectrum only after
overlap, where our pool gives 20 % more power than a pool eight times
larger at the box scale and agrees to within 10 % at k ≥ 0.5 h/Mpc")
describes the 256³ test in the 20 Mpc/h box (§8.1), and against this run:

- *"within 10 % at k ≥ 0.5"* holds with room: within 4 % at every epoch.
- *"20 % more power at the box scale after overlap"* is not seen in the
  paper's box. After overlap the pool of 15 has 0.98–0.99 of the power of
  the pool of 64 at k = 0.16–0.3 h/Mpc. The 256³ test gives 1.20 / 1.06 =
  1.13 for the same pair of pools at k = 0.3, which is the fundamental
  mode of that box.
- *"only after overlap"*: no epoch stands out. The largest systematic
  difference is before overlap, at x_V = 0.54: the pool of 15 has 4 %
  more power at k ≥ 1 h/Mpc (1 % at x_V = 0.80 and 0.96, 1–2 % after
  overlap).

So the footnote overstates the pool's effect on the paper's own run; a
statement that fits this test is "a pool four times larger changes the
Γ_HI power spectrum by at most 4 % at any epoch". The paper is not
changed (the user's instruction); this is for the user to decide.
Not tested: a pool of 120 at 512³ (the footnote's "eight times larger");
at 256³ going from 64 to 120 moved P_Γ by 6 % at k = 0.3 after overlap.

**Ray statistics of both runs** (from `run/Log/ray.log` by
`$RUNS/rayf64/ana/raystats.py`, the Slurm logs and `sacct`):

| | `reion512late`, f = 15 | `reion512late_f64`, f = 64 |
|---|---|---|
| pool, `Nray_max` = f · 512³ | 2.013 · 10⁹ | 8.590 · 10⁹ |
| live rays, high-water (at the end, z = 4.99) | 1.536 · 10⁹ = 0.763 of the pool | 3.910 · 10⁹ = 0.455 of the pool |
| live rays per cell at z = 9, 7, 6, 5 | 6.5, 9.0, 10.3, 11.4 | 21.1, 24.0, 26.5, 29.1 |
| pool half full | z = 7.95 (x_V = 0.22) | never |
| first merge | z = 11.8 (RT substep 356 of 4751) | z = 11.0 (substep 478 of 4750) |
| substeps with merging | 92 % | 90 % |
| casts, merges, splits (totals) | 5.72 · 10¹², 7.44 · 10¹¹, 6.31 · 10¹¹ | 1.51 · 10¹³, 1.60 · 10¹², 1.90 · 10¹² |
| pool guard (F3): split limited, merging forced | 0, 0 substeps | 0, 0 substeps |
| peak RSS | 498 GB | 735 GB |
| wall time, one cpu-g2 node, 192 threads | 20:59 h (RT 14.2 h, output 4.1 h) | 45:33 h (RT 32.0 h, output 10.8 h) |

The pool of 64 carries 2.5–3.3 times the rays of the pool of 15 and
traces 2.6 times the ray segments. The feasibility estimates below held
(live rays 3.9 · 10⁹ against 4.0 · 10⁹ estimated, 735 GB against 750,
45.6 h against 46–48). Neither run reached the pool guard. Merging does not wait for a full
pool: the merge and split thresholds are quantiles of the pool (rays
outside the brightest quarter of the pool merge, only the brightest half
may split; §8, `calc_ngam_ray`), so the pool size sets how hard the rays
are merged from z = 11.8 on.

**The code.** A pool of 64 · 512³ = 8.59 · 10⁹ rays is above the 2³¹ of
the serial solver's int32 links. The build option `RADRAY_RAY_LINK64`
(PR #51, `docs/parallel.md` §4.1) makes the links int64 (96 B per ray
instead of 88); the default build is unchanged. Both builds reproduce
`reion512late` bit for bit over its first 36 steps (to z = 10.12, merging
since step 30; `$RUNS/rayf64/check15_build{,64}/`). The f = 64 run uses
the frozen 64-bit binary `$RUNS/rayf64/bin_build64/radhydro` (2456dcc,
the build settings of `rt_late512_bin2`).

**Feasibility** (estimated before submitting):

| | estimate | from |
|---|---|---|
| live rays at the end | 4.0 · 10⁹ (0.47 of the pool); at most 5.2 · 10⁹ | the 256³ runs of §8.1: 10.1, 17.5, 26.5, 41.3 live rays per cell at the end for f = 15, 32, 64, 120; the f = 15 run here has 11.4 |
| peak RSS | 750 GB (715–855); 1190 GB with the pool full | 363 GB without rays (498 GB − 1.536 · 10⁹ × 88 B) + 96 B per ray; the nodes have 1.5 TB; requested 1200 GB |
| wall time | 46–48 h | the 256³ f = 64 run took 2.0× the f = 15 one in total; RT 14.2 h × 2.6 + the rest |
| checkpoint | 460 GB at the end, two while one is written | 70 GB + 96 B per ray |
| outputs | 102 GB | as `reion512late` |
| disk (2026-12-01 17:00) | `/gscratch/astro` 1.2 TB free (97 %), `/gscratch/scrubbed` 4.9 TB free (97 %) | `df`, `hyakstorage` |

f = 64 fits in one node's memory and in about two days. The checkpoints
do not fit safely on `/gscratch/astro` (two of them would take the group
to 99.5 %), so they go to
`/gscratch/scrubbed/mcquinn/reion512late_f64/restart` through the
`run/restart` symlink, as `reion512late`'s did. They are needed only
while the run lasts. Nothing was deleted.

**The run.** `$RUNS/reion512late_f64`: `params.txt` is `reion512late`'s
with the one line `nray_max_factor = 64` (`diff` shows only that line),
`ics` is the same symlink (`hmf512_40mpc_r2/ics`). The output schedule is
therefore the original's: `zdata1 = 15 7 6.5 6.25 6 5.75 5.5 5.25 5` with
`fields_at_data1 = 1`, which gave `reion512late` its cubes at steps 23,
62, 69, 74, 79, 84 (z = 5.695, the `zdata1 = 5.75` output), 88, 93 and 99.
Made and submitted by `$RUNS/rayf64/make_run.sh submit` (from the worktree
`ray-link64`, `tools/hyak/reion_production.slurm`, `--exclusive -c 192
--mem=1200G --time=4-00:00:00`): job 43686338, submitted 2026-12-01 17:00.
The job resumes from the newest checkpoint when resubmitted with the same
command; klone has a maintenance on 2026-12-08 09:00.

Job 43686338 ended 2026-12-03 14:40 with exit 0 and all nine cube steps.
Its checkpoints on scrubbed are no longer needed.

**The comparison** (`$RUNS/rayf64/ana/regen_f64.sh`, job 43781684: the
commands that make the paper's data, with `rays_f64` appended to the run
list; outputs under `$RUNS/rayf64/ana/`, nothing written into the run
directories or the paper's repository). "f64 / f15" is the pool of 64
over the paper's Rays; the closure columns are the same quantity for the
paper's runs, over the same reference.

*History.* z at which x_V first reaches a value, difference from the
paper's Rays:

| x_V | 0.10 | 0.25 | 0.50 | 0.75 | 0.90 | 0.95 | 0.99 | 0.999 |
|---|---|---|---|---|---|---|---|---|
| Rays (f = 15), z | 10.023 | 7.744 | 6.619 | 5.844 | 5.440 | 5.289 | 5.105 | 4.992 |
| f = 64 − f = 15 | −0.001 | −0.001 | −0.001 | −0.001 | −0.001 | −0.001 | −0.001 | −0.001 |
| M1 − Rays | +0.013 | +0.008 | +0.012 | +0.032 | +0.038 | +0.049 | +0.090 | +0.131 |
| OTVET − Rays | −0.007 | −0.015 | +0.001 | +0.020 | +0.033 | +0.046 | +0.060 | +0.070 |
| Screen − Rays | +0.001 | +0.001 | +0.023 | +0.050 | +0.063 | +0.076 | +0.098 | +0.111 |
| Cone − Rays | −0.004 | −0.003 | +0.009 | +0.027 | +0.034 | +0.037 | +0.036 | +0.022 |
| Rays case A + RR − Rays | +0.053 | +0.041 | +0.028 | +0.029 | +0.021 | +0.019 | +0.017 | +0.014 |

Over the snapshots max |Δx_V| = 0.0005 and max |Δx_M| = 0.0004 (the
closures: 0.013–0.024 and 0.011–0.021).

*Median Γ_HI of the ionised cells (x_HI < 0.01) and mean free path*
(1/e distance from ionised starting points), f64 / f15:

| z (x_V) | 6.93 (0.42) | 6.48 (0.54) | 6.23 (0.62) | 5.97 (0.71) | 5.70 (0.80) | 5.48 (0.88) | 5.24 (0.96) | 4.99 (1.00) |
|---|---|---|---|---|---|---|---|---|
| median Γ, f = 15 [10⁻¹³ s⁻¹] | 0.823 | 0.844 | 0.825 | 0.823 | 0.874 | 1.122 | 1.638 | 2.873 |
| median Γ, f64 / f15 | 0.995 | 1.021 | 0.983 | 0.986 | 1.002 | 1.002 | 1.001 | 0.996 |
| λ_mfp, f = 15 [pMpc] | 0.554 | 0.846 | 1.04 | 1.35 | 1.95 | 3.08 | 6.36 | 17.6 |
| λ_mfp, f64 / f15 | 0.988 | 0.979 | 1.006 | 1.010 | 0.989 | 1.003 | 1.009 | 1.043 |
| λ_mfp, closures / Rays | 1.00–1.07 | 0.99–1.05 | 0.98–1.08 | 0.97–1.06 | 0.96–1.07 | 1.02–1.07 | 1.07–1.27 | 1.04–1.21 |

The closures' median Γ is 0.73–1.01 of the Rays' before overlap and
0.93–1.03 at z = 4.99 (`igm_stats.py` rows of the data file).

*P(k) of δ_Γ: ratio to the paper's Rays and r(k) with it:*

| epoch | | k = 0.3 | 0.5 | 1 | 2 | 5 | 8 h/Mpc | min r(k), k ≤ 8 |
|---|---|---|---|---|---|---|---|---|
| x_V = 0.54 (z = 6.48) | f64 / f15 | 1.00 | 0.99 | 0.97 | 0.96 | 0.96 | 0.96 | 0.999 |
| | closures | 0.64–0.95 | 0.63–1.10 | 0.75–1.53 | 0.75–2.13 | 0.86–2.59 | 0.87–2.73 | 0.68–0.98 |
| x_V = 0.80 (z = 5.70) | f64 / f15 | 1.00 | 0.99 | 0.99 | 0.99 | 0.99 | 0.99 | 0.997 |
| | closures | 0.90–1.10 | 0.66–1.28 | 0.85–2.16 | 0.79–2.63 | 0.98–2.89 | 0.99–2.95 | 0.60–0.97 |
| x_V = 0.96 (z = 5.24) | f64 / f15 | 1.01 | 0.98 | 0.99 | 0.99 | 0.99 | 0.99 | 0.995 |
| | closures | 0.30–1.36 | 0.44–1.22 | 0.50–1.78 | 0.50–2.11 | 0.83–2.25 | 0.88–2.26 | 0.34–0.95 |
| after overlap (z = 4.99) | f64 / f15 | 1.01 | 0.96 | 0.99 | 0.98 | 0.99 | 0.99 | 0.988 |
| | closures | 0.52–7.4 | 0.28–3.6 | 0.12–3.9 | 0.18–3.8 | 0.57–3.4 | 0.70–3.1 | 0.34–0.93 |

("closures": M1, OTVET, Screen and Cone; the last column is each run's
own minimum over the six k.) Over all bins to k = 10 h/Mpc the f64 / f15
ratio spans 0.958–1.005, 0.986–1.003, 0.977–1.010 and 0.959–1.036 at the
four epochs. At the two box-scale bins, k = 0.16 and 0.22 h/Mpc, it is
1.00–1.02 at every epoch. The 4 % at x_V = 0.54 is a smooth deficit of
the larger pool at k ≥ 1; the ±4 % after overlap are single bins at
k = 0.3–0.5. Case A with recombination radiation, for scale, has
0.87–0.96 of the Rays' power.

*P(k) of x_HII*, f64 / f15: 1.00 at k ≤ 1 and 1.01–1.02 at k = 2–8 h/Mpc
at x_V = 0.54, 0.80 and 0.96, with r ≥ 0.976 (the closures: 0.34–1.16,
r down to 0.09). After overlap, where x_HII's power is that of the last
neutral gas: 1.04–1.05 at k < 0.5, 1.03–1.04 at k = 0.5–2, r ≥ 0.981.

*Γ PDF after overlap (z = 4.99), volume fractions:*

| | Γ/⟨Γ⟩ < 0.1 | < 0.32 | < 0.5 | > 2 | > 3.2 | neutral volume, 1 − x_V |
|---|---|---|---|---|---|---|
| Rays, f = 15 | 1.19 · 10⁻³ | 2.07 · 10⁻³ | 3.26 · 10⁻³ | 2.66 · 10⁻³ | 5.3 · 10⁻⁴ | 7.8 · 10⁻⁴ |
| Rays, f = 64 | 1.20 · 10⁻³ | 2.08 · 10⁻³ | 3.28 · 10⁻³ | 2.51 · 10⁻³ | 5.2 · 10⁻⁴ | 7.9 · 10⁻⁴ |
| Cone | 6.3 · 10⁻⁴ | 1.37 · 10⁻³ | 2.55 · 10⁻³ | 3.57 · 10⁻³ | 7.8 · 10⁻⁴ | 2.8 · 10⁻⁴ |
| M1 | 4 · 10⁻⁵ | 5 · 10⁻⁵ | 5 · 10⁻⁵ | 5.9 · 10⁻⁴ | 2.4 · 10⁻⁴ | 4 · 10⁻⁵ |
| OTVET | 1 · 10⁻⁵ | 1 · 10⁻⁵ | 1 · 10⁻⁵ | 1.61 · 10⁻² | 2.4 · 10⁻³ | 3 · 10⁻⁵ |
| Screen | 1 · 10⁻⁵ | 1 · 10⁻⁵ | 1 · 10⁻⁵ | 5.0 · 10⁻³ | 9.8 · 10⁻⁴ | 3 · 10⁻⁵ |

The low tail, which is where the Rays differ most from the closures, is
the same for the two pools to 1 %. The high tail (Γ > 2⟨Γ⟩) has 6 % less
volume with the larger pool. The quantiles of log Γ/⟨Γ⟩ agree to 0.01
dex.

*84–16 % width of τ_eff over 50 Mpc/h* (τ rescaled to the observed mean
flux; joined segments):

| z | 5.97 | 5.70 | 5.48 | 5.24 | 4.99 |
|---|---|---|---|---|---|
| Rays, f = 15 | 2.83 | 1.68 | 1.09 | 0.69 | 0.65 |
| f64 / f15 | 1.007 | 1.003 | 1.001 | 1.001 | 1.003 |
| closures / Rays | 0.83–1.05 | 0.83–1.06 | 0.86–1.04 | 0.93–1.07 | 0.94–1.09 |

The factor A that rescales τ to the observed mean flux is 0 to 4 % larger
with the pool of 64 (0.494, 0.428, 0.421, 0.558, 1.002 against 0.494,
0.422, 0.413, 0.544, 0.967): the larger pool transmits slightly more.

**Not done:** nothing in the paper was changed; no run with a pool of 120
at 512³; the 256³ result of §8.1 was not re-examined (its 20 % is at the
fundamental mode of a 20 Mpc/h box, and why it differs from this box is
not established).

### 8.13 How cheap can the rays be made, and what do they lose

*Asked by the user on 2026-12-27, for the closure paper (which is not
changed). Scripts: `tools/hyak/ray_cost.sh` (the runs),
`tools/analysis/ray_cost_stats.py` (logs and timers),
`tools/analysis/ray_cost_table.py` (the table). Runs:
`$RUNS/raycost_N256_*`, `$RUNS/reion512late_rc_*`; analysis in
`$RUNS/raycost/ana`,
`$RUNS/raycost/ana512`. **State: done 2026-12-28.***

**Result.** The cheapest ray configuration that stays closer to the
reference than the best closure is a pool of 4 rays per cell with 12 rays
emitted per source cell (`nray_max_factor = 4`, `ray_lside_init = 0`), at
1.16 × M1's RT time and 1.24 × its wall time in the paper's box, but only
up to x_V ≈ 0.9: from x_V = 0.96 on it loses the level of Γ and the mean
free path (10 % and 30 % low after overlap, where M1 is within 2–4 %), and
no ray configuration tested below about 2 × M1's cost holds there.

| 512³, 40 Mpc/h, one cpu-g2 node, 192 threads | binary | wall | RT [s] | RT / M1 | rays [s] | photochemistry [s] | peak RSS | live rays per cell (mean) | casts | guard limited / forced |
|---|---|---|---|---|---|---|---|---|---|---|
| M1, `moment_inject = 2`: `reion512late_rc_m1_inj2` | `raycost/bin` (18a4d626) | 8:40 h | 19 942 | 1.00 | – | 9 416 | 375 GB | – | – | – |
| Rays f = 4, 12 rays: `reion512late_rc_f4_l0` | `raycost/bin` | 10:45 h | 23 141 | 1.16 | 13 430 | 8 817 | 395 GB | 3.0 | 1.94 · 10¹² | 3 652 / 2 |
| Rays f = 6, 48 rays: `reion512late_rc_f6_l1` | `raycost/bin` | 12:24 h | 28 280 | 1.42 | 18 826 | 8 529 | 414 GB | 4.3 | 2.82 · 10¹² | 2 662 / 421 |
| Rays f = 15: `reion512late` (November) | `rt_late512_bin2` (6658086), no prefetch | 20:59 h | 51 230 | 2.57 (about 2.2 with this binary, from the 256³ rerun) | 41 050 | 8 632 | 485 GB | 8.8 | 5.72 · 10¹² | 0 / 0 |
| M1, `moment_inject = 2`: `reion512late_m1_fc` (November) | `inject2-suite` build, injection not threaded | 12:16 h | 31 848 | 1.60 | – | 9 749 | 376 GB | – | – | – |

The three new runs have no movie frames and no checkpoints (see "Not
done"), the November runs have both, so the wall times of the two groups
are not comparable; the RT timers are.

Errors against the paper's Rays (`reion512late`, f = 15), the closures
beside them (the paper's runs; ratios to the reference; P and r at
k = 0.3–8 h/Mpc; data: `docs/figures/ray_cost_cmp512.txt`):

| | Rays f = 4, 12 rays | Rays f = 6, 48 rays | Rays f = 64 (§8.12) | M1 | OTVET | cone |
|---|---|---|---|---|---|---|
| P_Γ, x_V = 0.54 | 0.97–1.02 | 0.96–1.01 | 0.96–1.00 | 0.63–0.95 | 0.76–1.47 | 0.88–1.91 |
| P_Γ, x_V = 0.80 | 1.06–1.13 (its cube is at x_V = 0.78) | 1.02–1.05 | 0.99–1.00 | 0.66–0.99 | 0.87–1.65 | 1.10–1.93 |
| P_Γ, x_V = 0.96 | 1.04–1.11 | 1.36–1.45 | 0.98–1.01 | 0.30–0.88 | 1.21–1.82 | 1.13–1.85 |
| P_Γ, after overlap (z = 4.99) | 1.30–1.72 | 1.48–1.59 | 0.96–1.01 | 0.12–0.70 | 3.1–7.4 | 1.01–1.77 |
| min r_Γ at the four epochs | 0.995, 0.93, 0.987, 0.96 | 0.998, 0.996, 0.979, 0.93 | ≥ 0.988 | 0.68, 0.60, 0.35, 0.34 | 0.96, 0.95, 0.79, 0.81 | 0.98, 0.97, 0.95, 0.93 |
| P_x, x_V = 0.54 / 0.80 / 0.96 | 0.99–1.02 / 1.05–1.13 / 1.05–1.10 | 1.00–1.01 / 1.00–1.02 / 1.24–1.32 | 1.00–1.02 | 0.85–1.06 / 0.79–1.16 / 0.46–0.73 | 0.79–1.05 / 0.73–1.03 / 0.46–0.76 | 0.83–1.02 / 0.79–1.00 / 0.64–0.82 |
| r_x at k = 8, x_V = 0.54 / 0.80 / 0.96 | 0.91 / 0.71 / 0.83 | 0.99 / 0.98 / 0.45 | 0.99 / 0.98 / 0.98 | 0.56 / 0.40 / 0.22 | 0.73 / 0.58 / 0.27 | 0.83 / 0.68 / 0.35 |
| median Γ (x_HI < 0.01), z = 6.48 / 5.97 / 5.48 / 5.24 / 4.99 | 0.98 / 0.96 / 0.96 / 0.90 / 0.70 | 1.00 / 0.97 / 0.79 / 0.64 / 0.57 | 1.02 / 1.00 / 1.01 / 1.01 / 1.01 | 0.95 / 0.91 / 0.99 / 0.97 / 1.02 | 0.91 / 0.81 / 0.81 / 0.86 / 0.93 | 0.99 / 0.96 / 0.98 / 1.01 / 1.03 |
| λ_mfp, the same redshifts | 0.95 / 0.97 / 0.97 / 0.91 / 0.69 | 0.99 / 0.98 / 0.88 / 0.74 / 0.62 | 1.02 / 1.00 / 1.01 / 1.01 / 1.03 | 1.01 / 0.97 / 1.06 / 1.10 / 1.04 | 1.05 / 1.02 / 1.06 / 1.18 / 1.22 | 1.11 / 1.09 / 1.11 / 1.17 / 1.18 |
| Δz at x_V = 0.5 / 0.9 / 0.99 | −0.005 / −0.008 / −0.021 | −0.002 / −0.030 / −0.054 | −0.001 | +0.012 / +0.038 / +0.090 | +0.001 / +0.033 / +0.060 | +0.009 / +0.034 / +0.036 |
| τ_eff width over the reference's (joined 50 Mpc/h, rescaled to the observed ⟨F⟩), z = 5.97 / 5.48 / 5.24 / 4.99 | 1.04 / 1.03 / 1.01 / 0.95 | 1.01 / 1.02 / 1.00 / 0.87 | – | 1.05 / 1.04 / 1.07 / 1.09 | 0.88 / 0.89 / 0.93 / 0.94 | 0.92 / 0.91 / 0.93 / 0.98 |

- **Up to x_V ≈ 0.9 the pool of 4 with 12 rays is closer to the reference
  than every closure in every measure**: P_Γ within 3 % at x_V = 0.54 and
  within about 10 % later, r_Γ ≥ 0.93, P_x within 13 %, r_x at k = 8 of
  0.71–0.91 (the cone, the best closure there, 0.68–0.83), the median Γ
  and λ within 5 %, the history within Δz = 0.01.
- **From x_V = 0.96 it fails in the level of the radiation field.** The
  median Γ is 10 % low at x_V = 0.96 and 30 % low after overlap, λ 9 % and
  31 % short; M1 and the cone are within 4 % in the median Γ there, M1
  within 4–10 % in λ. Its P_Γ after overlap is 1.3–1.7 × the reference,
  nearer than M1 (0.12–0.70) and OTVET (3–7 ×) and like the cone (1.0–1.8),
  and r_Γ stays ≥ 0.96. Reionisation ends later: x_V = 0.998 at the last
  step against 0.9992.
- **The pool of 6 with 48 rays is worse, at 1.42 × M1.** It is as good as
  f = 64 to x_V = 0.80 and then falls off earlier and further (median Γ
  0.79 at x_V = 0.88, 0.57 after overlap), with 421 forced-merge substeps.
  At 256³ it had none: the paper's box has 0.40 % of its cells as sources
  against 0.21 %, so 48 fresh rays per source fill a pool of 6 there.
- **The 256³ test understated the loss this time.** §8.12 found the pool's
  effect overstated at 256³ for f = 15 against 64. For the small pools it
  is the other way: f = 4 with 12 rays lost 2 % of the median Γ and 13 %
  of λ after overlap at 256³ and loses 30 % and 31 % here, with the splits
  limited in 3 652 of 4 743 substeps (3 069 of 4 745 at 256³).
- **Cost.** The ray timers follow the casts at 6.9 ns per cast (7.2 ns in
  November's f = 15 run): 0.34 of f = 15's casts at f = 4, as step 0
  required for M1's old cost. But the threaded injection made M1 cheaper
  too (RT 19 942 s against 31 848 s), and the photochemistry (8 500–9 400 s
  in every run) is 38 % of the cheap rays' RT and 47 % of M1's. The cheap
  rays' output is 4 900 s against M1's 1 600 s without any checkpoint;
  what in it scales with the rays was not looked at.

**For the paper's question:** rays cannot be brought to M1's cost with
these knobs and keep an error below the closures' over the whole run.
At 1.2 × M1 they are far better than any closure in the morphology and
the fluctuations until late reionisation and worse than M1 and the cone
in the mean Γ and mean free path from overlap on. What has not been
tried is listed under "Not done".


**Step 0: where the time goes** (no new runs; `ray_cost_stats.py --fit` on
the logs of the paper's runs, 512³, 40 Mpc/h, one cpu-g2 node, 192
threads; data: `docs/figures/ray_cost_step0.txt`).

| | Rays `reion512late` (f = 15) | Rays `reion512late_f64` | M1 `reion512late_m1` (`moment_inject = 1`) | M1 `reion512late_m1_fc` (`moment_inject = 2`) |
|---|---|---|---|---|
| binary | `rt_late512_bin2` (6658086) | `rayf64/bin_build64` (2456dcc) | `rt_late512_bin2` | `inject2-suite` build, injection not threaded |
| wall | 20:59 h | 45:33 h | 9:10 h | 12:16 h |
| RT [s] | 51 230 | 115 154 | 21 894 | 31 848 |
| `ray_tracing_1` (rays: emission, merging, splitting, deposit; moments: injection and transport) | 20 770 (40.5 %) | 51 214 | 10 680 (48.8 %) | 20 188 (63.4 %) |
| `ray_tracing_3` (rays: attenuation, advance, relinking) | 18 499 (36.1 %) | 47 969 | 814 | 855 |
| `calc_ray_1` (histogram of the pool) | 1 782 (3.5 %) | 4 762 | 0 | 0 |
| `radiative_physics` (photochemistry) | 8 632 (16.8 %) | 8 560 | 9 232 (42.2 %) | 9 749 (30.6 %) |
| the rest of the RT (`calc_rt_1`, sync, `post_rt`) | 1 547 (3.0 %) | 2 649 | 1 167 | 1 056 |
| output (`io`: cubes, movie frames, checkpoints) [s] | 14 622 | 38 721 | 1 609 | 1 682 |
| PM + P(k), halos, hydro, summaries [s] | 9 372 | 9 404 | 9 257 | 10 368 |
| peak RSS | 485 GB | 717 GB | 376 GB | 376 GB |
| casts | 5.72 · 10¹² | 1.51 · 10¹³ | – | – |
| ray timers per cast | 7.18 ns | 6.90 ns | – | – |

- **The starting numbers hold**, with one correction: the photochemistry
  is 16.8 % of the rays' RT in the paper's box, not 22 % (that is the 512³
  run of the 20 Mpc/h box, §8.5). It costs the same 8 600–9 700 s in every
  run, rays or moments.
- **The rays' RT is 80 % ray-proportional** (`ray_tracing_1`,
  `ray_tracing_3`, `calc_ray_1`: 41 050 s) at 7.2 ns of wall time per cast
  (6.9 ns with 2.6 times the casts: no fixed part is visible in those
  timers), and 20 % grid-proportional (10 180 s).
- **The target.** M1's RT is 21 900 s with `moment_inject = 1`. With
  `moment_inject = 2` it was 31 850 s before the injection was threaded
  (§10.4; the fit over its steps gives 4.2 s per substep plus 1.0 s per
  substep and 10⁵ source cells, against 4.1 and 0.5 with
  `moment_inject = 1`); the threaded cost at 512³ has not been measured.
  Rays with the RT of M1 at 21 900 s may spend 11 700 s on rays, 0.285 of
  `reion512late`'s casts: **3.5 times fewer casts**. Against the unthreaded
  31 850 s: 1.9 times fewer.
- **The casts are set by the pool and by nothing else.** The merge and
  split thresholds are quantiles of the pool (`calc_ngam_ray`: rays outside
  the brightest quarter of `Nray_max` merge, only the brightest half may
  split), so the live rays settle at a fraction of `nray_max_factor`: 0.43
  of the pool at z = 9, 0.60 at z = 7, 0.76 at the end for f = 15 (mean
  over the substeps 8.8 rays per cell). A pool of 4–5 should give the
  3.5 times fewer casts, as the user estimated, if the live fraction stays
  the same.
- **Source cells and their rays.** 1.4 · 10⁵ source cells at z = 10,
  4.6 · 10⁵ at z = 7, 5.0 · 10⁵ at z = 5 (0.37 % of the cells), each
  emitting 192 rays per substep: 2.7 · 10⁷, 8.8 · 10⁷ and 9.5 · 10⁷ rays per
  substep, **3.5 %, 7.3 % and 6.2 % of the live rays**. Splits per emitted
  ray: 7.6 at z = 10, 2.1 at z = 7, 0.7 at z = 5: late in the run most
  rays are merged before their first split at r = 3.9 cells.
- **Rays near their source** (upper bounds from the logs: a ray moves one
  cell per substep and stays at the emission level until r = 3.9 cells, so
  at most 4 × and 8 × the emitted rays are within 4 and 8 cells of their
  emission, before absorption, and before the splits for 8): ≤ 14 % and
  ≤ 28 % of the live rays at z = 10, ≤ 29 % and ≤ 58 % at z = 7, ≤ 25 % and
  ≤ 50 % at z = 5 for f = 15; ≤ 10 % and ≤ 20 % for f = 64. The share
  itself is not in the logs and was not measured (a ray dump of a
  restarted run, `ray_dump_at`, would give it).

**Which knob can matter** (said before any run):

- **(a) `nray_max_factor` is the cost knob.** Casts follow the pool.
- **(c) the rays emitted per source cell cannot save much by itself**: at
  most the 6–7 % of the casts that are fresh rays, and less, because the
  pool refills to its quantiles with rays that would otherwise have merged.
  With `ray_per_cell = 1` a level-0 ray (12 per cell) splits after one cell
  and a level-1 ray (48) after two, so from r = 2 cells on the rays are
  back at 192 per source. It matters in another way: **at a small pool the
  fresh rays alone fill it.** 192 rays × 5 · 10⁵ sources × 4 substeps is
  3.8 · 10⁸ rays, 71 % of a pool of 4 · 512³ and more than a pool of 2; the
  guard counts 192 rays per source against 0.9 `Nray_max` and forces every
  other ray to merge once that is exceeded. Fewer emitted rays are then
  what lets a small pool carry anything but fresh rays.
- **(d) `ray_per_cell`** was to be built only if (c) cannot save much, which
  is the case, so it is built. By itself it moves no cost either at a
  pool that is quantile-limited; it decides, with (c), where a small pool's
  rays sit (0.25 doubles every split radius: 12 rays to r = 2 cells, 48 to
  3.9, 192 to 7.8).
- **(b) `nside_merge = 1`** changes the number of merged rays a crowded
  cell keeps (12 instead of 48), hence the live count at a given pool,
  and the angular resolution of the merged field.
- The output is the second cost: 14 600 s against M1's 1 600 s, mostly the
  ten checkpoints of the ray pool (88 B per ray). It scales with the pool.

**Step 1: the scan at 256³** (20 Mpc/h, siblings of `rtconv_N256_rays`
with `movie_dz = 0`; every run on one whole cpu-g2 node with 192 threads
and the same binary, `$RUNS/raycost/bin/radhydro` of 18a4d626, which has
the ray prefetch and the threaded injection; data:
`docs/figures/ray_cost_stats256.tsv`, `docs/figures/ray_cost_cmp256.txt`).
"12 cones" is `nside_merge = 1`, "48 rays" and "12 rays" are
`ray_lside_init = 1` and `0`. Cost:

| run | wall [s] | wall / M1 | RT [s] | RT / M1 | photochemistry [s] | peak RSS [GB] | live rays per cell (mean) | casts [10¹¹] | guard: limited / forced substeps |
|---|---|---|---|---|---|---|---|---|---|
| f = 15 | 7536 | 2.14 | 6567 | 2.18 | 1338 | 60 | 7.8 | 6.30 | 0 / 0 |
| f = 8 | 5695 | 1.62 | 4930 | 1.64 | 1156 | 55 | 5.2 | 4.16 | 1920 / 0 |
| f = 6 | 5071 | 1.44 | 4418 | 1.47 | 1199 | 53 | 4.0 | 3.24 | 2260 / 574 |
| f = 15, 12 cones | 6220 | 1.76 | 5395 | 1.79 | 1171 | 56 | 6.0 | 4.85 | 0 / 0 |
| f = 15, 48 rays | 7493 | 2.13 | 6484 | 2.16 | 1180 | 59 | 7.9 | 6.37 | 0 / 0 |
| f = 15, 12 rays | 7652 | 2.17 | 6575 | 2.19 | 1162 | 59 | 7.9 | 6.35 | 0 / 0 |
| f = 15, `ray_per_cell` 0.5 | 8086 | 2.29 | 7083 | 2.36 | 1926 | 61 | 8.2 | 6.59 | 0 / 0 |
| f = 15, `ray_per_cell` 0.25 | 7364 | 2.09 | 6245 | 2.08 | 1150 | 62 | 8.7 | 6.98 | 0 / 0 |
| f = 6, 48 rays | 5673 | 1.61 | 4979 | 1.66 | 1781 | 53 | 4.1 | 3.31 | 2490 / 0 |
| f = 5, 48 rays | 4684 | 1.33 | 4066 | 1.35 | 1195 | 52 | 3.5 | 2.83 | 2809 / 111 |
| f = 4, 48 rays | 4352 | 1.24 | 3680 | 1.22 | 1204 | 50 | 2.9 | 2.32 | 2453 / 747 |
| f = 4, 12 rays | 4328 | 1.23 | 3641 | 1.21 | 1167 | 50 | 2.8 | 2.29 | 3069 / 0 |
| f = 3, 12 rays | 3867 | 1.10 | 3236 | 1.08 | 1159 | 49 | 2.2 | 1.77 | 3348 / 12 |
| f = 8, 12 cones | 5060 | 1.44 | 4372 | 1.45 | 1186 | 53 | 3.9 | 3.18 | 0 / 0 |
| f = 6, 12 cones | 4619 | 1.31 | 3941 | 1.31 | 1186 | 51 | 3.2 | 2.62 | 0 / 0 |
| f = 4, 12 cones | 4109 | 1.17 | 3483 | 1.16 | 1160 | 50 | 2.5 | 2.00 | 1937 / 0 |
| f = 4, 12 cones, 48 rays | 4040 | 1.15 | 3389 | 1.13 | 1169 | 50 | 2.4 | 1.92 | 0 / 0 |
| f = 4, 12 cones, 12 rays | 4048 | 1.15 | 3390 | 1.13 | 1162 | 49 | 2.3 | 1.89 | 0 / 0 |
| f = 3, 12 cones, 12 rays | 3615 | 1.03 | 3091 | 1.03 | 1178 | 49 | 1.9 | 1.50 | 0 / 0 |
| f = 2, 12 cones, 12 rays | 3238 | 0.92 | 2736 | 0.91 | 1120 | 48 | 1.4 | 1.11 | 1181 / 0 |
| M1, `moment_inject = 2` | 3524 | 1.00 | 3007 | 1.00 | 1231 | 48 | – | – | – |

Errors against `rtconv_N256_rays_f120` at matched x_V. The first six
columns give x_V = 0.57 / 0.79 / 0.92: the largest |P/P_ref − 1| and the
smallest cross-correlation r over the bins with k ≤ 8 h/Mpc, for Γ and for
x_HII; the median Γ of the ionised cells and the mean free path as ratios
to the reference. The last four are the after-overlap snapshot (z = 4.96).
The closures are the November runs of the series (`rtconv_N256_rays_*`);
the M1 rerun reproduces its November run in every number, and the f = 15
and f = 8 reruns reproduce theirs, so the prefetch changed the timing
only.

| run | max \|ΔP_Γ\|/P_Γ | min r_Γ | max \|ΔP_x\|/P_x | min r_x | median Γ | λ_mfp | after overlap: P_Γ at k = 0.3, 0.5, 1 | min r_Γ | median Γ | λ_mfp |
|---|---|---|---|---|---|---|---|---|---|---|
| f = 15 | 0.01 / 0.02 / 0.05 | 1.00 / 1.00 / 1.00 | 0.01 / 0.01 / 0.02 | 0.98 / 0.96 / 0.95 | 1.00 / 1.00 / 0.99 | 0.99 / 0.99 / 0.99 | 1.20, 0.89, 1.09 | 0.99 | 1.00 | 0.96 |
| f = 8 | 0.02 / 0.03 / 0.05 | 1.00 / 1.00 / 0.99 | 0.02 / 0.02 / 0.03 | 0.96 / 0.93 / 0.92 | 0.99 / 0.99 / 0.99 | 0.97 / 0.98 / 0.98 | 1.65, 0.97, 1.37 | 0.99 | 0.86 | 0.79 |
| f = 6 | 0.02 / 0.03 / 0.17 | 1.00 / 1.00 / 0.99 | 0.03 / 0.03 / 0.07 | 0.95 / 0.91 / 0.91 | 0.99 / 0.99 / 0.94 | 0.97 / 0.98 / 0.90 | 2.79, 0.70, 2.20 | 0.89 | 0.78 | 0.50 |
| f = 15, 12 cones | 0.08 / 0.25 / 0.35 | 0.99 / 0.98 / 0.92 | 0.07 / 0.09 / 0.24 | 0.84 / 0.70 / 0.56 | 0.99 / 0.99 / 1.01 | 0.99 / 0.98 / 1.00 | 1.88, 0.44, 0.82 | 0.90 | 1.03 | 0.91 |
| f = 15, 48 rays | 0.03 / 0.03 / 0.04 | 1.00 / 1.00 / 1.00 | 0.04 / 0.03 / 0.03 | 0.97 / 0.95 / 0.95 | 0.99 / 0.99 / 0.99 | 0.98 / 0.99 / 0.99 | 1.16, 0.93, 1.06 | 0.99 | 1.00 | 0.96 |
| f = 15, 12 rays | 0.09 / 0.11 / 0.21 | 0.98 / 0.99 / 0.99 | 0.11 / 0.17 / 0.15 | 0.86 / 0.82 / 0.82 | 0.98 / 1.01 / 0.97 | 0.97 / 0.99 / 0.97 | 1.16, 0.88, 1.08 | 0.99 | 0.99 | 0.95 |
| f = 15, `ray_per_cell` 0.5 | 0.06 / 0.02 / 0.05 | 0.98 / 1.00 / 0.99 | 0.01 / 0.02 / 0.02 | 0.98 / 0.95 / 0.93 | 1.00 / 1.00 / 0.99 | 0.99 / 0.99 / 0.99 | 1.31, 0.87, 1.16 | 0.98 | 1.00 | 0.96 |
| f = 15, `ray_per_cell` 0.25 | 0.01 / 0.01 / 0.04 | 1.00 / 1.00 / 0.99 | 0.01 / 0.02 / 0.03 | 0.98 / 0.95 / 0.92 | 1.00 / 1.00 / 0.99 | 0.99 / 1.00 / 0.99 | 1.37, 0.90, 1.30 | 0.94 | 1.01 | 0.97 |
| f = 6, 48 rays | 0.03 / 0.03 / 0.05 | 1.00 / 1.00 / 0.99 | 0.04 / 0.02 / 0.03 | 0.95 / 0.92 / 0.92 | 0.99 / 0.99 / 0.99 | 0.97 / 0.98 / 0.97 | 1.33, 0.92, 1.15 | 0.99 | 0.95 | 0.87 |
| f = 5, 48 rays | 0.04 / 0.04 / 0.07 | 1.00 / 1.00 / 1.00 | 0.04 / 0.02 / 0.04 | 0.94 / 0.92 / 0.92 | 0.99 / 0.99 / 0.97 | 0.96 / 0.97 / 0.95 | 1.48, 0.76, 1.83 | 0.98 | 0.79 | 0.66 |
| f = 4, 48 rays | 0.04 / 0.04 / 0.21 | 1.00 / 1.00 / 0.99 | 0.04 / 0.03 / 0.10 | 0.94 / 0.92 / 0.90 | 0.98 / 0.99 / 0.93 | 0.95 / 0.96 / 0.86 | 3.84, 1.52, 3.43 | 0.97 | 0.55 | 0.33 |
| f = 4, 12 rays | 0.08 / 0.10 / 0.20 | 0.98 / 0.99 / 0.99 | 0.11 / 0.15 / 0.14 | 0.84 / 0.80 / 0.80 | 0.98 / 1.00 / 0.97 | 0.96 / 0.98 / 0.96 | 1.20, 0.84, 1.09 | 0.99 | 0.98 | 0.87 |
| f = 3, 12 rays | 0.08 / 0.10 / 0.20 | 0.98 / 0.99 / 0.99 | 0.11 / 0.15 / 0.14 | 0.84 / 0.80 / 0.81 | 0.98 / 1.00 / 0.97 | 0.95 / 0.97 / 0.94 | 1.22, 1.17, 1.42 | 0.97 | 0.83 | 0.67 |
| f = 8, 12 cones | 0.09 / 0.28 / 0.37 | 0.99 / 0.97 / 0.90 | 0.09 / 0.11 / 0.26 | 0.80 / 0.64 / 0.50 | 0.98 / 0.99 / 1.02 | 0.98 / 0.97 / 0.99 | 2.22, 0.41, 0.82 | 0.87 | 1.03 | 0.87 |
| f = 6, 12 cones | 0.11 / 0.29 / 0.38 | 0.99 / 0.97 / 0.89 | 0.10 / 0.12 / 0.27 | 0.77 / 0.61 / 0.47 | 0.99 / 0.99 / 1.02 | 0.98 / 0.97 / 0.99 | 2.38, 0.40, 0.83 | 0.86 | 1.03 | 0.84 |
| f = 4, 12 cones | 0.11 / 0.31 / 0.40 | 0.99 / 0.96 / 0.87 | 0.11 / 0.13 / 0.29 | 0.73 / 0.57 / 0.44 | 0.98 / 1.00 / 1.02 | 0.96 / 0.96 / 0.98 | 2.62, 0.38, 0.83 | 0.85 | 1.03 | 0.79 |
| f = 4, 12 cones, 48 rays | 0.10 / 0.28 / 0.39 | 0.99 / 0.97 / 0.89 | 0.09 / 0.11 / 0.30 | 0.78 / 0.63 / 0.50 | 0.97 / 0.98 / 1.00 | 0.97 / 0.95 / 0.96 | 2.27, 0.39, 0.79 | 0.87 | 1.03 | 0.80 |
| f = 4, 12 cones, 12 rays | 0.09 / 0.24 / 0.44 | 0.98 / 0.97 / 0.89 | 0.10 / 0.22 / 0.46 | 0.76 / 0.60 / 0.47 | 0.96 / 0.96 / 0.98 | 0.96 / 0.94 / 0.95 | 1.80, 0.36, 0.85 | 0.88 | 1.01 | 0.78 |
| f = 3, 12 cones, 12 rays | 0.09 / 0.24 / 0.45 | 0.98 / 0.97 / 0.89 | 0.11 / 0.21 / 0.47 | 0.74 / 0.59 / 0.46 | 0.96 / 0.96 / 0.98 | 0.94 / 0.93 / 0.94 | 1.88, 0.37, 0.85 | 0.87 | 1.01 | 0.74 |
| f = 2, 12 cones, 12 rays | 0.09 / 0.23 / 0.46 | 0.98 / 0.97 / 0.88 | 0.12 / 0.21 / 0.48 | 0.73 / 0.57 / 0.45 | 0.96 / 0.95 / 0.98 | 0.93 / 0.92 / 0.93 | 1.96, 0.38, 0.85 | 0.86 | 1.01 | 0.68 |
| M1, `moment_inject = 2` | 0.41 / 0.53 / 0.64 | 0.85 / 0.73 / 0.62 | 0.28 / 0.41 / 0.58 | 0.49 / 0.32 / 0.19 | 0.98 / 1.02 / 0.90 | 0.97 / 1.03 / 0.98 | 0.04, 0.08, 0.19 | 0.78 | 1.07 | 0.97 |
| OTVET, `moment_inject = 2` (November run) | 0.56 / 0.70 / 1.22 | 0.98 / 0.98 / 0.94 | 0.26 / 0.29 / 0.33 | 0.70 / 0.63 / 0.57 | 0.92 / 0.80 / 0.73 | 1.03 / 1.00 / 1.02 | 5.19, 11.08, 10.00 | 0.88 | 0.89 | 1.21 |
| cone (November) | 1.22 / 1.12 / 1.36 | 0.98 / 0.98 / 0.97 | 0.21 / 0.21 / 0.26 | 0.80 / 0.77 / 0.68 | 0.96 / 0.93 / 0.93 | 1.06 / 1.07 / 1.11 | 1.15, 1.01, 1.27 | 0.94 | 1.07 | 1.16 |
| screen (November) | 1.76 / 1.88 / 2.23 | 0.97 / 0.96 / 0.94 | 0.24 / 0.28 / 0.41 | 0.72 / 0.62 / 0.39 | 0.84 / 0.75 / 0.70 | 1.04 / 1.02 / 1.08 | 1.35, 1.71, 1.86 | 0.90 | 1.04 | 1.17 |
| f = 32 (November) | 0.01 / 0.01 / 0.03 | 1.00 / 1.00 / 1.00 | 0.01 / 0.01 / 0.01 | 0.99 / 0.98 / 0.98 | 1.00 / 1.00 / 1.00 | 1.00 / 1.00 / 1.00 | 1.13, 0.92, 1.06 | 1.00 | 1.00 | 0.98 |
| f = 64 (November) | 0.01 / 0.01 / 0.01 | 1.00 / 1.00 / 1.00 | 0.00 / 0.00 / 0.01 | 1.00 / 1.00 / 1.00 | 1.00 / 1.00 / 1.00 | 1.00 / 1.00 / 1.00 | 1.06, 0.95, 1.02 | 1.00 | 1.00 | 0.99 |

- **The reruns.** With this binary the rays (f = 15) take 6 567 s of RT
  against 7 787 s in November (16 % less, the prefetch), M1 with
  `moment_inject = 2` 3 007 s against 3 962 s (24 % less, the threaded
  injection). The rays cost 2.18 × M1's RT and 2.14 × its wall time. The
  photochemistry is 1 150–1 340 s in every run (one outlier, 1 927 s in
  the `ray_per_cell = 0.5` run, not explained; no other timer of that run
  is off), so M1's RT is 41 % photochemistry and a ray run at M1's RT may
  spend 1 800 s on rays, 0.36 of f = 15's.
- **(a) The pool is the cost knob, and by itself it stops at 8.** The live
  rays are 0.52 of the pool at f = 15 and 0.64–0.73 at f = 3–8, so the
  casts fall more slowly than the pool. f = 8 is fine before overlap and
  loses 14 % of the median Γ and 21 % of λ after it. f = 4, 2 and 1 with
  nothing else changed **overflow the pool** (at x_V = 0.89, 0.47 and 0.22,
  after 1 154, 424 and 228 substeps of forced merging): the 192 fresh
  rays per source cell and substep fill it. f = 6 finishes with 574 forced
  substeps and is wrong after overlap (λ 0.50 of the reference).
- **(b) 12 merge cones are cheap and cost the most accuracy.** They cut
  the live rays by 23 % at f = 15 and let every pool down to 2 finish
  without a forced merge, down to 0.91 of M1's RT. But at any pool they
  put a 25–40 % dip into P_Γ at k = 0.5 h/Mpc from x_V = 0.79 on, lower r_x
  to 0.44–0.56 at x_V = 0.92 (OTVET 0.57, the cone 0.68) and after
  overlap leave P_Γ at 1.8–2.6 × the reference at k = 0.3 and 0.4 × at
  k = 0.5, with λ 9–32 % short. Those are errors of the closures' size.
  No configuration with 12 cones passes.
- **(c) Fewer rays per source cost nothing in casts at f = 15, as step 0
  said, and are what lets a small pool work.** 48 rays change nothing
  measurable (≤ 4 % in P_Γ and P_x). 12 rays cost 9–21 % in P_Γ and
  11–17 % in P_x before overlap, with r_x 0.82–0.86: a coarser start that
  the first splits do not fully repair. With 12 rays the pool can go to
  4 with no forced merge and to 3 with 12 forced substeps. With 48 rays
  the forced merges come back below 6 (111 at f = 5, 747 at f = 4), and
  with them the after-overlap errors (λ 0.66 and 0.33 of the reference).
- **(d) `ray_per_cell`** 0.5 and 0.25 raise the casts by 5 and 11 % at
  f = 15 (fewer merges) and change the results by ≤ 6 % before overlap;
  after overlap P_Γ is 31–37 % high at k = 0.3 h/Mpc (f = 15: 20 %). It
  saves nothing and was not combined further.
- **The forced merges are what breaks a run, not the pool size.** Every
  run with more than a few forced substeps is wrong after overlap. Among
  the runs with 48 cones and no forced merge, the after-overlap error
  falls with the rays per source, not with the pool: the median Γ is 14 %
  low at f = 8 with 192 rays, 5 % at f = 6 with 48 and 2 % at f = 4 with
  12; λ is 21 %, 13 % and 13 % short. All three have the splits limited
  in 1 900–3 100 of 4 745 substeps.
- **What passes.** Taking, for each measure, the closure nearest the
  reference (M1 for P_Γ, the median Γ and λ; OTVET or the cone for r_Γ,
  P_x and r_x):
  - **f = 4 with 12 rays** (RT 1.21 × M1, wall 1.23 ×, no forced merge):
    before overlap P_Γ within 8–20 % (M1 41–64 %), r_Γ ≥ 0.98 (the cone
    0.97–0.98), P_x within 11–15 % (the cone 21–26 %), r_x 0.80–0.84 (the
    cone 0.68–0.80), median Γ within 3 %, λ within 4 %, the history within
    Δz = 0.01 (M1 0.09). After overlap P_Γ is 1.20, 0.84, 1.09 at k = 0.3,
    0.5, 1 (f = 15 itself: 1.20, 0.89, 1.09) and the median Γ is within
    2 %. It is below the best closure in everything but the after-overlap
    mean free path, 13 % short where M1 is 3 % short (f = 15: 4 %).
  - **f = 6 with 48 rays** (RT 1.66 × M1 as measured, 1.4 × by its ray
    timers: its photochemistry timer is 600 s above the others'; wall
    1.61 ×): within 5 % of the reference in everything before overlap; the
    same 13 % in λ after it, and 5 % in the median Γ.
  - **f = 3 with 12 rays** (RT 1.08 × M1) is as good as f = 4 before
    overlap and fails after it (median Γ 0.83, λ 0.67).
  - Nothing at or below M1's RT passes: those runs all have 12 cones.

**Step 2: the paper's box.** Before submitting, `/gscratch/astro` was at
91 % (36 414 of 39 936 GB) and `/gscratch/scrubbed` at 98–99 % (2.4 TB
free). The two configurations taken were f = 4 with 12 rays and f = 6 with
48 rays, as siblings of `reion512late` (`ray_cost.sh sib512`), and M1 with
`moment_inject = 2` was rerun with the same binary because the threaded
injection had never been timed at 512³. The first submission, with the
checkpoints on scrubbed as asked, failed in all three runs at the first
checkpoint (step 10: "error writing … checkpoint_0010.bin.tmp"; scrubbed
refused the write). The runs were resubmitted with `restart_every = 0`,
so their params.txt differs from `reion512late`'s in the ray keys,
`movie_dz = 0` and `restart_every = 0`. The failed directories were kept as
`reion512late_rc_<tag>.ckfail` and deleted on 2026-12-31 (user). The comparison is `ray_cost_cmp512.sh`,
the script of §8.12 with the two runs added. The results are in the tables
at the top of this subsection.

**Not done.**
- No run between the pool of 4–6 and 15 at 512³ (f = 8 with 12 or 48
  rays is the obvious next one: about 1.6 × M1), so where the after-overlap
  level recovers in the paper's box is not known.
- The cause of the after-overlap loss was not isolated. The runs point at
  the split limit of the guard (the splits are limited in most substeps
  of every small-pool run) and at forced merges; whether a different rule
  for which rays may split would keep the level was not tested.
- f = 15 was not rerun at 512³ with this binary; its ratio to M1 there
  (about 2.2) is scaled from the 256³ rerun.
- The M1 rerun at 512³ was not compared field by field with the paper's
  M1 run (at 256³ the rerun reproduces the November run exactly).
- The share of the live rays within 4 and 8 cells of their source was not
  measured.
- The nightly test label was not run; the fast suite passes.
- One timer is unexplained: 1 927 s of photochemistry in the 256³
  `ray_per_cell = 0.5` run and about 600 s extra in f = 6 with 48 rays,
  against 1 150–1 340 s elsewhere.
- The 24 finished 256³ runs kept their last checkpoint (8–21 GB each,
  about 0.3 TB on `/gscratch/astro`); the checkpoints were deleted on
  2026-12-31 (user), the runs' other outputs are kept.

**Restart (2026-12-31).** The two keys are not stored in the checkpoint.
A restart refuses a checkpoint that holds rays below the run's lowest
level, which is one written with a smaller `ray_lside_init`
(`read_checkpoint`; ctest `restart_smoke_ray_lside_init`, which also
requires the restart with the same value to be bit-identical). A
checkpoint of a run with a larger `ray_lside_init`, or with another
`ray_per_cell`, holds only rays the restarted run can carry, and is read
without a message: the emission and the split radii change from the
restart on. `plane_parallel = 1` and `recomb_rad = 1` are exempt from
the check (face markers of nside = 1, recombination emissions below the
stellar level; both refuse the keys anyway). The fewer rays per
source of the scan change two things together, the emission and the
floor of the level of merged rays (`lside_min` = min(2,
`ray_lside_init`)); the scan does not separate them.

## 9. Second-order transport (`moment_order = 2`)

§7 found that M1's small-scale power is set by two numerical terms: the
diffusion of the first-order GLF flux, (ĉΔx/2)∇² on both moment equations,
and the white floor of `moment_inject = 1`. `moment_order = 2` removes the
first to leading order. The default `moment_order = 1` is unchanged, bit for
bit.

**Scheme** (`moment_transport2`, `src/rt_moments.cpp`; kernels `mc_slope`,
`face_flux`, `muscl_flux` in `kernels/moment_cell.hpp`):

- Linear reconstruction of N, F, E in each cell with the monotonized-central
  limiter, per component and per axis.
- The two face states are made realizable (N ≥ 0, |F| ≤ N, E ≥ 0), each gets
  the closure of its own state (M1: of its N, F; OTVET and the split: the
  tensor h and N_dir of its own cell), and the face flux is GLF:
  Φ = ½(f(U_L) + f(U_R)) − ½(U_R − U_L).
- Unsplit in the three axes, two stages (Heun, SSP-RK2); each stage ends with
  the realizability clamp of the first-order kernel.
- Needs `moment_nsub ≥ 6` (the code refuses otherwise): positivity of the
  unsplit limited update needs half the first-order Courant number, C ≤ 1/6.
- Uniform grid only. `rt_backend = amrex` refuses it.
- Applies to M1, OTVET, the split/cone closures and the `ga01` background
  field. Photons and energy are conserved to rounding as before (flux form).

Where the limiter is inactive the scheme's diffusion is fourth order: in the
linear model of §7, q = κ + Σ_d (2 − 2 cos k_d)²/8 replaces
q = κ + Σ_d (1 − cos k_d), and the gradient is s̃_d = sin k_d (3 − cos k_d)/2
(curves "lin+MUSCL" of `moment_transfer.py`).

**Tests** (`tests/test_moments.cpp`, label `moments`):

| Test | Result |
|---|---|
| point pulse in vacuum, 5 substeps | photons conserved, realizable; mean radius 5.04 cells (M1) and 4.78 (OTVET) against 5.85 and 5.92 at first order (the front moves 5); rms width 1.11 and 0.80 against 1.85 and 1.48 |
| smooth wave advected one period (isotropic closure) | L1 error 1.21e-2, 3.39e-3, 9.29e-4 at N = 16, 32, 64: ratios 3.6 per doubling |
| thread independence | identical for 1, 2, 4 threads, M1 and OTVET |
| `restart_smoke_m1_order2`, `restart_smoke_otvet_order2` | the full loop restarts bit-identically |

**Uniform-opacity transfer function** (`moment_transfer <...> 2`, 64³ and
128³, every cell a source, λ = L/4 and L;
`docs/figures/moment_transfer_order2.txt`). T relative to the continuum
linear M1, 128³:

| kΔx | λ = L/4: order 1 | order 2 | order 1, inject 0 | order 2, inject 0 | λ = L: order 1 | order 2 | order 1, inject 0 | order 2, inject 0 |
|---|---|---|---|---|---|---|---|---|
| 0.11 | 1.13 | 1.06 | 1.01 | 0.93 | 1.84 | 1.37 | 1.36 | 0.88 |
| 0.19 | 1.56 | 1.28 | 1.20 | 0.90 | 3.69 | 2.22 | 2.19 | 0.73 |
| 0.34 | 2.89 | 1.96 | 1.71 | 0.76 | 9.41 | 5.04 | 4.59 | 0.34 |
| 0.63 | 6.89 | 4.38 | 2.98 | 0.46 | 26.4 | 15.0 | 10.4 | 1.44 (r < 0) |
| 1.14 | 17.1 | 13.3 | 4.15 | 0.80 | 68.8 | 51.8 | 16.1 | 3.66 (r < 0) |
| exact, kΔx = 0.63 | 10.0 | | | | 40.6 | | | |

- **With the default `moment_inject = 1` the gain is modest.** Order 2
  lowers M1's T by 1.1–1.9 at kΔx = 0.1–0.8; it stays 2–15 times the
  continuum M1 at kΔx = 0.3–0.6, because what is left is the white floor of
  the injection, which the transport order does not touch. M1 still crosses
  the exact T at kΔx ≈ 1.3–1.5.
- **With `moment_inject = 0` order 2 removes the excess** and undershoots:
  0.9 of the continuum at kΔx = 0.1–0.2, 0.3–0.8 at kΔx = 0.3–0.5 (order 1:
  1.0–2.2 and 1.7–7). The linear model predicts 1.0–1.4 there; the deficit
  is nonlinear. The sources of this test are white noise, the least
  favourable input for a limiter (an extremum in every other cell, where the
  slope is set to zero). At λ = L and kΔx = 0.5–1.1 the response is
  anticorrelated with the sources (r = −0.4 to −0.8) at |T| below the
  continuum M1's, which is itself 30–70 times below the exact T there. Not
  understood in detail; it is a regime where M1 has almost no response.
- **OTVET changes little**: at λ = L its T is within 0.9–1.2 of its
  continuum at either order (its tensor term dominates); at λ = L/4 order 2
  lowers the lift from 1.2–2.1 to 1.1–1.8 at kΔx = 0.2–0.8.
- The mean ⟨N⟩/(⟨L⟩λ) is the same for both orders.

**Cost.** Per RT substep the transport does 6 subcycles of 2 stages, each
with 6 closure evaluations per cell (two face states per axis) against one
at first order. Measured: the transfer driver's transport is 10 times
(M1) to 17 times (OTVET) slower at 128³; the full-loop smoke tests take
73 s against 6 s. Memory: 15 more floats per cell (two stage copies and the
face fluxes of one group). Reconstructing the pressure tensor from one
closure evaluation per cell would cut most of this; not done.

**Not done:** no production run yet with `moment_order = 2`; no AMReX
levels; the limiter is fixed (monotonized central); HLL fluxes (the other
common way to cut M1's diffusion) are not implemented.

## 10. The sources' first cell of travel (`moment_inject = 2`)

*2026-11-28, on the user's decision ("treat the first cell analytically").
The serial solver and `rt_backend = amrex` (§10.1); the default stays
`moment_inject = 1`.*

**Why.** A substep is one cell of light travel. The chemistry sees a cell's
photon density once per substep, so the solver has to say where the photons
emitted during the substep are at that moment:

- `moment_inject = 0` (before the transport): they are diffused away by the
  four subcycles first, and the source cell sees almost none of them (§5a).
- `moment_inject = 1` (after it): all of them count in the source cell for
  the substep. This is the white floor of §7, and it makes the source cells
  too bright.
- **The rays** have neither problem. A ray starts at the cell centre, is
  cast one cell in the substep of its emission and shares its photons among
  the cells it crosses by its path length in each
  (`rrk::cast_1`). Averaged over directions the source cell gets
  **0.6107** of them: the mean distance from the centre of a cube to its
  faces, which is also the cell average of 1/(4πr²).

**The scheme.** The photons a steady source emits in a substep fill, at the
end of it, the sphere of radius one cell evenly in radius. `moment_inject =
2` injects them after the transport as the cell averages of that sphere
(`mk::first_cell_weights`, `mk::inject_first_cell` in
`kernels/moment_cell.hpp`):

| cells | share of the photons (all cells of the class) | reduced flux |
|---|---|---|
| the source cell | 0.6107 | 0 |
| 6 face neighbours | 0.3196 | outward |
| 12 edge neighbours | 0.0684 | outward |
| 8 corner neighbours | 0.0013 | outward |

- The share is the part of the path r ∈ [0, 1] that lies in the cell,
  averaged over directions; the flux is the same average of the share times
  the direction. The weights come from a midpoint rule over 6 × 512²
  directions (only +, ×, ÷ and √, so the same bits everywhere).
- Nothing else changes: the same photons are injected (the budget is
  closed as before), there is no state besides the moments, and a restart
  is bit-identical.
- The recombination photons of `recomb_rad = 1` are injected as with
  `moment_inject = 1`.
- `rt_backend = amrex` has the mode too (§10.1). `otvet_background = ga01`
  stays a serial-only field, with any injection.

**Results** (`rt_driver`, 32³, ĉ = 0.1c; the rays with `ray_rotate = 3`).

*One source in a uniform medium:* Γ_HI over the rays', mean of steps 8–15,
by distance from the source cell.

| | M1, 0 | M1, 1 | **M1, 2** | OTVET, 0 | OTVET, 1 | **OTVET, 2** |
|---|---|---|---|---|---|---|
| source cell | 0.08 | 1.72 | **1.05** | 0.20 | 1.84 | **1.16** |
| face neighbours (r = 1) | 0.47 | 0.47 | **0.97** | 0.96 | 0.95 | **1.41** |
| edge neighbours (1.41) | 0.73 | 0.73 | **0.69** | 1.33 | 1.32 | **1.22** |
| corner neighbours (1.73) | 0.81 | 0.81 | **0.68** | 1.37 | 1.36 | **1.18** |
| r = 2 | 1.20 | 1.20 | **0.98** | 1.42 | 1.41 | **1.19** |
| r = 2.2–2.5 | 1.03 | 1.03 | **0.93** | 1.21 | 1.21 | **1.12** |
| r = 3 | 1.03 | 1.02 | **1.01** | 1.06 | 1.05 | **1.05** |
| r = 4–4.5 | 1.02 | 1.01 | **1.00** | 0.92 | 0.91 | **0.91** |

The front's radius over the rays' minus 1, at steps 1, 2, 5, 15 (ĉt = 2, 4,
10, 30 cells):

| | step 1 | 2 | 5 | 15 |
|---|---|---|---|---|
| M1, 0 | +0.58 | +0.14 | +0.056 | +0.015 |
| M1, 1 | +0.34 | +0.023 | +0.013 | +0.002 |
| **M1, 2** | +0.35 | +0.078 | +0.032 | +0.008 |
| OTVET, 0 | +0.58 | +0.13 | +0.042 | +0.007 |
| OTVET, 1 | +0.33 | +0.019 | −0.001 | −0.007 |
| **OTVET, 2** | +0.34 | +0.071 | +0.020 | −0.001 |

*16 sources in the lognormal density* (`lognormal_16src`, the source cells
at 31–140 times the mean density), at steps 20 / 40 / 60:

| | M1, 0 | M1, 1 | **M1, 2** | OTVET, 0 | OTVET, 1 | **OTVET, 2** |
|---|---|---|---|---|---|---|
| Γ in the source cells over the rays' | 0.01 / 0.03 / 0.04 | 1.49 / 1.50 / 1.49 | **1.00 / 1.00 / 1.00** | 0.03 / 0.18 / 0.23 | 1.54 / 1.61 / 1.62 | **1.04 / 1.10 / 1.11** |
| ⟨x_HII⟩ over the rays' − 1, step 60 | +0.165 | +0.059 | **+0.069** | +0.112 | +0.030 | **+0.042** |
| cells with \|x_HII − rays\| > 0.1, step 60 | 0.233 | 0.194 | **0.197** | 0.202 | 0.179 | **0.178** |

*The uniform mean free path test of §7* (`moment_transfer`, inject = 2;
64³, every cell a source): T over the exact arctan(kλ)/(kλ).

| λ | kΔx | M1, 0 | M1, 1 | **M1, 2** | OTVET, 1 | **OTVET, 2** |
|---|---|---|---|---|---|---|
| L/4 | 1.3 | 0.19 | 1.02 | **0.80** | 1.16 | **0.94** |
| L/4 | 2.2 | 0.05 | 1.39 | **0.99** | 1.44 | **1.03** |
| L/4 | 2.8 | 0.03 | 1.76 | **1.11** | 1.77 | **1.12** |
| L | 1.7 | 0.10 | 1.17 | **0.88** | 1.56 | **1.27** |
| L | 2.2 | 0.05 | 1.41 | **0.99** | 1.60 | **1.18** |
| L | 2.8 | 0.03 | 1.78 | **1.12** | 1.83 | **1.17** |

- **The source cell is right:** Γ within 5 % of the rays' for M1 (16 % for
  OTVET with one source, 4–11 % in the box), against 1.5–1.8 times with
  `moment_inject = 1` and a few per cent of it with 0.
- **The white floor falls by the same 0.61:** at the grid scale T is
  1.1–1.2 times the exact solution instead of 1.8, and M1 crosses above
  it at kΔx ≈ 2.3 instead of 1.3. Part of the floor is physical: the exact field
  averaged over a cell has the self term 0.61 (1 − e^(−Δx/λ)).
- **The global ionization is that of `moment_inject = 1`** to 1 % (the box:
  +6.9 against +5.9 % for M1, +4.2 against +3.0 % for OTVET).
- **What it does not fix.** The first cells beyond the source are the
  transport's: M1's edge and corner neighbours have 0.7 of the rays' Γ, and
  OTVET is 1.2–1.4 times the rays' out to r ≈ 2.5, as with the other modes.
  The front runs 3–8 % ahead of the rays' while it is under 10 cells
  (`moment_inject = 1` holds a substep's photons back in the source cell,
  which happens to cancel the first-order scheme's lead; 2 does not).

**Two other hand-offs to the transport were tried and dropped** (same
single-source test; M1 / OTVET):

| | source cell | face | edge | r = 2 | r = 3 | front, step 2 |
|---|---|---|---|---|---|---|
| kept (the photons stay where they are injected) | 1.05 / 1.16 | 0.97 / 1.41 | 0.69 / 1.22 | 0.98 / 1.19 | 1.01 / 1.05 | +0.08 / +0.07 |
| what the absorption leaves is moved to the sphere r = 1 with its flux, as a ray's packet ends its first substep | 1.01 / 1.08 | 0.74 / 1.06 | 0.38 / 0.78 | 0.52 / 0.73 | 0.93 / 1.00 | +0.16 / +0.16 |
| it is held out of the next transport and then spread over r ∈ [1, 2] | 1.00 / 1.06 | 1.06 / 1.32 | 1.14 / 1.47 | 0.92 / 1.13 | 0.82 / 0.89 | +0.05 / +0.05 |

The second treats the emission as a packet at the end of its path, but the
chemistry sees one moment per substep, so the cells between the packets
are missed. The third needs state across substeps (and in the checkpoint)
and dims r = 2–3. The kept form is the one consistent with a snapshot: the
steady stream's own cell averages.

**Checks.** With the key at 0 or 1 the outputs are byte-identical to
`main` (rays, M1, OTVET, `moment_inject = 0`, `otvet_background = ga01`,
`moment_order = 2`; `lognormal_16src`, 6 steps). New: `test_moments`
(the weights; one substep of one source), `thread_rt_{m1,otvet}_inject2_lognormal_16src`,
`restart_smoke_{m1,otvet}_inject2`.

**Not done:** (the reionization runs on klone are in §10.3, those of the screen and the
cone in §10.10;) the recombination photons.
The second-order transport with it is §10.2.

### 10.1 On `rt_backend = amrex`

*2026-11-28, asked by the user for the klone runs.*
`MomentLevel::build_first_cell_list` and `inject_first_cell` in
`src/amrex/moment_level.cpp`.

**The difficulty.** A source's 27 cells can belong to other MPI ranks, and
two neighbouring sources share cells. A cell's moments are floats, each
share is added with a rounding and followed by the realizability clamp, so
the result depends on the order of the shares.

**What is done.**

- Once per hydro step every rank gathers the other ranks' sources that
  sit next to a box boundary (one `MPI_Allgatherv` of cell index and
  `Luv`) and keeps those with a cell among its own.
- Each substep a rank goes through its own and those sources **in
  ascending cell index**, each group, each of the 27 offsets, and adds only
  the shares of its own cells. Every cell then takes its shares in the
  serial order, whichever rank has the source.
- No ghost cell and no message per substep is involved.
- **The injected total.** The serial solver summed it source by source,
  which no split over ranks can reproduce in floating point. It is now
  summed by the z plane of the receiving cell and then over the planes
  (`inject_first_cell`'s `plane`, as the recombination photons already
  were). The fields are unchanged by this, bit for bit; the logged
  `injected` of a serial `moment_inject = 2` run can differ from PR #46's
  in the last digits.

**Slabs (`amrex_max_level = 0`): bitwise identical to the serial solver**,
fields, statistics and `ray.log`, for any rank count, slab thickness and
thread count.

**Refined levels (`amrex_max_level > 0`).** Each level injects its own
sources over its own cells (a level-l source: 27 cells of that level).
A share whose cell the level does not evolve, because it lies outside the
level's grids or under a finer level, **stays in the source cell**,
isotropic (`mk::first_cell_keep`). It is not handed to the coarser or
finer level. Reasons: the photons are conserved exactly, nothing lands in
a covered cell (which the average-down would overwrite), and the result
does not depend on the rank count. The cost: a source on a refinement
boundary keeps more of its photons in its own cell for the substep (the 9
cells beyond one face missing: 0.61 + 0.08 = 0.69; at a corner of the
level, 19 cells missing: 0.82).
The budget sums are in fixed point there, as the levels' other sums.

**Checks** (AMReX 26.10, OpenMPI, gcc 13, in a cloud container; none of
this runs in CI, which has no AMReX):

| test | what | result |
|---|---|---|
| `amrex_moment_{m1inj2,otvetinj2,m1recombinj2}_lognormal_16src_*` | 14 configurations, 1–4 ranks, 1–2 threads, slabs of 2–32 planes, against the serial run | bitwise |
| by hand: 1477 sources in 32³ (random, and whole columns of adjacent sources through every slab boundary), M1 and OTVET | 1–4 ranks, slabs of 2, 4, 8, 16 planes | bitwise, `ray.log` included |
| `amrex_moment_amr_ranks_inject2` | 9 sources on both sides of the faces and at a corner of the refined box, one level, 1, 2, 3 ranks, with checkpoints | 84 files identical |
| the same by hand with two levels | 1, 2, 3 ranks | 84 files identical |
| the budget on those (`RADRAY_MOMENT_AMR_DEBUG`) | photons added by the injection against `injected`, every substep | equal; 38 shares kept in source cells (one level) |

- The remaining budget residual of the refined runs is the reflux's
  realizability clamp, as before: −1.1 × 10⁻³ of 0.53 injected with one
  level (−1.8 × 10⁻³ with `moment_inject = 1`), −1.7 × 10⁻² with two
  (−2.8 × 10⁻² with 1). This test puts sources on the level boundary on
  purpose.
- The existing AMReX moment slab tests with `moment_inject = 0` and `1`
  (`ctest -L amrex_moments` without the refined, full-loop and restart
  ones): 88 of 88 pass. The stock refined smoke and restart tests were not
  run (over an hour each in the container).

**Limits.** `otvet_background = ga01` and `moment_order = 2` are still
serial only, so an OTVET run with the `ga01` background cannot use the
backend with any injection. No GPU path for the injection (a host loop
over the sources, as the other modes).

### 10.2 With the second-order transport (`moment_order = 2`)

*2026-11-29, asked by the user: the second-order transport with the
first-cell injection on the fixed grid, for the uniform mean free path
test.*

**The solver needed no change.** The injection follows the transport in
either order and the two do not share state, so `moment_order = 2` with
`moment_inject = 2` already ran; it was untested. Serial solver and uniform
grid only, as `moment_order = 2` itself (`rt_backend = amrex` refuses it).

**Tests** (label `moments`; all pass):

| test | what |
|---|---|
| `test_moments`: `test_order2_first_cell` (M1, OTVET) | two adjacent sources, 16³, 3 substeps: photons conserved to float rounding, realizable, identical on 1 and 3 threads |
| `thread_rt_{m1,otvet}_order2_inject2_lognormal_16src` | `rt_driver` output identical for 1, 2, 4 threads |
| `restart_smoke_{m1,otvet}_order2_inject2` | the full loop restarts bit-identically |

The realizability check skips cells with N below 10⁻³⁰: at float denormals
the Heun average of two realizable stages can round to |F|/N − 1 of a few
per cent (seen at N = 10⁻⁴⁴). That is the existing second-order scheme, with
any injection; the solver is unchanged.

**The linear solution of the second-order scheme**
(`moment_transfer_exact.py --order 2`, default `moment_nsub = 6`), with the
limiter inactive (central slopes). In cell units, with c_d = cos k_d,
s_d = sin k_d and C = 1/`moment_nsub`:

- the centred part of the face flux has the gradient s̃_d = s_d (3 − c_d)/2
  and the dissipation of a stage is Σ_d (1 − c_d)²/2 (first order: s_d and
  Σ_d (1 − c_d));
- one stage maps (δN, s̃·δF) by E = [[a₂, −iC], [−iC |s̃|²/3, a₂]] with
  a₂ = 1 − C Σ_d (1 − c_d)²/2, plus OTVET's tensor source with
  w̃ = s̃_j s_d δh_jd in place of §7.1's w;
- the Heun step is m = (1 + E²)/2, its source (1 + E) b/2;
- the first-cell injection enters as in §7.1, its flux projected on s̃.

Checked mode by mode against a direct iteration of the linearised update in
numpy: 5 × 10⁻¹³. The first-order output of the script is unchanged.

**The uniform mean free path test** (`moment_transfer N λ 0 {m1,otvet}
steps prefix 1 2 6 2`; every cell a source; 32³, 64³ and 128³; steps = 20 λ
at 32³ and 64³, 8 λ at 128³, at least 400;
[`figures/moment_transfer_inject2_order2.txt`](figures/moment_transfer_inject2_order2.txt)
has every bin). Both orders with the first-cell injection, 128³, λ = L/4:

| kΔx | M1 / its continuum: order 1 | order 2 | M1 / exact: order 1 | order 2 | OTVET / its continuum: order 1 | order 2 | OTVET / exact: order 1 | order 2 |
|---|---|---|---|---|---|---|---|---|
| 0.11 | 1.08 | 1.01 | 0.59 | 0.55 | 0.97 | 0.95 | 0.92 | 0.90 |
| 0.19 | 1.43 | 1.14 | 0.47 | 0.38 | 1.12 | 1.04 | 0.84 | 0.78 |
| 0.34 | 2.48 | 1.53 | 0.46 | 0.28 | 1.34 | 1.12 | 0.81 | 0.68 |
| 0.63 | 5.64 | 2.98 | 0.57 | 0.30 | 1.66 | 1.30 | 0.86 | 0.68 |
| 1.14 | 13.5 | 8.79 | 0.74 | 0.48 | 1.96 | 1.67 | 0.93 | 0.79 |
| 2.06 | 32.0 | 30.4 | 0.96 | 0.91 | 2.29 | 2.35 | 1.02 | 1.04 |
| 2.78 | 49.9 | 51.4 | 1.11 | 1.14 | 2.58 | 2.71 | 1.12 | 1.18 |

128³, λ = L:

| kΔx | M1 / its continuum: order 1 | order 2 | M1 / exact: order 1 | order 2 | OTVET / its continuum: order 1 | order 2 | OTVET / exact: order 1 | order 2 |
|---|---|---|---|---|---|---|---|---|
| 0.11 | 1.66 | 1.19 | 0.24 | 0.17 | 0.93 | 0.92 | 1.71 | 1.69 |
| 0.19 | 3.14 | 1.68 | 0.26 | 0.14 | 1.05 | 1.02 | 1.84 | 1.79 |
| 0.34 | 7.70 | 3.30 | 0.35 | 0.15 | 1.08 | 1.04 | 1.84 | 1.78 |
| 0.63 | 21.2 | 9.29 | 0.52 | 0.23 | 1.06 | 1.07 | 1.77 | 1.79 |
| 1.14 | 54.1 | 33.3 | 0.73 | 0.45 | 0.91 | 1.06 | 1.51 | 1.76 |
| 2.06 | 129 | 122 | 0.96 | 0.91 | 0.73 | 0.91 | 1.20 | 1.50 |
| 2.78 | 202 | 208 | 1.11 | 1.15 | 0.71 | 0.80 | 1.18 | 1.32 |

At fixed kλ, M1 over its continuum solution:

| | 32³ | 64³ | 128³ | 256³ |
|---|---|---|---|---|
| λ = L/4, kλ = 10: order 1 | 3.9 | 3.1 | 2.2 | 1.7 |
| order 2 | 3.1 | 1.9 | 1.45 | not run |
| λ = L, kλ = 30: order 1 | 10.4 | 6.9 | 4.2 | 2.6 |
| order 2 | 6.1 | 3.3 | 2.1 | not run |

- **M1 stays on its continuum solution to about twice the wavenumber.**
  At λ = L/4 it is within 15 % of it up to kΔx ≈ 0.2 (first order: 0.12),
  and 1.6–2.4 times below the first-order run at kΔx = 0.3–0.8 for both λ.
  Second order at N³ is at or below first order at (2N)³ at fixed kλ (the
  second table), and its excess over the continuum halves per doubling of
  N (first order: a factor 1.5–1.9). That is still first-order
  convergence; see the limiter below. Compared with §9 (the same scheme
  with `moment_inject = 1`: 1.06, 1.28, 1.96, 4.38, 13.3 times the
  continuum at the first five rows) the first-cell injection removes a
  further 5–35 %.
- **So M1 is further from the exact solution**, 0.15–0.3 of it at
  kΔx = 0.3–0.6 against 0.35–0.6 at first order: the first-order diffusion
  was hiding part of the closure's deficit (§7).
- **The grid scale is the injection's**, as at first order: T is
  1.14–1.17 (M1) times the exact solution in the last bin and M1 crosses
  it at kΔx ≈ 2.3, for either order and every resolution.
- **OTVET, λ = L/4:** 0.8–0.93 of its first-order T at kΔx = 0.2–1.1,
  closer to its continuum solution.
- **OTVET, λ = L:** on its continuum solution to 8 % for kΔx = 0.15–1.5
  (the bins below have few modes and are the same at both orders), where
  the first-order run falls to 0.8–0.9 of it; so it is *further* from the
  exact solution at high k (1.7–1.8 against 1.3–1.5 times at
  kΔx = 1.1–1.5). The first-order
  diffusion pulled OTVET toward the exact curve there, the mirror image of
  M1. The last two bins are 1.3–1.5 times the exact solution against
  1.2.
- **Against the limiter-off linear solution** the code is within 2 % in
  the last bin and, for λ = L/4, at kΔx ≤ 0.1 (3–10 % above it there for
  λ = L), and above it in between: by up to 1.5–2.1 for M1 (the peak at
  kΔx ≈ 0.6–0.8, growing with λ/Δx) and 1.08–1.21 for OTVET. The limiter is active: the sources are white noise, so the
  injected field has an extremum in most cells, where the
  monotonized-central slope is zero and the scheme is locally first order
  (Godunov 1959; van Leer 1977). The limiter-off solution is therefore a
  lower bound in this test, not a prediction, unlike §7.1's for the
  first-order scheme. A field of sparse or smooth sources would sit closer
  to it; not tested.

**Cost.** The uniform test is 18 times slower than first order per substep
(64³, 400 substeps: 3 min 45 s against 12 s on 4 threads; §9 has the
breakdown). 128³ takes 30 min per 400 substeps here; 256³ would be 5 h at
λ = L/4 and 20 h at λ = L in this container and was not run.

**Not done:** 256³ (klone); a reionization run with the pair; the limiter's effect
with sparse sources; AMReX.

### 10.3 The late-end suite with `moment_inject = 2` (klone)

*2026-11-29, asked by the user: should `moment_inject = 2` be the default
of the paper's moment runs? Commit 6906bc5 (branch
`claude/great-hypatia-stoo2m`; §10.2 is that branch's later section on the
second-order transport). `moment_inject`: 0 = before the transport,
1 = after it (the default), 2 = the first cell of travel.*

**Runs.**

| run | what | solver | wall time |
|---|---|---|---|
| `reion512late_m1_fc` | the late-end suite's M1 with `moment_inject = 2` | serial, 1 rank × 192 threads | 12:16 h (original 9:10 h) |
| `reion512late_otvet_ga01_fc` | the suite's OTVET (`otvet_background = ga01`) with `moment_inject = 2` | serial, 1 rank × 192 threads | 13:03 h (original 10:06 h) |
| `rtconv_N256_rays_{m1,otvet}_inj2` | 256³ siblings in the configuration of `tools/hyak/rt_convergence.sh` | serial | 1:13 h each |

- The only other changes: `Luv` among the snapshot fields; the OTVET run
  also writes step 84 (the original's cubes there are read through
  `paper_view`).
- **Both originals ran on the serial solver** (no `rt_backend` key; one
  rank, 192 threads), M1 included. So both new runs do too, and no AMReX
  production run belongs to this comparison.
- **Cost:** 30–45 % more wall time per step late in the run (the serial
  loop over ~5 × 10⁵ sources × 27 cells × groups each substep), +34 % and
  +29 % over the whole run.
  The loop was threaded on 2026-11-30 (§10.4); these runs predate that.

**Checks before the runs** (klone, gcc 13, AMReX build with OpenMPI).

| check | result |
|---|---|
| plain build, fast suite | 183 of 183 pass |
| `ctest -L amrex_moments` | 128 of 128 pass, including the 14 `amrex_moment_{m1inj2,otvetinj2,m1recombinj2}_lognormal_16src_*`, `amrex_moment_amr_ranks_inject2` and `amrex_moment_amr_inject2_problem` |
| 30 steps of each original with the new executable, parameters unchanged | `stats.txt` of every step (1054 values) and the 7 cubes of step 23 identical |
| full loop at 256³, M1, `moment_inject = 2`, 38 steps (the sources turn on at step 19; 19 000–33 000 sources): serial RT against `rt_backend = amrex` slabs on 4 ranks × 48 threads | 112 fields and 1326 statistics identical (`compare.py --rtol 0 --atol-frac 0`); 161 of 162 files byte-identical, `ray.log` included (the other is `timing.txt`) |

The last check uses the criterion of the `amrex_moment_full_pair_*` tests,
byte identity, and their pairing: both runs with the AMReX executable,
`hydro_backend = amrex` and `pm_backend = amrex`; the reference with
`rt_backend = serial`, `amrex_state = 0`, the other with `amrex_state = 1`,
`amrex_slab = 1`. **The reference ran on one MPI rank**, for the reason
below.

**A defect found on the way (not fixed here).** With host state
(`amrex_state = 0`) on more than one rank, `update_sched_x` in
`apps/radhydro.cpp` broadcasts the x_HII,V of the ĉ schedule only when
the state is on the levels. Ranks ≥ 1 then keep ĉ at the schedule's first
value, their redundant serial RT differs once `c_reduced_schedule` moves,
and the hydro's copy-in mixes the ranks' gas.

- Seen as: the 4-rank reference left the slab run at step 29 (the
  schedule first moves at step 28) and was 1.8 % off in x_HII,V by step
  32; the plain serial sibling stayed within 0.03 % of the slab run.
- Restarts from step 28 agree bitwise for one step on 1, 2 and 4 ranks
  with `moment_inject` 0, 1 and 2, and part at the second: neither the
  injection nor the slab backend.
- The repository's pair tests do not combine the schedule with host state
  on several ranks. Production runs are not affected (one rank, or state
  on the levels). The fix is to broadcast whenever there is more than one
  rank.

**Results at 512³** (40 Mpc/h; the rays are `reion512late`; snapshots at
steps 69, 84, 93, 99; Γ is `gammaHI_avg`).

*Source cells* (cells with `Luv` > 0 in the new run, 4.8–5.0 × 10⁵): Γ
over the rays' in the same cell, median [ratio of the sums], and the mean
neutral fraction of those cells.

| z (rays' x_HII,V) | M1, 1 | **M1, 2** | OTVET, 1 | **OTVET, 2** |
|---|---|---|---|---|
| 6.48 (0.54) | 1.09 [1.25] | **0.89 [0.92]** | 1.06 [1.26] | **0.88 [0.94]** |
| 5.70 (0.80) | 0.97 [1.18] | **0.83 [0.88]** | 0.98 [1.24] | **0.85 [0.93]** |
| 5.24 (0.96) | 0.96 [1.11] | **0.85 [0.87]** | 1.05 [1.28] | **0.97 [1.04]** |
| 4.99 (1.00) | 1.06 [1.13] | **0.96 [0.93]** | 1.18 [1.40] | **1.10 [1.22]** |

| mean x_HI of the source cells | rays | M1, 1 | **M1, 2** | OTVET, 1 | **OTVET, 2** |
|---|---|---|---|---|---|
| z = 6.48 | 2.93 × 10⁻² | 2.85 × 10⁻² | **4.00 × 10⁻²** | 2.69 × 10⁻² | **3.80 × 10⁻²** |
| 5.70 | 1.48 × 10⁻² | 1.35 × 10⁻² | **1.88 × 10⁻²** | 1.21 × 10⁻² | **1.71 × 10⁻²** |
| 5.24 | 2.96 × 10⁻³ | 1.81 × 10⁻³ | **2.50 × 10⁻³** | 1.37 × 10⁻³ | **1.98 × 10⁻³** |
| 4.99 | 4.6 × 10⁻⁴ | 7.0 × 10⁻⁴ | **7.3 × 10⁻⁴** | 2.1 × 10⁻⁴ | **2.3 × 10⁻⁴** |
| fraction with x_HI > 0.5, z = 6.48 | 2.31 % | 2.15 % | **3.29 %** | 2.03 % | **3.13 %** |

*Around the 2000 brightest source cells at z = 5.70* (shell mean Γ over
the rays', median over the sources):

| distance [cells] | M1, 1 | **M1, 2** | OTVET, 1 | **OTVET, 2** |
|---|---|---|---|---|
| 0 (the source cell) | 1.67 | **1.02** | 1.72 | **1.06** |
| 1 (face neighbours) | 0.34 | **0.86** | 0.56 | **1.04** |
| 1.41, 1.73 | 0.64, 0.71 | **0.60, 0.58** | 0.91, 0.96 | **0.84, 0.81** |
| 2 | 0.84 | **0.72** | 0.99 | **0.88** |
| 3–8 | 0.75–0.72 | **0.70–0.69** | 0.88–0.81 | **0.84–0.78** |

![source cells](figures/moment_inject2_sources_512.png)

*Source cells of the 512³ suite at z = 5.70. Columns: the distribution of
Γ/Γ_rays over all source cells; the same by the cell's luminosity; the
shell means around the 2000 brightest; the neutral fraction of the source
cells. The 256³ counterpart with `moment_inject = 0`:
[`figures/moment_inject2_sources_256.png`](figures/moment_inject2_sources_256.png);
numbers: [`figures/moment_inject2_512.txt`](figures/moment_inject2_512.txt),
[`figures/moment_inject2_256.txt`](figures/moment_inject2_256.txt).*

- With `moment_inject = 1` the excess grows with the cell's luminosity
  (about 1.5 for the brightest twelfth, 0.85 for the faintest; read from
  the figure). With 2 the brightest are at the rays' value (about 0.96
  M1, 1.00 OTVET) and the faintest at about 0.8: a faint source cell
  shows the surrounding field, which both closures have 10–30 % below
  the rays' within 8 cells of bright sources, with either injection.
- So the median of `moment_inject = 1` near 1 is two errors cancelling
  (the own cell too bright, the surroundings too faint).

*Γ fluctuations:* P_Γ over the rays' and the correlation coefficient r
with the rays, `rt_suite_figures.py`'s spectra at k = 0.3, 0.5, 1, 2, 5,
8 h/Mpc.

| z | run | P_Γ / rays | r |
|---|---|---|---|
| 6.48 | M1, 1 | 0.93 0.64 0.76 0.80 1.01 1.09 | 0.977 0.858 0.694 0.840 0.966 0.985 |
| | **M1, 2** | 0.95 0.63 0.75 0.75 0.86 0.87 | 0.977 0.853 0.681 0.826 0.963 0.986 |
| | OTVET, 1 | 0.78 0.76 0.84 1.00 1.52 1.93 | 0.991 0.984 0.963 0.969 0.979 0.985 |
| | **OTVET, 2** | 0.79 0.76 0.78 0.88 1.23 1.47 | 0.992 0.984 0.961 0.968 0.981 0.987 |
| 5.70 | M1, 1 | 0.88 0.61 0.81 0.79 1.07 1.16 | 0.782 0.631 0.605 0.796 0.962 0.982 |
| | **M1, 2** | 0.91 0.66 0.85 0.79 0.98 0.99 | 0.791 0.643 0.601 0.785 0.960 0.984 |
| | OTVET, 1 | 0.89 0.83 1.03 1.15 1.61 2.00 | 0.985 0.957 0.945 0.949 0.968 0.971 |
| | **OTVET, 2** | 0.92 0.87 1.03 1.10 1.41 1.65 | 0.986 0.959 0.949 0.954 0.976 0.985 |
| 5.24 | M1, 1 | 0.25 0.37 0.43 0.46 0.86 0.98 | 0.677 0.299 0.461 0.754 0.955 0.979 |
| | **M1, 2** | 0.30 0.44 0.50 0.50 0.83 0.88 | 0.733 0.345 0.473 0.742 0.952 0.980 |
| | OTVET, 1 | 1.34 1.18 1.45 1.64 1.93 2.16 | 0.775 0.864 0.877 0.912 0.962 0.977 |
| | **OTVET, 2** | 1.36 1.21 1.45 1.58 1.71 1.82 | 0.794 0.875 0.883 0.918 0.965 0.979 |
| 4.99 | M1, 1 | 1.01 0.29 0.11 0.18 0.60 0.80 | 0.421 0.062 0.636 0.869 0.958 0.976 |
| | **M1, 2** | 0.52 0.28 0.12 0.18 0.57 0.70 | 0.470 0.335 0.622 0.845 0.953 0.974 |
| | OTVET, 1 | 7.22 3.64 4.03 4.03 3.79 3.62 | 0.853 0.834 0.910 0.939 0.958 0.963 |
| | **OTVET, 2** | 7.44 3.59 3.92 3.84 3.42 3.13 | 0.838 0.811 0.902 0.939 0.957 0.959 |

![power](figures/moment_inject2_power_512.png)

*P_Γ over the rays' and r(k) to the Nyquist wavenumber (40 h/Mpc), 512³.*

- **The gain is at the grid scale.** Above k ≈ 10 h/Mpc
  `moment_inject = 1` rises to 2.6–3.6 (M1) and 3.1–4.9 (OTVET) times the
  rays' power at the Nyquist wavenumber; with 2 it is 1.2–1.6 and
  1.3–2.1.
- **M1 at k = 5–8 h/Mpc is not closer.** At z = 6.48 and 5.70 it goes
  from 1–16 % above the rays to 1–14 % below; at k ≤ 2 it is unchanged
  before overlap (within 0.07). The excess that put `moment_inject = 1`
  near 1 there was the source cells'.
- **OTVET is closer at k = 5 and 8 at every epoch** (1.5–2.2 → 1.2–1.8
  before overlap), and at k = 2 except at z = 6.48 (1.00 → 0.88).
- **r:** M1 lower by up to 0.014 at k = 1–2 and equal or higher at the
  other k, before overlap; OTVET equal or higher (0.971 → 0.985 at
  k = 8, z = 5.70; its fall above k ≈ 10 at that epoch is gone).
- P_xHII and its r change by under 0.03 at x_HII,V ≈ 0.54 and 0.80. At
  z = 5.24 the runs with 2 are closer to the rays (P_xHII at k = 1: M1
  0.44 → 0.57, OTVET 0.54 → 0.63), as their x_HII,V is (below).

*History* (z at which x_HII,V is reached):

| x_HII,V | rays | M1, 1 | **M1, 2** | OTVET, 1 | **OTVET, 2** |
|---|---|---|---|---|---|
| 0.5 | 6.619 | 6.638 | **6.631** | 6.625 | **6.620** |
| 0.9 | 5.440 | 5.496 | **5.477** | 5.486 | **5.473** |
| 0.99 | 5.105 | 5.212 | **5.196** | 5.176 | **5.165** |
| 0.999 | 4.992 | 5.138 | **5.123** | 5.075 | **5.062** |

The shift from 1 to 2 is at most 0.019 in z for M1 and 0.014 for OTVET
(0.0074 and 0.0058 in x_HII,V), towards the rays.

*The ionised gas* (`igm_stats.py`: median Γ over x_HI < 0.01 in
10⁻¹² s⁻¹; 1/e mean free path from ionised starts in pMpc):

| z | | rays | M1, 1 | **M1, 2** | OTVET, 1 | **OTVET, 2** |
|---|---|---|---|---|---|---|
| 6.48 | Γ | 0.109 | 0.105 | **0.103** | 0.089 | **0.090** |
| | λ | 0.85 | 0.84 | **0.84** | 0.84 | **0.85** |
| 5.70 | Γ | 0.099 | 0.090 | **0.086** | 0.079 | **0.077** |
| | λ | 1.95 | 1.95 | **1.93** | 1.96 | **1.88** |
| 5.24 | Γ | 0.178 | 0.175 | **0.163** | 0.165 | **0.159** |
| | λ | 6.36 | 7.35 | **6.80** | 7.75 | **7.36** |
| 4.99 | Γ | 0.311 | 0.335 | **0.317** | 0.318 | **0.310** |
| | λ | 17.6 | 19.1 | **18.3** | 21.8 | **21.2** |

*The Γ PDF at z = 4.99* (fraction of the volume, Γ over its mean):

| | rays | M1, 1 | **M1, 2** | OTVET, 1 | **OTVET, 2** |
|---|---|---|---|---|---|
| below 10^-0.3 | 3.3 × 10⁻³ | 6 × 10⁻⁵ | **5 × 10⁻⁵** | 1 × 10⁻⁵ | **1 × 10⁻⁵** |
| above 10^0.5 | 5.3 × 10⁻⁴ | 2.5 × 10⁻⁴ | **2.4 × 10⁻⁴** | 2.4 × 10⁻³ | **2.4 × 10⁻³** |
| above 10^1.5 | 8.2 × 10⁻⁶ | 9.4 × 10⁻⁶ | **7.5 × 10⁻⁶** | 2.0 × 10⁻⁵ | **1.8 × 10⁻⁵** |

The injection moves neither tail by more than 20 %; the differences from
the rays are the closures'.

*τ_eff* (84 % − 16 % width over 50 Mpc/h at the observed mean flux):
5.70: rays 1.68, M1 1.75 → 1.78, OTVET 1.44 → 1.46; 4.99: rays 0.65, M1
0.68 → 0.71, OTVET 0.60 → 0.61. Changes of 1–4 %.

**Results at 256³** (20 Mpc/h, against the rays with f = 120; the rows of
`rt_convergence_cmp.py --ref256-f120`, k = 0.3, 0.5, 1, 2, 4, 8,
16 h/Mpc, at z = 5.74, the rays' x_HII,V = 0.79).

| run | P_Γ / rays | r | Γ in the source cells, median [sums] | mean x_HI of the source cells | x_HI of cells above 100 × the mean density |
|---|---|---|---|---|---|
| rays, f = 120 | 1 | 1 | 1 | 2.25 × 10⁻² | 0.199 |
| M1, 0 | 0.92 0.33 0.55 0.53 0.48 0.29 0.07 | 0.96 0.85 0.83 0.82 0.93 0.98 0.97 | 0.61 [0.32] | 8.07 × 10⁻² | 0.448 |
| M1, 1 | 1.01 0.45 0.71 0.80 0.94 1.03 1.28 | 0.97 0.89 0.86 0.87 0.96 0.99 0.99 | 1.13 [1.40] | 2.05 × 10⁻² | 0.284 |
| **M1, 2** | 1.05 0.48 0.71 0.79 0.87 0.87 0.93 | 0.97 0.90 0.85 0.86 0.96 0.99 1.00 | **0.90 [0.96]** | 2.78 × 10⁻² | 0.253 |
| OTVET, 0 | 0.83 0.89 1.00 0.98 0.95 0.83 0.41 | 0.99 1.00 0.99 0.98 0.98 0.99 0.98 | 0.73 [0.40] | 7.37 × 10⁻² | 0.355 |
| OTVET, 1 | 0.86 1.00 1.17 1.33 1.61 2.09 2.71 | 1.00 1.00 0.99 0.98 0.98 0.99 0.99 | 1.19 [1.49] | 1.81 × 10⁻² | 0.224 |
| **OTVET, 2** | 0.88 1.02 1.16 1.26 1.43 1.72 1.96 | 1.00 1.00 0.99 0.98 0.99 0.99 1.00 | **0.97 [1.04]** | 2.49 × 10⁻² | 0.207 |

- The same picture as at 512³ at the three other epochs
  (`moment_inject2_256.txt`). The source cells with 2: median 0.85–0.99
  and sums 0.92–0.98 for M1, median 0.97–0.99 and sums 1.04–1.09 for
  OTVET before overlap (1.25 [1.50] after it).
- The history moves by at most 0.019 (M1) and 0.011 (OTVET) in z.
- Two opposite signs in the neutral gas: until overlap the **source
  cells** are 35–45 % more neutral in the mean than with
  `moment_inject = 1`, while the **cells above 100 times the mean
  density** are 5–15 % less neutral (and 1.7–2 times less than with 0).
  For M1 that is closer to the rays at every epoch (z = 6.40: rays 0.147,
  M1 0.249 → 0.211).

**The four criteria of the decision.**

| criterion | M1 | OTVET |
|---|---|---|
| Γ in the source cells within about 10 % of the rays' | **Partly.** The brightest cells and the sums of the 256³ run: yes (sums 0.92–0.98). At 512³ the sums are 7–13 % low and the median 4–17 % low; `moment_inject = 1` has the median within 9 % and the sums 11–25 % high. | **Partly.** Sums within 7 % before overlap at both resolutions (1.22 after it at 512³; 1.40 with 1). The 512³ median is 12–15 % low at z ≥ 5.7. |
| P_Γ at k of a few h/Mpc closer to the rays', r no lower | **No.** k = 5–8 at z ≥ 5.7: from 1–16 % above to 1–14 % below; k ≤ 2 unchanged; r lower by up to 0.014 at k = 1–2. The gain is above k ≈ 10 h/Mpc. | **Yes** at k = 5 and 8 (and at k = 2 except at z = 6.48); r equal or higher before overlap. |
| history shifted by less than about 0.05 in z | **Yes** (≤ 0.019, towards the rays). | **Yes** (≤ 0.014, towards the rays). |
| the source cells' neutral fractions no higher than with `moment_inject = 1` | **No.** About 40 % higher in the mean until overlap (512³: 4.0 against 2.8 × 10⁻² at z = 6.48), and 27–37 % above the rays' at z ≥ 5.7. | **No.** About 40 % higher (3.8 against 2.7 × 10⁻²), 15–30 % above the rays' at z ≥ 5.7. |

**Not done:**

- The refined pair (`reion512late_amr_*`): left out on the user's
  instruction.
- An AMReX production run: none of the originals used the backend.
- A 512³ run with `moment_inject = 0` in this suite: none exists (the
  256³ series has it; `rtconv_N512_rays_m1_inj0` is the 20 Mpc/h box).
- The fix of the schedule broadcast above.
- The run logs are written with `--quiet`, so the moment-RT summary line
  is not in them; `moment_inject = 2` was confirmed from a separate
  non-quiet start of each parameter file.
- The source cells are those of the new runs' `Luv` (only they wrote it);
  the other runs' halos are found on nearly the same dark matter (their
  `Nsource` agree to 10⁻⁴). The `Luv`-weighted mean of the cell ratios is
  dominated by a few cells where the rays' Γ is small and is not used.

### 10.4 The injection threaded (serial solver)

*2026-11-30, asked by the user after §10.3's cost.*

The first-cell injection of the serial solver was one loop over the source
cells on one thread: about 3 of the 12–13 hours of the 512³ runs of §10.3.
It is now threaded, with the same result bit for bit.

- **Why it was serial.** Neighbouring sources share cells; a cell's moments
  are floats and each share is added with a rounding and followed by the
  realizability clamp, so the result depends on the order of the shares.
  The reference order is the sources in ascending cell index, each one's
  groups, each group's 27 offsets.
- **How it is threaded** (`moment_step_1`'s `inject`, `src/rt_moments.cpp`).
  A thread takes one receiving z plane and adds only the shares that land
  in it, from the sources of the planes below, of and above it, in that
  order. Every cell, and every plane's sum of the photons added, then sees
  the reference order. No two threads write the same cell. This is the
  rule the AMReX level already used across MPI ranks (§10.1).
- The scan for source cells (all N³ cells, every substep) is threaded by
  plane too, for every `moment_inject`.
- **`otvet_background = ga01`** needs each source's photons per group
  summed over its offsets in order. The shares are kept until the planes
  are done (27 × 5 doubles per source, about 0.5 GB for 5 × 10⁵ sources)
  and summed then, so the background's mean emission is unchanged too.
- `moment_inject = 0` and `1` add one cell per source and stay a loop over
  the sources (now from the per-plane lists, in the same order).

**Checks.** The previous binary on 1 thread against the new one on 1, 2, 3
and 4 threads, every output file and `ray.log` compared byte by byte
(`rt_driver`, 32³):

| problem | settings | result |
|---|---|---|
| `lognormal_16src`, 3 steps | M1, OTVET, OTVET + `ga01`, `moment_inject = 2` | identical |
| `lognormal_16src`, 3 steps | M1 with `moment_inject = 1` and `0`, OTVET + `ga01` with `1` | identical |
| 1477 sources, columns of adjacent sources, 3 steps | M1, OTVET + `ga01`, `moment_inject = 2` | identical |
| the same, 2 steps | OTVET, `moment_order = 2`, `moment_inject = 2` | identical |

**Not measured:** the speed-up at 512³ (klone). The AMReX level's injection
is still one host loop per rank.


### 10.5 Second order around isolated sources: beams along the grid axes

*2026-12-01, asked by the user: before M1 with `moment_order = 2` is run in
the 512³ suite, find why second order raised the small-scale power of Γ in
the full runs of §8.3 when it lowers it in the uniform test (§10.2). Done
with the constant-opacity tool of §7, in this container. The 256³ and 512³
runs of that request need klone and are not made.*

**Result.** Around a source with no neighbour within a mean free path,
second-order M1 does not produce a spherical field. The radiation collects
into six beams along the grid axes, about three cells in half-width, which
widen far more slowly than in proportion to distance; between them the
field is nearly empty. With
many sources per mean free path volume the beams overlap and second order
does what §9 intended. The change from one regime to the other is between
1 and 16 sources per λ³.

All runs: `moment_transfer`, M1, 64³, λ = 16 cells, 400 steps,
`moment_inject = 2` unless stated; first order with `moment_nsub = 4`,
second with 6. Tables in `docs/figures/moment_order2_point_source.txt`.

**1. The sign of the change depends on the source density.** T(k) of second
order over first order:

| sources per λ³ | kΔx = 0.24 | 0.47 | 0.67 | 0.95 | 1.34 |
|---|---|---|---|---|---|
| 0.016 (one source) | 1.14 | 1.23 | 1.25 | 1.24 | 1.19 |
| 0.06 | 1.15 | 1.24 | 1.25 | 1.24 | 1.19 |
| 1 | 1.11 | 1.16 | 1.21 | 1.27 | 1.21 |
| 16 | 0.86 | 0.67 | 0.65 | 0.73 | 0.89 |
| 256 | 0.86 | 0.65 | 0.60 | 0.63 | 0.75 |
| every cell (§10.2) | 0.87 | 0.68 | 0.62 | 0.65 | 0.77 |

First order with six substeps instead of four differs from four by at most
4 % in every row, so the substep count is not the cause.

**2. One source: the field on shells**, N over the exact
Σ exp(−r/λ)/(4πr²), same total (`tools/analysis/moment_point_source.py
shells`). "Axis" is the mean within 10° of a grid axis.

| run | shell (cells) | rms/mean over the shell | axis | face diagonal | body diagonal |
|---|---|---|---|---|---|
| first order | 8 | 0.04 | 1.06 | 0.96 | – |
| | 16 | 0.01 | 0.98 | 0.96 | 0.96 |
| second order | 8 | 0.82 | 3.1 | 0.05 | – |
| | 16 | 1.53 | 5.8 | 0.05 | 0.36 |
| second order, `moment_inject = 1` | 16 | 1.48 | 5.4 | 0.04 | 0.27 |
| second order, `moment_inject = 0` | 16 | 1.48 | 5.7 | 0.04 | 0.28 |
| OTVET, first order | 16 | 0.08 | 1.16 | 0.95 | 0.87 |
| OTVET, second order | 16 | 0.31 | 0.62 | 0.40 | 1.27 |

- The shell means are right to 10 % in every run (0.91–1.02 at 4–16
  cells): the photons are in the wrong directions, not at the wrong
  radius.
- In the plane of the source the second-order beam at 14 cells along x is
  5.9, 5.6, 4.8, 3.5, 2.1, 1.0, 0.3, 0.02 of the exact field at
  y = 0, …, 7 cells. Its half-width at half maximum is 3.0 cells at 10
  cells from the source and 3.4 at 14. On the face diagonal N is 0.93,
  0.62, 0.28, 0.08 of exact in the cells (i, i, 0), i = 2, …, 5: the
  radiation leaves the diagonals within five cells of the source.
- **It does not depend on the injection.** `moment_inject = 0`, `1` and `2`
  give the same beams, so this is the transport. It is therefore also what
  the full runs of §8.3 had (`moment_inject = 1`).
- OTVET's second order is anisotropic too, less (rms 0.3) and with the
  opposite pattern, the body diagonals high and the axes low.

**3. The slope limiter sets how strong it is** (a diagnostic build, not in
the repository; with the code's limiter its output is byte-identical to the
solver's). One source, shell at 16 cells; the last two columns are the
fraction of reconstructed face states and of cells, after the two-stage
average, that the realizability clamp changed:

| limiter | rms/mean | axis | face diagonal | faces clamped | cells clamped |
|---|---|---|---|---|---|
| minmod | 0.35 | 0.88 | 0.69 | 2.6 % | 3.1 % |
| monotonized central (the code's) | 1.53 | 5.8 | 0.05 | 10.8 % | 8.6 % |
| van Leer | 1.05 | 3.2 | 0.21 | 18.4 % | 12.7 % |
| central, unlimited | 1.90 | 8.0 | 0.16 | 28.6 % | 18.9 % |

The less the scheme dissipates, the stronger the beams. No limiter removes
them: minmod, the most diffusive, still has 35 % rms at one mean free path
against 1 % at first order. With a source in every cell the clamp never
acts under the first three limiters (0 of 7.5 × 10⁹ face states; the
unlimited run was not finished).

**4. Why (an interpretation; §10.7 tests the parts of it that can be tested).** In M1 a state with |F| = ĉN has
no pressure across its direction of travel, so parallel beams of any
profile across are a steady solution: nothing in the equations restores a
radial fan once the flux directions are parallel. The fan from a source one
cell wide has to be set up in the first few cells, where the directions are
not resolved. At first order the GLF dissipation there is as large as the
flux; it mixes photons of neighbouring cells with different directions,
which lowers |F|/ĉN and gives the pressure that spreads the flow. Second
order removes most of that dissipation. Whether the clamps of item 3 add to
it was not separated. Low-dissipation flux functions are known to make M1's
isolated sources less isotropic (the HLL against the GLF flux in Rosdahl et
al. 2013, MNRAS 436, 2188, their figure 1 – cited from memory, not
checked).

**5. A statistic for the full runs** (`moment_point_source.py aniso`):
T(k) of the modes with one wavevector component zero over that of the modes
with all three nonzero. A beam along a grid axis puts its power in the
first set; the exact transfer function gives 1.

| sources per λ³ | order | kΔx = 0.20 | 0.40 | 0.79 | 1.58 |
|---|---|---|---|---|---|
| 0.016 | 1 | 0.94 | 1.03 | 1.05 | 1.06 |
| | 2 | 1.24 | 1.37 | 1.24 | 1.09 |
| 1 | 1 | 1.00 | 1.04 | 1.05 | 1.06 |
| | 2 | 1.05 | 1.19 | 1.18 | 1.10 |
| 16 | 1 | 0.89 | 1.00 | 1.04 | 1.06 |
| | 2 | 0.85 | 0.99 | 1.05 | 1.07 |
| every cell | 1 | 0.96 | 1.06 | 1.04 | 1.06 |
| | 2 | 0.95 | 1.07 | 1.05 | 1.07 |

The same ratio of P_Γ, of a second-order run over the rays' at the same
x_V, measures the beams in a reionization run without a model.

**What this means for the planned 512³ run.**

- A second-order M1 run cannot be read as "M1 with less numerical
  diffusion" wherever a cell is lit by few sources per λ³: there its extra
  small-scale power is beams, an artefact of its own. The §8.3 results
  (more power than first order at k ≥ 2 h/Mpc during reionization, lower
  r_Γ with the rays) are what beams would give.
- Where there are many sources per λ³ it can be read that way. The suite
  has about 5 × 10⁵ source cells in 512³ (§10.3), one per (6.5 cells)³, so 16 per
  λ³ needs λ above about 16 cells, 1.3 h⁻¹ comoving Mpc: true after
  overlap, not in small bubbles. This count takes equal sources; a steep
  luminosity function lowers the effective number, so it is a lower limit
  on λ.
- So measure the anisotropy ratio of P_Γ at 256³ before the 512³ run is
  spent, at a few x_V and after overlap, for the rays, first-order and
  second-order M1. Above a few per cent over the rays' ratio, the epoch is
  in the beam regime.

**Not done.** No change to the solver; `moment_order = 2` is as it was. A
limiter option would not remove the beams (item 3). No full-physics run
with second order here; the 256³ pair and the 512³ run of the request.

### 10.6 Does second-order M1 make grid-axis beams in a reionization box? (256³, klone)

*2026-12-03, asked by the user. §10.5 finds that second-order M1 sends the light of isolated sources
along the grid axes. This section measures whether a reionization run is
in that regime, to decide whether a 512³ run with `moment_order = 2` is
worth making.*

**Answer.** It is, at every epoch: from x_HII,V = 0.12 to after overlap
the power of Γ_HI in the wavevectors that lie in a coordinate plane is
1.25–2 times the rays' share at k ≈ 4–13 h/Mpc, where first order's is
within 9 % of it. Around the 100 brightest sources Γ along the axes is
1.25–1.5 times Γ along the face diagonals at 8 cells, relative to the
rays. By the user's rule the 512³ run `reion512late_m1_fc_o2` was not
made. (The user then asked for it; it is in §10.9, with the same
result.)

**Runs** (`tools/hyak/rt_convergence.sh beam`, 256³, 20 Mpc/h, the
`rtconv` series' ICs and physics, the frozen binary of `main` 8248903,
one cpu-g2 node and 192 threads each, in `$RUNS/rtconv_N256_beam_*`):

| run | settings | label | wall time | RT | RT substeps | s per substep |
|---|---|---|---|---|---|---|
| `beam_rays` | the rays | Rays | 2.69 h | 2.40 h | – | – |
| `beam_m1` | M1, `moment_inject = 2` | M1 | 1.13 h | 0.99 h | 7745 | 0.46 |
| `beam_m1_n6` | the same with `moment_nsub = 6` (the control for the substeps) | M1 n6 | 1.43 h | 1.30 h | 7749 | 0.60 |
| `beam_m1_o2` | the same with `moment_order = 2`, `moment_nsub = 6` | M1 o2 | 8.87 h | 8.74 h | 7837 | 4.01 |

- The first two repeat `rtconv_N256_rays` and `rtconv_N256_rays_m1_inj2`
  with more output redshifts (`zdata1` = 15, 9.15, 7.4, 7, 6.6, 6.5, 6.25,
  6, 5.75, 5.5, 5.25, 5, 4.75), because those runs have no cubes below
  x_HII,V = 0.42 and one after overlap.
- **Check:** the 56 cubes of the steps both have (after step 20) are
  identical byte for byte, and so is `stats.txt` of all 50 shared steps
  apart from the output counter `idata1`. So neither the output schedule
  nor the binary (the threaded injection of §10.4) changes a run.
- Snapshots: steps 26, 32, 34, 36, 37, 38, 40, 42, 45, 47, 49, 52. The
  runs are compared at the same step. Second order's x_HII,V is
  0.006–0.024 above the rays' there (0.123 against 0.117 at step 26).
- M1 n6 agrees with M1 to 0.01 in A and in the stacks, and has up to
  5 % more P_Γ at k ≥ 10 h/Mpc. It is left out of the tables (it is in
  the data files). The substeps are not the cause of anything here.

**Step 0.** `main` 8248903 built on klone (gcc 13.2, Release, OpenMP,
FFTW3f float-omp); the fast suite passes, 188 of 188. The threaded
injection of §10.4, measured at 256³ on 192 threads over the same 49
steps and 7021 substeps (`beam_m1` against `rtconv_N256_rays_m1_inj2`,
which the binary before §10.4 ran):

| | RT total | per substep | per substep, steps 45–49 | run total |
|---|---|---|---|---|
| before §10.4 | 1.10 h | 0.56 s | 1.10 s | 1.22 h |
| `main` | 0.83 h | 0.42 s | 0.82 s | 0.95 h |

That is 1.33 times faster in the RT. The two runs were on different
nodes, and no 512³ run was made with the new binary, so §10.4's "not
measured at 512³" still stands.

**Measures** (`tools/analysis/gamma_beams.py`; the field is
`gammaHI_avg`):

- `aniso`: A(k) = the mean power of the modes with exactly one wavevector
  component zero over that of the modes with all three nonzero, in
  `gamma_power.py`'s |k| bins, for Γ_HI and x_HII. A beam along a grid
  axis is narrow across two axes and long along one, so its power is in
  the first set. Reported as R = A_run/A_rays. The error is the scatter
  of R between the three coordinate planes taken one at a time, divided
  by √3.
- The same command writes P_run/P_rays by the direction of the
  wavevector: "plane" as above, "near" (no zero component, within 6° of
  a coordinate plane) and "far" (more than 17° from all three).
- `stacks`: Γ/Γ_rays in the same cells around the brightest source
  cells, in shells 0.8 r to 1.25 r for r = 2, 4, 8, 16 and 32 cells, for
  the cells within 10° of a grid axis, of a face diagonal and of a body
  diagonal.
- `slices`: log Γ through the brightest sources, the runs side by side.
- `nsrc`: the sources per λ³, by count and by (ΣL)²/ΣL², with λ the 1/e
  mean free path from ionized starts (`igm_stats.py`).

**The rule** (the user's): an epoch is in the beam regime if A of second
order exceeds the rays' by more than 5 % and by more than three times the
error while first order's does not, or if the axis and face-diagonal
stacks differ by more than 20 % at r ≥ 8 cells.

**1. The anisotropy of P_Γ.** R ± error per bin; the header is the bin's
k in h/Mpc; `*` marks R − 1 above 0.05 and above three errors. "rays,
A − 1" is the rays' own departure from 1, the noise floor of A itself.
Below k ≈ 2.5 h/Mpc a bin has under 100 modes in the planes, the rays'
own A scatters by up to ±0.7, and nothing can be told.

| z | x_V | run | 2.7 | 3.4 | 4.2 | 5.3 | 6.7 | 8.3 | 10.4 | 13.1 | 16.4 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| | | modes in the planes | 162 | 204 | 372 | 570 | 918 | 1428 | 2214 | 3522 | 5628 |
| 9.10 | 0.12 | rays, A − 1 | +0.02 | +0.19 | +0.17 | +0.21 | +0.15 | +0.05 | +0.17 | +0.03 | +0.05 |
| | | M1 | 0.93 ± 0.05 | 0.96 ± 0.08 | 1.01 ± 0.02 | 1.02 ± 0.03 | 1.01 ± 0.03 | 1.01 ± 0.04 | 1.02 ± 0.02 | 1.05 ± 0.02 | 1.05 ± 0.01* |
| | | M1 o2 | 1.32 ± 0.25 | 1.34 ± 0.11 | 1.48 ± 0.06* | 1.44 ± 0.07* | 1.41 ± 0.05* | 1.44 ± 0.02* | 1.37 ± 0.05* | 1.25 ± 0.03* | 1.15 ± 0.02* |
| 7.35 | 0.31 | rays, A − 1 | -0.04 | +0.14 | +0.12 | +0.13 | +0.12 | +0.10 | +0.10 | +0.01 | +0.04 |
| | | M1 | 0.97 ± 0.03 | 0.93 ± 0.07 | 0.97 ± 0.04 | 1.00 ± 0.00 | 1.00 ± 0.05 | 1.01 ± 0.03 | 1.02 ± 0.02 | 1.04 ± 0.01 | 1.05 ± 0.01* |
| | | M1 o2 | 1.05 ± 0.15 | 1.16 ± 0.19 | 1.30 ± 0.03* | 1.47 ± 0.10* | 1.45 ± 0.11* | 1.42 ± 0.02* | 1.31 ± 0.01* | 1.24 ± 0.02* | 1.15 ± 0.01* |
| 6.93 | 0.42 | rays, A − 1 | -0.00 | +0.10 | +0.06 | +0.16 | +0.13 | +0.13 | +0.06 | +0.06 | +0.06 |
| | | M1 | 0.97 ± 0.08 | 0.96 ± 0.04 | 1.01 ± 0.02 | 1.01 ± 0.02 | 1.01 ± 0.03 | 1.01 ± 0.02 | 1.01 ± 0.01 | 1.01 ± 0.02 | 1.04 ± 0.03 |
| | | M1 o2 | 1.10 ± 0.24 | 1.24 ± 0.11 | 1.34 ± 0.05* | 1.47 ± 0.13* | 1.50 ± 0.13* | 1.44 ± 0.04* | 1.36 ± 0.03* | 1.27 ± 0.05* | 1.17 ± 0.03* |
| 6.56 | 0.52 | rays, A − 1 | -0.06 | +0.11 | +0.07 | +0.17 | +0.10 | +0.13 | +0.04 | +0.09 | +0.08 |
| | | M1 | 0.97 ± 0.06 | 0.96 ± 0.06 | 0.96 ± 0.05 | 0.99 ± 0.02 | 1.00 ± 0.04 | 1.01 ± 0.02 | 1.02 ± 0.02 | 1.03 ± 0.01 | 1.05 ± 0.02 |
| | | M1 o2 | 1.33 ± 0.41 | 1.34 ± 0.25 | 1.30 ± 0.10* | 1.47 ± 0.10* | 1.55 ± 0.10* | 1.43 ± 0.06* | 1.41 ± 0.02* | 1.28 ± 0.02* | 1.17 ± 0.03* |
| 6.40 | 0.57 | rays, A − 1 | -0.05 | +0.03 | -0.02 | +0.12 | +0.05 | +0.11 | -0.02 | +0.10 | +0.09 |
| | | M1 | 0.98 ± 0.02 | 0.98 ± 0.06 | 0.97 ± 0.05 | 0.99 ± 0.03 | 1.03 ± 0.05 | 1.02 ± 0.02 | 1.02 ± 0.02 | 1.02 ± 0.02 | 1.03 ± 0.02 |
| | | M1 o2 | 1.30 ± 0.40 | 1.39 ± 0.29 | 1.30 ± 0.11 | 1.49 ± 0.09* | 1.58 ± 0.09* | 1.41 ± 0.02* | 1.38 ± 0.02* | 1.28 ± 0.01* | 1.13 ± 0.03* |
| 6.25 | 0.62 | rays, A − 1 | -0.03 | +0.03 | -0.01 | +0.12 | +0.05 | +0.12 | +0.02 | +0.13 | +0.09 |
| | | M1 | 1.02 ± 0.03 | 0.99 ± 0.06 | 0.97 ± 0.02 | 0.99 ± 0.03 | 1.04 ± 0.03 | 1.03 ± 0.02 | 1.02 ± 0.02 | 1.02 ± 0.02 | 1.03 ± 0.02 |
| | | M1 o2 | 1.38 ± 0.40 | 1.52 ± 0.30 | 1.46 ± 0.12* | 1.63 ± 0.14* | 1.63 ± 0.11* | 1.49 ± 0.05* | 1.39 ± 0.03* | 1.26 ± 0.02* | 1.14 ± 0.03* |
| 5.98 | 0.71 | rays, A − 1 | -0.06 | +0.00 | -0.05 | +0.02 | -0.03 | +0.15 | +0.04 | +0.05 | +0.02 |
| | | M1 | 1.07 ± 0.06 | 1.01 ± 0.05 | 0.99 ± 0.04 | 1.00 ± 0.02 | 1.02 ± 0.03 | 1.01 ± 0.02 | 1.03 ± 0.01 | 1.04 ± 0.01 | 1.06 ± 0.01* |
| | | M1 o2 | 1.49 ± 0.44 | 1.51 ± 0.29 | 1.49 ± 0.11* | 1.67 ± 0.14* | 1.68 ± 0.12* | 1.55 ± 0.06* | 1.41 ± 0.03* | 1.28 ± 0.02* | 1.18 ± 0.02* |
| 5.74 | 0.79 | rays, A − 1 | -0.01 | -0.02 | +0.01 | +0.03 | -0.05 | +0.08 | +0.00 | +0.00 | -0.03 |
| | | M1 | 1.04 ± 0.05 | 1.00 ± 0.04 | 0.98 ± 0.04 | 1.00 ± 0.00 | 1.02 ± 0.02 | 1.02 ± 0.01 | 1.04 ± 0.01 | 1.05 ± 0.01 | 1.06 ± 0.01* |
| | | M1 o2 | 1.28 ± 0.44 | 1.48 ± 0.29 | 1.53 ± 0.18 | 1.66 ± 0.15* | 1.75 ± 0.08* | 1.52 ± 0.06* | 1.43 ± 0.04* | 1.28 ± 0.03* | 1.18 ± 0.02* |
| 5.40 | 0.92 | rays, A − 1 | -0.07 | -0.03 | -0.01 | +0.05 | -0.04 | +0.05 | -0.07 | -0.07 | -0.04 |
| | | M1 | 0.99 ± 0.06 | 0.97 ± 0.06 | 1.00 ± 0.04 | 0.99 ± 0.03 | 1.01 ± 0.03 | 1.03 ± 0.02 | 1.05 ± 0.02 | 1.06 ± 0.02* | 1.06 ± 0.01* |
| | | M1 o2 | 1.29 ± 0.22 | 1.53 ± 0.29 | 1.59 ± 0.21 | 1.61 ± 0.13* | 1.70 ± 0.05* | 1.57 ± 0.06* | 1.45 ± 0.07* | 1.28 ± 0.03* | 1.17 ± 0.02* |
| 5.18 | 0.98 | rays, A − 1 | -0.06 | -0.06 | -0.06 | +0.02 | -0.06 | +0.02 | -0.08 | -0.02 | +0.03 |
| | | M1 | 1.03 ± 0.09 | 0.96 ± 0.02 | 1.01 ± 0.00 | 1.03 ± 0.03 | 1.01 ± 0.04 | 1.04 ± 0.01 | 1.06 ± 0.01* | 1.07 ± 0.01* | 1.07 ± 0.02* |
| | | M1 o2 | 1.54 ± 0.38 | 1.57 ± 0.25 | 1.75 ± 0.26 | 1.75 ± 0.06* | 1.84 ± 0.03* | 1.71 ± 0.07* | 1.54 ± 0.06* | 1.32 ± 0.03* | 1.17 ± 0.03* |
| 4.96 | 1.00 | rays, A − 1 | -0.09 | -0.07 | -0.06 | +0.03 | -0.07 | -0.01 | -0.11 | -0.06 | -0.07 |
| | | M1 | 1.07 ± 0.04 | 0.93 ± 0.04 | 0.95 ± 0.05 | 1.01 ± 0.02 | 1.04 ± 0.03 | 1.06 ± 0.02 | 1.08 ± 0.03 | 1.09 ± 0.03 | 1.08 ± 0.02* |
| | | M1 o2 | 1.42 ± 0.28 | 1.46 ± 0.21 | 1.54 ± 0.24 | 1.62 ± 0.17* | 1.79 ± 0.15* | 1.69 ± 0.10* | 1.66 ± 0.07* | 1.52 ± 0.01* | 1.25 ± 0.02* |
| 4.69 | 1.00 | rays, A − 1 | -0.09 | -0.03 | -0.10 | -0.06 | -0.11 | +0.06 | +0.04 | +0.01 | -0.06 |
| | | M1 | 1.12 ± 0.02* | 1.04 ± 0.05 | 1.01 ± 0.08 | 1.02 ± 0.18 | 1.06 ± 0.16 | 0.97 ± 0.12 | 0.91 ± 0.11 | 0.99 ± 0.05 | 1.13 ± 0.06 |
| | | M1 o2 | 1.95 ± 0.34 | 1.99 ± 0.41 | 2.24 ± 0.49 | 2.05 ± 0.24* | 2.02 ± 0.19* | 1.87 ± 0.23* | 1.70 ± 0.13* | 1.50 ± 0.08* | 1.31 ± 0.04* |

- Second order: R = 1.3–1.8 at k = 4–10 h/Mpc at every epoch, falling to
  1.13–1.3 at k = 16; 1.7–2.2 at the last snapshot, with larger errors.
- First order: within 6 % at k = 4–8 at every epoch. It is 1.03–1.08 at
  k = 16 (marked in some bins), more after overlap. That is a small
  anisotropy of the first-order scheme at the grid scale.
- P_xHII: second order is 1.1–1.35 in one to three bins at
  k ≈ 2–4 h/Mpc before x_HII,V ≈ 0.8, and 1.13–1.3 at k = 4–16 at
  x_HII,V = 0.12; none at x_HII,V ≥ 0.9 apart from one bin at
  k = 2.2 at the last snapshot
  ([`figures/moment_beams_256_aniso.txt`](figures/moment_beams_256_aniso.txt)).

![anisotropy](figures/moment_beams_256_aniso.png)

*A of the rays (black) and R of first-order (blue) and second-order M1
(orange), for Γ_HI (top) and x_HII (bottom), at x_HII,V = 0.31, 0.71,
0.92 and after overlap.*

**2. Directional stacks.** Γ/Γ_rays summed over the cells of a direction
class around the 100 brightest source cells (0.37–0.46 of the
luminosity), the axis class over the face-diagonal class:

| z | run | r = 4 | r = 8 | r = 16 | r = 32 |
|---|---|---|---|---|---|
| 9.10 | M1 | 1.161 | 1.022 | 0.984 | 0.972 |
| 9.10 | M1 o2 | 1.542 | 1.453 | 1.237 | 1.059 |
| 7.35 | M1 | 1.180 | 1.012 | 0.982 | 0.976 |
| 7.35 | M1 o2 | 1.607 | 1.339 | 1.162 | 1.051 |
| 6.93 | M1 | 1.137 | 1.007 | 0.990 | 0.976 |
| 6.93 | M1 o2 | 1.504 | 1.390 | 1.187 | 1.073 |
| 6.56 | M1 | 1.153 | 1.011 | 0.989 | 0.988 |
| 6.56 | M1 o2 | 1.586 | 1.428 | 1.220 | 1.072 |
| 6.40 | M1 | 1.173 | 1.009 | 0.996 | 0.984 |
| 6.40 | M1 o2 | 1.604 | 1.403 | 1.198 | 1.067 |
| 6.25 | M1 | 1.206 | 1.011 | 0.993 | 0.996 |
| 6.25 | M1 o2 | 1.572 | 1.384 | 1.193 | 1.073 |
| 5.98 | M1 | 1.216 | 1.045 | 1.014 | 1.003 |
| 5.98 | M1 o2 | 1.683 | 1.494 | 1.264 | 1.080 |
| 5.74 | M1 | 1.179 | 1.030 | 0.992 | 0.994 |
| 5.74 | M1 o2 | 1.683 | 1.527 | 1.253 | 1.075 |
| 5.40 | M1 | 1.219 | 1.043 | 0.999 | 0.987 |
| 5.40 | M1 o2 | 1.711 | 1.521 | 1.183 | 1.049 |
| 5.18 | M1 | 1.132 | 1.024 | 0.997 | 0.990 |
| 5.18 | M1 o2 | 1.486 | 1.463 | 1.148 | 1.037 |
| 4.96 | M1 | 1.172 | 1.009 | 0.993 | 0.993 |
| 4.96 | M1 o2 | 1.471 | 1.250 | 1.066 | 1.020 |
| 4.69 | M1 | 1.079 | 0.988 | 1.003 | 0.996 |
| 4.69 | M1 o2 | 1.295 | 1.126 | 1.037 | 1.010 |

- Second order: 1.25–1.53 at r = 8 until z = 4.96, 1.15–1.26 at r = 16
  before overlap, 1.13 at r = 8 at the last snapshot. The excess is both
  more light along the axes and less along the diagonals: at
  x_HII,V = 0.31 and r = 8, Γ/Γ_rays is 1.05 on the axes, 0.78 on the
  face diagonals and 0.82 on the body diagonals, where first order has
  0.84, 0.83 and 0.83.
- First order: 1.08–1.22 at r = 4 (the 27-cell injection's footprint),
  within 5 % from r = 8.
- Around the 1000 brightest source cells (0.69–0.81 of the luminosity)
  second order's ratio is 1.05–1.11 at r = 8 before overlap and 1.01–1.03
  after: under the rule's 20 %. The beams are those of the brightest
  sources ([`figures/moment_beams_256_stacks.txt`](figures/moment_beams_256_stacks.txt)).

**3. Slices.**

![slices at z = 7.35](figures/moment_beams_256_slices_z7.35.png)

![slices at z = 4.96](figures/moment_beams_256_slices_z4.96.png)

*log Γ_HI in the plane of the three brightest source cells, 81 cells
across, at x_HII,V = 0.31 (top figure) and after overlap (bottom): rays,
M1, M1 n6, M1 o2. The colour scale is per row.*

Second order draws crosses along the grid axes through the bright
sources at both epochs, and at x_HII,V = 0.31 the ionized region itself
is a cross. After overlap the crosses sit on a background that is as
smooth as first order's.

**4. Sources per λ³** (the rays' run; N_grid³ λ³ in cells):

| z | x_V | λ (cells) | source cells | (ΣL)²/ΣL² | per λ³, by count | per λ³, by (ΣL)²/ΣL² |
|---|---|---|---|---|---|---|
| 9.10 | 0.12 | 10 | 9933 | 216 | 0.62 | 0.013 |
| 7.35 | 0.31 | 24 | 23826 | 336 | 20 | 0.28 |
| 6.93 | 0.42 | 31 | 26470 | 393 | 46 | 0.69 |
| 6.56 | 0.52 | 38 | 29678 | 388 | 99 | 1.3 |
| 6.40 | 0.57 | 42 | 30484 | 396 | 136 | 1.8 |
| 6.25 | 0.62 | 46 | 31123 | 387 | 175 | 2.2 |
| 5.98 | 0.71 | 54 | 32879 | 311 | 317 | 3 |
| 5.74 | 0.79 | 70 | 33292 | 312 | 686 | 6.4 |
| 5.40 | 0.92 | 138 | 34779 | 317 | 5430 | 50 |
| 5.18 | 0.98 | 319 | 35071 | 297 | 6.8e+04 | 574 |
| 4.96 | 1.00 | 834 | 34910 | 322 | 1.2e+06 | 1.1e+04 |
| 4.69 | 1.00 | 1453 | 35131 | 298 | 6.4e+06 | 5.4e+04 |

- By count the box passes §10.5's threshold of 16 sources per λ³ from
  x_HII,V ≈ 0.3. Weighted by luminosity it passes 1 at x_HII,V ≈ 0.5 and
  16 only at x_HII,V ≈ 0.85–0.9.
- After overlap λ is 3 to 6 box lengths and there are at least 10⁴
  sources per λ³ by either count, yet R is 1.5–2. **Many sources per λ³
  do not remove the beams from P_Γ** (in §10.5's test box 16 per λ³
  did): Γ near a bright source is still that source's,
  out to the radius where it falls to the background (the stacks: 16
  cells or more before overlap, about 8 after).

**5. P_Γ, the ionized gas and the source cells against the rays.**

P_Γ/P_Γ(rays), all modes:

| z | x_V | run | 0.31 | 0.72 | 1.4 | 2.7 | 5.3 | 10.4 | 16.4 |
|---|---|---|---|---|---|---|---|---|---|
| 9.10 | 0.12 | M1 | 1.05 | 1.00 | 0.92 | 0.89 | 0.91 | 0.91 | 0.98 |
| | | M1 o2 | 0.90 | 0.82 | 0.84 | 0.97 | 1.15 | 1.11 | 1.15 |
| 7.35 | 0.31 | M1 | 1.05 | 0.87 | 1.07 | 0.87 | 0.85 | 0.88 | 0.94 |
| | | M1 o2 | 0.93 | 0.78 | 1.03 | 1.13 | 1.27 | 1.21 | 1.19 |
| 6.93 | 0.42 | M1 | 1.06 | 0.92 | 0.92 | 0.88 | 0.86 | 0.89 | 0.95 |
| | | M1 o2 | 0.96 | 0.90 | 0.93 | 1.25 | 1.34 | 1.27 | 1.23 |
| 6.56 | 0.52 | M1 | 1.08 | 0.95 | 0.82 | 0.90 | 0.85 | 0.88 | 0.95 |
| | | M1 o2 | 0.98 | 0.99 | 0.91 | 1.31 | 1.36 | 1.29 | 1.26 |
| 6.40 | 0.57 | M1 | 1.09 | 0.95 | 0.85 | 0.92 | 0.87 | 0.89 | 0.96 |
| | | M1 o2 | 0.99 | 1.03 | 0.97 | 1.33 | 1.37 | 1.27 | 1.27 |
| 6.25 | 0.62 | M1 | 1.09 | 0.93 | 0.89 | 0.91 | 0.86 | 0.88 | 0.94 |
| | | M1 o2 | 1.00 | 1.05 | 0.99 | 1.31 | 1.36 | 1.28 | 1.24 |
| 5.98 | 0.71 | M1 | 1.13 | 1.07 | 1.00 | 0.86 | 0.86 | 0.87 | 0.93 |
| | | M1 o2 | 1.00 | 1.23 | 1.15 | 1.27 | 1.33 | 1.25 | 1.24 |
| 5.74 | 0.79 | M1 | 1.05 | 1.19 | 1.03 | 0.88 | 0.88 | 0.88 | 0.94 |
| | | M1 o2 | 0.95 | 1.21 | 1.12 | 1.30 | 1.37 | 1.27 | 1.27 |
| 5.40 | 0.92 | M1 | 0.73 | 1.32 | 1.06 | 0.98 | 1.02 | 1.00 | 1.09 |
| | | M1 o2 | 0.62 | 1.38 | 1.15 | 1.45 | 1.62 | 1.47 | 1.49 |
| 5.18 | 0.98 | M1 | 0.08 | 0.72 | 0.82 | 0.82 | 0.94 | 0.98 | 1.06 |
| | | M1 o2 | 0.06 | 0.76 | 0.82 | 1.14 | 1.36 | 1.37 | 1.36 |
| 4.96 | 1.00 | M1 | 0.04 | 0.22 | 0.24 | 0.49 | 0.62 | 0.68 | 0.76 |
| | | M1 o2 | 0.02 | 0.39 | 0.40 | 0.69 | 0.93 | 0.92 | 0.99 |
| 4.69 | 1.00 | M1 | 0.06 | 0.09 | 0.12 | 0.33 | 0.49 | 0.72 | 0.75 |
| | | M1 o2 | 0.10 | 0.22 | 0.26 | 0.56 | 0.79 | 1.03 | 1.11 |

r(k) with the rays:

| z | x_V | run | 0.31 | 0.72 | 1.4 | 2.7 | 5.3 | 10.4 | 16.4 |
|---|---|---|---|---|---|---|---|---|---|
| 9.10 | 0.12 | M1 | 1.00 | 0.99 | 0.96 | 0.96 | 0.99 | 1.00 | 1.00 |
| | | M1 o2 | 1.00 | 0.99 | 0.94 | 0.88 | 0.91 | 0.96 | 0.99 |
| 7.35 | 0.31 | M1 | 1.00 | 0.95 | 0.92 | 0.91 | 0.97 | 0.99 | 1.00 |
| | | M1 o2 | 1.00 | 0.95 | 0.88 | 0.78 | 0.86 | 0.95 | 0.99 |
| 6.93 | 0.42 | M1 | 1.00 | 0.92 | 0.89 | 0.89 | 0.97 | 0.99 | 0.99 |
| | | M1 o2 | 0.99 | 0.91 | 0.86 | 0.75 | 0.83 | 0.95 | 0.99 |
| 6.56 | 0.52 | M1 | 0.99 | 0.88 | 0.85 | 0.89 | 0.97 | 0.99 | 1.00 |
| | | M1 o2 | 0.99 | 0.87 | 0.81 | 0.74 | 0.82 | 0.95 | 0.99 |
| 6.40 | 0.57 | M1 | 0.99 | 0.86 | 0.85 | 0.88 | 0.96 | 0.99 | 0.99 |
| | | M1 o2 | 0.99 | 0.84 | 0.81 | 0.72 | 0.82 | 0.95 | 0.99 |
| 6.25 | 0.62 | M1 | 0.99 | 0.84 | 0.85 | 0.89 | 0.96 | 0.99 | 0.99 |
| | | M1 o2 | 0.99 | 0.82 | 0.81 | 0.72 | 0.82 | 0.95 | 0.98 |
| 5.98 | 0.71 | M1 | 0.98 | 0.77 | 0.86 | 0.90 | 0.97 | 0.98 | 0.98 |
| | | M1 o2 | 0.98 | 0.76 | 0.83 | 0.75 | 0.86 | 0.95 | 0.99 |
| 5.74 | 0.79 | M1 | 0.97 | 0.74 | 0.85 | 0.90 | 0.97 | 0.99 | 0.99 |
| | | M1 o2 | 0.97 | 0.75 | 0.81 | 0.76 | 0.85 | 0.96 | 0.99 |
| 5.40 | 0.92 | M1 | 0.95 | 0.69 | 0.80 | 0.89 | 0.97 | 0.99 | 0.99 |
| | | M1 o2 | 0.93 | 0.72 | 0.74 | 0.73 | 0.84 | 0.95 | 0.98 |
| 5.18 | 0.98 | M1 | 0.79 | 0.73 | 0.79 | 0.88 | 0.96 | 0.99 | 0.99 |
| | | M1 o2 | 0.85 | 0.74 | 0.74 | 0.72 | 0.83 | 0.95 | 0.98 |
| 4.96 | 1.00 | M1 | 0.79 | 0.84 | 0.81 | 0.90 | 0.96 | 0.99 | 0.99 |
| | | M1 o2 | 0.94 | 0.83 | 0.75 | 0.73 | 0.81 | 0.91 | 0.93 |
| 4.69 | 1.00 | M1 | 0.96 | 0.82 | 0.78 | 0.88 | 0.91 | 0.66 | 0.70 |
| | | M1 o2 | 0.94 | 0.79 | 0.72 | 0.71 | 0.82 | 0.93 | 0.97 |

Ratios to the rays (median Γ over x_HI < 0.01; λ the 1/e mean free path
from ionized starts; Γ in the source cells):

| z | x_V rays | x_V M1 | x_V M1 o2 | median Γ: M1 | M1 o2 | λ_mfp: M1 | M1 o2 | source-cell Γ, median: M1 | M1 o2 | source cells, ratio of sums: M1 | M1 o2 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 9.10 | 0.117 | 0.117 | 0.123 | 0.99 | 1.01 | 1.00 | 0.81 | 0.90 | 0.93 | 1.00 | 1.06 |
| 7.35 | 0.313 | 0.314 | 0.328 | 1.00 | 0.94 | 1.00 | 0.81 | 0.92 | 0.93 | 0.98 | 1.04 |
| 6.93 | 0.417 | 0.414 | 0.433 | 0.99 | 0.93 | 1.00 | 0.80 | 0.92 | 0.91 | 0.97 | 1.02 |
| 6.56 | 0.523 | 0.519 | 0.540 | 1.02 | 0.95 | 0.99 | 0.83 | 0.92 | 0.89 | 0.97 | 1.00 |
| 6.40 | 0.572 | 0.568 | 0.589 | 1.02 | 0.97 | 1.00 | 0.83 | 0.91 | 0.89 | 0.97 | 1.00 |
| 6.25 | 0.619 | 0.614 | 0.636 | 1.02 | 0.97 | 1.03 | 0.87 | 0.91 | 0.88 | 0.97 | 1.00 |
| 5.98 | 0.706 | 0.701 | 0.724 | 1.06 | 1.02 | 1.03 | 0.90 | 0.90 | 0.87 | 0.95 | 0.99 |
| 5.74 | 0.787 | 0.787 | 0.807 | 1.02 | 1.01 | 1.02 | 0.93 | 0.90 | 0.87 | 0.95 | 0.98 |
| 5.40 | 0.918 | 0.932 | 0.943 | 0.91 | 0.91 | 0.97 | 0.96 | 0.85 | 0.82 | 0.92 | 0.94 |
| 5.18 | 0.984 | 1.000 | 1.000 | 0.94 | 1.01 | 1.22 | 1.28 | 0.82 | 0.85 | 0.89 | 0.92 |
| 4.96 | 1.000 | 1.000 | 1.000 | 1.08 | 1.11 | 1.01 | 1.02 | 0.99 | 1.00 | 0.95 | 0.99 |
| 4.69 | 1.000 | 1.000 | 1.000 | 1.05 | 1.07 | 1.02 | 1.03 | 0.99 | 1.01 | 0.96 | 0.99 |

- At k ≥ 2.7 h/Mpc first order has 0.85–0.98 of the rays' power until
  x_HII,V = 0.8. Second order has 1.13–1.37 at x_HII,V = 0.3–0.8
  (0.97–1.15 at 0.12, 1.45–1.62 at 0.92), and r falls from 0.88–0.97 to
  0.72–0.86 at k = 2.7–5.3.
- After overlap both are far below the rays at k ≤ 1.4 h/Mpc. Second
  order is closer in amplitude at every k (0.69–0.99 against 0.49–0.76
  at k = 2.7–16 at z = 4.96) with a lower r (0.73–0.93 against
  0.90–0.99).
- The history moves earlier: z(x_HII,V = 0.1) by 0.12, 0.5 by 0.06, 0.9
  by 0.06 against the rays, where first order is within 0.03. The end of
  reionization (0.999) is the same as first order's.
- λ is 0.80–0.83 of the rays' until x_HII,V ≈ 0.6 (first order: 1.00).
  The medians of Γ and the source cells differ from first order's by up
  to 0.07.
- First order at the last snapshot (z = 4.69) has r = 0.66–0.70 at
  k = 10–16 and a noisy A. Its `Luv` there differs from the other runs'
  ((ΣL)²/ΣL² = 314 against 298), so the sources are not the same set at
  that step. Not looked into; the z = 4.96 snapshot does not have it.

**How much of second order's small-scale power is beams.**
P_Γ/P_Γ(rays) by the direction of the wavevector:

| z | run | modes | 1.4 | 2.7 | 4.2 | 6.7 | 10.4 | 16.4 |
|---|---|---|---|---|---|---|---|---|
| 9.10 | M1 | all | 0.92 | 0.89 | 0.89 | 0.90 | 0.91 | 0.98 |
| | M1 | far | 0.91 | 0.96 | 0.87 | 0.86 | 0.88 | 0.92 |
| | M1 o2 | all | 0.84 | 0.97 | 1.10 | 1.09 | 1.11 | 1.15 |
| | M1 o2 | plane | 0.93 | 1.21 | 1.53 | 1.48 | 1.50 | 1.31 |
| | M1 o2 | near | - | - | 1.44 | 1.44 | 1.44 | 1.30 |
| | M1 o2 | far | 0.74 | 0.74 | 0.63 | 0.63 | 0.78 | 0.94 |
| 7.35 | M1 | all | 1.07 | 0.87 | 0.83 | 0.87 | 0.88 | 0.94 |
| | M1 | far | 1.05 | 0.92 | 0.84 | 0.84 | 0.85 | 0.88 |
| | M1 o2 | all | 1.03 | 1.13 | 1.13 | 1.22 | 1.21 | 1.19 |
| | M1 o2 | plane | 1.13 | 1.18 | 1.41 | 1.71 | 1.56 | 1.36 |
| | M1 o2 | near | - | - | 1.36 | 1.65 | 1.57 | 1.35 |
| | M1 o2 | far | 0.82 | 0.89 | 0.78 | 0.72 | 0.79 | 0.96 |
| 6.56 | M1 | all | 0.82 | 0.90 | 0.85 | 0.86 | 0.88 | 0.95 |
| | M1 | far | 0.86 | 0.94 | 0.86 | 0.84 | 0.84 | 0.90 |
| | M1 o2 | all | 0.91 | 1.31 | 1.25 | 1.31 | 1.29 | 1.26 |
| | M1 o2 | plane | 0.92 | 1.65 | 1.56 | 1.96 | 1.78 | 1.46 |
| | M1 o2 | near | - | - | 1.58 | 1.76 | 1.70 | 1.45 |
| | M1 o2 | far | 0.67 | 1.03 | 0.78 | 0.73 | 0.86 | 1.03 |
| 5.98 | M1 | all | 1.00 | 0.86 | 0.86 | 0.86 | 0.87 | 0.93 |
| | M1 | far | 0.88 | 0.84 | 0.86 | 0.84 | 0.83 | 0.87 |
| | M1 o2 | all | 1.15 | 1.27 | 1.24 | 1.31 | 1.25 | 1.24 |
| | M1 o2 | plane | 1.22 | 1.74 | 1.76 | 2.11 | 1.73 | 1.45 |
| | M1 o2 | near | - | - | 1.72 | 1.86 | 1.64 | 1.43 |
| | M1 o2 | far | 0.65 | 0.79 | 0.69 | 0.77 | 0.81 | 1.00 |
| 5.40 | M1 | all | 1.06 | 0.98 | 1.01 | 1.00 | 1.00 | 1.09 |
| | M1 | far | 1.24 | 1.01 | 1.01 | 0.99 | 0.96 | 1.01 |
| | M1 o2 | all | 1.15 | 1.45 | 1.52 | 1.60 | 1.47 | 1.49 |
| | M1 o2 | plane | 1.15 | 1.78 | 2.26 | 2.59 | 2.10 | 1.73 |
| | M1 o2 | near | - | - | 1.96 | 2.30 | 1.95 | 1.70 |
| | M1 o2 | far | 0.99 | 0.96 | 0.94 | 0.95 | 0.98 | 1.22 |
| 4.96 | M1 | all | 0.24 | 0.49 | 0.59 | 0.64 | 0.68 | 0.76 |
| | M1 | far | 0.27 | 0.48 | 0.63 | 0.63 | 0.65 | 0.71 |
| | M1 o2 | all | 0.40 | 0.69 | 0.85 | 0.94 | 0.92 | 0.99 |
| | M1 o2 | plane | 0.40 | 0.90 | 1.24 | 1.60 | 1.49 | 1.23 |
| | M1 o2 | near | - | - | 1.08 | 1.36 | 1.30 | 1.15 |
| | M1 o2 | far | 0.38 | 0.48 | 0.62 | 0.58 | 0.59 | 0.83 |
| 4.69 | M1 | all | 0.12 | 0.33 | 0.49 | 0.50 | 0.72 | 0.75 |
| | M1 | far | 0.18 | 0.31 | 0.52 | 0.54 | 0.77 | 0.68 |
| | M1 o2 | all | 0.26 | 0.56 | 0.68 | 0.88 | 1.03 | 1.11 |
| | M1 o2 | plane | 0.28 | 0.94 | 1.35 | 1.67 | 1.70 | 1.44 |
| | M1 o2 | near | - | - | 1.10 | 1.38 | 1.48 | 1.31 |
| | M1 o2 | far | 0.15 | 0.25 | 0.29 | 0.48 | 0.64 | 0.94 |

- All of second order's excess over the rays is in or near the
  coordinate planes: 1.2–2.1 times the rays' power there at k = 4–10,
  and "near" (not in a plane, within 6°) follows "plane", as it should
  for beams of finite length.
- More than 17° from the planes second order has **less** power than
  first order until x_HII,V = 0.8: 0.63–0.86 of the rays' at k = 4–10
  against 0.82–0.90. After overlap, at z = 4.96, the two agree to 0.06
  at k = 2.7–10 (0.48–0.62 against 0.48–0.65). At k = 16 second order
  is higher at every epoch (0.94–1.05 against 0.87–0.92 until
  x_HII,V = 0.8, 0.83 against 0.71 at z = 4.96).
- The "far" numbers are not those of a beam-free second-order M1: the
  light in the beams is missing from the other directions.

**Verdict per epoch** (the rule above; bins of k = 0.3–16 h/Mpc):

| z | x_V (rays) | P_Γ bins where M1 o2 is anisotropic and M1 is not | max R (k > 2.5) | P_xHII bins | stacks beyond 20 % at r ≥ 8 | beam regime |
|---|---|---|---|---|---|---|
| 9.10 | 0.12 | 6 of 15 (k = 4.2–13.1) | 1.48 at k = 4.2 | 6 of 15 (k = 1.7–16.4) | 100 brightest, r = 8: 1.45; 100 brightest, r = 16: 1.24 | yes |
| 7.35 | 0.31 | 6 of 15 (k = 4.2–13.1) | 1.47 at k = 5.3 | 1 of 15 (k = 3.4–3.4) | 100 brightest, r = 8: 1.34 | yes |
| 6.93 | 0.42 | 7 of 15 (k = 4.2–16.4) | 1.50 at k = 6.7 | 3 of 15 (k = 2.2–4.2) | 100 brightest, r = 8: 1.39 | yes |
| 6.56 | 0.52 | 7 of 15 (k = 4.2–16.4) | 1.55 at k = 6.7 | 3 of 15 (k = 2.7–13.1) | 100 brightest, r = 8: 1.43; 100 brightest, r = 16: 1.22 | yes |
| 6.40 | 0.57 | 6 of 15 (k = 5.3–16.4) | 1.58 at k = 6.7 | 1 of 15 (k = 2.7–2.7) | 100 brightest, r = 8: 1.40 | yes |
| 6.25 | 0.62 | 7 of 15 (k = 4.2–16.4) | 1.63 at k = 5.3 | 2 of 15 (k = 3.4–10.4) | 100 brightest, r = 8: 1.38 | yes |
| 5.98 | 0.71 | 6 of 15 (k = 4.2–13.1) | 1.68 at k = 6.7 | 2 of 15 (k = 2.7–4.2) | 100 brightest, r = 8: 1.49; 100 brightest, r = 16: 1.26 | yes |
| 5.74 | 0.79 | 5 of 15 (k = 5.3–13.1) | 1.75 at k = 6.7 | 1 of 15 (k = 2.7–2.7) | 100 brightest, r = 8: 1.53; 100 brightest, r = 16: 1.25 | yes |
| 5.40 | 0.92 | 4 of 15 (k = 5.3–10.4) | 1.70 at k = 6.7 | 0 of 15 | 100 brightest, r = 8: 1.52 | yes |
| 5.18 | 0.98 | 4 of 15 (k = 1.4–8.3) | 1.84 at k = 6.7 | 0 of 15 | 100 brightest, r = 8: 1.46 | yes |
| 4.96 | 1.00 | 5 of 15 (k = 5.3–13.1) | 1.79 at k = 6.7 | 0 of 15 | 100 brightest, r = 8: 1.25 | yes |
| 4.69 | 1.00 | 6 of 15 (k = 5.3–16.4) | 2.24 at k = 4.2 | 1 of 15 (k = 2.2–2.2) | none | yes |

Every epoch is in the beam regime by the P_Γ criterion. The stack
criterion is met until z = 4.96 and not at the last snapshot.

**Step 2: the 512³ run was not made** (the user's rule for "beams after
overlap too").

- *Cost, had it been made:* second order's RT took 8.8 times first
  order's at 256³ on 192 threads (8.74 h against 0.99 h; §9 has 10–18
  times per substep). On `reion512late_m1_fc`'s
  8.85 h of RT that is about 78 h, 3.4 days with the rest; by cells and
  substeps (4.0 s × 8 × 7092) about 63 h. So 2.6–3.4 days on one cpu-g2
  node: feasible.
- *A late switch* (first order until x_HII,V ≈ 0.9, then second order)
  is not indicated, because the two snapshots after overlap are in the
  beam regime too. `reion512late_m1_fc` kept only its last checkpoint
  (step 99, z = 4.99), so it would also have needed a first-order rerun
  with a checkpoint near x_HII,V = 0.9.
- *2026-12-03, later: the user asked for the run anyway* ("could we
  start the M1 512^3 2nd order transport"). `reion512late_m1_fc_o2` is
  `reion512late_m1_fc` with `moment_order = 2` and `moment_nsub = 6` and
  nothing else changed, on one cpu-g2 node with the binary of the 256³
  test (main 8248903); submitted as job 43753435 with a 4-day limit
  (klone's maintenance starts 2026-12-08 09:00). Its checkpoints are on
  scrubbed; `runs/m1o2/make_512.sh submit` resubmits and resumes from the
  newest one. Step 3 below follows when it is done.
  **Cost, measured on its first RT steps (24–27):** 62–63 s per RT
  substep against 3.4–4.0 s for the first-order run, a factor 17
  (the 256³ pair: 15 at the start, 7 at the end, 8 over the run). With
  the 256³ pair's growth of the cost the run needs about 4.5 days
  (4.2–4.8), so it does not fit the 4-day limit: the checkpoint of step
  90 is expected between the evening of 2026-12-06 and the early morning
  of 2026-12-07, the limit is 2026-12-07 07:45. Plan: when that
  checkpoint is written, cancel and resubmit at once with a limit that
  ends before the maintenance (`TIME=… make_512.sh submit`), so that the
  steps after 90 are not run twice.
  **Done 2026-12-07** (resubmitted 2026-12-06 as job 43900231 from the
  step-90 checkpoint): §10.9.
- The older run `rtconv_N256_rays_m1_o2` (§8.3, `moment_inject = 1`)
  gives the same picture (R = 1.3–1.6 at k = 5–10, crosses in the
  slices), so the injection does not matter, as §10.5 found for single
  sources. §8.3's "the cause is not known" for that run's extra P_Γ at
  k = 2–16 and lower r is answered: beams.

**Step 3 was not done here** (no 512³ run at the time; §10.9 has it,
with the 512³ run). What the 256³ runs say about its questions:

- *(a) Towards or away from the rays?* In P_Γ at k ≥ 2.7 h/Mpc before
  overlap, away: from 10–15 % below the rays to 10–40 % above, with r
  lower by 0.1–0.17 at k = 2.7–5.3. The rise is beams. Away from the
  coordinate planes second order's P_Γ/P_Γ(rays) is 0.02–0.24 lower than
  first order's at k = 4–10. After overlap the all-mode amplitude is closer and r is
  lower.
- *(b) Does M1's deficit after overlap still shrink toward high k?* Yes:
  0.39 at k = 0.7, 0.69 at 2.7, 0.93 at 5.3, 0.99 at 16 (z = 4.96; first
  order 0.22, 0.49, 0.62, 0.76). Away from the planes it shrinks as
  well, and like first order's: 0.38, 0.48, 0.62, 0.58, 0.59, 0.83 at
  k = 1.4, 2.7, 4.2, 6.7, 10.4, 16.4 against 0.27, 0.48, 0.63, 0.63,
  0.65, 0.71.
- *(c) "The shrinking of M1's deficit toward high k is numerical, and a
  converged M1 would have less small-scale power":* not supported by
  these runs, and not tested by them either. The less diffusive scheme
  keeps the trend after overlap in every direction set, and has as much
  power as first order away from the planes there (within about 0.1 at
  k ≤ 10) and more at k = 16. Before overlap it does have less power
  away from the planes (the 0.02–0.24 of (a)), which is the direction the statement
  predicts. But second-order M1 in the beam regime is not a converged
  M1, so neither result can be taken as the converged answer.
- *(d) Against the differences between closures.* Second order changes
  M1's P_Γ at k = 2.7–10 by a factor 1.3–1.6 from x_HII,V = 0.3 on (all
  modes). The paper's M1 and OTVET differ by 1.4–2.1 at k = 5–8 at
  z = 6.48–5.24 at 512³ (§10.3).
  So the transport order moves M1 by as much as the closures differ, at
  the scales where the closures are compared. At k ≤ 1.4 before overlap
  the change is under 20 %; in x_HII,V it is 0.006–0.024.
- *(e) Epochs in the beam regime:* all twelve, x_HII,V = 0.12 to
  z = 4.69.

**Not done, and why.**

- The bit-for-bit check of the current binary against
  `reion512late_m1_fc`'s first 30 steps and the restart test of a late
  switch at 256³. The 512³ run, Step 3's paper tools with the label
  `M1_o2` and A(k) at 512³ were made later: §10.9.
- The paper's text and figures were not changed.

**Files.** `tools/hyak/rt_convergence.sh` (phase `beam`),
`tools/analysis/gamma_beams.py`. Data:
[`figures/moment_beams_256_aniso.txt`](figures/moment_beams_256_aniso.txt),
[`moment_beams_256_aniso_dir.txt`](figures/moment_beams_256_aniso_dir.txt),
[`moment_beams_256_stacks.txt`](figures/moment_beams_256_stacks.txt),
[`moment_beams_256_nsrc.txt`](figures/moment_beams_256_nsrc.txt),
[`moment_beams_256_pk.txt`](figures/moment_beams_256_pk.txt),
[`moment_beams_256_tables.txt`](figures/moment_beams_256_tables.txt)
(every table above with M1 n6, the history, the source cells and
`igm_stats.py`'s numbers). On klone: `$RUNS/m1o2/step1/` (outputs),
`$RUNS/m1o2/step1_post.sh` (the job that makes them),
`$RUNS/m1o2/bin/radhydro` (the binary).

### 10.7 Are the beams an error? A resolved source and an independent solver

*2026-12-03, asked by the user: why are there grid-aligned beams, are they
not spurious; run a resolved source; implement another second-order
method to check.*

**Answer.** The beams are not physical (the exact field of a source is
round), and they are not a coding error in `moment_transport2`. They are
what M1 does with a source the grid does not resolve once the transport's
dissipation is low:

- a source three or more cells wide is round at second order;
- an independent solver reproduces the solver's field;
- a scheme that never needs the realizability clamp still makes beams;
- the HLL flux makes beams already at first order;
- splitting the update by axis changes nothing.

![slices](figures/moment_order2_resolved_source.png)

*N over the exact field in the grid plane through the source, 64³,
λ = 16 cells. Top: the solver, first order, second order, and second
order with a Gaussian source of rms width 2 and 4 cells. Bottom: the
independent solver with the solver's scheme, with slopes that need no
clamp, and with the HLL flux at first and second order. The frame beyond
about 27 cells is where the light of the periodic images meets: M1's
streams cannot cross and pile up there, in every panel. Data:
[`figures/moment_order2_resolved_source.txt`](figures/moment_order2_resolved_source.txt).*

**The realizability clamp** (for reference). An M1 state is realizable if
N ≥ 0 and |F| ≤ ĉN: no radiation field has more flux than all its photons
moving one way, and the closure is defined only there. The second-order
scheme extrapolates N and each component of F to the faces separately, so
a face state can have |F| > ĉN; the clamp keeps N and the direction of F
and sets |F| = ĉN (`face_flux`, and `realizable_cell` after each stage).
It conserves photons and changes the momentum flux.

**1. A resolved source** (`moment_transfer … sigma`: a Gaussian of rms
width σ cells instead of one cell; M1, `moment_inject = 2`, first order
with `moment_nsub = 4`, second with 6; `$RUNS/m1o2/beamcheck/cxx.sh`).
rms/mean of N over the exact field on shells, and the axis, face-diagonal
and body-diagonal means at 16 cells:

| N³, λ | σ | order | rms at 8 | 16 | 24 | 32 | 48 cells | axis | face diag. | body diag. |
|---|---|---|---|---|---|---|---|---|---|---|
| 64³, 16 | 0 | 1 | 0.04 | 0.01 | 0.02 | | | 0.98 | 0.96 | 0.96 |
| | 0 | 2 | 0.82 | 1.53 | 1.90 | | | 5.8 | 0.05 | 0.36 |
| | 1 | 2 | 0.34 | 0.71 | 0.87 | | | 2.0 | 0.22 | 0.25 |
| | 2 | 2 | 0.02 | 0.11 | 0.18 | | | 1.05 | 0.83 | 0.72 |
| | 3 | 2 | 0.01 | 0.02 | 0.05 | | | 0.95 | 0.92 | 0.88 |
| | 4 | 2 | 0.01 | 0.01 | 0.02 | | | 0.95 | 0.95 | 0.94 |
| 128³, 32 | 0 | 1 | 0.03 | 0.00 | 0.01 | 0.01 | 0.03 | 0.99 | 0.98 | 0.98 |
| | 0 | 2 | 0.78 | 1.44 | 1.80 | 2.01 | 2.27 | 5.7 | 0.06 | 0.53 |
| | 2 | 2 | 0.02 | 0.11 | 0.19 | 0.29 | 0.49 | 1.09 | 0.86 | 0.76 |
| | 4 | 2 | 0.01 | 0.01 | 0.02 | 0.03 | 0.10 | 0.99 | 0.98 | 0.98 |
| | 8 | 2 | 0.00 | 0.00 | 0.00 | 0.00 | 0.02 | 1.01 | 1.01 | 1.01 |

- First order is at 0.00–0.01 at 16 cells for every σ (data file).
- **The beams go with the resolution of the source.** σ = 1 halves them,
  σ = 2 leaves 11 % rms at 16 cells, σ ≥ 3 leaves 2 % or less.
- **They are set in cells from the source, not by λ.** The one-cell
  source at 128³ with λ = 32 has the 64³ run's field at the same number
  of cells (5.7 against 5.8 on the axes at 16 cells).
- **What is left grows with distance.** σ = 2 at 128³: 0.11, 0.29, 0.49
  at 16, 32, 48 cells; σ = 4: 0.01, 0.03, 0.10 (the last shells also feel
  the periodic images, 0.03 at first order). An angular error made near
  the source is not damped further out, as expected of a flow without
  transverse pressure. The pattern at those radii was not examined.

**2. An independent solver** (`tools/analysis/m1_order2_check.py`: numpy,
double precision, N and F only, no code shared with the solver; isotropic
injection after the transport, the driver's `inject = 1`; 64³, λ = 16,
400 steps; `$RUNS/m1o2/beamcheck/py.sh`). At 16 cells from a one-cell
source, and the rms for the σ = 2 source:

| scheme | rms/mean | axis | face diag. | body diag. | faces clamped | rms, σ = 2 |
|---|---|---|---|---|---|---|
| the solver (`inject = 1`) | 1.48 | 5.36 | 0.04 | 0.27 | (10.8 %, §10.5) | 0.11 |
| the solver's scheme (MC slopes, clamp, GLF, unsplit two-stage) | 1.48 | 5.36 | 0.04 | 0.27 | 10.5 % | 0.11 |
| slopes scaled so the face states are realizable: no clamp | 1.16 | 3.91 | 0.28 | 0.13 | 0.001 % | 0.11 |
| one axis at a time (split) | 1.45 | 5.23 | 0.04 | 0.26 | 9.9 % | 0.11 |
| minmod slopes | 0.33 | 0.62 | 0.70 | 0.50 | 2.7 % | |
| minmod slopes, scaled: no clamp | 0.33 | 0.62 | 0.70 | 0.50 | 2 · 10⁻⁸ | |
| HLL flux, second order | 3.57 | 11.1 | 0.09 | 0.57 | 10.8 % | 0.04 |
| first order, GLF | 0.00 | 0.95 | 0.94 | 0.94 | 0 | 0.01 |
| first order, HLL flux | 0.20 | 1.52 | 1.01 | 0.73 | 0 | 0.19 |

- **The solver's field is reproduced.** First order agrees with
  `moment_transfer` to 7 · 10⁻⁷ in every cell (float32 against double).
  Second order has the same shell statistics to the digits shown at every
  radius and an rms difference of 3 · 10⁻⁵ of the rms field; cell by cell
  the median difference is 0.2 %, larger only in the nearly empty cells
  between the beams (the limiter amplifies the rounding there). With
  σ = 2 the median is 3 · 10⁻⁶ and the maximum 1.6 %.
- **The clamp is not the cause.** With the slopes of a cell scaled by one
  factor so that both face states stay realizable, the clamp acts on
  10⁻⁵ of the face states and the beams are still there: 3.9 times the
  exact field on the axes and 0.13–0.28 on the diagonals. The clamp makes
  them narrower and stronger (5.4 on the axes). With minmod the clamp
  changes nothing.
- **A less dissipative flux makes it worse.** HLL with the M1 system's
  own extreme wave speeds (a table in |F|/N and the angle to the face
  normal, from the numerical Jacobian of the closure; check values in the
  data file: ±1/√3 at F = 0, the cosine of the angle at |F| = N) is
  anisotropic at first order already, 1.5 on the axes and 0.73 on the body
  diagonals at 16 cells, where GLF is round to 1 %. At second order it
  has 11 times the exact field on the axes. Its second-order field is not
  symmetric about the source, which the scheme should keep to the
  accuracy of the table (a few 10⁻⁴); it looks unsteady, and its details are
  not to be trusted. With σ = 2 second-order HLL is rounder than
  second-order GLF (0.04 against 0.11), and first-order HLL is not round
  (0.19).
- **Unsplit or split makes no difference.**
- With minmod the excess is no longer on the axes (0.62 there, maxima of
  1.8 elsewhere on the shell): an anisotropy of 33 %, not axis beams.

**What this establishes about §10.5's explanation.** Its two parts that
could be tested hold: the anisotropy is made where the source is not
resolved (item 1), and it grows as the scheme's dissipation falls,
through the limiter, the flux function and the order alike (item 2 and
§10.5 item 3). That a free-streaming M1 flow has no transverse pressure
to undo it is a property of the closure, not tested here. First-order GLF
is round because its dissipation near the source is as large as the flux.

**For runs.** Every source of a reionization run is one cell, so
second-order M1 is in the first row of item 1 wherever few sources light
a cell (§10.6). Spreading the sources over a few cells would remove the
beams; it would also smooth Γ on the scale of the spreading. Not done, and
not proposed without the user: it changes what the run means.

**Not done.** No other code was run (a published second-order M1 solver
would be the independent check of the scheme itself, as distinct from its
implementation). No third-order or characteristic-wise reconstruction.
OTVET was not rerun. The second-order HLL field's asymmetry was not
tracked down.

**Files.** `tools/analysis/moment_transfer.cpp` (the `sigma` argument),
`tools/analysis/m1_order2_check.py`, `tools/analysis/moment_point_source.py`
(`shells` for extended sources, `slices`). On klone:
`$RUNS/m1o2/beamcheck/`.

### 10.8 Can the injection make a one-cell source round? Flux seeding, and what published codes do

*2026-12-04, asked by the user: is there a way to seed the fluxes so the
emission is more isotropic, does the source injection help; the first
order looks boxy too; would others not have seen this, or do they
implement M1 so that it does not occur.*

**Answer.**

- **Seeding the flux does not help.** Giving the injected photons the
  outward flux of a point source, over the first cell or over a sphere of
  up to 4 cells, leaves the second-order beams (table). What reduces them
  is the width of the region the photons are put into, with or without a
  flux.
- **First order is round.** The square outline in the first-order panels
  is the periodic box, not the transport: it moves out with the box.
- **Published codes have seen it.** RAMSES-RT reports the axis preference
  for the HLL flux at first order and uses GLF for that reason, which is
  this solver's first-order scheme. The second-order M1 codes read here
  spread their sources over several cells.

**1. Flux seeding** (`moment_transfer … ball ballflux`: the photons of a
step enter as a point source's spread evenly in radius over a sphere of R
cells, cell-averaged, with the outward free-streaming flux or with none;
R = 1 with flux is `moment_inject = 2`. M1, second order, 64³, λ = 16
cells; `$RUNS/m1o2/beamcheck/ball.sh`). rms/mean of N over the exact
field on shells, and the means at 16 cells:

| injected over | flux | rms radius (cells) | rms at 8 | 16 | 24 cells | axis | face diag. | body diag. |
|---|---|---|---|---|---|---|---|---|
| R = 1 | none | 0.6 | 0.66 | 1.30 | 1.62 | 4.6 | 0.03 | 0.28 |
| R = 1 | outward | 0.6 | 0.82 | 1.53 | 1.90 | 5.8 | 0.05 | 0.37 |
| R = 2 | none | 1.2 | 0.51 | 1.04 | 1.31 | 3.1 | 0.07 | 0.22 |
| R = 2 | outward | 1.2 | 0.43 | 0.90 | 1.16 | 2.2 | 0.08 | 0.26 |
| R = 3 | none | 1.7 | 0.31 | 0.68 | 0.84 | 2.2 | 0.23 | 0.25 |
| R = 3 | outward | 1.7 | 0.26 | 0.57 | 0.71 | 1.9 | 0.36 | 0.31 |
| R = 4 | none | 2.3 | 0.12 | 0.33 | 0.43 | 1.13 | 0.58 | 0.52 |
| R = 4 | outward | 2.3 | 0.19 | 0.41 | 0.52 | 1.24 | 0.35 | 1.35 |
| Gaussian σ = 1 (§10.7) | none | 1.7 | 0.34 | 0.71 | 0.87 | 2.0 | 0.22 | 0.25 |
| Gaussian σ = 2 (§10.7) | none | 3.5 | 0.02 | 0.11 | 0.18 | 1.05 | 0.83 | 0.72 |
| R = 2, first order | outward | 1.2 | 0.01 | 0.02 | 0.04 | 0.95 | 1.01 | 1.03 |
| R = 3, first order | outward | 1.7 | 0.00 | 0.03 | 0.05 | 0.97 | 1.04 | 1.07 |

![ball](figures/moment_order2_ball_injection.png)

*N over the exact field in the grid plane through the source, second
order, 64³, λ = 16 cells. Columns: the radius of the injection sphere.
Top: no flux injected. Bottom: the outward flux. Data:
[`figures/moment_order2_ball_injection.txt`](figures/moment_order2_ball_injection.txt).*

- **The flux changes the anisotropy by 13–24 %, in either direction:**
  worse at R = 1 and 4, better at R = 2 and 3. At R = 4 it moves the
  excess to the body diagonals.
- **The width of the injection sets it.** The sphere of R = 3 and the
  Gaussian of σ = 1 have the same rms radius (1.7 cells) and the same
  anisotropy (0.57–0.68 and 0.71); R = 4 (2.3 cells) lies between σ = 1
  and σ = 2.
- **It grows with distance** as in §10.7. At 128³ with λ = 32, with the
  flux: R = 2 has 0.87, 1.28, 1.48 at 16, 32, 48 cells; R = 3 has 0.53,
  0.75, 0.83; R = 4 has 0.44, 0.63, 0.72 (0.31, 0.51, 0.66 without).
- **Why.** The flux of a cell is one vector. Near the source the grid
  holds a few directions however the cells are filled, and nothing in the
  free-streaming M1 flow spreads the photons in angle afterwards (no
  transverse pressure; not tested separately, §10.7). The first-order
  scheme's dissipation does spread them: with the same injections it is
  round to 2–3 %.

**2. First order and the box.** The same one-cell source (λ = 16) in a
box of 128 cells instead of 64:

![box](figures/moment_order2_box128.png)

- The square outline of the first-order field moves from about 27 cells
  to about 57. It is where the light of the periodic copies of the source
  meets: M1's opposed streams cannot cross and pile up at the faces of the
  box.
- Inside it first order is round: rms/mean 0.02, 0.01, 0.00, 0.01, 0.02
  at 12, 16, 24, 32, 48 cells.
- Within 8 cells first order does favour the axes: 1.29 times the exact
  field on them at 4 cells, 1.10 at 6, 1.07 at 8, 1.03 at 12.
- The second-order beams go on growing in the larger box: 6.0, 8.8, 9.7
  times the exact field on the axes at 16, 32, 48 cells.

**3. Published codes** (read 2026-12-04 through a web search and the
ar5iv copies; what could not be read verbatim is marked).

- **RAMSES-RT** (Rosdahl et al. 2013, arXiv:1304.7126), first order, HLL
  or GLF. It reports that the HLL flux gives radiation around isotropic
  sources that is "noticeably asymmetric, due to the preference of the
  axis directions", shows it in a figure, and that GLF is more diffusive
  and more isotropic; the later RAMSES-RT papers use GLF for this. That
  is the first-order HLL row of §10.7 (1.5 on the axes) against the GLF
  row (round). ATON's scheme is the same first-order GLF (from memory,
  not checked).
- **AREPO-RT** (Kannan et al. 2019, arXiv:1804.01987), second order:
  least-squares gradients with a limiter, Heun's method, HLL (GLF also
  implemented), on a moving Voronoi mesh. A later paper using the code
  (arXiv:2309.15900) says a star's photons are shared among its nearest
  gas cells, 32 by default: an injection region about two cells in
  radius, on a mesh with no global axes. Its own statement on the
  sphericity of a point source was not read verbatim.
- **Athena's M1 module** (Skinner & Ostriker 2013, arXiv:1306.0010),
  second order: piecewise-linear reconstruction and HLL. Its compact
  source is a Gaussian profile (seen in a summary of the section, not
  verbatim; the width in cells was not found). Kim, Kim & Ostriker 2017
  (arXiv:1711.06277) describe their M1 source as smoothed over the cell
  scale and needing 4–5 cells to build up the point-source flux (from the
  search summary, not read).
- No paper was found that shows second-order M1 with a one-cell source on
  a fixed Cartesian grid, the case that makes the beams here.

**For runs.** An injection scheme does not rescue second-order M1 with
one-cell sources: it would have to put the photons over about 3 cells in
rms radius (§10.7: Gaussian σ ≥ 2), with or without a flux, and the field
is then smoothed on that scale. First-order GLF is the scheme the
cosmological M1 codes use, and it is round.

**Not done.** A flux seeded on a Gaussian profile; a shell without the
central cusp; any change of the solver. The AREPO-RT and Athena papers'
point-source sections were not read in full.

**Files.** `tools/analysis/moment_transfer.cpp` (`ball`, `ballflux`),
`tools/analysis/moment_point_source.py` (`slices` for any N). On klone:
`$RUNS/m1o2/beamcheck/ball.sh`, `shells_ball*.txt`.

### 10.9 Second-order M1 in the paper's box (512³, 40 Mpc/h)

*2026-12-07. The run the user asked for on 2026-12-03 (§10.6):
`reion512late_m1_fc_o2` is the paper's M1 run `reion512late_m1_fc` with
`moment_order = 2` and `moment_nsub = 6` and nothing else changed. This
is Step 3 of §10.6, the paper's tools with the extra label `M1_o2`, and
the beam measures of §10.6 at 512³.*

**Answer.** The 256³ result holds in the paper's box, and is a little
stronger. At every epoch second-order M1 has 1.5–1.8 times first-order
M1's P_Γ at k = 2–10 h/Mpc (up to 2.5 at k = 2–3 at z = 4.99), all of
the excess in and near the coordinate planes of **k** space, and a lower
cross-correlation with the rays. Away from the planes it has less power
than first order at k = 3–6. Below k ≈ 1 the two orders agree to
10–20 % until the last snapshot.

![P_Γ of the paper's runs and second-order M1](figures/moment_beams_512_pk_gamma.png)

*`rt_suite_figures.py` on the suite's runs and second-order M1 (`M1_o2`,
dashed purple; first order `M1`, blue). Top: Δ²(k) of δ_Γ; middle: over
the rays'; bottom: r(k) with the rays.*

**P_Γ against the rays** (the paper's four epochs; `rt_suite_figures.py`
with the paper's options). P₁, P₂: first and second order; r: the
cross-correlation coefficient with the rays.

| z, x_V (rays) | k [h/Mpc] | 0.5 | 1.1 | 2.3 | 3.8 | 6.4 | 10.6 |
|---|---|---|---|---|---|---|---|
| 6.48, 0.54 | P₁/P_rays | 0.62 | 0.74 | 0.78 | 0.85 | 0.86 | 0.88 |
| | P₂/P_rays | 0.56 | 0.95 | 1.22 | 1.40 | 1.49 | 1.44 |
| | P₂/P₁ | 0.90 | 1.28 | 1.56 | 1.65 | 1.73 | 1.64 |
| | r₁, r₂ | 0.86, 0.84 | 0.68, 0.66 | 0.85, 0.74 | 0.94, 0.79 | 0.98, 0.87 | 0.99, 0.95 |
| 5.70, 0.80 | P₁/P_rays | 0.66 | 0.82 | 0.82 | 0.95 | 0.99 | 1.00 |
| | P₂/P_rays | 0.64 | 1.10 | 1.33 | 1.56 | 1.66 | 1.62 |
| | P₂/P₁ | 0.96 | 1.34 | 1.62 | 1.64 | 1.68 | 1.61 |
| | r₁, r₂ | 0.65, 0.60 | 0.61, 0.61 | 0.83, 0.70 | 0.93, 0.79 | 0.98, 0.87 | 0.99, 0.95 |
| 5.24, 0.96 | P₁/P_rays | 0.45 | 0.47 | 0.54 | 0.74 | 0.87 | 0.89 |
| | P₂/P_rays | 0.40 | 0.63 | 0.95 | 1.21 | 1.40 | 1.42 |
| | P₂/P₁ | 0.89 | 1.33 | 1.76 | 1.63 | 1.62 | 1.60 |
| | r₁, r₂ | 0.34, 0.33 | 0.48, 0.51 | 0.79, 0.66 | 0.92, 0.75 | 0.97, 0.85 | 0.99, 0.94 |
| 4.99, 1.00 | P₁/P_rays | 0.28 | 0.11 | 0.22 | 0.43 | 0.65 | 0.73 |
| | P₂/P_rays | 0.34 | 0.24 | 0.53 | 0.76 | 1.00 | 1.16 |
| | P₂/P₁ | 1.22 | 2.17 | 2.46 | 1.76 | 1.52 | 1.60 |
| | r₁, r₂ | 0.35, 0.23 | 0.65, 0.62 | 0.87, 0.71 | 0.93, 0.76 | 0.97, 0.84 | 0.98, 0.93 |

At 256³ (20 Mpc/h, §10.6) P₂/P₁ is 1.4–1.6 at k = 2–10 at the first
three epochs; here it is 1.6–1.8.

**Where the power is** (`gamma_beams.py aniso`). A is the power of the
modes with one wavevector component zero over that of the modes with
none; R is A over the rays' A.

- R of second order at k = 2.3–10.6 is 1.4–1.8 at the six snapshots from
  x_V = 0.42 to 0.88, 1.5–1.9 at z = 5.24 and 1.8–2.2 at z = 4.99
  (k = 2.3–8.2). First order's R is within 5 % of 1 in the same bins.
- P/P_rays by direction, first order then second order:

| z | k [h/Mpc] | 3.0 | 4.9 | 8.2 | 13.6 |
|---|---|---|---|---|---|
| 6.48 | in a plane | 0.88, 2.11 | 0.86, 2.33 | 0.88, 2.22 | 0.92, 1.76 |
| | more than 17° from the planes | 0.81, 0.76 | 0.86, 0.79 | 0.85, 0.87 | 0.85, 1.06 |
| 5.70 | in a plane | 0.90, 2.22 | 0.99, 2.64 | 1.02, 2.53 | 1.06, 1.97 |
| | more than 17° from the planes | 0.90, 0.85 | 0.98, 0.85 | 0.97, 0.96 | 0.98, 1.20 |
| 5.24 | in a plane | 0.65, 1.70 | 0.84, 2.33 | 0.91, 2.43 | 0.96, 1.83 |
| | more than 17° from the planes | 0.63, 0.60 | 0.83, 0.65 | 0.87, 0.80 | 0.87, 1.06 |
| 4.99 | in a plane | 0.31, 1.20 | 0.58, 1.79 | 0.73, 2.08 | 0.79, 1.62 |
| | more than 17° from the planes | 0.31, 0.29 | 0.56, 0.38 | 0.69, 0.59 | 0.72, 0.90 |

  Away from the planes second order has 5–33 % less power than first
  order at k = 3–6.4 at every epoch (5–13 % at the first two, 5–33 % at
  the last two), and more from k ≈ 8–13 up. At 256³
  the two were equal there after overlap (§10.6 (c)); at 512³ second
  order is lower after overlap too.
- Around the 100 brightest source cells (12 % of the luminosity), Γ
  within 10° of a grid axis over Γ near a face diagonal, each relative to
  the rays (`gamma_beams.py stacks`; the range over the eight
  snapshots): 2.0–2.3 at 4 cells, 2.0–2.4 at 8, 1.4–1.7 at 16, 1.1–1.2
  at 32. First order: 1.27–1.32 at 4 cells, 0.99–1.02 from 8 cells out.
  Around the 1000 brightest: 1.17–1.34 at 8 cells.

![Γ around the three brightest sources, z = 5.70](figures/moment_beams_512_slices_z5.70.png)

*Γ in the grid plane through the three brightest source cells at
z = 5.70 (x_V = 0.80): rays, first-order M1, second-order M1.
[`moment_beams_512_slices_z4.99.png`](figures/moment_beams_512_slices_z4.99.png)
is the same after overlap.*

**The questions of Step 3 (§10.6), at 512³.**

- *(a) Towards or away from the rays?* In P_Γ at k ≥ 2, away at the
  first two epochs: from 0–20 % below the rays to 20–70 % above, with r
  lower by 0.1–0.15 at k = 2–6. At z = 5.24 and 4.99 the amplitude is
  closer to the rays' (first order is 10–80 % below them, second order
  within 5–50 %) and r is lower by 0.13–0.17 at k = 2–5. The change is
  beams at every epoch.
- *(b) Does M1's deficit after overlap still shrink toward high k?* Yes:
  P₂/P_rays = 0.24, 0.53, 0.76, 1.00, 1.16 at k = 1.1, 2.3, 3.8, 6.4,
  10.6 at z = 4.99 (first order 0.11, 0.22, 0.43, 0.65, 0.73). Away from
  the planes: 0.29, 0.38, 0.59, 0.90 at k = 3.0, 4.9, 8.2, 13.6 (first
  order 0.31, 0.56, 0.69, 0.72).
- *(c) "A converged M1 would have less small-scale power":* away from
  the planes the less diffusive scheme does have less power than first
  order at k = 3–6.4, by 5–33 %, before and after overlap. That is the
  direction the statement predicts. Its all-mode power is higher, from
  the beams, so the run is not a converged M1.
- *(d) Against the differences between closures.* The transport order
  changes M1's P_Γ at k = 2–10 by a factor 1.5–1.8. The paper's M1 and
  OTVET differ by 1.2–1.7 at k = 2–8 at the first two epochs, 2–3 at
  z = 5.24. Second-order M1's P_Γ/P_rays at k = 5 and 8 (1.46, 1.47;
  1.63, 1.65; 1.31, 1.42) equals OTVET's at k = 8 and is 15–20 % above it
  at k = 5 at the first two epochs (OTVET 1.23, 1.47; 1.41, 1.65), and is
  20–25 % below it at z = 5.24 (1.71, 1.82).
- *(e) Epochs in the beam regime:* all eight, x_V = 0.42 to z = 4.99.

**The other measures of the paper** (the paper's tools; full tables in
[`moment_beams_512_tables.txt`](figures/moment_beams_512_tables.txt)).

| | first order | second order | rays |
|---|---|---|---|
| Δz of x_V = 0.25, 0.5, 0.75 against the rays | +0.01, +0.01, +0.03 | +0.06, +0.05, +0.07 | – |
| Δz of x_V = 0.95, 0.99 against the rays | +0.05, +0.09 | +0.07, +0.10 | – |
| mean free path from ionized starts [pMpc], z = 6.48, 5.70, 5.24, 4.99 | 0.84, 1.93, 6.8, 18.3 | 0.68, 1.74, 6.8, 17.9 | 0.85, 1.95, 6.4, 17.6 |
| median Γ (x_HI < 0.01) [10⁻¹³ s⁻¹], same z | 0.80, 0.82, 1.63, 3.07 | 0.75, 0.78, 1.63, 3.07 | 0.84, 0.87, 1.69, 3.00 |
| τ_eff width (84 % − 16 %, 50 Mpc/h, rescaled), z = 5.70, 5.24, 4.99 | 1.78, 0.735, 0.709 | 1.72, 0.731, 0.687 | 1.68, 0.689, 0.649 |
| P_xHII/P_rays at k = 2, 5, 8, x_V = 0.54 | 1.03, 0.94, 0.85 | 1.05, 1.25, 1.21 | – |
| r of x_HII with the rays at k = 2, 5, 8, x_V = 0.54 | 0.73, 0.62, 0.56 | 0.53, 0.42, 0.38 | – |

- Second order reionizes earlier than first order by Δz = 0.04–0.05 up
  to x_V = 0.75 and by 0.01 at x_V = 0.99 (largest x_V difference 0.014).
- Its mean free path before overlap is 7–20 % shorter than first
  order's (0.80, 0.81, 0.87, 0.87, 0.90, 0.93 of it at the six snapshots
  from x_V = 0.42 to 0.88) and the same after (0.98–0.99). The
  sightlines of `igm_stats.py` have random directions.
- The ionization field decorrelates from the rays' more than first
  order's does at k ≥ 1, and has more small-scale power.
- The width of the τ_eff distribution moves by 0.5–3 % towards the rays.

**Cost.** 96.7 h on one cpu-g2 node with 192 threads (RT 93.3 h, 7152
substeps, 47 s each) against 12.2 h for the first-order run (RT 8.85 h,
4.5 s per substep): 10.5 times the RT. The job hit nothing: it was
cancelled after the step-90 checkpoint, 16.6 h before its 4-day limit
with about 17 h of work left and no checkpoint due before the end, and
resumed from that checkpoint (step 91 was run twice, with the same
substeps and source count).

**Not done.**

- The paper's text and figures were not changed here. The paragraph
  written for the paper at the user's request (2026-12-04) quotes the
  256³ numbers of §10.6.
- The 21cmFAST comparison, the temperature figures and the maps of the
  paper's regeneration script were not made with the extra run.
- No run tells how much of the shorter mean free path and the earlier
  reionization is beams and how much is lower diffusion.

**Files.** Data:
[`moment_beams_512_pk.txt`](figures/moment_beams_512_pk.txt),
[`moment_beams_512_tables.txt`](figures/moment_beams_512_tables.txt),
[`moment_beams_512_aniso.txt`](figures/moment_beams_512_aniso.txt),
[`moment_beams_512_aniso_dir.txt`](figures/moment_beams_512_aniso_dir.txt),
[`moment_beams_512_stacks.txt`](figures/moment_beams_512_stacks.txt),
[`moment_beams_512_nsrc.txt`](figures/moment_beams_512_nsrc.txt). On
klone: `$RUNS/reion512late_m1_fc_o2` (the run), `$RUNS/m1o2/make_512.sh`
(set up, submit, resubmit), `$RUNS/m1o2/ana512/regen_o2.sh` (the
comparison job; outputs beside it).

### 10.10 The screen and the cone with `moment_inject = 2`, and the paper's tests (klone)

*2026-11-30 (numbered 10.10 when merged on 2026-12-17: §10.4–§10.9 were taken; it follows §10.3). After §10.3 the user decided that the paper's fixed-mesh moment
runs use `moment_inject = 2` and asked for the screen and the cone with it
(`docs/PLAN.md`). The refined pair keeps `moment_inject = 1`.*

**Runs** (the serial solver, one cpu-g2 node, 192 threads, commit 6532483):

| run | original (`moment_inject = 1`) | wall time |
|---|---|---|
| `reion512late_otvet_screen_fc` | `reion512late_otvet_screen` | 12:36 h |
| `reion512late_otvet_conenb_fc` | `reion512late_otvet_conenb` (`otvet_cone_blend = 0`, the paper's cone) | 12:19 h |

- Before the launch each original was reproduced for 30 steps with the new
  binary: statistics and the step-23 cubes bit-identical.
- A non-quiet start of each parameter file prints `moment_inject = 2` with
  `otvet_closure = screen` and `cone (… blend 0)`.
- Snapshots as the rays' (cubes at steps 62, 69, 74, 79, 84, 88, 93, 99), so
  the comparison at z = 5.70 needs no `_z570` rerun.

**P_Γ over the rays' at k = 5 and 8 h/Mpc** (injection 1 → 2; `tables.txt`):

| z | screen k = 5 | screen k = 8 | cone k = 5 | cone k = 8 |
|---|---|---|---|---|
| 6.48 | 2.94 → 2.59 | 3.28 → 2.73 | 2.03 → 1.85 | 2.24 → 1.91 |
| 5.70 | 3.24 → 2.89 | 3.52 → 2.95 | 2.13 → 1.93 | 2.27 → 1.93 |
| 5.24 | 2.43 → 2.25 | 2.58 → 2.26 | 2.02 → 1.85 | 2.10 → 1.82 |
| 4.99 | 2.08 → 1.91 | 2.17 → 1.89 | 1.93 → 1.77 | 2.00 → 1.73 |

- At k ≤ 2 h/Mpc the ratios change by at most 5 %. r(k) with the rays is
  equal within 0.001 or higher (by up to 0.014, at k = 8), except the
  screen's k = 0.3 bin after overlap (0.904 → 0.881).
- So the excess of the thin-tensor closures falls by 7–12 % at k = 5 and
  12–17 % at k = 8 h/Mpc, and most of it remains: it is not the source
  cells' own light.
- P of x_HII: within 0.02 of injection 1 at z ≥ 5.7; at z = 5.24 the
  screen's r at k = 1 goes from 0.63 to 0.69 and the cone's from 0.93 to
  0.94 (both runs are 0.002 less ionised there, nearer the rays).

**History, Γ, λ, τ_eff.**

| | screen | cone |
|---|---|---|
| shift of z(x_HII,V) at 0.25–0.999 | −0.005 … −0.009 | −0.003 … −0.007 |
| largest change of x_HII,V | 0.0035 (z = 5.54) | 0.0031 (z = 5.64) |
| largest distance from the rays in x_HII,V | 0.027 → 0.024 | 0.016 → 0.013 |
| median Γ of the ionised gas | −3.4 % … +1.2 % | −3.4 % … 0 |
| λ_mfp (1/e, random starts), z ≤ 6 | −1.5 … −3.5 % | −1.2 … −2.9 % |
| 84–16 % width of τ_eff (joined 50 Mpc/h, ⟨F⟩ matched) | +1.4 % … −0.4 % | +0.8 % … −0.5 % |

The history, λ_mfp and the τ_eff widths move towards the rays, as for M1
and OTVET; the median Γ falls by up to 3.4 %.

**Source cells** (cells with `Luv` > 0; Γ over the rays' cell by cell;
z = 6.48, 5.70, 5.24, 4.99; `src_cells_{screen,cone}.txt`):

| | screen, 1 | screen, 2 | cone, 1 | cone, 2 |
|---|---|---|---|---|
| median Γ / rays | 1.25, 1.11, 1.08, 1.15 | 1.01, 0.97, 1.00, 1.09 | 1.29, 1.22, 1.17, 1.15 | 1.05, 1.07, 1.09, 1.09 |
| ΣΓ / ΣΓ_rays | 1.43, 1.36, 1.33, 1.32 | 1.11, 1.07, 1.11, 1.15 | 1.47, 1.44, 1.38, 1.30 | 1.14, 1.14, 1.16, 1.13 |
| mean x_HI, 10⁻² (rays 2.93, 1.48, 0.30, 0.045) | 2.58, 1.09, 0.097, 0.024 | 3.66, 1.54, 0.136, 0.026 | 2.63, 1.16, 0.166, 0.026 | 3.74, 1.64, 0.237, 0.028 |

- With injection 2 the median source cell of the screen and of the cone is
  within 9 % of the rays' at every epoch (OTVET with the thin tensor and
  the ga01 background is 12–15 % low at z ≥ 5.7, §10.3: the screen and the
  cone have a higher field around the sources).
- The source cells are about 40 % more neutral than with injection 1
  until overlap, as for M1 and OTVET, and 4–28 % above the rays' at
  z ≥ 5.7 (injection 1 was 10–27 % below).

**The four criteria of §10.3 for the screen and the cone:** Γ in the
source cells within 10 %: yes for the median, the sums are 7–16 % high
(30–47 % with injection 1). P_Γ at k = 5–8 closer with r no lower: yes.
History within 0.05 in z: yes. Source cells no more neutral than with
injection 1: no.

**The paper's figures with the four runs at injection 2 (staged).**
`$R/inj2_suite/ana/paper_inj2/regen_inj2.sh` repeats the paper's data job
with M1, OTVET, the screen and the cone replaced by the `_fc` runs (the
split run and the rays unchanged) and draws every figure with the paper's
own scripts into `$R/inj2_suite/ana/paper_inj2/stage/{data,figures}`.
Nothing is written into the paper's repository.

**The appendix's tests with `moment_inject = 2`** (`$R/inj2_suite/unif`,
`tests45`):

- *Uniform mean free path test* (§7; first order, 32³–256³, λ = L/4 and
  L): the same job's injection-1 and injection-0 columns equal the paper's
  tables in every digit. The code is within 3 % of the linear solution of
  the discrete scheme (0.971–1.014). At kΔx ≈ 2.8, T is 1.10–1.18 times
  the exact solution (1.71–1.85 with injection 1). M1 crosses the exact
  solution at kΔx = 2.24–2.32 (1.3). M1 over its continuum solution at
  kλ = 10, λ = L/4 (log interpolation): 3.95, 3.05, 2.24, 1.66 at 32³ to
  256³ (4.94, 3.65, 2.58, 1.84); OTVET 1.49, 1.43, 1.30, 1.17 (1.81, 1.62,
  1.41, 1.22). The floor is 0.61–0.74 f in place of f for M1.
- *Second order with it* (§10.2 on klone, 32³–128³, `moment_nsub = 6`):
  the tables equal that section's digit for digit where both ran the same
  number of substeps; at 128³, λ = L (20 λ substeps here, 8 λ there) 15 of
  28 cells differ by one or two units in the fourth digit. Second order
  lowers M1's T by factors of 1.07–2.39 at kΔx = 0.1–0.8 at 128³ and
  leaves the grid-scale value (1.14–1.15 times exact).
- *Sparse sources* (one cell in 512, the ray test's): T is within 6 % of
  the every-cell result for M1 and 2 % for OTVET (4.5 % and 2 % with
  injection 1, whose columns equal the earlier table).
- *I-front* (§4; `rt_methods.py`, 32³): R/R_pred − 1 at ĉt = 2, 10, 30
  cells: M1 +37.4, +4.9, +0.9 % (injection 1: +36.2, +3.0, +0.3; 0: +60.9,
  +7.4, +1.7); OTVET +36.7, +3.7, +0.1 % (+35.5, +1.6, −0.6; +61.1, +6.0,
  +0.8); rays +1.9, +1.7, +0.2 %.
- *Shadow*: mean x_HII on the axis behind the clump: M1 0.039 (0.044 with
  1, 0.054 with 0), OTVET 0.005 (0.004, 0.005), rays 0.000.

**Not done:** the split run with injection 2 (not asked; the paper's
split stays at 1); the refined pair (the user's decision); the second
order at 256³; the code's default (`moment_inject = 1`, unchanged).
