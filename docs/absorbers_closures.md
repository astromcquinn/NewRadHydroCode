# Why the closures do not change the mean Γ_HI after overlap: the photon sink by density

*Branch `absorbers-wu21`, 2026-11-06. For the paper's §5 ("IGM statistics
the same for every method"). Tool: `tools/analysis/absorber_budget.py`
(self-test `absorber_budget_selftest`, ctest label `analysis`); job
`tools/hyak/absorber_budget.slurm`; outputs `$RUNS/absorbers_wu21/`
(`budget.txt`, `budget.json`, `absorbers.txt`, `absorber_budget.png`);
figure copied to `docs/figures/absorbers_closures.png`.*

## 1. The question

Wu, McQuinn & Eisenstein 2021 (JCAP 02, 042; `docs/otvet_closure_literature.md`
§1, read through a summarising tool) find that the moment closures
over-ionise self-shielding absorbers: in a spherical r⁻² absorber in a
uniform background the recombination rate is about 1.3× the exact one with
OTVET and 1.4× with M1, so at fixed emissivity the moment methods' Γ_HI is
about 0.4× the exact one and the effective mean free path is biased. In the
uniform 512³ suite (40 Mpc/h, 78 kpc/h cells, `docs/rt_suite_512.md`)
nothing like this shows: the median Γ of the ionised cells agrees between
the rays and every moment method to ≤ 10 % from z = 12 to 5 (§5 there), and
so do Γ, λ_mfp and ⟨F⟩ at z = 5–6 (§7). Three hypotheses, not exclusive:

* **H1, resolution.** With 78 kpc/h cells the Lyman-limit systems are
  under-resolved (λ_mfp is 3.5–5× the observed in every run, the rays
  included), so the absorbers hold too small a share of the photon sink
  for the closure to matter.
* **H2, the dense-gas rule.** The suite ran on 2026-10-21/22 with the
  original `photo_cell` rule: in a cell denser than 50× the mean only
  x = min(exp(−(δ − 50)/50), 1) of the photons its photoionisations use
  are removed from the radiation (0.37 at δ = 100, 0.02 at δ = 250), so
  the densest gas neither consumes nor shields. P11
  (`photon_consume_dense`, part of `legacy_physics = 0` since 2026-10-28,
  `docs/port_notes.md` §5b) makes x = 1.
* **H3, the sink is elsewhere.** If the photons go mostly to the diffuse
  IGM's recombinations, to redshifting out of the groups and to the light
  horizon at the reduced ĉ, the absorbers do not set ⟨Γ⟩ whatever the
  closure.

## 2. Phase 1: the existing snapshots

### 2.1 What is measured

The snapshots at z ≈ 5.98, 5.49, 5.25 and 4.99 (the zdata1 outputs
`run/step_{0078,0088,0093,0099}`, the moment runs' nearest within 0.03) of
`reion512_rays` (case B, the reference), `_m1`, `_otvet`, `_otvet_cone`,
`_otvet_split` and `_otvet_screen`, with Γ from `gammaHI_avg` (the
substep-averaged rate of the step the snapshot ends; the gas is the state
at the end of the step). Per cell, with the code's units and rate functions
(`cosmology.cpp` `calc_sim_var`, `rt_rates.cpp`, `kernels/rt_cell.hpp`):

| quantity | expression |
|---|---|
| hydrogen, electrons | n_H = δ ⟨n_H⟩, n_HI = x_HI n_H, n_e = n_HII + n_He (x_HeII + 2 x_HeIII) |
| photoionisations P | Γ_HI n_HI V [s⁻¹] |
| photons removed X | x(δ) P, x = min(exp(−(δ − 50)/50), 1): the suite's rule; P11 makes X = P |
| recombinations R | α_B(T) n_e n_HII V, the HII case-B fit of `rt_rates.cpp` at the code's 0.01 dex table nodes, log-linear between them (P9) |

binned in log δ (0.1 dex) and log x_HI (0.25 dex), with histograms of
log Γ and log x_HI per δ bin for the medians. The box totals are compared
with the sources' emission rate ṅ = 0.2 × 10^25.2 × Luv × V_box
(`igm_stats.py`, Luv of the step's `stats.txt`) and with the code's own
photon budget: the moment runs write " Moments : in flight, injected,
absorbed, lost" to `Log/ray.log` after every hydro step (cumulative, in
photons per hydrogen atom of a mean-density cell; `absorbed` is what
`photo_cell` took out of the field, i.e. X, and `lost` the photons
redshifted below 13.6 eV), the rays keep only the photons in flight
(`ngam_rays_total` of `stats.txt`), so their absorbed + lost is the
emission minus the change in flight.

The absorbers (the rays at z = 5.49 and 4.99): 6-connected components of
x_HI > 0.5 on the periodic grid, their sizes and the largest HI column
through each along a grid line of each axis (N_HI = Σ n_HI Δx over the
component's cells on that line), the number above the Lyman limit
(N_HI > 1.6×10¹⁷ cm⁻²), and the share of the volume-averaged 912 Å
opacity ⟨σ n_HI⟩ in cells whose own τ_912 = σ n_HI Δx exceeds 1.

### 2.2 H2 confirmed: the suite ran with the original rule

The runs' `params.txt` has no `photon_consume_dense` line and
`legacy_physics = 0`; the binary `$RUNS/rt_suite512_bin/radhydro_interp`
(built 2026-10-21 09:48 from the pre-move `rt-suite-512`, its README; the
commit id `df3f26a` of `docs/STATUS.md` is from the archived repository)
contains no `photon_consume_dense` string at all (`strings | grep` finds
none, against three for `photon_conserve`): the key did not exist in that
build, so `photo_cell` used x(δ). The same binary built today would make
x = 1 in production (P11 under `legacy_physics = 0`).

## 3. Results

The full tables are `$RUNS/absorbers_wu21/budget.txt`; the figure:

![sink and self-shielding curves](figures/absorbers_closures.png)

*Top: the share of the removed photons (solid) and of the recombinations
(dashed) in cells above δ; the vertical line is `rho_source` = 50.
Middle and bottom: the median Γ_HI and x_HI against δ. Columns z = 5.98,
5.49, 5.25, 4.99; black the rays, colours the moment methods.*

### 3.1 The photon budget of a hydro step (H3)

Per hydro step, as fractions of the emitted photons ṅ Δt (the moment
runs' `ray.log` counters; the rays from `ngam_rays_total`; the per-cell
X Δt is the end-of-step estimate):

| z | run | absorbed (code) | lost to redshift (code) | into the reservoir | in flight / ṅ Δt | X Δt / absorbed |
|---|---|---|---|---|---|---|
| 5.98 | rays | 0.89 (abs. + lost) | – | 0.11 | 2.2 | – |
| | M1 / OTVET / cone / split / screen | 0.89 / 0.88 / 0.88 / 0.88 / 0.87 | 0.008–0.010 | 0.10–0.13 | 1.7–2.1 | 0.50–0.52 |
| 5.49 | rays | 0.38 (abs. + lost) | – | 0.62 | 5.1 | – |
| | moments | 0.30–0.34 | 0.024–0.026 | 0.64–0.67 | 5.0–5.3 | 0.77–0.86 |
| 5.25 | rays | 0.30 (abs. + lost) | – | 0.70 | 8.5 | – |
| | moments | 0.26 | 0.038–0.040 | 0.70 | 8.3–8.7 | 0.87–0.88 |
| 4.99 | rays | 0.28 (abs. + lost) | – | 0.72 | 12.0 | – |
| | moments | 0.22 | 0.055–0.056 | 0.72 | 11.9–12.1 | 0.88 |

- **After overlap only a fifth to a quarter of a step's emission is
  absorbed in that step**; 4–6 % redshifts below 13.6 eV and 70 % goes
  into the photons in flight, whose stock is 12 steps' emission at
  z = 5. The reservoir n_γ ≈ ṅ λ/ĉ grows because λ_mfp grows (15 → 28
  pMpc from z = 5.5 to 5.25 at 3.5–5× the observed, §7 of the suite
  report) while ĉ Δt is 1.9 pMpc per step at 0.5c: a photon emitted at
  z = 5 is absorbed over the next ≈ 15 steps. The mean Γ is σ ĉ n_γ of
  this reservoir, which every method fills from the same ṅ and drains at
  the same rate as long as its opacity is the same. **The rays and the
  moment methods agree on every column to 0.01–0.03**, including the
  reservoir and its growth.
- At z = 5.98 (x_V = 0.88) 88 % is absorbed within the step, almost all
  of it in the I-fronts of the last neutral islands: the end-of-step
  estimate X Δt recovers only half of the code's absorption there (the
  front cells end the step ionised, with a small x_HI and a step-averaged
  Γ that misses the photons that ionised them), against 88 % after
  overlap. The by-density fractions below are of the estimate; the
  missing front absorption sits in the islands, at low δ.
- The estimate's shortfall after overlap (12 %) is the same for every
  method, so the method ratios below are unaffected.

### 3.2 Where the removed photons and the recombinations are, by density (H2)

Fractions of the box total (the rays; the moment methods in brackets as
the range over M1, OTVET, cone, split, screen):

| z | X(δ > 10) | X(δ > 50) | X(δ > 100) | P(δ > 50) | R(δ > 10) | R(δ > 50) | R(δ > 100) | fV(δ > 50) | (P − X)/ṅ |
|---|---|---|---|---|---|---|---|---|---|
| 5.98 | 25 % (24–28) | 4.4 % (4.2–7.1) | 0.6 % (0.7–2.1) | 12 % (14–30) | 44 % (42–45) | 21 % (20–22) | 14 % (13–14) | 0.012 % | 0.04 (0.05–0.15) |
| 5.49 | 34 % (34–38) | 5.9 % (5.8–8.5) | 0.7 % (0.7–2.0) | 15 % (15–31) | 48 % (47–50) | 25 % (25–27) | 18 % (17–19) | 0.018 % | 0.03 (0.03–0.09) |
| 5.25 | 35 % (34–37) | 5.9 % (5.9–7.1) | 0.6 % (0.7–1.0) | 14 % (15–22) | 50 % (49–52) | 28 % (27–29) | 20 % (19–21) | 0.022 % | 0.02 (0.02–0.04) |
| 4.99 | 35 % (35–36) | 5.8 % (6.0–6.4) | 0.7 % (0.8–1.1) | 15 % (16–18) | 53 % (51–54) | 30 % (29–32) | 22 % (22–23) | 0.027 % | 0.02 (0.02–0.03) |

and by neutral fraction: cells with x_HI > 0.1 hold 22 % of the removed
photons at z = 5.98 (the islands' fronts), 0.9 % at z = 5.49 and none
after overlap; x_HI > 0.5 holds 9 % at z = 5.98 and 0.4 % at 5.49, while
their recombinations are 1.3 % and 0.5 % (the rays; M1 5 % and 4 %).

- **The dense gas is a recombination sink that does not pay for itself
  under the suite's rule.** Cells above δ = 50 are 0.01–0.03 % of the
  volume (16 000–36 000 cells) but host 21–30 % of all recombinations
  (14–22 % above δ = 100), and they remove 4–6 % of the photons; the
  photoionisations there (P) are 12–15 % of the box's for the rays. The
  rest of the sink is diffuse: half of the recombinations are at δ < 10
  (δ < 10 holds 56 % of R at z = 5.98, 47 % at 4.99) and 65–75 % of the
  removed photons; the median density of the removed photons is δ ≈ 5,
  of the recombinations δ ≈ 10–13.
- **With P11 (x = 1) the budget would change by (P − X)/ṅ:** 2–4 % of
  the emission for the rays, but 15 % for M1, 7 % for OTVET and split,
  6 % for the cone and 5 % for screen at z = 5.98, converging to 2–3 %
  for all after overlap. M1 photoionises 2.5× more in δ > 50 than the
  rays before overlap (30 % of its P against 12 %; 4.7× the rays' P in
  the 100–300 bin) because its diffusive flux fills the dense cells near
  the sources without being consumed there; the rule turns those into
  free ionisations. **So H2 is real: the suite's rule hid the moment
  methods' over-ionisation of the dense gas from the photon budget**,
  and the per-cell estimate put it at a 5–11 % difference in the
  effective emissivity between M1 and the rays at z ≈ 6 (and ≤ 1 % at
  z ≤ 5.25) with P11 on, not Wu's 30–40 %. **Measured with P11 (§6.2)
  the difference is a few per cent in Γ:** the per-cell P over-counts in
  dense cells that cycle within a hydro step.
- The dense cells are the source cells and their neighbours: the median
  Γ at δ = 1000 is 1.4–7×10⁻¹¹ s⁻¹ (30–100× the mean) and the median
  x_HI there 1–3×10⁻⁷. None of them self-shields (§3.4).

### 3.3 Wu's mechanism at this resolution

The recombination rate of each moment method relative to the rays, in
bins of δ (the rays' share of all recombinations in the bin at z = 4.99:
16, 15, 13, 9, 0.3 %):

| z | run | 10–30 | 30–100 | 100–300 | 300–1000 | > 1000 |
|---|---|---|---|---|---|---|
| 5.98 | M1 | 1.05 | 1.11 | 1.05 | 1.04 | 0.51 |
| | OTVET / split | 1.02 | 1.02 | 1.01 | 1.00 | 0.49 |
| | cone / screen | 0.99 | 0.97 / 0.95 | 0.96 / 0.94 | 0.98 / 0.95 | 0.49 |
| 5.49 | M1 | 1.03 | 1.12 | 1.12 | 1.07 | 0.98 |
| | OTVET / split | 0.99 / 1.00 | 0.94 / 0.97 | 0.95 / 0.98 | 0.98 / 0.99 | 0.99 |
| | cone / screen | 0.98 | 0.96 / 0.95 | 0.97 / 0.95 | 0.97 / 0.95 | 0.97 |
| 5.25 | M1 | 1.02 | 1.08 | 1.11 | 1.09 | 1.00 |
| | OTVET / split | 0.97 / 0.99 | 0.91 / 0.97 | 0.95 / 0.99 | 0.96 / 0.99 | 0.84 / 0.91 |
| | cone / screen | 0.98 | 0.97 / 0.96 | 0.99 / 0.98 | 0.97 / 0.96 | 0.85 |
| 4.99 | M1 | 1.01 | 1.05 | 1.06 | 1.07 | 1.07 |
| | OTVET | 0.96 | 0.91 | 0.96 | 0.93 | 0.89 |
| | cone / screen | 0.98 | 0.97 | 0.99 | 0.97 / 0.95 | 0.85 / 1.04 |

- **M1 recombines 5–12 % more than the rays in the gas between δ = 30
  and 1000** at every redshift, the sign Wu+21 predict (the two-moment
  closure diffuses radiation into the dense gas that the rays shadow),
  but a quarter to a third of their 1.4× for a resolved r⁻² absorber.
  The excess sits on 30–45 % of the recombination sink (the δ > 30
  bins), so it is a 2–4 % excess in the box's recombination rate, which
  matches the 2–5 % by which M1's R/ṅ exceeds the rays' (0.417 vs 0.405
  at z = 5.98, 0.278 vs 0.273 at 4.99). In Γ this is invisible at the
  10 % level of the suite's comparison.
- **The OTVET family recombines 3–9 % less than the rays in the same
  bins** (thin OTVET the least, screen next, the cone and split within
  3 %): the optically thin tensor keeps the proximity zones and the
  after-overlap patches around the source clusters (§5 of the suite
  report), which over-ionise the dense gas instead of letting it
  recombine; the opposite sign to Wu's M1 case and to their OTVET
  estimate, because their OTVET absorber is far from any source, while
  here the dense cells *are* the source neighbourhoods.
- Above δ = 1000 (0.01–0.3 % of the sink; the source cells and their
  neighbours) the moment methods recombine half as much as the rays at
  z = 5.98 and 0.85–1.07× after overlap; too small a share to matter and
  not analysed further.
- The x_HI(δ) curves (figure, bottom) show the rule itself: the median
  x_HI rises with δ up to δ ≈ 30–50 as photoionisation equilibrium
  requires, then *falls* by an order of magnitude above `rho_source`,
  where the cells ionise without consuming photons and sit next to the
  sources. In every method the gas above 50× the mean is more ionised
  than the gas at 30×.

### 3.4 How resolved the absorbers are (H1)

The rays' snapshots (`absorbers.txt`; the cell is 17–19 pkpc proper):

| z | cells with x_HI > 0.5 | components | sizes | peak N_HI per component | opacity share: neutral cells / τ_912 > 1 cells (count) | 1/(σ⟨n_HI⟩) |
|---|---|---|---|---|---|---|
| 5.49 | 290 256 (0.22 % of the volume) | 65 | median 1, three of 10⁵–2.9×10⁵ cells (the last islands) | median 6.5×10¹⁸, max 3.9×10²⁰ cm⁻²; all 65 above 1.6×10¹⁷ on all three axes | 89 % / 95 % (321 355 cells) | 0.69 pMpc |
| 4.99 | 2 | 2 | single cells | 6–7×10²⁰ cm⁻² | 10 % / 28 % (16 cells) | 31 pMpc |

and for the other methods at z = 4.99 the τ_912 > 1 cells are 5 (OTVET),
11 (screen), 13 (cone) and 233 (M1; 84 % of its opacity: M1 leaves a few
hundred dense cells it cannot ionise, the cells with P(x_HI > 0.1) = 1.9 %
of its photoionisations), against 16 for the rays.

- **There is no population of self-shielding absorbers in any run.**
  Before overlap the "absorbers" of x_HI > 0.5 are the last neutral
  islands of the IGM at low density (three of 10⁵ cells each hold
  almost all of the 290 000 neutral cells at z = 5.49) with 62 small
  fragments at their edges; every one is a Lyman-limit column because a
  neutral cell at the mean density already has N_HI = n_H Δx ≈ 2×10¹⁸
  cm⁻². After overlap 2 cells of 1.3×10⁸ are neutral and 16 have
  τ_912 > 1 (5–13 in the OTVET family). No dense cell self-shields: the
  median x_HI at δ = 100–1000 is 10⁻⁵–10⁻⁷ (§3.2), the self-shielding
  density δ_ss, defined as where the median x_HI reaches 0.5, does not
  exist in any snapshot.
- **The 912 Å opacity after overlap is the residual neutral fraction of
  the ionised gas**, 70 % of it in cells with τ_912 < 1 (the diffuse IGM
  in photoionisation equilibrium at the local Γ) and 28 % in 16 cells
  that a random sightline almost never crosses: hence λ_mfp from the
  sightlines (28 pMpc at z = 5.25, §7 of the suite report) equals
  1/(σ⟨n_HI⟩) = 31 pMpc at z = 4.99, as for a uniform absorber, and is
  3.5–5× the observed. The missing opacity is the Lyman-limit systems
  (N_HI = 10¹⁷–10²⁰ over 1–10 pkpc, δ = 10²–10³ at these redshifts):
  at 17–19 pkpc per cell a 10²–10³ overdensity is smeared over a cell
  of 2–4×10⁻⁴ cm⁻³ and ionised through by Γ ≈ 10⁻¹²; the cell's HI
  column at x_HI = 10⁻⁴ is 10¹⁵–10¹⁶ cm⁻², two orders below the Lyman
  limit, and under the suite's rule it does not even consume the
  photons that keep it ionised.
- So the quantity Wu+21's mechanism acts on, the recombination rate
  of self-shielding absorbers that the closure over-ionises, is not in
  the simulation: what the dense cells do is recombine as optically
  thin gas at the local Γ (21–30 % of the box's recombinations, §3.2),
  which every method computes alike to 5–12 %.

### 3.5 Which hypotheses the numbers support

| | supported? | the fractions |
|---|---|---|
| **H1** resolution | **yes, decisive** | no self-shielding cell in any run; 2 neutral cells and 16 cells with τ_912 > 1 at z = 4.99 in 1.3×10⁸; 70 % of the 912 Å opacity in τ < 1 cells; λ_mfp = 1/(σ⟨n_HI⟩) |
| **H2** the dense-gas rule | **yes, as a hidden difference, a small one** | δ > 50 removes 4–6 % of the photons but hosts 21–30 % of the recombinations and 12–30 % of the photoionisations; the per-cell estimate put the hidden M1-vs-rays difference at 5–11 % at z ≈ 6, the P11 runs of §6 measure 2–3 % in the median Γ (7 % in the box mean at z = 5.49) |
| **H3** the sink is elsewhere | **yes** | the sink is half diffuse (δ < 10: 47–56 % of R, 65–75 % of X); after overlap 70 % of a step's emission goes into the in-flight reservoir (12 steps' emission at z = 5), 4–6 % redshifts away, 22–28 % is absorbed; every method agrees on this budget to 0.01–0.03 |

The mean Γ after overlap is σ ĉ n_γ with n_γ the reservoir, filled by the
same ṅ and drained by the same diffuse opacity in every method; the
closures differ in the 20–30 % of the sink above δ = 50 by 5–12 %, i.e.
2–4 % of the total, and that only in the recombinations, since under the
suite's rule the photons those cells use are not removed. Wu+21's
1.3–1.4× needs a resolved, self-shielding r⁻² absorber, of which the
suite has none; whether it appears at a resolution where the absorbers
exist is Phase 2.

## 4. Phase 2: the controlled tests (proposed 2026-11-06; (a) and (c) launched the same day on the user's decision, (b) not)

Nothing below has been launched. Costs from `docs/rt_suite_512.md` §3 (one
whole cpu-g2 node per run: the rays 24 h at 512³/40 Mpc/h, the moment
methods 10 h, of which the 2048³-mesh PM 1.6–1.9 h and the I/O 0.5–4.4 h)
and from the 256³ precheck grid of `docs/STATUS.md` (2026-10-19: 256³ gas,
512³ particles, 20 Mpc/h, `pm_refine = 2`, the rays with the ĉ schedule,
1.6–2.9 h per run on one node, ≈ 13 GB each without a checkpoint).

### (a) H2 at the suite's resolution: 256³ in 20 Mpc/h, P11 on and off

The precheck configuration (`tools/hyak/rt_suite512.sh precheck`: 256³
gas, 512³ particles, 20 Mpc/h, seed 7 with the 256³ large-scale phases,
`pm_refine = 2`, the Sheth–Tormen table, f6 = 0.11, the continuous ĉ
schedule; the same 78 kpc/h cell and the same 1.3×10⁸ M☉ FoF floor as the
suite, so the same source population per volume) with the rays, M1 and the
cone, each with `photon_consume_dense = 1` and `= 0` (explicit keys, the
current `main` binary; `make_production.py --photon-consume-dense`). Six
runs; the ICs exist (`$RUNS/rt512cal256/ics`).

| | per run | the six |
|---|---|---|
| wall (one cpu-g2 node each) | rays 1.6–2.9 h (the precheck grid), M1/cone ≈ 1–1.3 h (2.4× cheaper RT, §3 of the suite report) | ≈ 9–10 node-hours |
| disk | ≈ 13 GB without a checkpoint, +16 GB with the last one kept | ≈ 0.1–0.2 TB |

What it answers: with x = 1 the dense gas consumes what it ionises, so
the method difference in P(δ > 50) (12 % of the rays' photoionisations
against 30 % of M1's at z = 5.98, 15–18 % after overlap) becomes a
difference in the photon budget. The expectation from §3.2 is a
4–11 % lower ṅ_eff for M1 than for the rays at z ≈ 6 and ≤ 1 % after
overlap, visible in Γ and z99; and the post-processing of this report on
the P11 runs gives the sink fractions with the shielding switched on
(whether any cell self-shields at 78 kpc/h once the dense cells absorb).
Also P11's own effect on the history at fixed f6 (the pending f_esc
recalibration of `docs/production_run.md` §8) comes free from the rays
pair.

### (b) H1: 512³ in 20 Mpc/h (39 kpc/h cells), P11 on

The rays, M1 and the cone at twice the suite's resolution in the same
20 Mpc/h volume as (a), so (a) with P11 is its own resolution control.
Sources: keep the **particle mass** of the suite (512³ particles in
20 Mpc/h = 1024³ in 40 Mpc/h, `--ndm 512`, `pm_refine = 2` → a 1024³ PM
mesh), so the FoF floor stays 1.3×10⁸ M☉ and the Sheth–Tormen L(M) gives
the suite's luminosity density; the finer gas cells raise the
recombination clumping, which moves z99 later (not retuned: f6 = 0.11 is
the suite's), or a 1-h 256³/10 Mpc/h precheck first if z99 must stay at
5.5. Not 1024³ particles in 20 Mpc/h: that lowers the floor to 1.6×10⁷ M☉
and re-creates the first launch's problem (§1b of the suite report).

| | per run | the three |
|---|---|---|
| RT substeps | the cell halves, so nstep_rt doubles at every ĉ: ≈ 10 600 substeps at 512³ | |
| wall | rays ≈ 2× the suite's RT (16 h → 32 h) + hydro (2× the steps) + a cheaper 1024³ PM: ≈ 40 h; M1/cone ≈ 16 h | ≈ 70–75 node-hours, 3 nodes for 2 days |
| memory | ≈ 200 GB (the suite's 370–480 GB less the 275 GB of the 2048³ PM) | |
| disk | ≈ 105 GB each without a checkpoint (the suite's per-run size), ≈ 130 GB with one | ≈ 0.35–0.4 TB |

What it answers: whether any cell self-shields and whether the τ_912 > 1
cells become a population (hundreds to thousands rather than 16–48), i.e.
whether the absorbers begin to be resolved; and the method ratios of the
recombination rate in δ > 100 at twice the resolution. The published
convergence of λ_mfp needs ≲ 10 kpc/h cells (`docs/fesc_evolution.md`
§6), so 39 kpc/h is a trend point, not convergence; the AMR
(`fesc512_b2.5_amr`, 19.5 kpc/h on two levels) is the cheaper way to go
further, but only the rays run on the levels so far.

### (c) Wu+21's own §4 problem: one self-shielding absorber

Wu's setup is a spherical r⁻² absorber in a **uniform** background of
Γ(∞) = 5×10⁻¹³ s⁻¹. The plane-parallel mode (`docs/plane_parallel.md`)
gives such a background but is implemented for the rays only
(`plane_parallel.cpp`: "plane_parallel = 1 is implemented for rt_method =
rays only"), so the exact problem needs the moment RT to accept the
face injection (photons with F = ĉ n along +x on the x = 0 plane every
substep, the far face a sink): a code item of about a day, with tests.

The cheap substitute that needs no code: `rt_driver` with
`rt_method = rays | m1 | otvet` (and the closures) on a 64³ problem
(`tests/problems/*`: `gas.bin` (9, N, N, N) and `sources.txt`), one r⁻²
absorber of 10–20 cells radius at the centre, ionised uniform gas around
it, and the illumination from 6 or 26 bright sources on the box faces (a
crude uniform background) or one point source: compare the recombination
rate inside the absorber, its ionised fraction profile and the Γ behind
it between the methods against the rays with 10³–10⁴ rays per source. A
run is seconds to minutes on one core, the set an hour; it checks that
the code reproduces Wu's 1.3–1.4× when the absorber is resolved (10–20
cells across) and how fast the excess vanishes when the absorber is 1–2
cells, which is the suite's case (§3.4). With the plane-parallel moment
injection it becomes Wu's problem exactly.

### Recommendation

(c)-cheap first (an hour, no code): it tests the mechanism and its
resolution dependence directly. Then (a) (10 node-hours) to see P11 and
the closure together at the suite's resolution, since the suite's rule is
what hid Wu's mechanism in the budget. (b) only if (a) shows the
closure matters once the dense gas consumes photons, as a trend point
before investing in the moment methods on the AMR levels.

## 5. Phase 2 (c): one self-shielding absorber with every method (done 2026-11-06)

`tools/analysis/absorber_single.py` and `tools/hyak/absorber_single.slurm`
(outputs `$RUNS/absorbers_wu21/single/`, the last two steps of every run
kept): an r⁻² absorber, δ = 100 inside r_c = 20 pkpc and 100 (r_c/r)²
outside, cut at δ = 10 (r_t = 63 pkpc), neutral at 10⁴ K, at the centre
of a periodic 5 Mpc/h box at z = 6 otherwise at the mean density, ionised
(x_HI = 10⁻⁴) and at 10⁴ K; 64 equal sources on a 4³ lattice, the
absorber equidistant (221 pkpc) from the 8 nearest; `apps/rt_driver`
(the gas static, the RT physics as in production: `legacy_rt =
legacy_physics = 0`, so P11 on, `ray_rotate = 3`, ĉ = c), 60 steps of
1.01 Myr. The sources' Luv is set per resolution so that the rays give
Γ_HI = 5×10⁻¹³ s⁻¹ (Wu+21's Γ(∞)) in the shell r_t < r ≤ 2 r_t of the
same box without the absorber, read at the same step (in the periodic
box the background keeps rising while the images within a mean free
path, ≈ 8 box lengths, arrive, 3–4 % per step at step 60; both the
calibration and the measurement are taken there). The absorber's
recombinations if fully ionised would be about half the photons entering
r_t, its core density 6.5×10⁻³ cm⁻³ is above the self-shielding density
at this Γ, and its recombination time is 19 Myr. Three resolutions of the
same physical absorber: N = 32, 64, 128 (31.9, 15.9, 8.0 pkpc cells; the
suite's 78 kpc/h cell is the 16 pkpc one), r_t = 2, 4, 8 cells.

![single absorber](figures/absorbers_single.png)

*Shell-mean x_HI, Γ_HI and T against the distance from the absorber's
centre at the last step; the vertical line is r_t. Black the rays, grey
the rays under the suite's dense-gas rule (`photon_consume_dense = 0`),
colours the moment methods.*

| N (cell) | quantity | rays | M1 | OTVET | cone | split | screen |
|---|---|---|---|---|---|---|---|
| 32 (31.9 pkpc) | R(< r_t) / rays | 1 | **2.00** | 1.56 | 1.81 | 1.87 | 1.87 |
| | M_HI(< r_t) / rays | 1 | 0.73 | 0.83 | 0.77 | 0.76 | 0.76 |
| | r(x_HI = ½) [pkpc] | 45.8 | 36.5 | 40.0 | 37.8 | 37.4 | 37.4 |
| | Γ at the rim [10⁻¹³] | 2.38 | 2.70 | 2.45 | 2.66 | 2.70 | 2.70 |
| 64 (15.9 pkpc) | R(< r_t) / rays | 1 | **2.08** | 1.65 | 1.67 | 1.90 | 1.90 |
| | M_HI(< r_t) / rays | 1 | 0.69 | 0.79 | 0.78 | 0.72 | 0.72 |
| | r(x_HI = ½) [pkpc] | 48.7 | 39.2 | 43.6 | 43.5 | 41.3 | 41.4 |
| | Γ at the rim [10⁻¹³] | 2.44 | 2.74 | 2.40 | 2.51 | 2.78 | 2.78 |
| 128 (8.0 pkpc) | R(< r_t) / rays | 1 | **2.27** | 1.75 | **1.39** | 2.03 | 2.02 |
| | M_HI(< r_t) / rays | 1 | 0.68 | 0.78 | 0.87 | 0.72 | 0.72 |
| | r(x_HI = ½) [pkpc] | 48.7 | 38.6 | 41.5 | 45.4 | 39.7 | 39.8 |
| | Γ at the rim [10⁻¹³] | 2.40 | 2.81 | 2.48 | 2.25 | 2.85 | 2.85 |

*(R: the case-B recombination rate inside r_t; M_HI: the HI mass inside
r_t; the rim: r_t < r ≤ r_t + 2 cells. The rays with the suite's rule
(`photon_consume_dense = 0`) are identical to the rays with P11 in every
number: the neutral core has no photoionisations to discount.)*

- **Wu+21's mechanism is reproduced, and it is larger than their 1.3–1.4×
  for this absorber.** The rays leave the inner 46–49 pkpc neutral with
  Γ = 0 inside (a shadow: no photon reaches the core); every moment
  method's Γ decays smoothly into the absorber instead (the middle row:
  10⁻¹⁷–10⁻¹⁵ s⁻¹ at 20–40 pkpc against 0 for the rays), ionises it to
  a smaller radius (37–45 pkpc) and recombines **2.0–2.3× (M1), 1.6–1.75×
  (OTVET thin), 1.9–2.0× (split, screen) and 1.8 → 1.4× (cone)** as much
  inside r_t, with 13–32 % less HI. The methods' Γ at the rim is also
  higher than the rays' by 12–17 % (M1, split, screen): they do not cast
  the shadow that halves the rays' Γ in the shell around the absorber
  relative to the empty box (2.4 against 5×10⁻¹³).
- **The resolution trend separates the closures.** From 2 to 8 cells
  across r_t, M1's excess grows (2.0 → 2.27) as the ionised skin it
  creates is resolved, thin OTVET's too (1.56 → 1.75), split and screen
  stay at 1.9–2.0, and **the cone's falls from 1.81 to 1.39**: its
  HI-attenuated tensor is the only closure that sees the absorber's
  column and turns the flux away from it, and it converges toward the
  rays as the absorber is resolved. At the suite's cell (16 pkpc, the
  middle column) no closure is better than 1.65×.
- **This is the effect the suite cannot show** (§3): it needs a
  self-shielded core with an ionised skin, which the suite's cells never
  contain. Where it would act, the recombinations of such absorbers, is
  outside the simulation at 78 kpc/h.
- The first try (`single_try1_summary/`: δ_c = 1000, r_c = 5 pkpc, ĉ =
  0.3c, 40 Myr, the calibration on the centre cell without `ray_rotate`)
  stayed neutral out to r_t at every resolution and had the rays of the
  8 symmetric sources focusing on the centre cell (Γ there 2–6× the box
  mean, growing with N: the B16 quirk); it is kept only as the record of
  what was changed. Its ratios were of the same kind (M1 1.4–2.1×, the
  cone 0.8× at N = 128).

## 6. Phase 2 (a): P11 on and off at the suite's resolution (done 2026-11-06)

`tools/hyak/absorber_p11_runs.sh`: six runs of the suite's configuration
at 256³ in 20 Mpc/h (the precheck box: 512³ particles, seed 7,
`pm_refine = 2`, the Sheth–Tormen table, f6 = 0.11, β = 2.5, the
continuous ĉ schedule, case B, cooling suppression 200, the current
production defaults including `dual_e_self = 1`), the rays, M1 and the
OTVET cone each with `photon_consume_dense = 1` (P11) and `= 0` (the
suite's rule), the binary `$RUNS/absorbers_wu21_bin/radhydro` (`main` at
29cf798), 64 threads each (the account's CPU limit; the rays 4.9 h, the
moment methods 1.8 h), runs `$RUNS/abs256_{rays,m1,cone}_p11{1,0}` to
z = 4.93 (34 GB each). Analyses: `absorber_budget.py` at the snapshots
z = 5.96, 5.49, 5.15, 4.93 (`$RUNS/absorbers_wu21/p11_256/`),
`igm_stats.py` (`p11_256/igm/`), the histories from `run/reion.txt`.

### 6.1 What P11 does, for every method alike

| | rays | | M1 | | cone | |
|---|---|---|---|---|---|---|
| | rule | P11 | rule | P11 | rule | P11 |
| z50 / z90 / z99 | 6.90 / 5.95 / 5.60 | 6.90 / 5.85 / 5.55 | 6.90 / 5.95 / 5.70 | 6.85 / 5.85 / 5.60 | 6.90 / 5.95 / 5.65 | 6.90 / 5.85 / 5.55 |
| τ_es | 0.0569 | 0.0567 | 0.0570 | 0.0568 | 0.0571 | 0.0568 |
| Γ (median × x_V, 10⁻¹² s⁻¹) z = 5.96 / 5.49 / 5.15 / 4.93 | 0.100 / 0.318 / 0.606 / 0.790 | 0.082 / 0.249 / 0.528 / 0.712 | 0.088 / 0.307 / 0.606 / 0.790 | 0.074 / 0.233 / 0.510 / 0.696 | 0.090 / 0.318 / 0.613 / 0.799 | 0.074 / 0.253 / 0.540 / 0.720 |
| λ_mfp [pMpc] z = 5.49 / 5.15 / 4.93 | 12.6 / 29.4 / 43.9 | 9.3 / 25.8 / 39.7 | 12.2 / 28.1 / 43.3 | 9.5 / 23.9 / 38.1 | 14.7 / 32.7 / 49.3 | 11.5 / 29.2 / 45.0 |
| ⟨F⟩ z = 5.49 / 4.93 | 0.095 / 0.305 | 0.071 / 0.286 | 0.104 / 0.320 | 0.077 / 0.298 | 0.100 / 0.319 | 0.072 / 0.301 |
| absorbed per step / emitted (code) z = 5.96 / 5.49 / 5.15 / 4.93 | – | – | 0.96 / 0.34 / 0.28 / 0.24 | 0.98 / 0.43 / 0.32 / 0.28 | 0.92 / 0.36 / 0.27 / 0.23 | 0.95 / 0.47 / 0.30 / 0.26 |
| photons in flight, P11 / rule, z = 5.49 / 4.93 | 0.80 / 0.90 | | 0.76 / 0.89 | | 0.80 / 0.91 | |

- **P11 is a 10–25 % effect on the IGM at fixed f_esc, the same for
  every method:** the dense cells' recombinations are now paid for in
  photons, so 4–10 % more of each step's emission is absorbed (the
  code's budget: M1 absorbs 0.43 of a step's emission at z = 5.49 with
  P11 against 0.34 under the rule), the reservoir of photons in flight
  is 10–24 % smaller, the median Γ 18–24 % lower before and at overlap
  and 10–13 % after, λ_mfp 10–27 % shorter, ⟨F⟩ 6–25 % lower, the end
  of reionization 0.05–0.10 later in z and τ_es 0.0003 lower. **The
  f_esc(z) of the suite needs recalibrating for P11** (as
  `docs/STATUS.md` 2026-10-28 anticipated): at z = 5.49 Γ is 0.72× the
  Gaikwad+23 value with P11 against 0.92× under the rule, so f6 ≈ 0.13
  rather than 0.11 for the same Γ, with the end then ≈ 0.1 earlier.

### 6.2 The closures with P11: the hidden difference is a few per cent, not 5–11 %

| Γ(method)/Γ(rays), median × x_V | z = 5.96 | 5.49 | 5.15 | 4.93 |
|---|---|---|---|---|
| M1, rule | 0.88 | 0.97 | 1.00 | 1.00 |
| M1, P11 | 0.91 | 0.94 | 0.97 | 0.98 |
| cone, rule | 0.89 | 1.00 | 1.01 | 1.01 |
| cone, P11 | 0.90 | 1.01 | 1.02 | 1.01 |

and in the box mean ⟨Γ⟩_V: M1/rays 0.84, 0.93, 0.97, 0.97 under the rule
and 0.86, 0.86, 0.95, 0.96 with P11; the cone 0.94, 1.01, 1.01, 1.00 and
0.94, 1.01, 1.02, 1.01. The recombination rate of M1 relative to the
rays in the δ = 30–1000 bins is 1.00–1.08 under the rule and 1.03–1.14
with P11 (the cone 0.85–0.97 and 0.88–0.98).

- **With P11 the M1-to-rays difference in the median Γ changes by 3
  points** (0.97 → 0.94 at z = 5.49, 1.00 → 0.97–0.98 after overlap;
  +3 at z = 5.96, where M1's later overlap dominates), 7 points in the
  box mean at z = 5.49 and nothing for the cone. This is the size of
  the difference the suite's rule hid: a few per cent, **not the 5–11 %
  that §3.2 estimated** from the per-cell photoionisations. That
  estimate (P − X)/ṅ over-counted: the dense cells cycle between
  ionised and recombined within a hydro step (their recombination time
  is a few Myr against the 10 Myr step), so the step-averaged Γ times
  the end-of-step n_HI exceeds the photons they actually use (P/ṅ
  reaches 1.5 in the P11 runs, more than the emission), and the code's
  own budget, which counts the photons removed, is the number to use.
  §3.2 and §3.5 are corrected accordingly.
- **The closure still does not matter at 78 kpc/h with P11**, for the
  reason of §3.4: the 256³ box has, like the suite, no self-shielding
  cell (zero neutral cells at z = 4.93, 11 with τ_912 > 1; the 61
  components of x_HI > 0.5 at z = 5.49 are the last islands), so the
  dense gas recombines as optically thin gas at the local Γ in every
  method, and P11 only makes that recombination cost photons. The
  resolved-absorber effect of §5 (2× for M1, 1.4× for the cone) needs
  cells that hold a self-shielded core with an ionised skin.

![P11 sink](figures/absorbers_p11_256.png)

*`absorber_budget.py` on the six runs: the share of the removed photons
(solid; for the P11 runs the x(δ)-weighted estimate is not the removed
number, see above) and of the recombinations (dashed) above δ, and the
median Γ and x_HI against δ.*

![P11 IGM](figures/absorbers_p11_256_igm.png)

*`igm_plot.py`: Γ, λ_mfp, ⟨F⟩ and ṅ of the six runs against the data.*

## 7. What this means for the paper, and next

1. **Why the IGM statistics are the same for every method (§5 of the
   outline):** the mean Γ after overlap is set by the photon reservoir
   that the same emissivity fills and the same diffuse opacity drains
   (§3.1); the methods differ in where the photons go only in the
   20–30 % of the sink above δ = 50, by 5–12 % (§3.3), and with the
   dense gas consuming photons that becomes a 2–3 % difference in the
   median Γ (§6.2). Wu+21's absorber effect is real and large in the
   code (2× for M1, §5) but acts on self-shielding absorbers that
   78 kpc/h cells do not contain (§3.4).
2. **The cone tensor is the closure to carry forward:** alone among the
   closures its over-ionisation of a resolved absorber falls with
   resolution (1.8 → 1.4× from 2 to 8 cells across, §5), and in the
   boxes it matches the rays' Γ to 1–2 % after overlap with or without
   P11 (§6.2).
3. **Next (the user, 2026-11-06): an AMR run with M1 or OTVET where the
   absorbers are resolved.** The moment RT does not run on the AMReX
   levels yet (Thread C of `docs/PLAN.md`, "the moment methods and FLD on
   the AMReX hierarchy"); the refinement that `fesc512_b2.5_amr` used
   (two levels above 8 ρ̄ and 64 ρ̄, 19.5 kpc/h cells) is the 4 pkpc
   column of §5, where M1's excess is 2.3× and the cone's 1.4× for a
   63 pkpc absorber. Option (b), 512³ in 20 Mpc/h, was not run.

## 8. Is the refined M1's higher Γ an escape fraction? (2026-12-28, branch `escape-fraction-amr`)

**In the 128³ refined pair the escape fraction explains all of the
difference at z = 5, to the accuracy of the runs: 96 % of ln Γ and the
whole of ln λ, and what is left for Wu+21's mechanism is a λ about 4 %
_shorter_ in M1 at matched Γ (the λ fits' errors are 1–2 % each), the
opposite sign to over-ionised absorbers.** M1 lets 13 % more of the
sources' light out past one base cell; with f_esc lowered by 7.5 %, so
that its escaping emissivity is within 1 % of the rays', Γ agrees to 1 %.
This is one 10 Mpc/h box; the 512³ pair is consistent with it but cannot
test it (§8.6).

Tables: `docs/figures/escape_fraction_128_tables.md` (all epochs, all
radii), data `docs/figures/escape_fraction_128.json`. Tools:
`tools/analysis/escape_fraction.py`, `tools/hyak/escape_fraction_runs.sh`,
the diagnostic `rt_absorb_diag = 1` (`src/amrex/rt_absorb_diag.hpp`).

![escape fraction](figures/escape_fraction_128.png)

*x_V; the light that gets past one base cell; Γ and λ at z = 5 against the
escaping emissivity; Δ_ss against Γ.*

### 8.1 The runs

- **Configuration** (that of the budget runs `budget128_z5_{rays,m1}`,
  made by `late_amr_bin/budget_runs.sh`): N = 128, 256³ particles,
  10 Mpc/h, two levels (above 8 and 64 ρ̄; finest cell 19.5 kpc/h),
  f_esc = 0.2 constant, sink at 3000 ρ̄, no cooling suppression, case-B
  recombination, `sn_heating = 0`, the ĉ schedule 0.1–0.5,
  `legacy_* = 0`; M1 with `moment_inject = 1` and
  `moment_level_subcycle = 1` (`docs/moment_amr.md` §2.2).
- **New runs** `$RUNS/esc128_*`, one change each: `base_rays`, `base_m1`;
  (a) M1 at f_esc = 0.185 and 0.192; (b) rays at 0.208 and 0.216;
  (c) M1 with `moment_inject = 2`; a control, M1 with
  `moment_level_subcycle = 0`. The factors bracket the ratio expected from
  the old budgets, because (a) and (b) were queued before the baselines
  had run.
- `base_m1` gives the old M1 run's Γ, λ and x_V to every printed digit;
  `base_rays` has the same Γ at z = 5 and λ within
  0.5 % (at z = 5.48, during overlap, Γ is 1 % and λ 5 % lower).
- **The old budgets' bins do not overlap**: a source cell is counted as a
  source cell whatever its density. The sources have emitted 1.65 photons
  per H by z = 6 and 3.56 by z = 5, the same in both methods.
- **M1 conserves photons well enough**: the budget closes to better than
  0.001 % of the emission, and the realizability clamp of the reflux at
  coarse-fine faces, which creates photons, adds 0.1–0.2 %.

### 8.2 The resolved escape fraction

f_esc,res(R) = 1 − (absorbed within R base cells of a source) / (emitted),
R = 0 the source cells themselves; the steps within 0.1 of z.

| z | run | R = 0 | 1 | 2 | 4 | 8 |
|---|---|---|---|---|---|---|
| 4.98 | rays | 0.849 | 0.571 | 0.537 | 0.521 | 0.511 |
| 4.98 | M1 | 0.876 | 0.641 | 0.608 | 0.591 | 0.581 |
| | **M1 / rays, ε_esc** | 1.033 | 1.126 | 1.134 | 1.138 | 1.140 |
| 5.2 | **M1 / rays, ε_esc** | 1.033 | 1.114 | 1.122 | 1.130 | 1.140 |
| 5.48 | **M1 / rays, ε_esc** | 1.045 | 1.126 | 1.164 | 1.334 | 1.875 |
| 5.92 | **M1 / rays, ε_esc** | 1.030 | 1.082 | 1.086 | 1.079 | 0.899 |

- The answer at z = 5 does not depend on R from 1 to 8 cells. At z ≥ 5.5
  the large radii also contain the neutral IGM and measure the stage of
  reionization, not the escape; R = 1 is the number to use there.
- **Where the difference is:** in the gas above Δ = 10³. At z = 5 the rays
  lose 0.234 of the emission there and M1 0.168. That is 0.066 of the
  0.070 difference at R = 1: 0.026 in source cells and 0.040 in their
  neighbours. In Δ = 10²–10³ the two absorb the same (0.161, 0.158).
- That gas is *more* neutral in M1 (0.70 of its volume against 0.65), so
  M1 does not absorb less there because it over-ionises it. Our reading,
  not tested: M1's single flux vector bends the light round the dense
  clump next to a source, where the rays run into it.

### 8.3 Does Γ ∝ ε_esc λ hold?

Γ: the median of the ionised cells × x_V; λ: the sightline fit
(`igm_stats.py`); ratios to the rays at z = 4.98.

| run | ε_esc, R = 1 | Γ | λ | Γ/(ε_esc λ) |
|---|---|---|---|---|
| M1 | 1.126 | 1.365 | 1.169 | 1.04 |
| M1, `moment_inject = 2` (c) | 1.102 | 1.303 | 1.157 | 1.02 |
| M1, f_esc = 0.192 | 1.060 | 1.161 | 1.065 | 1.03 |
| **M1, f_esc = 0.185 (a)** | 1.009 | 1.012 | 0.957 | 1.05 |
| rays, f_esc = 0.208 | 1.051 | 1.148 | 1.095 | 1.00 |
| rays, f_esc = 0.216 (b) | 1.110 | 1.303 | 1.154 | 1.02 |
| M1, `moment_level_subcycle = 0` | 1.339 | 2.065 | 1.021 | 1.51 |

- **It holds to 5 % between the methods at z = 5** and at z = 5.92, except
  for the control. It does not hold at z = 5.48 (0.54 for M1), where the
  runs are finishing overlap at different times.
- **The rays with 8 % more light look like M1**: Γ × 1.30, λ × 1.15.
- **History of (a):** x_V = 0.99 at z = 5.37 against the rays' 5.35
  (M1: 5.52). It is slightly late before that (x_V = 0.58 against 0.61 at
  z = 6), because M1's excess grows from 8 % at z = 5.9 to 13 % at z = 5
  and one constant factor cannot follow it.
- **Self-shielding agrees:** at matched Γ, (a) and the rays have the same
  neutral share of the Δ = 10²–10³ gas, 0.079. M1 at f_esc = 0.2 has
  0.057 and the rays at the same Γ (0.216) 0.059.

**The exponents**, from pairs of runs of one method:

| z | runs | d ln Γ/d ln f_esc | d ln Γ/d ln ε_esc | ξ = d ln λ/d ln Γ |
|---|---|---|---|---|
| 4.98 | rays 0.208, 0.216 / 0.2 | 3.6, 3.5 | 2.8, 2.5 | 0.65, 0.54 |
| 4.98 | M1 0.2 / 0.192, 0.185 | 3.9, 3.8 | 2.7, 2.7 | 0.58, 0.67 |
| 5.48 | rays | 11 | 9 | 1.4 |
| 5.48 | M1 | 13–15 | 9–11 | 1.3–1.4 |

- The f6 precheck's numbers are as the hypothesis quoted them: Γ × 3.3 and
  λ × 2.9 for f_esc × 1.35, so d ln Γ/d ln ε = 4.0 and ξ = 0.88. But
  1/(1 − 0.88) is 8.5, not 4: that pair is not described by
  Γ ∝ ε λ with one power law. Its low run had barely overlapped.
- Here ξ ≈ 0.6 gives 1/(1 − ξ) ≈ 2.5, which is the measured response to
  ε_esc. The response to f_esc is steeper (3.6) because more light also
  raises f_esc,res itself: 8 % more emission is 11 % more escaping.

**(c) The injection** is a small part: `moment_inject = 2` lowers the
excess of ε_esc from 13 to 10 % and that of ln Γ by 15 %. It lets more
light out of the source cells (0.89 of the emission) and loses it again
within the next cell.

### 8.4 The M1 result depends on the level's operator split

With `moment_level_subcycle = 0` M1 has 1.34 times the rays' ε_esc and
twice their Γ, and reaches x_V = 0.99 at z = 5.78. The option decides how
often a refined cell absorbs per crossing. It moves M1's escape fraction by
more than the M1–rays difference itself, so the 13 % is a property of M1
*with this split at this resolution*, not a converged number. The refined
M1 runs of November set it to 1, which is the default since 2026-12-30
(`docs/moment_amr.md` §2.2).

### 8.5 Where the absorbed light came from

**Rays**, the travelled distance r at absorption, in base cells; the steps
around z = 4.98, cells that are not source cells:

| cells | of the emission | r < 1 | 1–8 | 8–64 | > 64 |
|---|---|---|---|---|---|
| Δ > 10³ | 0.099 | 0.92 | 0.02 | 0.01 | 0.05 |
| Δ = 10²–10³ | 0.145 | 0.49 | 0.09 | 0.06 | 0.36 |
| Δ < 10² | 0.094 | 0.06 | 0.08 | 0.13 | 0.73 |

- **The gas where M1 and the rays differ, Δ > 10³, absorbs its
  neighbour's light.** The background (r > 64) is 5 % of it.
- **External absorption is in Δ = 10²–10³**, a third of what that gas
  absorbs at z = 5 (cumulatively only a tenth). This is where Wu+21's
  effect would act, and there the methods absorb the same.
- **How r is counted.** A level-l ray counts r in cells of its level; the
  diagnostic divides by 2^l. A ray that crosses to another level has its r
  converted by the code. Split rays keep the parent's r. Merged rays carry
  the photon-weighted rms r of their parents, so a merged ray can mix near
  and far light; merging acts on rays far from their sources, so it blurs
  the bins beyond a few cells and not r < 1. Two thirds of what the source
  cells absorb (0.10 of 0.15) is deposited directly at emission and is not
  in the table.

**M1**, cumulative to z = 4.98, weighted by the absorbed photons: f the
reduced flux |F|/(ĉE), cos the angle between F and the direction from the
nearest source.

| cells | distance | of the emission | ⟨f⟩ | ⟨cos⟩ | cos < 0 |
|---|---|---|---|---|---|
| Δ > 10³ | ≤ 1 cell | 0.036 | 0.46 | 0.89 | 3 % |
| Δ = 10²–10³ | ≤ 1 cell | 0.099 | 0.45 | 0.67 | 15 % |
| Δ < 10² | 2–8 cells | 0.247 | 0.78 | 0.21 | 37 % |

The flux in the dense gas next to a source points away from that source:
M1 agrees that this is local light. In source cells f ≈ 0 and the cosine
means nothing.

### 8.6 Δ_ss against Γ, and the 512³ pair

**Δ_ss** (the density above which most of the volume has x_HI > 0.5, the
first crossing above Δ = 30) and the mean Γ₁₂ of the ionised volume:

| run | z = 5.92 | 5.48 | 5.2 | 4.98 |
|---|---|---|---|---|
| rays | 178 (0.05) | 223 (0.10) | 440 (0.42) | 705 (0.76) |
| M1 | 266 (0.05) | 322 (0.18) | 551 (0.63) | 696 (1.02) |
| M1, f_esc = 0.185 | 237 (0.04) | 287 (0.08) | 419 (0.39) | 631 (0.76) |
| rays, f_esc = 0.216 | 203 (0.06) | 292 (0.22) | 586 (0.64) | 788 (1.01) |

After overlap Δ_ss ≈ 690–840 Γ₁₂^(2/3), the scaling of a fixed
temperature, for both methods; at the same Γ M1's is 5–12 % lower. Before
overlap Δ_ss is above that relation, and M1's is a third to a half higher
than the rays'. The bins are 0.25 dex wide.

**The 512³ refined pair** (`reion512late_amr_f13`,
`reion512late_amr_m1_f13`; `reion512late_amr_r2` holds only its
parameters and `reion512late_amr_m1` is gone). At z = 4.99, M1 / rays:
Γ 1.59, λ 1.45, x_V 0.9999 / 0.9978.

- *Not obtainable:* f_esc,res(R), ε_esc and Δ_ss. The logs have no
  absorption lines and the snapshots are averaged to the base grid, where
  most of the volume is ionised in every density bin.
  Recombinations on that grid are 0.355 and 0.356 of the emission.
- *Consistent:* λ ∝ Γ^ξ with ξ = 0.81 leaves no residual. The 128³ runs
  give 0.6 well after overlap and 1.4 during it, and the 512³ rays have
  only just overlapped. For the same reason the size of the escape excess
  cannot be read back from Γ × 1.59.
- **The M1 rerun with the diagnostic** was submitted on 2026-12-30
  (`reion512late_amr_m1_f13_diag`, `tools/hyak/escape_fraction_512.sh`; not
  finished at this writing). It will give M1's f_esc,res and Δ_ss, but no
  ratio to the rays, whose 512³ run has no diagnostic.
- **What the reruns cost:** from the November logs the rays
  took 53 h on 3–4 nodes, about 33 000 core-hours, and M1 17 h on 4 nodes,
  about 13 000; roughly 0.1 TB each. It would add f_esc,res and Δ_ss with
  40 Mpc/h of sources, and whether the 13 % holds with the f_esc(z) used
  there. The M1 rerun with matched f_esc, the actual test, would be a third
  run of 13 000. All would start from the beginning: no checkpoints of the
  pair are kept.

### 8.7 Limits

- One box of 10 Mpc/h with λ ≈ 20 pMpc at z = 5, longer than the box: the
  exponents belong to this box, and λ's fit errors are per run, not a
  sample variance.
- Finest cell 19.5 kpc/h: absorbers smaller than that are not here, and
  §5 found Wu+21's excess in M1 to be a factor 2 for a *resolved*
  absorber. The result is that this effect does not show in the refined
  runs, not that it is absent.
- Γ and λ are measured at the three snapshots z = 5.92, 5.48, 4.98 only.
