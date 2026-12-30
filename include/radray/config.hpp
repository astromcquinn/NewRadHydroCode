// Grid / ray-storage sizes. Mirrors the parameters of radhydro_global.f90,
// but with a runtime N (Ngas = Nrt = N per docs/validation_spec.md).
#pragma once

#include <cstdint>

#include "radray/cosmo_params.hpp"

namespace radray {

// Hydro solver (docs/hydro_unsplit.md): Legacy = the original's split
// moving-frame TVD scheme (src/hydro.cpp, bit-identical to the Fortran);
// Unsplit = the unsplit MUSCL-Hancock + HLLC scheme with the dual-energy
// formulation (src/hydro_unsplit.cpp, kernels/hydro_mh.hpp).
enum class HydroScheme { Legacy, Unsplit };
enum class HydroBackend { Serial, AMReX };

// Radiative transfer method (docs/rt_moments.md): Rays = the original's
// adaptive ray tracing (default, bit-identical to the Fortran); M1 and OTVET
// = the two-moment photon solver of src/rt_moments.cpp with the M1
// (Levermore 1984) closure or the optically thin variable Eddington tensor
// (Gnedin & Abel 2001). New methods, not in the original.
enum class RTMethod { Rays, M1, OTVET };

// Where the ray tracing runs (docs/stage_d.md): Serial = the original's
// per-cell ray chains on the host (default, bit-identical to the Fortran);
// AMReX = the sorted-ray-array RT on an AMReX level (MPI + OpenMP),
// legacy_rt = 0 only. The ray storage of the AMReX backend: Float = the
// original's float fields (80 B of ray data, bitwise validation); RStruct =
// the compact R-struct of docs/ray_compression.md (dithered, lossy).
enum class RTBackend { Serial, AMReX };
enum class RayEncoding { Float, RStruct };

// Where the PM gravity runs (docs/stage_e_pm.md): Serial = the original's
// linked lists, float CIC and FFTW on the host (default, bit-identical to
// the Fortran); AMReX = the dark matter in an AMReX ParticleContainer, int64
// fixed-point CIC deposits and the amrex::FFT Poisson solve on an AMReX
// level of the PM mesh (MPI + OpenMP, rank- and thread-independent).
enum class PMBackend { Serial, AMReX };

struct Config {
  // radhydro_global.f90: Ncpu. The reference is run with ONE thread, and the
  // port is serial; Ncpu enters ray-buffer sizes and the domain
  // decomposition, so we keep it explicit.
  int Ncpu = 1;

  int Ngas = 0;  // gas grid size per dimension
  int Nrt = 0;   // RT grid size per dimension (== Ngas here)
  int Hrt = 0;   // Nrt/2
  int Ndm = 0;   // DM particles per dimension (Npart = Ndm^3); default Ngas/2
  std::int64_t Npart = 0;  // Ndm^3
  // PM mesh refinement (params.txt pm_refine, docs/pm_refine.md): the PM
  // mesh has pm_refine*Ngas cells per dimension; Ndm must divide it.
  // 1 (default) is the original, where the mesh is the gas grid.
  int pm_refine = 1;

  // cosmo_parameters.f90: box (comoving Mpc/h). A compile-time parameter in
  // the original (5); a run-time value here (the Fortran harnesses set it
  // with -DBOX).
  double box = 5;
  std::int64_t Ncell = 0;  // Ngas^3

  // The runtime cosmology (cosmo_params.hpp; params.txt omegam, omegab,
  // hubble0, sigma8, ns): the original's real(4) literals by default, which
  // keep every run bit-identical to the original. Read by calc_sim_var, the
  // clock (init_variables, calc_dt_from_da, calc_da_from_dt), the RT step
  // count, the PM masses, summarize_gas, the halo units and the sources.
  Cosmology cosmo;

  // Preheating floor (docs/production_run.md section 10; params.txt T_min,
  // z_floor): at redshifts z < z_floor the RT cell physics (photo_cell)
  // keeps the gas temperature at or above T_min kelvin, as the original
  // keeps it above temp_min, and the hydro floor (Thydro_min) and the PM
  // step's clamp (Tgas_min) are raised to it too, so the floor holds in
  // the hydro steps the RT does not run in (the plane-parallel mode before
  // plane_z_re; docs/thermal_history.md section 5). C26: 100 K or 1000 K
  // below z = 15, a plain switch-on (user decision 2026-10-29). T_min = 0
  // (default) is off and bit-identical to the original; T_min > 0 needs
  // z_floor. Not tied to legacy_physics; no Fortran mirror (a new flag).
  double T_min = 0;
  double z_floor = -1;
  // Temperature cap (params.txt T_max, kelvin; user decision 2026-11-04 for
  // the C1 1024^3 reruns): the unsplit hydro clamps the thermal energy of
  // every cell to T_max at the end of each CFL substep (both E - KE and the
  // dual-energy e; the ionised gas's mean molecular weight, temp2_unit, so
  // ~2 T_max in neutral gas), and the RT cell
  // physics clamps its temperature to T_max after the heating. A handful of
  // low-density cells at c_s ~ 10^4 km/s (~10^9 K) otherwise set the global
  // step and the hydro substeps. T_max = 0 (default) is off and
  // bit-identical; hydro_scheme = unsplit, on the host grids or the AMReX
  // levels (hydro_backend = amrex, since 2026-11-15). No Fortran mirror (a
  // new flag). A cap removes the shock-heated warm-hot gas (the WHIM) of the
  // low-redshift IGM, so radhydro refuses it in a run whose last zdata1
  // output is below z = 4 unless T_max_low_z = 1 (user, 2026-11-15: the cap
  // is for the z >= 5 runs only).
  double T_max = 0;
  bool T_max_low_z = false;
  std::int64_t Nrtc = 0;   // Nrt^3
  double ngasr = 0, nrtr = 0, hrtr = 0, nrtcr = 0, ncellr = 0;

  // N_rt_gas = Ngas/Nrt (gas cells per RT cell per dimension)
  int N_rt_gas = 1;
  int N_rt_gas_c = 1;
  double x_rt_gas = 1;

  double x_gas_box = 0;  // box/ngasr
  double x_dm_box = 0;   // box/ndmr
  double x_rt_box = 0;   // box/nrtr

  // Rays: Nray_max = nray_max_factor*Nrt^3 (64 in the original),
  // Nfree_max = Nray_max/(4*Ncpu)
  int nray_max_factor = 64;
  std::int64_t Nray_max = 0;
  std::int64_t Nfree_max = 0;

  // Runtime switch for the RT bookkeeping fixes B1-B4, B8, B9
  // (docs/port_notes.md section 5). true (params.txt legacy_rt = 1, the
  // default) reproduces the original Fortran bit-for-bit.
  bool legacy_rt = true;

  // Runtime switch for the atomic-physics fixes P1-P6 (docs/port_notes.md
  // section 5b). true (params.txt legacy_physics = 1, the default) keeps the
  // original rates and cooling sum bit-for-bit. The rate tables depend on it:
  // call calc_atomic_rates(rates, legacy_physics) after changing it.
  bool legacy_physics = true;

  // Reduced speed of light: c_hat = c_reduced * c. Enters only through
  // calc_timestep (the original's cscale): nstep_rt = nint(dl_c/dl_rt*cscale).
  // 1 (default) is the original.
  double c_reduced = 1.0;

  // Deterministic parallel ray tracing (docs/parallel.md). false (default):
  // the original sweep order (8 domains, one thread) and the Fortran ray
  // pool, bit-identical to the Fortran harness. true: ray_tracing_1/3 run
  // over 8^3-cell domains in colour-major order, in parallel within a
  // colour, with per-thread free lists; bit-identical for any thread count,
  // but not to the legacy order. Requires legacy_rt = false.
  bool det_parallel = false;

  // Maximum expansion per hydro step, da/a <= ra_max/(1-ra_max). The
  // original's real(4) 0.1 (da/a = 1/9) unless set (apps/radhydro allows a
  // different value only with legacy_rt = 0).
  double ra_max = static_cast<double>(0.1f);

  // Carry the rounding remainder of nstep_rt = nint(light cells) from one
  // hydro step to the next, so that the total number of RT substeps (light
  // travel at c_reduced) is exact over the run even when a hydro step spans
  // only a few cells of light travel. false: the original rounding.
  bool rt_substep_carry = false;

  // Rotation of the HEALPix frame of the rays a source emits, against the
  // grid-aligned photon deficit B16 (docs/port_notes.md). 0 (default): the
  // original frame, fixed to the grid. 1: one fixed rotation for the whole
  // run. 2: a new rotation every RT substep (the same for all sources).
  // 3: a new rotation every RT substep and source cell. Only emission
  // changes: a rotated ray keeps its direction in dx and the grid-frame
  // pixel containing it in ipix, so splits and merges are unchanged
  // (ray_frame_rotation in ray_tracing.hpp). Deterministic: the rotation is
  // a hash of ray_rotate_seed, the substep and the cell, independent of the
  // thread count.
  int ray_rotate = 0;
  std::uint64_t ray_rotate_seed = 0;

  // HEALPix nside of the direction bins in which ray_tracing_1 merges the
  // faint rays of a cell (12 nside^2 cones per cell): 1, 2 or 4. 2 (default)
  // is the original's (B12: both branches of its choice give 2). 4 gives the
  // merged rays 4x the angular resolution (192 cones, rrk::kNconeMax). The
  // recombination-ray crowding of recomb_rad.cpp still lowers it to 1 while
  // the pool is crowded. params.txt key nside_merge (docs/rt_moments.md 8.6).
  int nside_merge = 2;

  // The rays of a stellar emission and the rays' split radii (docs/
  // rt_moments.md section 8.13; research keys for the cost of the ray RT,
  // serial backend, legacy_rt = 0 and rt_method = rays only).
  //   ray_lside_init: the HEALPix level of an emission, 12 * 4^level rays
  //                per source cell and substep: 2 (default; the original's
  //                lside_init, 192 rays), 1 (48) or 0 (12). The lowest
  //                level of any ray, the original's lside_min = 2 (the
  //                floor of the level of merged rays, lside_from_radius),
  //                becomes min(2, ray_lside_init). With ray_per_cell = 1 a
  //                level-0 ray splits after 1 cell and a level-1 ray after
  //                2, so the rays are back at 192 from r = 2 cells.
  //   ray_per_cell: rays per cell face area at which a ray splits (the
  //                original's ray_per_cell = 1): level l has 12 * 4^l rays
  //                and splits at r = 2^l sqrt(3 / (pi ray_per_cell)) cells.
  //                0 < ray_per_cell <= 1; 0.25 doubles every split radius.
  // Refused with rt_backend = amrex, recomb_rad = 1, plane_parallel = 1,
  // ray_quant_* and legacy_rt = 1 unless both have their defaults
  // (check_rt_backend_param, ray_quantise).
  int ray_lside_init = 2;
  double ray_per_cell = 1;

  // The deepest HEALPix level of a ray: nside <= 2^ray_lside_max. 13
  // (default; nside 8192, rayp::lside_max) is the original, whose int32
  // pixel index holds 12 nside^2 up to there; a ray that reaches the cap is
  // deleted (rrk::classify), so rays end r_max(4096) ~ 4000 RT cells from
  // their source, and on a refined level (whose rays count the distance in
  // that level's cells) 4000 / 2^l base cells from it. 14..17: the pixel
  // index is 64-bit (rrk::RayP packs it into the original's 8 bytes, so the
  // ray layout and size do not change), for the deep levels of a zoom
  // (docs/zoom_turbulence.md section 4.4). Rays, both backends;
  // ray_encoding = rstruct (30-bit pixel id, 16-bit radius) and the
  // ray_quant_* experiment are refused above 13. Checkpoints written above
  // 13 are version 12 and carry the value (a restart must not lower it
  // below the checkpoint's). params.txt key ray_lside_max.
  int ray_lside_max = 13;
  // What happens to a ray that reaches the cap (nside = 2^ray_lside_max). 0
  // (default, the original): it is deleted, and its photons with it. 1: it is
  // kept and never split again, so its photons stay in flight and it is cast
  // and merged as any other ray; beyond the cap's radius the rays then thin
  // out below ray_per_cell per cell instead of disappearing (user decision,
  // 2026-12-11: no photons deleted in the zoom runs). Rays, both backends.
  // params.txt key ray_cap_keep.
  int ray_cap_keep = 0;

  // Cosmological redshift of the radiation per distance travelled instead of
  // per time (docs/production_run.md, reduced speed of light). The rays
  // (ray_redshifting) and the moment RT (moment_redshift) are redshifted once
  // per hydro step by fscale = (a - da)/a. false (default): the original.
  // true with c_reduced < 1: by fscale^s, s = min(nstep_rt*dl_rt/dl_c, 1) the
  // distance the radiation actually moved in the step over the light distance
  // (redshift_fscale in cosmology.hpp); with c_reduced >= 1 it changes
  // nothing. Not tied to legacy_physics.
  bool redshift_per_distance = false;

  // RT cells a ray crosses per RT substep (docs/rt_multicell.md). 1
  // (default) is the original: nstep_rt counts the light crossings of one RT
  // cell. k > 1: nstep_rt = nint(dl_c/(k dl_rt)*cscale) substeps, each k
  // times longer, in which every ray moves k cells (up to 3k+1 segments),
  // so the light distance per hydro step is unchanged; the photo-ionisation
  // rate of a cell uses the crossing speed k*len_rt/dtsec_rt, the split
  // radius clamp is [rmin, rmin+k], and for k > 4 sources emit at the nside
  // whose split radius covers the first path (rrk::emit_nside: 768 rays for
  // k = 5..8). legacy_rt = 0 and rt_method = rays only;
  // with rt_backend = amrex the ghost layers grow to k+1. The test of
  // coarse-substep RT for AMR (Stage F): a level-l region would move rays
  // 2^l fine cells per coarse substep.
  int rt_cells_per_substep = 1;

  // B17 fix (docs/port_notes.md, docs/rt_multicell.md): photo_cell's photon
  // limit is iterated to convergence (at most rrk::kPhotonIterMax
  // iterations) instead of ending with ne after at most 5 iterations, which
  // lets photon-starved front cells ionise without the photons. false is
  // the original; part of legacy_physics = 0 since 2026-10-14 (mirrored in
  // the Fortran harnesses, PATCHES.md 14); rays and the moment RT.
  bool photon_conserve = false;
  // The params.txt key photon_conserve: -1 (default) follows legacy_physics
  // (B17 is part of legacy_physics = 0 since 2026-10-14), 0 | 1 override.
  static bool photon_conserve_effective(int key, bool legacy_physics) {
    return key < 0 ? !legacy_physics : key == 1;
  }

  // params.txt cool_suppress_overdensity (Stage F, docs/stage_f.md section
  // 2; docs/port_notes.md 5b "Other suspected physics issues"): above this
  // gas overdensity x = rho/rho_avg the original multiplies the cooling rate
  // by (200/x)^2 and the SN heating by (200/x)^1.5, an overcooling guard.
  // 200 (default) is the original; 0 turns the suppression off (dense gas
  // cools; the star-formation sink is then the guard). Not tied to
  // legacy_physics; no Fortran mirror (a new flag).
  double cool_suppress_overdensity = 200.0;

  // params.txt sn_heating: photo_cell's SN heating (T > 1e4 K and rho >
  // rho_source = 50 times the mean: eSN eSF rho / t_dyn c^2, the original's
  // sub-grid feedback, applied with or without sources). 1 (default) is the
  // original; 0 switches it off (user decision 2026-10-30: no SN heating in
  // any run; make_production.py writes 0; docs/plane_parallel.md). Not tied
  // to legacy_physics; no Fortran mirror (a new flag).
  bool sn_heating = true;

  // params.txt thermal_init = floor (default, the original) | recfast
  // (docs/thermal_history.md, quirk T1 of docs/port_notes.md 5b). floor:
  // the gas starts at temp_min and neutral gas never couples to the CMB.
  // recfast: the ICs start at the RECFAST temperature of z_init, every cell
  // couples to the CMB through the residual electrons of recombination
  // (thermal_history.hpp, compton_residual_step), and temp_min is no longer
  // the instantaneous-decoupling adiabat (calc_sim_var). No Fortran mirror.
  int thermal_init = 0;  // 0 floor, 1 recfast
  // params.txt thermal_floor (K): the hydro's temperature floor (check_temp
  // of the legacy scheme, the unsplit scheme, the AMReX hydro level), 1 K
  // in the original; with thermal_init = recfast also the RT physics floor
  // temp_min (at least 1 K with legacy_physics = 1, the rate table's lower
  // edge). Default 1 K, or 0.1 K with thermal_init = recfast (radhydro).
  double thermal_floor = 1.0;

  // How a ray deposits its photons along the segments of its path
  // (rrk::cast_1/cast_3, docs/rt_multicell.md): 0 = share (the original),
  // 1 = exposure, which keeps a ray's photons for the cells further along
  // the path unless absorbed, so that an I-front reached in mid-path gets all
  // of them (with k cells per substep the share deposit smears fronts over
  // ~k cells). legacy_rt = 0 only; any rt_cells_per_substep.
  int ray_deposit = 0;

  // params.txt hydro_scheme = legacy (default) | unsplit, and the parameters
  // of the unsplit scheme (set_hydro_scheme_param in hydro_unsplit.hpp):
  //   unsplit_cfl: Courant number against sum_d(|v_d| + c) of the sub-cycled
  //                unsplit substeps;
  //   dual_energy: 1 = dual-energy formulation (Bryan et al. 1995), 0 = total
  //                energy only;
  //   dual_eta1, dual_eta2: its selection thresholds, the values of Bryan
  //                et al. 1995 as restated in Bryan et al. 2014 (Enzo, section
  //                4.1.1, eqs. 44-45); docs/hydro_unsplit.md section 2.
  HydroScheme hydro_scheme = HydroScheme::Legacy;
  double unsplit_cfl = 0.8;
  //   hydro_recon: the reconstruction of the unsplit scheme, plm (default:
  //                MC-limited linear, MUSCL-Hancock) | ppm (Colella &
  //                Woodward 1984 parabolae with characteristic tracing,
  //                docs/hydro_unsplit.md section 11; serial unsplit step
  //                only, 3 ghost cells)
  bool hydro_ppm = false;
  bool dual_energy = true;
  double dual_eta1 = 1e-3;
  double dual_eta2 = 0.1;
  //   dual_eta1_local: 1 = the eta1 test against the cell's own E (the
  //                cell-local form); 0 (default) = against the maximum of E
  //                over the cell and its 6 face neighbours, which is not
  //                fooled by stagnation cells between fast streams.
  bool dual_eta1_local = false;
  //   dual_nb_radius: the neighbourhood of that maximum, +-1 cell (6
  //                neighbours) or +-2 cells (12) along the axes. 2 (default)
  //                keeps the eta2 synchronisation from thermalising the
  //                unresolved velocity dispersion of a stagnation cell
  //                (docs/hydro_unsplit.md section 2).
  int dual_nb_radius = 2;
  //   dual_reset_rule: when the pressure comes from e, E := KE + e always
  //                (0), only if the change is at most eta1 E (1), as 1 or
  //                in thermal-dominated cells (2), only if E - KE <= eta1
  //                max_{+-1} E (3). docs/hydro_unsplit.md section 2.
  int dual_reset_rule = 0;
  //   floor_rho_reset: 1 = a cell below the density floor is reset to rest
  //                at the temperature floor (rrh::DualEnergy::floor_reset);
  //                0 (default) = the original, which keeps its momenta and
  //                energies
  bool floor_rho_reset = false;
  //   dual_eta2_local: 1 = the eta2 test against the cell's own E (Nyx's
  //                resync); dual_p_old: 1 = the old-time cell pressure in
  //                the -p div v work term (Bryan et al. 2014 eq. 43) instead
  //                of the Hancock half-step pressure. Both for the
  //                comparison of docs/hydro_unsplit.md section 2.
  bool dual_eta2_local = false;
  bool dual_p_old = false;
  //   dual_e_self: 1 = in cells whose pressure comes from E - KE the
  //                internal energy is advected with its own e/rho
  //                (reconstructed like the species) and does the p div v
  //                work with its own pressure (the Hancock pressure times
  //                e/e_sel), so it stays on its own adiabat instead of
  //                drifting to the floor or heating (U7,
  //                docs/hydro_unsplit.md section 7). 0: the scheme before
  //                the key, bit for bit. Default 0, or 1 with
  //                thermal_init = recfast in apps/radhydro (user decision
  //                2026-10-27); an explicit key wins (dual_e_self_set).
  bool dual_e_self = false;
  bool dual_e_self_set = false;

  // params.txt rt_method = rays (default) | m1 | otvet and the parameters
  // of the moment solver (set_rt_method_param in rt_moments.hpp):
  //   moment_nsub: transport subcycles per RT substep (Courant number
  //                1/moment_nsub of the explicit GLF scheme; >= 3 in 3-D,
  //                and 3 decouples odd and even cells, docs/rt_moments.md);
  //   otvet_tensor: how the OTVET tensor is summed over the sources:
  //                0 = auto, 1 = direct sum, 2 = FFT convolution;
  //   moment_inject: when the source and recombination photons of an RT
  //                substep enter the moments: 1 = after the transport
  //                (default since 2026-11-10, user decision), so they are
  //                absorbed in their own cell first, as the rays' photons
  //                are; 0 = before it (the first implementation: a source
  //                cell's photons are mostly moved to its neighbours before
  //                photo_cell absorbs anything, and dense source cells stay
  //                neutral; docs/rt_moments.md section 5a); 2 = after it,
  //                with the sources' first cell of travel treated as the
  //                rays treat it: the photons enter shared among the source
  //                cell (0.61) and its 26 neighbours by path length, with
  //                the outward flux in the neighbours (docs/rt_moments.md
  //                section 10; the recombination photons as with 1; on
  //                rt_backend = amrex too, where a share whose cell the
  //                source's level does not evolve stays in the source cell).
  //   moment_order: 1 = the first-order GLF transport (default, the first
  //                implementation); 2 = second order: slope-limited linear
  //                reconstruction (monotonized central) of N, F, E, the GLF
  //                flux of the face states and a two-stage (Heun) step
  //                (docs/rt_moments.md section 9). Needs moment_nsub >= 6
  //                (positivity at half the first-order Courant number);
  //                uniform grid only (not rt_backend = amrex).
  RTMethod rt_method = RTMethod::Rays;
  int moment_nsub = 4;
  int moment_order = 1;
  int otvet_tensor = 0;
  int moment_inject = 1;
  //   moment_level_subcycle: the moment RT on the AMReX refined levels
  //                (docs/moment_amr.md section 2.2). 0 (as built
  //                2026-11-06, the default before 2026-12-30): a level-l cell's moments are transported
  //                moment_nsub 2^l times per coarse substep, then the
  //                sources and the physics run once with the coarse
  //                dtsec_rt, so light crosses 2^l of its cells between two
  //                absorptions and a dense cell on a refined level lets
  //                photons through that a uniform grid of its resolution
  //                absorbs. 1 (default since 2026-12-30, user
  //                decision): a level-l substep is 2^l blocks of
  //                moment_nsub transport subcycles, each followed by the
  //                level's sources and physics with dtsec_rt / 2^l, so
  //                light crosses one of its cells between absorptions, as
  //                on a uniform grid of that resolution (written 2026-11-16
  //                for the refined late-end pair, which ran with 1). Not implemented with
  //                otvet_split = 1. No effect without refined levels.
  int moment_level_subcycle = 1;
  // Alternative OTVET tensors (otvet_closure.hpp, docs/otvet_closure.md;
  // set_otvet_closure_param). New options, not in the original; the
  // defaults keep the thin minimum-image tensor:
  //   otvet_closure: 0 = thin (default), 1 = screen (e^(-r/lambda) over the
  //                periodic images), 2 = cone (HI-attenuated cones);
  //   otvet_split: 1 = the direct light carries h, the rest of the photons
  //                is isotropic (thin or screen);
  //   otvet_screen_lambda: screening length in RT cells (0 = from the
  //                photon budget);
  //   otvet_cone_nside, _coarse, _rc, _taucap, _smax, _budget, _blend: the
  //                cones (HEALPix nside, receiver grid factor, near-field
  //                radius in cells, per-cell tau cap, reach in boxes, extra
  //                cutoff from the photon budget, Gaussian sigma in cells of
  //                the blend with the split thin tensor; 0 = none).
  int otvet_closure = 0;
  int otvet_split = 0;
  double otvet_screen_lambda = 0;
  int otvet_cone_nside = 4;
  int otvet_cone_coarse = 4;
  double otvet_cone_rc = 8;
  double otvet_cone_taucap = 1;
  double otvet_cone_smax = 8;
  int otvet_cone_budget = 1;
  double otvet_cone_blend = 4;
  // The isotropic background of Gnedin & Abel 2001, eq. 17
  // (docs/otvet_background.md; set_otvet_closure_param). New options, not
  // in the original; the default keeps one field with the thin tensor:
  //   otvet_background: 0 = none (default), 1 = ga01: a second field per
  //                group with the isotropic tensor, which receives
  //                min(N, Lambda_g s_g) of each cell's photons per substep
  //                (s_g the box-mean injection), Lambda_g = exp(-0.611 N_rt
  //                <tau_cell,g>) from the box's volume-mean opacity;
  //   otvet_background_fix: Lambda in [0, 1] for every group instead of
  //                the box's (tests); -1 (default) = from the box.
  int otvet_background = 0;
  double otvet_background_fix = -1;

  // params.txt rt_backend = serial (default) | amrex and the parameters of
  // the AMReX backend (set_rt_backend_param in rt_backend.hpp;
  // docs/stage_d.md):
  //   ray_encoding: float (default) | rstruct;
  //   amrex_max_grid_size: box size of the level's decomposition;
  //   amrex_ghosts: ghost layers of the optical depth / deposit FabArrays
  //                (2 is the reach of one substep, checked at run time;
  //                at least k+1 are used with rt_cells_per_substep = k);
  //   amrex_redist_local: cells a ray may move per substep for the local
  //                (neighbour-only) Redistribute; 0 = global (at least k+1
  //                are used with rt_cells_per_substep = k).
  //   amrex_slab: 0 (default) = boxes of amrex_max_grid_size; 1 = z-slabs
  //                of amrex_slab_planes k-planes (0 = about N / ranks, even),
  //                mapped to the ranks in z order (the decomposition of the
  //                moment RT, docs/stage_e_moments.md section 2; with
  //                amrex_state = 1 also that of the hydro and PM levels);
  //   amrex_moment_stats: the photochemistry statistics (rt_stat) of the
  //                moment RT on the level: exact (default; the serial
  //                order, a chain over the ranks) | fixed (128-bit fixed
  //                point: exact and decomposition-independent, but not
  //                the serial rounding; production runs);
  //   amrex_moment_fft_threads: the threads of the OTVET FFT plans of a
  //                component task (0 = the rank's OpenMP threads; 1 = the
  //                serial plans). Threaded plans are checked bitwise against
  //                the serial ones at their first use (the run stops on a
  //                difference); without the threaded FFTW library: 1.
  RTBackend rt_backend = RTBackend::Serial;
  RayEncoding ray_encoding = RayEncoding::Float;
  int amrex_max_grid_size = 16;
  int amrex_ghosts = 2;
  int amrex_redist_local = 3;
  bool amrex_slab = false;
  int amrex_slab_planes = 0;
  int amrex_moment_stats = 0;  // 0 exact, 1 fixed
  int amrex_moment_fft_threads = 0;  // threads of the OTVET FFT plans (0: OpenMP's)
  //   amrex_split_on_entry: 1 = a ray moved down to a finer level (Stage F3)
  //                is split on arrival as often as its new radius needs
  //                (r <= r_max(nside)), keeping its radius (no clamp to
  //                r_min + cells, which pulled the children back toward the
  //                source when they split at the next substep), if it is above
  //                the level's split threshold; 0 (default) = the next
  //                substep's split, as before (default 1 since 2026-10-20,
  //                user decision; it only acts with amrex_max_level > 0)
  int amrex_split_on_entry = 1;
  //   amrex_ghost_rule: a refined level's ray in a ghost cell outside the
  //                level (Stage F3): 3 = conserve (default since 2026-10-21,
  //                user decision; see below); 0 = sqrt (before): the
  //                ray loses 1 - sqrt(fgam_parent), its deposit goes to the
  //                parent in full; 1 = parent: the ray loses 1 - fgam_parent
  //                (photon conserving with the parent's absorption of the
  //                deposit); 2 = half: the deposit goes to the parent with
  //                weight 1/2 (a fine cell is half the coarse path) and the
  //                ray keeps sqrt(fgam_parent); 3 = conserve: the deposit
  //                goes to the parent with weight 1/(1 + sqrt(fgam_parent))
  //                (the previous substep's), the ray keeps sqrt(fgam_parent):
  //                the parent absorbs what the ray loses, half the path in
  //                thin gas, the full deposit in thick gas (docs/stage_f.md
  //                section 3: sqrt created photons just outside the level;
  //                half loses them in thick gas)
  int amrex_ghost_rule = 3;
  //   rt_level_cells_max (docs/zoom_turbulence.md section 4.4, "deep
  //                levels"): 0 (default) = a level-l ray moves
  //                rt_cells_per_substep 2^l of its cells per coarse substep
  //                (refused above 16, kMaxCellsPerSubstep: the Stage F3
  //                rule); K > 0 (a power of 2, rt_cells_per_substep <= K
  //                <= 16) = a level moves at most K of its cells per
  //                substep and takes rt_cells_per_substep 2^l / K substeps
  //                of its own per coarse substep where that is more than one
  //                (transport sub-cycling of the deep levels; rays leaving a
  //                sub-cycled level join the parent at the parent's next
  //                synchronisation). Rays only, amrex_max_level > 0.
  int rt_level_cells_max = 0;
  //   rt_absorb_diag (src/amrex/rt_absorb_diag.hpp,
  //                docs/absorbers_closures.md section 8): 1 = per hydro step
  //                the "rt_absorb" lines on stderr: the photons absorbed,
  //                the HI photoionisations and recombinations of the leaf
  //                cells by level, by distance from the nearest source and
  //                by overdensity; the neutral volume by overdensity; for
  //                the rays what they lose by their travelled distance, for
  //                the moments the absorption-weighted reduced flux and its
  //                angle to the nearest source. A diagnostic: the run's
  //                outputs are byte-identical with it on or off. 0
  //                (default) = off. rt_backend = amrex only.
  int rt_absorb_diag = 0;

  // params.txt pm_backend = serial (default) | amrex (set_pm_backend_param
  // in pm_backend.hpp; docs/stage_e_pm.md):
  //   amrex_pm_max_grid_size: box size of the PM mesh's decomposition
  //                (0 = amrex_max_grid_size; a multiple of pm_refine);
  //   amrex_pm_fft: fft of the Poisson solve: pencil (default; 1-D FFTW
  //                transforms per pencil, bitwise rank- and thread-
  //                independent) | amrex (the amrex::FFT::R2C solver).
  //   pm_gas_levels: with a refined gas hierarchy (amrex_max_level > 0,
  //                amrex_state = 1) the gas of every level enters the PM:
  //                1 (default) the mesh takes the density of the finest
  //                level covering each mesh cell and every level's cells
  //                are kicked by the mesh force over their own volume
  //                (docs/stage_f.md section 4); 0 the level-0 coupling of
  //                Stage F1 (the fine cells get the level-0 kick through
  //                the hydro's push-down). No effect without refinement.
  //   pm_level_solve: Stage G (docs/stage_g.md): with a refined gas
  //                hierarchy (amrex_max_level > 0, amrex_state = 1) the
  //                particles live on the finest level covering them, every
  //                level deposits its particles and gas on its own mesh
  //                (the level's gas grid times pm_refine), level 0 keeps
  //                the FFT and every refined level solves its own Poisson
  //                equation with AMReX's MLMG (MLPoisson, Dirichlet values
  //                from the parent's potential), the 4-point gradient and
  //                the kicks per level. 0 (default): the uniform mesh of
  //                pm_gas_levels. No effect without refinement.
  //   pm_mlmg_iters: the V-cycles of each level solve (a fixed count, so
  //                the solve is rank-independent; it stops early when the
  //                residual is below pm_mlmg_tol times the initial one);
  //   pm_mlmg_tol:   that relative residual target (0 = always the full count);
  //   pm_mlmg_bottom_sweeps: the minimum Gauss-Seidel sweeps of the bottom
  //                solve (the coarsest multigrid level; default 8, AMReX's);
  //                a rectangular level gets at least the square of its
  //                bottom grid's width (a level whose width has an odd
  //                factor, e.g. 144 = 16 x 9 cells, coarsens only to 9^3: 81
  //                sweeps); a solve ending at pm_mlmg_iters above 1e-6 is
  //                reported;
  //   pm_mlmg_bottom_scale: the width^2 rule above is ceil(scale * width^2)
  //                (default 1);
  //   pm_mlmg_verbose: 1 prints the MLMG residuals (rank 0).
  //   pm_level_subcycle: with pm_level_solve (and refinement) every refined
  //                level gets its gravity on its own time step
  //                (docs/stage_g.md section 6): its particles and gas are
  //                kicked, drifted and solved for inside its hydro substeps
  //                (kick-drift-kick, the boundary values from the parent's
  //                potential interpolated in time), level 0 keeps its one
  //                kick per base step. 0 (default): every level is kicked
  //                once per base step. Needs pm_refine = 1.
  //   pm_level_regions: a refined level made of several separate regions
  //                (several zoom regions, docs/zoom_turbulence.md 4.2) is
  //                solved one connected region at a time (each has the
  //                parent's Dirichlet data on its whole boundary, so the
  //                problems are independent; each region that fills its
  //                bounding box coarsens fully, where the whole level would
  //                coarsen only log2(blocking factor) - 1 times). -1
  //                (default): on in a zoom run whose initial conditions have
  //                several patches on a level, off otherwise; 0 off; 1 on.
  //                A level with one region is solved as before.
  PMBackend pm_backend = PMBackend::Serial;
  int amrex_pm_max_grid_size = 0;
  int amrex_pm_fft = 0;
  //   amrex_pk: the power spectrum of the data1 outputs (Pk/) with
  //   amrex_state = 1: host (default; rank 0's host PM mesh and serial FFTs,
  //   as before) or level (on the PM and gas levels with the pencil FFT and
  //   exact bin sums: rank- and thread-independent, the host's at round-off;
  //   rank 0 then frees its host PM mesh, docs/rank0_streaming.md step 11)
  int amrex_pk = 0;
  int pm_gas_levels = 1;
  int pm_level_solve = 0;
  int pm_mlmg_iters = 20;
  double pm_mlmg_tol = 1e-10;
  int pm_mlmg_bottom_sweeps = 8;
  double pm_mlmg_bottom_scale = 1.0;
  int pm_mlmg_verbose = 0;
  int pm_level_subcycle = 0;
  int pm_level_regions = -1;
  // params.txt hydro_backend = serial (default) | amrex (the unsplit step on
  // AMReX MultiFabs, MPI + OpenMP, bitwise identical to the serial unsplit
  // step; hydro_scheme = unsplit only; set_hydro_backend_param in
  // hydro_backend.hpp, docs/stage_e_hydro.md) and
  //   amrex_hydro_max_grid_size: box size of the hydro level's decomposition.
  HydroBackend hydro_backend = HydroBackend::Serial;
  int amrex_hydro_max_grid_size = 32;
  // Stage F (docs/stage_f.md): the gas hierarchy of hydro_backend = amrex.
  //   amrex_max_level: refinement levels (0 = one level, the Stage E step);
  //   amrex_refine_mass: a level-l cell is tagged when its gas mass exceeds
  //                amrex_refine_mass times the mean base-cell mass, i.e.
  //                rho/rho_avg > amrex_refine_mass * 8^l;
  //   amrex_regrid_every: regrid every n hydro calls;
  //   amrex_fine_max_grid_size, amrex_blocking_factor, amrex_n_error_buf,
  //   amrex_grid_eff: the AMReX gridding parameters of the refined levels.
  int amrex_max_level = 0;
  double amrex_refine_mass = 8.0;
  int amrex_regrid_every = 1;
  int amrex_fine_max_grid_size = 32;
  int amrex_blocking_factor = 8;
  int amrex_n_error_buf = 1;
  double amrex_grid_eff = 0.7;
  // amrex_refine_box = i0,j0,k0,i1,j1,k1 (level-0 cells, inclusive): a
  // fixed region refined to amrex_max_level in addition to the density
  // tagging (tests: a refined region around a source). Empty = none.
  // Up to 4 boxes (6 values each): box l is tagged on level l, so level l+1
  // covers it (nested regions); the last box serves the deeper levels.
  int amrex_refine_box[144] = {0, 0, 0, -1, -1, -1};  // kRefineBoxInts
  int amrex_refine_nbox = 0;
  // amrex_refine_box_fine = the same list (up to 8 boxes), box l in the
  // cells of level l (tests of deep hierarchies whose regions are smaller
  // than a base cell; docs/zoom_turbulence.md section 4.4); the deeper
  // levels take the last box refined. Sets amrex_refine_box_fine = 1.
  // Several disjoint chains of nested boxes (tests of separate deep
  // sub-regions): chains separated by ';', each the same number of boxes,
  // up to 4 chains and 24 boxes in all; box l of every chain is tagged on
  // level l (chain c's box l at amrex_refine_box[6 (c nbox + l)]).
  int amrex_refine_box_fine = 0;
  int amrex_refine_nchain = 1;
  static constexpr int kRefineBoxInts = 144;
  // WP2 of docs/zoom_turbulence.md section 4.2 (static zoom levels; needs
  // amrex_state = 1, pm_backend = amrex, pm_refine = 1 and Ndm = N; the
  // serial PM stays single-mass). set_pm_backend_param reads the keys.
  //   zoom_levels: 1 = the initial conditions are a zoom set written by
  //                tools/ics/music_convert.py (<ics>/ics_levels.txt): the
  //                dark matter is the base particles outside level 1 plus one
  //                stream per mass class (xv_dm.L<l>), each particle carrying
  //                its class mass; the contamination diagnostic is written
  //                every step (zoom.txt); the FoF is mass-weighted. 0
  //                (default): the single-mass run, byte-identical.
  //   zoom_tag:    with zoom_levels = 1 and amrex_max_level > 0: a level-l
  //                cell is tagged when it holds a particle of class > l, and
  //                every level is the bounding box of its tags (one rectangle
  //                per level, user decision 2026-10-31); 1 by default. 0: the
  //                tagging of amrex_refine_mass / amrex_refine_box only.
  //   zoom_density_tag: with zoom_tag acting, 1 keeps the gas-overdensity
  //                tagging (amrex_refine_mass) in addition; 0 (default) turns
  //                it off (the finest level must be uniform for the
  //                turbulence measurement). amrex_refine_box always acts.
  //   zoom_density_level: with zoom_density_tag = 1, the density criterion
  //                acts only on the levels >= this one (default 0: every
  //                level, the behaviour without the key). Density-only
  //                levels inside the zoom: amrex_max_level above the finest
  //                zoom class and zoom_density_level = that class, so that
  //                the base and the intermediate zoom levels are not
  //                refined by density outside the region (the threshold
  //                amrex_refine_mass * 8^l stays relative to the base cell).
  //                With a value > 0 the density tags are also confined to
  //                the zoom: on level l to the tag box of level min(l, fz)
  //                refined to level l, fz the finest level with a tag box
  //                (the box of the finest-class particles) less a margin
  //                of amrex_blocking_factor + 2 amrex_n_error_buf cells of
  //                the finest zoom level on every face, so that the
  //                density levels do not grow the zoom levels through
  //                AMReX's proper nesting.
  //   zoom_gas_ics: 1 (default with zoom_levels = 1): a refined level made
  //                at the first regrid of a run from initial conditions is
  //                filled from u_gas.init.L<l> where the file covers it (the
  //                parent's interpolation elsewhere), then averaged down; 0:
  //                always from the parent.
  int zoom_levels = 0;
  int zoom_tag = 1;
  //   zoom_tag_trim: the fraction of a level's tagging particles that its
  //                box may leave out along each axis, half at each end
  //                (default 0.01, user decision 2026-12-10: the box holds
  //                99 % of them per axis), so that a few stray particles do
  //                not stretch the level; 0: the box of every particle.
  double zoom_tag_trim = 0.01;
  int zoom_density_tag = 0;
  int zoom_density_level = 0;
  int zoom_gas_ics = 1;
  // The star-formation sink (docs/stage_f.md section 2; hydro_backend =
  // amrex): a cell above the gas overdensity sf_overdensity loses
  // min(1, sf_efficiency dt/t_ff) of its mass per hydro call, at constant
  // specific quantities, to a star particle (pm_backend = amrex with
  // amrex_state = 1; a mass loss in the hydro-only drivers). 0 = off (the
  // original).
  double sf_overdensity = 0;
  double sf_efficiency = 1;
  // the largest fraction of a cell's mass one sink event takes: 1 (default,
  // the original) lets f = 1 empty a cell, a near-vacuum next to dense gas
  // that the hydro can heat without bound (2026-11-14, the late AMR pair);
  // < 1 keeps (1 - sf_max_fraction) of it
  double sf_max_fraction = 1;
  // params.txt amrex_state = 0 (default) | 1: the gas state lives on the
  // AMReX levels between steps on one shared decomposition
  // (amrex_max_grid_size), the host arrays only on rank 0 as a mirror for
  // the outputs (amrex_state.hpp, docs/stage_e_state.md). Needs the three
  // backends and hydro_scheme = unsplit; the moment methods need
  // amrex_slab = 1 or the hierarchy, and recomb_rad works with them only
  // (check_amrex_state_param).
  bool amrex_state = false;
  // params.txt amrex_balance = 0 (default) | 1: with amrex_state = 1, the
  // shared decomposition is rebalanced before every RT step on the cost
  // cells + amrex_balance_ray_weight * rays per box (amrex_balance_method
  // = sfc | knapsack), when the balance efficiency would improve by more
  // than amrex_balance_min_gain (negative: at every RT step;
  // docs/stage_e_state.md section 5).
  bool amrex_balance = false;
  double amrex_balance_ray_weight = 10.0;
  double amrex_balance_min_gain = 0.05;
  int amrex_balance_method = 0;  // 0 sfc, 1 knapsack

  // Recombinations and recombination radiation (docs/recomb_radiation.md;
  // set_recomb_param in recomb_rad.hpp). New options, not in the original:
  //   recomb_case: B (default, the original) = case B recombination rates
  //                and cooling in photo_cell (on-the-spot); A = case A.
  //   recomb_rad:  1 = the ground-state recombinations (alpha_A - alpha_B)
  //                of every ionised cell are emitted as rays (requires
  //                recomb_case = A; with the rays legacy_rt = 0; with
  //                rt_method = m1 | otvet every cell emits into the moments).
  //   recomb_rad_lines: 1 = also the helium recombination photons that
  //                ionise H (HeI 19.8/21.2 eV lines and 2-photon, HeII
  //                Lya, 2-photon and Balmer continuum; needs recomb_rad).
  //   recomb_rad_nside: HEALPix nside of the emitted rays (12 nside^2 rays
  //                per emission; default 1, i.e. 12 rays).
  //   recomb_rad_block: emission is gathered over blocks of b^3 RT cells and
  //                launched from one cell of the block, rotating every
  //                substep (default 2).
  //   recomb_rad_pool: recombination rays are only launched while the live
  //                rays stay below this fraction of Nray_max; the rest of
  //                the emission is absorbed on the spot (default 0.75).
  //   recomb_rad_cell_onspot: tau > 0 = a cell whose own optical depth at
  //                the HI edge (group 1, where the HI recombination photons
  //                are) exceeds tau keeps its recombination photons on the
  //                spot (case B) even when its block launches; 0 (default) =
  //                the block decides for all its cells
  //                (docs/rt_methods_512.md section 6c).
  bool recomb_case_A = false;
  bool recomb_rad = false;
  bool recomb_rad_lines = false;
  int recomb_rad_nside = 1;
  int recomb_rad_block = 2;
  double recomb_rad_pool = 0.75;
  double recomb_rad_cell_onspot = 0;

  // Plane-parallel RT-domain mode (docs/plane_parallel.md; set_plane_param
  // in plane_parallel.hpp). New, not in the original; off by default:
  //   plane_parallel: 1 = the RT's only sources are the faces of cubic RT
  //                domains: one ray per face cell per substep along the
  //                axis, never split or merged, deleted at the domain's far
  //                face; the halo sources are not used, the rays are not
  //                redshifted (they live a domain crossing). The spectrum
  //                is J_nu ~ nu^-plane_alpha between 1 Ry and
  //                plane_nu_max_ry Ry in 5 bins of equal photon number
  //                (each group's effective frequency is its bin's
  //                photon-weighted mean), the amplitude the one that gives
  //                Gamma_HI = plane_gamma12 * 1e-12 s^-1 in the source
  //                cells (fixed in time: the photon density does not
  //                dilute with the expansion). legacy_rt = 0, rt_method =
  //                rays, ray_encoding = float, no recomb_rad, no refinement.
  //   plane_ndom:  domains per dimension (Nrt / plane_ndom cells each; 1 =
  //                the whole box, sources on the box faces: one front
  //                crossing the entire box with a single face);
  //   plane_faces: the faces that emit, bit 2*axis (+) and 2*axis+1 (-):
  //                params.txt "+x +y" (the default: two orthogonal
  //                directions, one face per domain and direction, as DM20
  //                and C26), any of +x -x +y -y +z -z;
  //   plane_gamma12: Gamma_HI in the source cells in 1e-12 s^-1 (C26: 0.3);
  //   plane_z_re:  the turn-on redshift (apps/radhydro: hydro and gravity
  //                only before it; the hydro step before it lands on it
  //                exactly; required there, ignored by rt_driver);
  //   plane_alpha, plane_nu_max_ry: the spectral index and the upper edge.
  bool plane_parallel = false;
  //   plane_transport: rays (0, default) = the face packets are rays of the
  //                ray pool (one ray object per face cell per substep);
  //                sweep (1) = the packets in flight are a field of
  //                kNfreq floats per cell and lit direction, shifted
  //                along its axis by rt_cells_per_substep cells every
  //                substep through the same cast, physics and attenuation
  //                kernels (src/plane_sweep.cpp, the backend's PF fields):
  //                no ray pool (no Nray_max limit), a fifth of the memory,
  //                no sorting or migration. The same photons to round-off.
  //                The packets in flight are not checkpointed (a restart
  //                refills the domains within one crossing).
  int plane_transport = 0;
  int plane_ndom = 1;
  int plane_faces = 0x5;  // +x +y
  double plane_gamma12 = 0.3;
  double plane_z_re = -1;
  double plane_alpha = 1.5;
  double plane_nu_max_ry = 4.0;
  // params.txt plane_packet_rescale (set_plane_param; docs/plane_parallel.md
  // "Packet rescaling"; user request 2026-11-05). plane_transport = sweep
  // only. A packet in flight holds the photons its face emitted in one RT
  // substep (gamma * dtsec_rt at launch) and moves rt_cells_per_substep
  // cells every substep, and a cell's rates are its absorbed photons over
  // the current dtsec_rt. 0 (default) = as before: when dtsec_rt changes
  // (a new hydro step, the c_reduced_schedule switch, a landing step) the
  // packets launched at the old dtsec_rt give rates off by dt_old/dt_new
  // until they leave the domain, a wave that crosses every domain. 1 = at
  // the first substep with a new dtsec_rt, every packet in flight is
  // multiplied by dt_new/dt_old, so it holds the photons of one current
  // substep (the photon density follows F / c_reduced); the change counts
  // as emitted in the photon bookkeeping (stats.txt plane_emitted).
  bool plane_packet_rescale = false;
  // Caps on the hydro step (docs/zoom_turbulence.md section 4.4, the T4
  // test; timestep_core in cosmology.cpp), both off (0) by default:
  //   dt_max_myr:      the hydro step is at most this many Myr;
  //   rt_substeps_max: the hydro step is shortened so that it holds at
  //                    most this many RT substeps (1: the hydro step is the
  //                    light crossing of rt_cells_per_substep cells at
  //                    c_reduced, i.e. the RT and the hydro are coupled
  //                    every substep).
  double dt_max_myr = 0;
  int rt_substeps_max = 0;
  // P11 (docs/port_notes.md 5b; photo_cell's rho_source factor): false =
  // the original: a cell denser than rho_source = 50 times the mean removes
  // only the fraction exp(-(delta - 50)/50) of the photons its
  // photoionisations used from the radiation, so dense gas is ionised
  // without consuming photons (no self-shielding of dense cells); true =
  // every photoionisation consumes its photon. Part of legacy_physics = 0
  // since 2026-10-28 (user decision); not mirrored in the Fortran harnesses
  // (a new flag), so the Fortran comparisons of legacy_physics = 0 set
  // photon_consume_dense = 0. Rays (serial, sweep, AMReX) and the moment RT.
  bool photon_consume_dense = false;
  // The params.txt key photon_consume_dense: -1 (default) follows
  // legacy_physics (P11 is part of legacy_physics = 0 since 2026-10-28),
  // 0 | 1 override in either mode.
  static bool photon_consume_dense_effective(int key, bool legacy_physics) {
    return key < 0 ? !legacy_physics : key == 1;
  }
  // params.txt land_outputs (set_plane_param): 1 = the hydro step before a
  // zdata1 output ends exactly on it (apps/radhydro sets land_a to the next
  // output's scale factor before every step; timestep_core clips da to it),
  // so that the outputs of runs with different step caps are at the same
  // time. 0 (default) = the original: the first step past the redshift.
  bool land_outputs = false;
  double land_a = 0;  // the next landing scale factor (0 = none); set per step by the driver
  // params.txt plane_turnon_cfl, plane_turnon_temp (set_plane_param;
  // docs/plane_parallel.md "Turn-on and the step caps"; user request
  // 2026-10-28). Plane-parallel mode only (plane_parallel = 1 with
  // plane_z_re >= 0; nothing changes otherwise). The hydro step runs before
  // the RT of the same interval, so the RT heating reaches the hydro only
  // at the next step, and the step starting at the turn-on is sized by the
  // cold gas's signal speed. plane_turnon_cfl = 1 (default): the step that
  // starts at plane_z_re (the first with the RT on) is at most the CFL step
  // 2 dt_gas_factor / (cmax_gas + c_hot), c_hot the sound speed of fully
  // ionised gas at plane_turnon_temp (K, default 2e4), times
  // plane_turnon_courant (default 0.05, user decision 2026-10-28: the T4
  // test at 64^3 needs a turn-on step of ~1 Myr to remove the lag, which 1,
  // the CFL step with c_hot alone, does not: docs/plane_parallel.md);
  // plane_turnon_cfl = 0 = the uncapped step (the behaviour before
  // 2026-10-28).
  int plane_turnon_cfl = 1;
  double plane_turnon_temp = 2e4;
  double plane_turnon_courant = 0.05;
  // params.txt plane_couple_courant (set_plane_param; docs/plane_parallel.md
  // "Turn-on and the step caps"; user decision 2026-10-30). Plane-parallel
  // mode only. Every step from plane_z_re on is at most plane_couple_courant
  // dx / c_hot (dx the proper cell, c_hot as for the turn-on step): the RT
  // heating and cooling meet the hydro once per step, and with the CFL step
  // (~0.45 dx / c_hot after the turn-on) gas next to a cooling clump can be
  // drained and heated numerically within one coupling interval (the hot
  // cells of the C1 ladder). A cap that scales with the cell, unlike
  // dt_max_myr. 0 (default) = off; make_production.py --plane-parallel
  // writes 0.15.
  double plane_couple_courant = 0;
  // params.txt plane_xray_substeps (set_plane_param; docs/plane_parallel.md):
  // plane-parallel mode with xray_heating only. Before plane_z_re the RT
  // runs only for the uniform X-ray background (no rays), so each hydro step
  // takes this many RT substeps instead of the light crossings at c_reduced.
  // 0 (default): the light crossings, the original count.
  int plane_xray_substeps = 0;

  // Ngas = Nrt = N; Ndm <= 0 means the original's Ngas/2; box in Mpc/h.
  static Config make(int N, int nray_max_factor = 64, int Ndm = -1, double box = 5);
};

}  // namespace radray
