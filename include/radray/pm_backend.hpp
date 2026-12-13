// The PM backend switch (docs/stage_e_pm.md): pm_backend = serial (the
// original's linked lists, float CIC and FFTW on the host, src/pm.cpp) |
// amrex (the dark matter in an AMReX ParticleContainer, int64 fixed-point
// CIC deposits, the Poisson solve on an AMReX level of the PM mesh and the
// kicks of the particles and the gas on that level, src/amrex/pm_level.cpp,
// MPI + OpenMP). This header is AMReX-free; with RADRAY_AMREX off the
// amrex_pm_* functions are stubs that throw (src/amrex/pm_level_stub.cpp).
// The process functions (backend_init, io_rank, ...) are those of
// rt_backend.hpp: one amrex::Initialize serves both backends.
#pragma once

#include <cstdint>
#include <string>

#include <vector>

#include "radray/config.hpp"
#include "radray/cosmology.hpp"
#include "radray/hydro_backend.hpp"
#include "radray/zoom_levels.hpp"

namespace radray {

namespace pm {
struct PMState;
}

// Parameters: pm_backend, amrex_pm_max_grid_size, amrex_pm_fft, amrex_pk,
// pm_gas_levels; the level Poisson solve (docs/stage_g.md): pm_level_solve,
// pm_mlmg_iters, pm_mlmg_tol, pm_mlmg_bottom_sweeps, pm_mlmg_bottom_scale,
// pm_mlmg_verbose, pm_level_subcycle, pm_level_regions; the static zoom levels: zoom_levels,
// zoom_tag, zoom_density_tag, zoom_gas_ics; false for any other key.
bool set_pm_backend_param(Config& c, const std::string& key, const std::string& val);
void copy_pm_backend_param(const Config& from, Config& to);
std::string pm_backend_summary(const Config& c);
// Throws for a combination the backend does not implement or a build
// without AMReX.
void check_pm_backend_param(const Config& c);
inline bool use_amrex_pm(const Config& c) { return c.pm_backend == PMBackend::AMReX; }

// One PM step on the level, in place of the host's link_dm /
// calc_density_field / calc_gravity_field / calc_kick (the two drifts of
// particle_mesh stay on the host, before and after): the particles of s.xv
// (after the first drift) and the gas of u_gas (and v_gas or e_gas) are
// copied onto the level at the start, the kicked velocities and gas are
// gathered back onto every rank at the end. s.density is left as the
// potential on the mesh (pm_driver writes it), as the host code does.
// calc_kick's amax/arms/vmax/vrms go into clk as on the host.
void amrex_pm_step(pm::PMState& s, float* u_gas, float* v_gas, SimClock& clk, const Units& u);
void amrex_pm_step_unsplit(pm::PMState& s, float* u_gas, const float* e_gas, double eta1,
                           SimClock& clk, const Units& u);
// The fields alone (tests): the density of s.xv (no drift) and u_gas, the
// potential and the mesh force on the level, gathered into s.density (the
// potential, as calc_gravity_field leaves it) and s.fmesh (fmesh_valid =
// true), so the host's force_at and gas_force read the backend's mesh.
void amrex_pm_fields(pm::PMState& s, const float* u_gas, double scalefactor);
// amrex_pk = level (docs/rank0_streaming.md step 11): calc_power_spectrum on
// the levels: the dark matter's CIC density on the PM mesh (Nm) and the gas
// density of the gas state (Ngas), each through the pencil FFT, binned as
// calc_pk_3d (pk_dm deconvolved, pk_gas not) with exact (fixed-point) sums.
// Collective; every rank gets the result. Needs amrex_state = 1 and the
// particles on level 0 only (no pm_level_solve).
void amrex_pm_power_spectrum(pm::PMState& s, double box, std::vector<double>& pk_dm, std::vector<double>& pk_gas);
// pm_level_solve tests (docs/stage_g.md): after amrex_pm_fields, the force
// a particle at each position of xs (DM-grid units, 3 per point) would
// receive from the finest level covering it, in level-0 mesh units (what
// kick_dm adds to its velocity times x_dm_m / dt_sim), 3 per point into F.
// Collective; the result on every rank. levels (optional): the level each
// point's force came from.
void amrex_pm_force_at(pm::PMState& s, const std::vector<float>& xs, std::vector<double>& F,
                       std::vector<int>* levels = nullptr);
// One line of the backend's phase timers ("" without the level)
std::string amrex_pm_timers(const pm::PMState& s);
// amrex_state = 1 (amrex_state.hpp, docs/stage_e_state.md): the particles
// live on the level between steps. load: rank 0's s.xv onto the level
// (broadcast in chunks, every rank keeps its own; the ICs and a restart);
// gather: the level's particles into rank 0's s.xv by id (the mirror, for
// the halo finder, the summaries, the outputs and the checkpoint); drift:
// calc_drift on the level followed by a Redistribute. All collective.
void amrex_pm_load_particles(pm::PMState& s);
// zoom_levels = 1 (zoom_levels.hpp, docs/zoom_turbulence.md section 4.2;
// amrex_state = 1, pm_refine = 1). Both collective, the result on every rank.
// zoom_boxes: the tags by particle mass class as one box per level l = 0 ..
// nlev - 1, boxes[6 l ..] = the first level-l cell and the cell count per
// axis of the shortest periodic arcs that hold every cell with a particle
// of class > l (count 0: none; first + count may exceed the level's width,
// a box across the periodic boundary).
// zoom_contamination: per mass class, the particles inside the hierarchy's
// level `level` = min(finest class, finest level in use), their total, and
// those inside the tag box of the finest class (boxes of zoom_boxes: the
// bounding box of the finest-class particles in the cells of the level
// above; the particles of coarser classes in it are the contamination of the
// Lagrangian region itself, whatever the level's padding).
struct ZoomContamination {
  int level = 0;
  std::int64_t cells = 0;             // the cells of that level
  std::vector<std::int64_t> inside;   // per class
  std::vector<std::int64_t> total;    // per class
  std::vector<std::int64_t> in_box;   // per class: inside the finest class's tag box
};
// trim (zoom_tag_trim): the fraction of a level's tagging particles its box
// may leave out per axis, half at each end of the arc (0: none).
void amrex_pm_zoom_boxes(pm::PMState& s, int nlev, std::vector<std::int64_t>& boxes, double trim = 0.0);
void amrex_pm_zoom_contamination(pm::PMState& s, const std::vector<std::int64_t>& boxes, ZoomContamination& zc);
// Several zoom regions (the mass classes have a patch table,
// ParticleClasses::regions(); docs/zoom_turbulence.md 4.2, "Several
// disjoint regions per level"). zoom_regions: the tag boxes of levels
// 0 .. nlev - 1, one per patch of the level below each merged by the rule
// of zoom::merge_region_boxes (grow = amrex_n_error_buf, bf =
// amrex_blocking_factor / 2, eff = amrex_grid_eff); patch_boxes (optional)
// every patch's own box before the merging (zoom::region_tag_boxes).
// region_contamination: per finest region (a patch without children, its
// box from patch_boxes), the particles of each class inside its box and
// inside the connected region of the hierarchy's level min(its level, the
// finest in use) that holds its box's centre. Both collective, the result on
// every rank.
struct ZoomRegionContamination {
  int patch = 0;                      // the leaf patch (ParticleClasses index)
  int level = 0;                      // the hydro level examined
  std::int64_t cells = 0;             // the cells of its region there (0: none holds the centre)
  std::int64_t lo[3] = {0, 0, 0}, hi[3] = {0, 0, 0};  // that region's bounding box (level cells, inclusive)
  std::vector<std::int64_t> inside;   // per class: inside that region
  std::vector<std::int64_t> in_box;   // per class: inside the patch's tag box
};
void amrex_pm_zoom_regions(pm::PMState& s, int nlev, double trim, int grow, int bf, double eff,
                           std::vector<zoom::RegionBox>& boxes, std::vector<zoom::RegionBox>* patch_boxes = nullptr);
void amrex_pm_zoom_region_contamination(pm::PMState& s, const std::vector<zoom::RegionBox>& patch_boxes,
                                        std::vector<ZoomRegionContamination>& out);
void amrex_pm_gather_particles(pm::PMState& s);
void amrex_pm_drift(pm::PMState& s, double dt_sim);
// The star-formation sink's particles (docs/stage_f.md section 2; needs
// amrex_state = 1). add: this rank's sink events become star particles
// (ids Npart + 1 + s.nstar ..., a global prefix count; collective), with
// a_form; gather: every star into rank 0's s.stars (collective; returns
// the count on every rank); load: s.stars (the same list on every rank, a
// checkpoint read) onto the level, each rank keeping its own.
// pm_level_subcycle (docs/stage_g.md section 6; pm_level_solve with
// refinement): subcycled is s.pc.subcycle; then the PM step (after the
// first hydro call) kicks level 0's particles and gas only and defers
// level 0's second drift, and the caller calls amrex_pm_subcycle_call before
// each of the base step's two hydro calls (clk at that call's start: the
// refined levels' gravity runs inside it) and amrex_pm_subcycle_finish after
// the second (level 0's deferred drift, every particle onto its level, the
// kick statistics into clk). Collective.
bool amrex_pm_subcycled(const pm::PMState& s);
void amrex_pm_subcycle_call(pm::PMState& s, const SimClock& clk);
void amrex_pm_subcycle_finish(pm::PMState& s, SimClock& clk);
std::int64_t amrex_pm_add_stars(pm::PMState& s, const std::vector<SinkEvent>& ev, double a_form);
std::int64_t amrex_pm_gather_stars(pm::PMState& s);
void amrex_pm_load_stars(pm::PMState& s);

}  // namespace radray
