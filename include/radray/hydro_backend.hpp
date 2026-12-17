// The hydro backend switch (docs/stage_e_hydro.md): hydro_backend = serial
// (the unsplit step on the host arrays, src/hydro_unsplit.cpp) | amrex (the
// same step on AMReX MultiFabs, src/amrex/hydro_level.cpp, MPI + OpenMP;
// hydro_scheme = unsplit only). This header is AMReX-free; with
// RADRAY_AMREX off the amrex_hydro_* functions are stubs that throw
// (src/amrex/hydro_level_stub.cpp). The process functions (backend_init,
// io_rank, ...) are those of rt_backend.hpp: one AMReX/MPI process set-up
// serves both backends.
//
// Stage E1 model: every rank holds the full host state (GasGrid); a step
// copies the rank's boxes in from it, sub-cycles the unsplit kernel on the
// level, and gathers the result back onto every rank (MPI_Allgatherv), so
// the host state stays complete on every rank until the PM, the halo finder
// and the I/O are distributed too.
#pragma once

#include <cstdint>
#include <functional>
#include <string>
#include <vector>

#include "radray/config.hpp"
#include "radray/cosmology.hpp"
#include "radray/grid.hpp"
#include "radray/hydro.hpp"

namespace radray {

// Parameters: hydro_backend, amrex_hydro_max_grid_size; the gas hierarchy
// of Stage F (docs/stage_f.md): amrex_max_level, amrex_refine_mass,
// amrex_regrid_every, amrex_fine_max_grid_size, amrex_blocking_factor,
// amrex_n_error_buf, amrex_grid_eff, amrex_refine_box; the star-formation
// sink: sf_overdensity, sf_efficiency, sf_max_fraction; false for any other key.
bool set_hydro_backend_param(Config& c, const std::string& key, const std::string& val);
void copy_hydro_backend_param(const Config& from, Config& to);
std::string hydro_backend_summary(const Config& c);
// Throws for a combination the backend does not implement (hydro_scheme =
// legacy, a refined level whose boxes are not multiples of
// amrex_blocking_factor, ...) or a build without AMReX; also refuses
// sf_overdensity > 0 with the serial split hydro.
void check_hydro_backend_param(const Config& c);
inline bool use_amrex_hydro(const Config& c) { return c.hydro_backend == HydroBackend::AMReX; }

// Advances the gas by dt (code time) with the unsplit kernel on the level,
// sub-cycled on its CFL condition exactly as hydro_step_unsplit, and
// updates hs.ucounters; called by hydro_step_unsplit after fold_frame.
// gas.u/w/e are the complete host arrays on every rank, in and out.
// scalefactor: the sink's free-fall time (unused with sf_overdensity = 0).
void amrex_hydro_step(const Config& cfg, const Units& un, double dt, double scalefactor, GasGrid& gas,
                      HydroState& hs);
// The star-formation sink (docs/stage_f.md section 2): one event per cell
// and hydro call that lost mass. x: the cell centre in level-0 cell units;
// v: the gas velocity (gas-cell units per code time); mass: the mass
// removed, in units of the mean matter density times a level-0 cell
// volume. take_sink_events moves this rank's events of the last call out
// (empty with sf_overdensity = 0).
struct SinkEvent {
  float x[3], v[3];
  float mass;
};
void amrex_hydro_take_sink_events(std::vector<SinkEvent>& out);
// One line of the level's phase timers ("" without a level)
std::string amrex_hydro_timers();
// Frees the level (backend_finalize calls it before amrex::Finalize)
void amrex_hydro_release();
// Stage F (docs/stage_f.md): the finest level in use (0 without refinement);
// the refined levels to and from a directory of AMReX VisMF files (the
// checkpoint; nothing with amrex_max_level = 0). read builds the level if
// needed. Collective.
int amrex_hydro_finest_level();
void amrex_hydro_write_levels(const std::string& dir);
void amrex_hydro_read_levels(const Config& cfg, int N, const std::string& dir);
// zoom_levels = 1 (docs/zoom_turbulence.md section 4.2; config.hpp).
// set_zoom_tags: the tags by particle mass class for the regrids that
// follow, one box per level (amrex_pm_zoom_boxes: boxes[6 l ..] = the first
// level-l cell and the count per axis, a periodic arc); density_tag keeps
// the gas-overdensity tagging in addition.
// set_level_ics: the refined levels the next regrid makes are filled from
// <ics_dir>/u_gas.init.L<l> where the file covers them, and the parents
// averaged down; one shot, for a run from initial conditions. cell: the
// base level's treatment of one cell of the file (the driver's
// pm::ics_gas_cell and unsplit_init_e: u(5) in place, the species w(4) and
// the thermal energy e out).
// level_boxes: per refined level in use, the bounding box of its grids in
// its own cells (lo(3), hi(3)) and its cell count: 7 numbers per level.
// gas_slice: one plane of the gas at the finest resolution, from the finest
// level covering each fine cell, inside the window of the refined region
// (win: first fine cell and length along the two in-plane axes; the
// bounding box of level 1's grids, the whole plane without refined levels,
// so the size follows the region and not the box): (kGasSliceComps, win[2],
// win[3]) floats in Fortran order, the in-plane axes in the order x, y, z
// without the slice's axis; the components are u(1..5) (density, momenta,
// total energy), the thermal energy e and the level. The plane is the fine
// plane just above the middle of base cell base_index, or with base_index
// < 0 the middle of the finest level's bounding box. nf: the fine cells
// across the whole box. Collective; every rank gets the result.
constexpr int kGasSliceComps = 7;
// region >= 0 (several zoom regions): the plane through the middle of the
// finest level's connected region `region` (numbered by its smallest box),
// the window that of the level-1 region holding it.
void amrex_hydro_gas_slice(int axis, int base_index, std::vector<float>& out, int& nf, int& finest, int& plane,
                           int win[4], int region = -1);
// Several zoom regions (user design, 2026-12-13): the leaf regions of the
// hierarchy (a connected region of a refined level with no finer level
// inside its bounding box; the finest level first), and for leaf `leaf`
// the nested slices of one plane normal to `axis` through the middle of
// the leaf: per level l from the leaf's level L down to 0, the level-l
// cells of that plane inside the bounding box of the level-l region
// holding the leaf (the leaf's box on L, the whole plane on 0), at level
// l's resolution; the finer levels appear there averaged down. data:
// (kGasSliceComps, win[2], win[3]) floats in Fortran order as above, the
// last component the finest level covering the cell; win: the window's
// first cell and size in level-l cells along the two in-plane axes; plane:
// the level-l plane index. Collective; every rank gets the result.
struct GasSliceLevel {
  int level = 0, plane = 0;
  int win[4] = {0, 0, 0, 0};
  std::vector<float> data;
};
int amrex_hydro_leaf_regions();
void amrex_hydro_gas_slice_stack(int axis, int leaf, std::vector<GasSliceLevel>& out, int& leaf_level);
// The connected regions of refined level lev (0 without the level).
int amrex_hydro_level_regions(int lev);
// density_level (zoom_density_level): the density criterion acts only on
// the levels >= it (0: every level).
void amrex_hydro_set_zoom_tags(const std::vector<std::int64_t>& boxes, bool density_tag, int density_level = 0);
// Several zoom regions: the tag boxes of every level, 7 numbers each (level,
// first cell and count per axis; zoom::RegionBox), tagged in addition to
// (and in place of an empty) amrex_hydro_set_zoom_tags box list.
void amrex_hydro_set_zoom_region_tags(const std::vector<std::int64_t>& rboxes);
using LevelIcsCell = std::function<void(float* u, float* w, float& e)>;
void amrex_hydro_set_level_ics(const std::string& ics_dir, LevelIcsCell cell);
std::vector<std::int64_t> amrex_hydro_level_boxes();
// Per refined level and connected region, 9 numbers: level, region, the
// bounding box (lo, hi: level cells, inclusive), the cells
std::vector<std::int64_t> amrex_hydro_level_region_boxes();

}  // namespace radray
