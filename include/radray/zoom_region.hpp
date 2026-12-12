// Diagnostics of the refined region (WP6 of docs/zoom_turbulence.md section
// 4.6; radhydro's zoom_movie and zoom_cube): a box of the hierarchy at the
// finest resolution, streamed onto rank 0 in z-slabs. Each fine cell takes
// the values of the finest level that covers it (a coarser cell fills its
// fine cells unchanged: piecewise-constant injection) and the index of that
// level. A movie frame is such a box one cell thick; the cube is the
// bounding box of a level.
//
// This header is AMReX-free; with RADRAY_AMREX off the functions throw
// (src/amrex/gas_state_stub.cpp). Needs amrex_state = 1 (the gas on the
// levels). Implemented in src/amrex/zoom_region.cpp.
#pragma once
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

namespace radray {

struct Simulation;

// The fields of a cell. rho: the gas density in units of the mean baryon
// density (the RT cells' rhog); temp [K] and xHI (the neutral hydrogen
// fraction n_HI / n_H): the RT cells' temp and fHI; gammaHI: Gamma_HI of the
// last RT substep [1/s] (the RT cells' gamma(1); 0 before the first RT
// step); vx, vy, vz: the gas velocity, proper peculiar km/s (momentum over
// density times vel_unit, as the movie's vmag).
//
// Derived from the velocities of neighbouring cells (not in the default
// lists): vort, the magnitude of the vorticity |curl v| in km/s per proper
// kpc. Differences of the streamed fine cells: centred over the two
// neighbours, (v(i+1) - v(i-1)) / 2 cells, one-sided at the faces of the
// stencil box (amrex_zoom_region_stream), zero along an axis on which the
// stencil box is one cell thick; in double from the float velocities, |curl|
// = sqrt(wx^2 + wy^2 + wz^2) / cell. Fine cells filled from one coarser
// cell have equal velocities: zero differences inside the coarse cell and
// steps at its faces (the level index tells).
enum ZoomField { kZfRho = 0, kZfTemp, kZfXHI, kZfGammaHI, kZfVx, kZfVy, kZfVz, kZfCount, kZfVort = kZfCount, kZfAll };
// The name of a field and the reverse (-1: no such field)
inline const char* zoom_field_name(int f) {
  static const char* const names[kZfAll] = {"rho", "temp", "xHI", "gammaHI", "vx", "vy", "vz", "vort"};
  return f >= 0 && f < kZfAll ? names[f] : "";
}
inline int zoom_field_index(const std::string& name) {
  for (int f = 0; f < kZfAll; ++f)
    if (name == zoom_field_name(f)) return f;
  return -1;
}

// The geometry of the refined region in cells of the finest level in use.
// lo, n: the bounding box of the grids of `level` (first cell and count per
// axis); nf: the fine cells across the whole box (N 2^finest). Without a
// refined level the region is the whole box.
struct ZoomRegionGeom {
  int finest = 0, level = 0, nf = 0;
  int lo[3] = {0, 0, 0}, n[3] = {0, 0, 0};
  // the middle plane of the finest level's bounding box along each axis
  // (the default plane of zoom_gas_slice.bin, amrex_hydro_gas_slice)
  int mid[3] = {0, 0, 0};
};
// region_level: the level whose bounding box is the region; <= 0 or beyond
// the finest level in use: the finest level in use. Every rank gets the
// result (no communication: the grids are known on every rank).
ZoomRegionGeom amrex_zoom_region_geom(int region_level);

// A run of consecutive z-planes of the region on rank 0: planes k0 .. k0 +
// nk - 1 of the box (0-based within the box), nx by ny cells each, x
// fastest; per cell the requested fields in the order asked and then the
// level index as a float: data[(i + nx (j + ny (k - k0))) * ncomp + m],
// ncomp = fields + 1.
struct ZoomRegionSlab {
  int k0 = 0, nk = 0, nx = 0, ny = 0, ncomp = 0;
  const float* data = nullptr;
  std::int64_t ncell() const { return static_cast<std::int64_t>(nk) * nx * ny; }
};
using ZoomRegionFn = std::function<void(const ZoomRegionSlab&)>;

// Streams the box lo .. lo + n - 1 (cells of the finest level in use, inside
// the domain) onto rank 0 in z order: fn(slab) on rank 0 only. Collective.
// Rank 0's transient is one slab (at most about max_slab_cells fine cells,
// at least one plane); no rank holds the box, and no message exceeds 2^31
// bytes.
//
// from_rt = false: rho, temp, xHI and the velocities are derived from the
// gas state of the levels (u, e, w) with the RT's own gas -> RT-cell kernel
// (rrk::prep_cell), so they are current after a hydro step and equal the RT
// cells' after an RT step; gammaHI comes from the RT levels' cells (the
// finest RT level that covers the cell; zero without an RT level).
// from_rt = true: every field from the RT levels' cells, which are the
// current ones inside an RT step (the gas state is updated when the RT step
// ends): for the movie frames written from the RT substeps.
//
// vort (kZfVort) needs the velocities of the neighbouring cells: the stream
// then gathers the box grown by one cell on every side, cut to the stencil
// box stencil_lo .. stencil_lo + stencil_n - 1 (which must contain the box;
// null: the box itself, so one-sided differences at all its faces, as the
// cube), and holds two slabs on rank 0. A frame one cell thick passes the
// plane and its two neighbours as the stencil box along its normal.
void amrex_zoom_region_stream(Simulation& s, const int lo[3], const int n[3], const std::vector<int>& fields,
                              bool from_rt, const ZoomRegionFn& fn, std::int64_t max_slab_cells = std::int64_t(1) << 22,
                              const int* stencil_lo = nullptr, const int* stencil_n = nullptr);

}  // namespace radray
